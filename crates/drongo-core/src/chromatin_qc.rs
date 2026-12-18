//! Lightweight internal enriched-window pass (`< 0.3 s` on in-memory nuclear fragments),
//! ENCODE TSS enrichment on 5' Tn5 cut sites, insert-size nucleosome periodicity QC,
//! external `--peaks <bed>` loader, `.chromatin_qc.tsv`, and unified 2-line horizontal `.qc.tsv`.

use crate::{DrongoError, Result};
use drongo_align::{AssayPreset, LibraryComplexity, Tn5ShiftMode, UniqueFragment};
use drongo_index::seq::canonical_chrom_loris;
use drongo_index::{IntervalRecord, MmapDidx};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use genomics_core::stats::poisson_sf;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

/// Resolution of the internal enriched-window pass (200 bp bins).
pub const ENRICH_BIN_BP: u32 = 200;

/// One internal enriched window (strictly for FRiP, off-peak background masking & variant/ASCA scope).
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct EnrichedWindow {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
}

/// Insert-size distribution & nucleosome periodicity summary.
#[derive(Clone, Debug, Default)]
pub struct InsertSizeQc {
    pub paired_fragments: u64,
    pub mean_bp: f64,
    pub median_bp: u32,
    /// Nucleosome-free region fraction (`< 100 bp`).
    pub nfr_frac: f64,
    /// Mononucleosome fraction (`180..=247 bp`).
    pub mono_nuc_frac: f64,
    /// Dinucleosome fraction (`315..=473 bp`).
    pub di_nuc_frac: f64,
    /// Trinucleosome fraction (`558..=615 bp`).
    pub tri_nuc_frac: f64,
    /// Ratio of NFR to mononucleosome fragments (ATAC/CUT&RUN QC).
    pub nfr_to_mono_ratio: f64,
    /// Nucleosome periodicity score (`mono_peak_density / trough_120_150_density`).
    pub periodicity_score: f64,
}

impl InsertSizeQc {
    /// Summarize from a `0..=2000` bp insert-size histogram (`hist[len] = count`).
    pub fn from_histogram(hist: &[u64]) -> Self {
        let total: u64 = hist.iter().sum();
        if total == 0 {
            return Self::default();
        }
        let mut weighted_sum = 0u64;
        let mut cum = 0u64;
        let half = total.div_ceil(2);
        let mut median_bp = 0u32;
        let mut found_med = false;

        let mut nfr = 0u64;
        let mut mono = 0u64;
        let mut di = 0u64;
        let mut tri = 0u64;
        let mut mono_peak = 0u64;
        let mut trough = 0u64;

        for (len, &cnt) in hist.iter().enumerate() {
            if cnt == 0 {
                continue;
            }
            weighted_sum = weighted_sum.saturating_add((len as u64).saturating_mul(cnt));
            cum += cnt;
            if !found_med && cum >= half {
                median_bp = len as u32;
                found_med = true;
            }
            if len < 100 {
                nfr += cnt;
            } else if (180..=247).contains(&len) {
                mono += cnt;
            } else if (315..=473).contains(&len) {
                di += cnt;
            } else if (558..=615).contains(&len) {
                tri += cnt;
            }
            if (185..=215).contains(&len) {
                mono_peak += cnt;
            }
            if (125..=155).contains(&len) {
                trough += cnt;
            }
        }
        let tf = total as f64;
        let nfr_frac = (nfr as f64) / tf;
        let mono_nuc_frac = (mono as f64) / tf;
        let di_nuc_frac = (di as f64) / tf;
        let tri_nuc_frac = (tri as f64) / tf;
        let nfr_to_mono_ratio = if mono > 0 {
            (nfr as f64) / (mono as f64)
        } else {
            0.0
        };
        let periodicity_score = if trough > 0 {
            (mono_peak as f64) / (trough as f64)
        } else {
            0.0
        };
        Self {
            paired_fragments: total,
            mean_bp: (weighted_sum as f64) / tf,
            median_bp,
            nfr_frac,
            mono_nuc_frac,
            di_nuc_frac,
            tri_nuc_frac,
            nfr_to_mono_ratio,
            periodicity_score,
        }
    }
}

/// Complete Phase 1 chromatin QC summary emitted to `.chromatin_qc.tsv` (and `.qc.tsv`).
#[derive(Clone, Debug)]
pub struct ChromatinQcReport {
    pub sample_name: String,
    pub assay: AssayPreset,
    pub total_read_pairs: u64,
    pub mapped_pairs: u64,
    pub concordant_pairs: u64,
    pub chrm_pairs: u64,
    pub chrm_pct: f64,
    pub blacklist_frags: u64,
    pub blacklist_pct: f64,
    pub adapter_trimmed_pct: f64,
    pub polyg_trimmed_pct: f64,
    pub complexity: LibraryComplexity,
    pub insert_qc: InsertSizeQc,
    pub tss_enrichment: f64,
    pub tss_sites_evaluated: usize,
    pub internal_windows_count: usize,
    pub internal_windows_bp: u64,
    pub internal_window_frip: f64,
    pub external_peaks_count: Option<usize>,
    pub external_peak_frip: Option<f64>,
    pub track_norm_mode: String,
    pub track_scale_factor: f64,
    pub cpm_scale_factor: f64,
    pub spikein_species: String,
    pub spikein_unique_reads: u64,
    pub spikein_scale_factor: Option<f64>,
    pub elapsed_secs: f64,
}

/// Load external user peaks (`--peaks <bed>`, plain or `.gz`, 0-based half-open) sorted & merged per chrom.
pub fn load_peaks_bed(path: &Path, didx: &MmapDidx) -> Result<Vec<EnrichedWindow>> {
    let mut f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    f.seek(SeekFrom::Start(0))?;
    let mut rdr: Box<dyn BufRead> = if n >= 2 && magic == [0x1F, 0x8B] {
        Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(f))))
    } else {
        Box::new(BufReader::new(f))
    };

    let mut canon_to_cid: FxHashMap<String, u32> = FxHashMap::default();
    for (cid, c) in didx.chroms().iter().enumerate() {
        canon_to_cid
            .entry(didx.get_str(c.canonical_name).to_owned())
            .or_insert(cid as u32);
    }

    let mut raw: Vec<EnrichedWindow> = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if rdr.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track") || s.starts_with("browser") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(ch), Some(st_s), Some(en_s)) = (it.next(), it.next(), it.next()) else {
            continue;
        };
        let canon = canonical_chrom_loris(ch);
        let Some(&cid) = canon_to_cid.get(&canon) else {
            continue;
        };
        let (Ok(st), Ok(en)) = (st_s.parse::<u32>(), en_s.parse::<u32>()) else {
            continue;
        };
        let clen = didx.chroms()[cid as usize].length;
        let sc = st.min(clen);
        let ec = en.min(clen);
        if ec > sc {
            raw.push(EnrichedWindow {
                chrom_id: cid,
                start: sc,
                end: ec,
            });
        }
    }

    raw.sort_unstable_by_key(|w| (w.chrom_id, w.start, w.end));
    let mut merged: Vec<EnrichedWindow> = Vec::with_capacity(raw.len());
    for w in raw {
        if let Some(last) = merged.last_mut() {
            if last.chrom_id == w.chrom_id && w.start <= last.end {
                last.end = last.end.max(w.end);
                continue;
            }
        }
        merged.push(w);
    }
    Ok(merged)
}

/// Fast `< 0.3 s` internal enriched-window pass on coordinate-sorted nuclear fragments.
/// Strictly for computing FRiP, separating off-peak background for DNA sex/CNV, and scoping variants/ASCA.
pub fn find_internal_enriched_windows(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    assay: AssayPreset,
    tn5_mode: Tn5ShiftMode,
) -> Vec<EnrichedWindow> {
    if sorted_frags.is_empty() {
        return Vec::new();
    }
    let chroms = didx.chroms();
    let mut ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < sorted_frags.len() {
            let cid = sorted_frags[i].chrom_id as usize;
            let s = i;
            while i < sorted_frags.len() && (sorted_frags[i].chrom_id as usize) == cid {
                i += 1;
            }
            ranges[cid] = (s, i);
        }
    }

    let blacklist = didx.blacklist();
    let mut bl_ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < blacklist.len() {
            let cid = blacklist[i].chrom_id as usize;
            let s = i;
            while i < blacklist.len() && (blacklist[i].chrom_id as usize) == cid {
                i += 1;
            }
            bl_ranges[cid] = (s, i);
        }
    }

    let total_nuclear_bp: u64 = chroms
        .iter()
        .filter(|c| !c.is_chrm() && !c.is_spikein())
        .map(|c| c.length as u64)
        .sum();
    let total_bins = (total_nuclear_bp / (ENRICH_BIN_BP as u64)).max(1);
    let genome_mean = (sorted_frags.len() as f64) / (total_bins as f64);
    let min_bin_cnt = (3.0 * genome_mean).ceil().max(5.0) as u32;
    let merge_gap: u32 = if matches!(assay, AssayPreset::Chip | AssayPreset::HiChip) {
        500
    } else {
        200
    };
    let flank_pad: u32 = 150;

    let per_chrom: Vec<Vec<EnrichedWindow>> = (0..chroms.len())
        .into_par_iter()
        .map(|cid| {
            let c = &chroms[cid];
            let (rs, re) = ranges[cid];
            if rs == re || c.is_chrm() || c.is_spikein() {
                return Vec::new();
            }
            let n_bins = (c.length as usize).div_ceil(ENRICH_BIN_BP as usize);
            if n_bins == 0 {
                return Vec::new();
            }
            let mut bins = vec![0u32; n_bins];
            for fr in &sorted_frags[rs..re] {
                if let Some((s, e)) = fr.shifted_interval(tn5_mode, c.length) {
                    let mid = s + (e - s) / 2;
                    let bi = (mid / ENRICH_BIN_BP) as usize;
                    if bi < n_bins {
                        bins[bi] = bins[bi].saturating_add(1);
                    }
                }
            }

            // Mask blacklist bins
            let (bs, be) = bl_ranges[cid];
            for iv in &blacklist[bs..be] {
                let b0 = (iv.start / ENRICH_BIN_BP) as usize;
                let b1 = (iv.end.saturating_sub(1) / ENRICH_BIN_BP) as usize;
                for slot in &mut bins[b0.min(n_bins)..=b1.min(n_bins - 1)] {
                    *slot = 0;
                }
            }

            // 10 kb local background via O(N) prefix sums (50 bins = 10,000 bp)
            let mut prefix = vec![0u64; n_bins + 1];
            for (i, &cnt) in bins.iter().enumerate() {
                prefix[i + 1] = prefix[i] + (cnt as u64);
            }
            const HALF_WIN: usize = 25; // ±25 bins = 10 kb window

            let mut flagged: Vec<(u32, u32)> = Vec::new();
            for (bi, &cnt) in bins.iter().enumerate() {
                if cnt < min_bin_cnt {
                    continue;
                }
                let lo = bi.saturating_sub(HALF_WIN);
                let hi = (bi + HALF_WIN + 1).min(n_bins);
                let local_mean = ((prefix[hi] - prefix[lo]) as f64) / ((hi - lo) as f64);
                let lambda = genome_mean.max(local_mean).max(0.05);
                // Upper-tail Poisson p-value P(X >= cnt | lambda) = P(X > cnt - 1 | lambda)
                let p_val = poisson_sf((cnt - 1) as u64, lambda);
                if p_val < 1e-5 {
                    let st = (bi as u32) * ENRICH_BIN_BP;
                    let en = (st + ENRICH_BIN_BP).min(c.length);
                    if let Some(last) = flagged.last_mut() {
                        if st <= last.1 + merge_gap {
                            last.1 = en;
                            continue;
                        }
                    }
                    flagged.push((st, en));
                }
            }

            // Pad ±150 bp and merge any newly overlapping windows
            let mut out: Vec<EnrichedWindow> = Vec::with_capacity(flagged.len());
            for (s, e) in flagged {
                let ps = s.saturating_sub(flank_pad);
                let pe = e.saturating_add(flank_pad).min(c.length);
                if let Some(last) = out.last_mut() {
                    if ps <= last.end {
                        last.end = last.end.max(pe);
                        continue;
                    }
                }
                out.push(EnrichedWindow {
                    chrom_id: cid as u32,
                    start: ps,
                    end: pe,
                });
            }
            out
        })
        .collect();

    per_chrom.into_iter().flatten().collect()
}

/// Count how many fragments overlap sorted, non-overlapping `windows` (O(N + W) two-pointer sweep).
pub fn count_fragments_in_windows(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    windows: &[EnrichedWindow],
    tn5_mode: Tn5ShiftMode,
) -> u64 {
    if sorted_frags.is_empty() || windows.is_empty() {
        return 0;
    }
    let chroms = didx.chroms();
    let mut wi = 0usize;
    let mut in_win = 0u64;
    for fr in sorted_frags {
        let cid = fr.chrom_id as u32;
        let clen = chroms[cid as usize].length;
        let Some((s, e)) = fr.shifted_interval(tn5_mode, clen) else {
            continue;
        };
        // Advance `wi` strictly on monotonic raw `fr.start` (SE `+` shifts +4 while `-` stays 0,
        // so shifted `s` can step backward by 4 bp across consecutive SE reads!).
        while wi < windows.len()
            && (windows[wi].chrom_id < cid
                || (windows[wi].chrom_id == cid && windows[wi].end <= fr.start))
        {
            wi += 1;
        }
        let mut k = wi;
        while k < windows.len() && windows[k].chrom_id == cid && windows[k].start < e {
            if windows[k].end > s {
                in_win += 1;
                break;
            }
            k += 1;
        }
    }
    in_win
}

/// Count fragments overlapping `.didx` blacklist intervals (O(N + B) two-pointer sweep).
pub fn count_blacklist_fragments(
    sorted_frags: &[UniqueFragment],
    blacklist: &[IntervalRecord],
) -> u64 {
    if sorted_frags.is_empty() || blacklist.is_empty() {
        return 0;
    }
    let mut bi = 0usize;
    let mut hit = 0u64;
    for fr in sorted_frags {
        let cid = fr.chrom_id as u32;
        while bi < blacklist.len()
            && (blacklist[bi].chrom_id < cid
                || (blacklist[bi].chrom_id == cid && blacklist[bi].end <= fr.start))
        {
            bi += 1;
        }
        if bi < blacklist.len() && blacklist[bi].chrom_id == cid && blacklist[bi].start < fr.end {
            hit += 1;
        }
    }
    hit
}

/// Compute ENCODE-standard TSS enrichment score on **5' Tn5/fragment cut sites** within `±2000 bp`
/// around `.didx` `TssSites`, normalized to the outer `±1900..2000 bp` flanking background.
pub fn compute_tss_enrichment(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    tn5_mode: Tn5ShiftMode,
) -> (f64, usize) {
    const FLANK: i64 = 2000;
    const PROFILE_LEN: usize = (2 * FLANK + 1) as usize; // 4001 bp
    let tss_all = didx.tss_sites();
    if tss_all.is_empty() || sorted_frags.is_empty() {
        return (0.0, 0);
    }
    let chroms = didx.chroms();
    let mut ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < sorted_frags.len() {
            let cid = sorted_frags[i].chrom_id as usize;
            let s = i;
            while i < sorted_frags.len() && (sorted_frags[i].chrom_id as usize) == cid {
                i += 1;
            }
            ranges[cid] = (s, i);
        }
    }

    let profile: Vec<u64> = (0..chroms.len())
        .into_par_iter()
        .map(|cid| {
            let c = &chroms[cid];
            let (rs, re) = ranges[cid];
            if rs == re || c.tss_count == 0 {
                return vec![0u64; PROFILE_LEN];
            }
            let c_tss = &tss_all[c.tss_offset as usize..(c.tss_offset + c.tss_count) as usize];
            let mut cuts: Vec<u32> = Vec::with_capacity((re - rs) * 2);
            for fr in &sorted_frags[rs..re] {
                let (c1, c2) = fr.cut_sites(tn5_mode, c.length);
                if let Some(p) = c1 {
                    cuts.push(p);
                }
                if let Some(p) = c2 {
                    cuts.push(p);
                }
            }
            cuts.sort_unstable();

            let mut local = vec![0u64; PROFILE_LEN];
            for t in c_tss {
                let tpos = t.pos as i64;
                let lo = (tpos - FLANK).max(0) as u32;
                let hi = (tpos + FLANK).min((c.length as i64) - 1) as u32;
                let idx0 = cuts.partition_point(|&p| p < lo);
                let mut idx = idx0;
                while idx < cuts.len() && cuts[idx] <= hi {
                    let rel = (cuts[idx] as i64) - tpos;
                    let oriented = if t.is_pos_strand() { rel } else { -rel };
                    let bin = (oriented + FLANK) as usize;
                    if bin < PROFILE_LEN {
                        local[bin] += 1;
                    }
                    idx += 1;
                }
            }
            local
        })
        .reduce(
            || vec![0u64; PROFILE_LEN],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b) {
                    *x += y;
                }
                a
            },
        );

    // Outer 100 bp on each side (`0..100` and `3901..4001`, 200 bp total) as background
    let flank_sum: u64 = profile[..100].iter().sum::<u64>()
        + profile[PROFILE_LEN - 100..].iter().sum::<u64>();
    let bg_mean = (flank_sum as f64) / 200.0;
    if bg_mean <= 1e-9 {
        return (0.0, tss_all.len());
    }

    // Smooth with a 101-bp (±50 bp) rolling mean around TSS (`±250 bp` window) per ENCODE spec
    let mut max_enrichment = 0.0f64;
    let center = FLANK as usize;
    for pos in (center - 250)..=(center + 250) {
        let s = pos - 50;
        let e = pos + 51;
        let mean = (profile[s..e].iter().sum::<u64>() as f64) / 101.0;
        let enr = mean / bg_mean;
        if enr > max_enrichment {
            max_enrichment = enr;
        }
    }
    (max_enrichment, tss_all.len())
}

/// Write rich chromatin QC summary (`<prefix>.chromatin_qc.tsv`).
/// Omits wall-clock `Elapsed_Secs` so `.chromatin_qc.tsv` is 100% SHA-256 deterministic across `-t`.
pub fn write_chromatin_qc_tsv(path: &Path, qc: &ChromatinQcReport) -> Result<()> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    let mapped_pct = if qc.total_read_pairs > 0 {
        100.0 * (qc.mapped_pairs as f64) / (qc.total_read_pairs as f64)
    } else {
        0.0
    };
    let conc_pct = if qc.total_read_pairs > 0 {
        100.0 * (qc.concordant_pairs as f64) / (qc.total_read_pairs as f64)
    } else {
        0.0
    };
    let dup_pct = if qc.complexity.total_fragments > 0 {
        100.0 * (qc.complexity.duplicate_fragments as f64) / (qc.complexity.total_fragments as f64)
    } else {
        0.0
    };
    writeln!(
        w,
        "Metric\tValue\n\
         Sample_Name\t{}\n\
         Assay\t{}\n\
         Total_Read_Pairs\t{}\n\
         Mapped_Pairs\t{} ({:.2}%)\n\
         Concordant_Pairs\t{} ({:.2}%)\n\
         ChrM_Pairs\t{} ({:.2}%)\n\
         Nuclear_Total_Fragments\t{}\n\
         Nuclear_Unique_Fragments\t{}\n\
         Duplicate_Rate_Pct\t{:.2}\n\
         NRF\t{:.4}\n\
         PBC1\t{:.4}\n\
         PBC2\t{:.2}\n\
         Blacklist_Fragments\t{} ({:.2}%)\n\
         Adapter_Trimmed_Pct\t{:.2}\n\
         PolyG_Trimmed_Pct\t{:.2}\n\
         Insert_Mean_Bp\t{:.1}\n\
         Insert_Median_Bp\t{}\n\
         NFR_Frac_Lt100\t{:.4}\n\
         MonoNuc_Frac_180_247\t{:.4}\n\
         DiNuc_Frac_315_473\t{:.4}\n\
         TriNuc_Frac_558_615\t{:.4}\n\
         NFR_To_Mono_Ratio\t{:.3}\n\
         Nucleosome_Periodicity\t{:.3}\n\
         TSS_Enrichment\t{:.3} (tss={})\n\
         Internal_Windows\t{} ({} bp)\n\
         Internal_Window_FRiP\t{:.4}\n\
         External_Peaks\t{}\n\
         External_Peak_FRiP\t{}\n\
         Track_Norm_Mode\t{}\n\
         Track_Scale_Factor\t{:.6}\n\
         CPM_Scale_Factor\t{:.6}\n\
         SpikeIn_Species\t{}\n\
         SpikeIn_Unique_Reads\t{}\n\
         SpikeIn_Scale_Factor\t{}",
        qc.sample_name,
        qc.assay.as_str(),
        qc.total_read_pairs,
        qc.mapped_pairs,
        mapped_pct,
        qc.concordant_pairs,
        conc_pct,
        qc.chrm_pairs,
        qc.chrm_pct,
        qc.complexity.total_fragments,
        qc.complexity.distinct_fragments,
        dup_pct,
        qc.complexity.nrf,
        qc.complexity.pbc1,
        qc.complexity.pbc2,
        qc.blacklist_frags,
        qc.blacklist_pct,
        qc.adapter_trimmed_pct,
        qc.polyg_trimmed_pct,
        qc.insert_qc.mean_bp,
        qc.insert_qc.median_bp,
        qc.insert_qc.nfr_frac,
        qc.insert_qc.mono_nuc_frac,
        qc.insert_qc.di_nuc_frac,
        qc.insert_qc.tri_nuc_frac,
        qc.insert_qc.nfr_to_mono_ratio,
        qc.insert_qc.periodicity_score,
        qc.tss_enrichment,
        qc.tss_sites_evaluated,
        qc.internal_windows_count,
        qc.internal_windows_bp,
        qc.internal_window_frip,
        qc.external_peaks_count
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_owned()),
        qc.external_peak_frip
            .map(|v| format!("{v:.4}"))
            .unwrap_or_else(|| "NA".to_owned()),
        qc.track_norm_mode,
        qc.track_scale_factor,
        qc.cpm_scale_factor,
        qc.spikein_species,
        qc.spikein_unique_reads,
        qc.spikein_scale_factor
            .map(|v| format!("{v:.6}"))
            .unwrap_or_else(|| "NA".to_owned()),
    )?;
    w.flush()?;
    Ok(())
}

/// Write the unified 2-line horizontal `<prefix>.qc.tsv` (header row + 1 data row) shared
/// across Drongo, Loris, and Spurfowl, with the 10 standardized leading columns:
/// `Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct`, `Inferred_Sex`, `Contam_Alpha`,
/// `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`, followed by Drongo
/// chromatin/Hi-C metrics. Omits wall-clock `Elapsed_Secs` so `.qc.tsv` is 100% SHA-256 deterministic.
#[allow(clippy::too_many_arguments)]
pub fn write_unified_qc_tsv(
    path: &Path,
    qc: &ChromatinQcReport,
    sex: &crate::fingerprint::DnaSexQcReport,
    fp: Option<&crate::fingerprint::SampleFingerprintReport>,
    mic: Option<&crate::microbial::MicrobialQcReport>,
    cnv: Option<&crate::cnv::CnvReport>,
    variants: Option<&[crate::variants::VariantCall]>,
    asca: Option<&crate::asca::AscaReport>,
    qc_skipped: bool,
) -> Result<()> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    let mapped_pct = if qc.total_read_pairs > 0 {
        100.0 * (qc.mapped_pairs as f64) / (qc.total_read_pairs as f64)
    } else {
        0.0
    };
    let dup_pct = if qc.complexity.total_fragments > 0 {
        100.0 * (qc.complexity.duplicate_fragments as f64) / (qc.complexity.total_fragments as f64)
    } else {
        0.0
    };
    let fp_status = fp
        .map(|r| r.status.as_str())
        .unwrap_or(if qc_skipped { "Skipped" } else { "NoDB" });
    let fp_sites_covered = fp.map(|r| r.sites_covered).unwrap_or(0);
    let fp_top_match = fp
        .and_then(|r| r.top_matches.first())
        .map(|m| format!("{}({})", m.name, m.model_id))
        .unwrap_or_else(|| "NA".to_owned());
    let fp_top_lod = fp
        .and_then(|r| r.top_matches.first())
        .map(|m| format!("{:.2}", m.lod_score))
        .unwrap_or_else(|| "NA".to_owned());
    let fp_mixture = fp
        .and_then(|r| r.mixture.as_ref())
        .map(|m| {
            format!(
                "{}+{:.1}%{}",
                m.primary_name,
                m.alpha * 100.0,
                m.contaminant_name
            )
        })
        .unwrap_or_else(|| "None".to_owned());
    let contam_alpha = fp
        .map(|r| format!("{:.4}", r.ref_free_contam.estimated_alpha))
        .unwrap_or_else(|| "NA".to_owned());
    let contam_status = fp
        .map(|r| r.ref_free_contam.status)
        .unwrap_or(if qc_skipped { "Skipped" } else { "NA" });
    let myco_status = mic
        .map(|m| m.mycoplasma_status)
        .unwrap_or(if qc_skipped { "Skipped" } else { "NA" });
    let myco_rpm = mic
        .map(|m| format!("{:.2}", m.mycoplasma_rpm))
        .unwrap_or_else(|| "NA".to_owned());
    let viral_hits = mic.map(|m| m.viral_hits_summary.as_str()).unwrap_or("NA");
    let xsp_hits = mic
        .map(|m| m.cross_species_hits_summary.as_str())
        .unwrap_or("NA");
    let vector_hits = mic
        .map(|m| m.vector_hits_summary.as_str())
        .unwrap_or("NA");

    let (emitted_vars, pass_snvs, pass_indels) = match variants {
        Some(vs) => (
            vs.len(),
            vs.iter().filter(|v| v.is_pass() && v.var_type == "SNV").count(),
            vs.iter().filter(|v| v.is_pass() && v.var_type != "SNV").count(),
        ),
        None => (0, 0, 0),
    };
    let (asca_tested, asca_sig) = match asca {
        Some(a) => (a.total_tested, a.significant_snps),
        None => (0, 0),
    };
    let (cnv_mode, alt_arms, focal_amps) = match cnv {
        Some(c) => (
            if c.offpeak_mode { "OffPeak_DNA" } else { "WGS_DNA" },
            c.altered_arm_count(),
            c.focal_amplicon_count(),
        ),
        None => ("NA", 0, 0),
    };

    writeln!(
        w,
        "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tAssay\tUnique_Fragments\tTSS_Enrichment\tFRiP\tNRF\tPBC1\tPBC2\tInsert_Mean\tInsert_Median\tChrM_Pct\tFP_Sites_Covered\tFP_Top_LOD\tFP_Mixture\tMycoplasma_RPM\tViral_Hits\tCross_Species_Hits\tVector_Hits\tSpikeIn_Species\tSpikeIn_Unique_Reads\tEmitted_Variants\tPASS_SNVs\tPASS_Indels\tASCA_Tested\tASCA_Sig\tCNV_Baseline_Mode\tCNV_Altered_Arms\tCNV_Focal_Amplicons"
    )?;
    writeln!(
        w,
        "{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.4}\t{:.4}\t{:.4}\t{:.2}\t{:.1}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        qc.sample_name,
        qc.total_read_pairs,
        mapped_pct,
        dup_pct,
        sex.inferred_sex,
        contam_alpha,
        contam_status,
        fp_status,
        fp_top_match,
        myco_status,
        qc.assay.as_str(),
        qc.complexity.distinct_fragments,
        qc.tss_enrichment,
        qc.internal_window_frip,
        qc.complexity.nrf,
        qc.complexity.pbc1,
        qc.complexity.pbc2,
        qc.insert_qc.mean_bp,
        qc.insert_qc.median_bp,
        qc.chrm_pct,
        fp_sites_covered,
        fp_top_lod,
        fp_mixture,
        myco_rpm,
        viral_hits,
        xsp_hits,
        vector_hits,
        qc.spikein_species,
        qc.spikein_unique_reads,
        emitted_vars,
        pass_snvs,
        pass_indels,
        asca_tested,
        asca_sig,
        cnv_mode,
        alt_arms,
        focal_amps,
    )?;
    w.flush()?;
    Ok(())
}
