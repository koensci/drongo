//! 3D chromatin conformation QC (`.hic_qc.tsv`) and log-binned `P(s)` contact-decay curve
//! (`.ps_curve.tsv`) for Hi-C, Micro-C, Omni-C, and HiChIP / PLAC-seq.
//!
//! Replaces `pairtools stats` + Dovetail `get_qc.py`:
//! - Exact 4DN pair-type breakdown (`UU`, `UR`, `RU`, `WW`, `MU`, `UM`, `MM`, `NU`, `UN`, `NN`, `DD`)
//! - `cis` vs `trans` contact counts and fractions
//! - Short-range `cis < 1 kb` orientation diagnostics (`FR` `+-` unligated/dangling, `RF` `-+`
//!   self-circle, `FF`/`RR` `++`/`--` same-strand baseline)
//! - Standard distance strata (`< 1 kb`, `1–10 kb`, `10–20 kb`, `>= 20 kb`, `100 kb–1 Mb`, `>= 1 Mb`)
//! - 64-bin log-spaced `P(s)` contact-decay curve (`100 bp`..`250 Mb`, 10 bins/decade) with local
//!   log-log slope `d(log10 P)/d(log10 s)`.

use crate::hic_dedup::HicContact;
use crate::{DrongoError, Result};
use drongo_align::{AssayPreset, PairType};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Number of log-spaced `P(s)` bins covering `10^2` (100 bp) to `10^8.4` (~251 Mb) at 10 bins/decade.
pub const PS_NUM_BINS: usize = 64;
const PS_LOG10_MIN: f64 = 2.0; // 100 bp
const PS_BINS_PER_DECADE: f64 = 10.0;

/// Streaming accumulator for 3D Hi-C / Micro-C / HiChIP QC metrics.
#[derive(Clone, Debug)]
pub struct HicQcAccum {
    pub total_pairs: u64,
    /// Counts per `PairType` index (`0..=10`: UU, UR, RU, WW, MU, UM, MM, NU, UN, NN, DD).
    pub pair_type_counts: [u64; 11],
    pub chrm_pairs: u64,
    pub unique_contacts: u64,
    pub duplicate_contacts: u64,
    pub cis_contacts: u64,
    pub trans_contacts: u64,
    /// `< 1 kb` cis orientation counts after upper-triangular flip (`pos1 <= pos2`):
    /// `+-` (FR unligated/dangling), `-+` (RF self-circle), `++`/`--` (same-strand).
    pub cis_lt_1k_fr: u64,
    pub cis_lt_1k_rf: u64,
    pub cis_lt_1k_same: u64,
    pub cis_1k_10k: u64,
    pub cis_10k_20k: u64,
    pub cis_20k_100k: u64,
    pub cis_100k_1m: u64,
    pub cis_ge_1m: u64,
    /// Log-spaced `P(s)` contact counts (`100 bp`..`251 Mb`, 10 bins/decade).
    pub ps_counts: [u64; PS_NUM_BINS],
}

impl HicQcAccum {
    pub fn new() -> Self {
        Self {
            total_pairs: 0,
            pair_type_counts: [0; 11],
            chrm_pairs: 0,
            unique_contacts: 0,
            duplicate_contacts: 0,
            cis_contacts: 0,
            trans_contacts: 0,
            cis_lt_1k_fr: 0,
            cis_lt_1k_rf: 0,
            cis_lt_1k_same: 0,
            cis_1k_10k: 0,
            cis_10k_20k: 0,
            cis_20k_100k: 0,
            cis_100k_1m: 0,
            cis_ge_1m: 0,
            ps_counts: [0; PS_NUM_BINS],
        }
    }

    #[inline]
    pub fn record_raw_pair_type(&mut self, pt: PairType) {
        self.total_pairs += 1;
        let idx = (pt as usize).min(10);
        self.pair_type_counts[idx] += 1;
    }

    pub fn merge_raw(&mut self, other: &Self) {
        self.total_pairs += other.total_pairs;
        self.chrm_pairs += other.chrm_pairs;
        for (a, &b) in self.pair_type_counts.iter_mut().zip(&other.pair_type_counts) {
            *a += b;
        }
    }

    /// Observe one surviving deduplicated contact during the post-sort dedup stream.
    #[inline]
    pub fn observe_dedup_contact(&mut self, c: &HicContact) {
        self.unique_contacts += 1;
        if !c.is_cis() {
            self.trans_contacts += 1;
            return;
        }
        self.cis_contacts += 1;
        let d = c.cis_dist();
        if d < 1_000 {
            match (c.strand1_rc(), c.strand2_rc()) {
                (false, true) => self.cis_lt_1k_fr += 1,  // +- (FR dangling / unligated)
                (true, false) => self.cis_lt_1k_rf += 1,  // -+ (RF self-circle)
                _ => self.cis_lt_1k_same += 1,            // ++ or -- (same-strand)
            }
        } else if d < 10_000 {
            self.cis_1k_10k += 1;
        } else if d < 20_000 {
            self.cis_10k_20k += 1;
        } else if d < 100_000 {
            self.cis_20k_100k += 1;
        } else if d < 1_000_000 {
            self.cis_100k_1m += 1;
        } else {
            self.cis_ge_1m += 1;
        }

        if d >= 100 {
            let bin = (((d as f64).log10() - PS_LOG10_MIN) * PS_BINS_PER_DECADE).floor() as isize;
            if (0..PS_NUM_BINS as isize).contains(&bin) {
                self.ps_counts[bin as usize] += 1;
            }
        }
    }

    pub fn cis_ge_20k(&self) -> u64 {
        self.cis_20k_100k + self.cis_100k_1m + self.cis_ge_1m
    }

    pub fn cis_lt_1k(&self) -> u64 {
        self.cis_lt_1k_fr + self.cis_lt_1k_rf + self.cis_lt_1k_same
    }
}

impl Default for HicQcAccum {
    fn default() -> Self {
        Self::new()
    }
}

/// Summary report emitted to `<prefix>.hic_qc.tsv` and `<prefix>.ps_curve.tsv`.
#[derive(Clone, Debug)]
pub struct HicQcReport {
    pub sample_name: String,
    pub assay: AssayPreset,
    pub walks_policy: String,
    pub wobble_bp: u32,
    pub accum: HicQcAccum,
    pub dup_pct: f64,
    pub cis_pct: f64,
    pub trans_pct: f64,
    pub cis_ge_20k_pct: f64,
    pub chrm_pct: f64,
    pub hichip_frip: Option<f64>,
    pub hichip_tss_enrichment: Option<f64>,
    pub elapsed_secs: f64,
}

impl HicQcReport {
    #[allow(clippy::too_many_arguments)]
    pub fn from_accum(
        sample_name: String,
        assay: AssayPreset,
        walks_policy: String,
        wobble_bp: u32,
        mut accum: HicQcAccum,
        duplicate_contacts: u64,
        hichip_frip: Option<f64>,
        hichip_tss_enrichment: Option<f64>,
        elapsed_secs: f64,
    ) -> Self {
        accum.duplicate_contacts = duplicate_contacts;
        accum.pair_type_counts[PairType::DD as usize] = duplicate_contacts;
        let tot_emitted = accum.unique_contacts + duplicate_contacts;
        let dup_pct = if tot_emitted > 0 {
            100.0 * (duplicate_contacts as f64) / (tot_emitted as f64)
        } else {
            0.0
        };
        let u = accum.unique_contacts.max(1) as f64;
        let cis_pct = if accum.unique_contacts > 0 {
            100.0 * (accum.cis_contacts as f64) / u
        } else {
            0.0
        };
        let trans_pct = if accum.unique_contacts > 0 {
            100.0 * (accum.trans_contacts as f64) / u
        } else {
            0.0
        };
        let cis_ge_20k_pct = if accum.unique_contacts > 0 {
            100.0 * (accum.cis_ge_20k() as f64) / u
        } else {
            0.0
        };
        let chrm_pct = if accum.total_pairs > 0 {
            100.0 * (accum.chrm_pairs as f64) / (accum.total_pairs as f64)
        } else {
            0.0
        };
        Self {
            sample_name,
            assay,
            walks_policy,
            wobble_bp,
            accum,
            dup_pct,
            cis_pct,
            trans_pct,
            cis_ge_20k_pct,
            chrm_pct,
            hichip_frip,
            hichip_tss_enrichment,
            elapsed_secs,
        }
    }
}

/// Write `<prefix>.hic_qc.tsv` and `<prefix>.ps_curve.tsv`.
pub fn write_hic_qc_reports(out_prefix: &Path, rep: &HicQcReport) -> Result<()> {
    let qc_path = Path::new(&format!("{}.hic_qc.tsv", out_prefix.display())).to_path_buf();
    let mut w = BufWriter::new(File::create(&qc_path).map_err(|e| DrongoError::io_path(&qc_path, e))?);
    let a = &rep.accum;
    let pt = &a.pair_type_counts;
    writeln!(w, "Metric\tValue")?;
    writeln!(w, "Sample_Name\t{}", rep.sample_name)?;
    writeln!(w, "Assay\t{}", rep.assay.as_str())?;
    writeln!(w, "Walks_Policy\t{}", rep.walks_policy)?;
    writeln!(w, "Dedup_Wobble_bp\t{}", rep.wobble_bp)?;
    writeln!(w, "Total_Read_Pairs\t{}", a.total_pairs)?;
    writeln!(w, "PairType_UU\t{}", pt[PairType::UU as usize])?;
    writeln!(w, "PairType_UR\t{}", pt[PairType::UR as usize])?;
    writeln!(w, "PairType_RU\t{}", pt[PairType::RU as usize])?;
    writeln!(w, "PairType_WW\t{}", pt[PairType::WW as usize])?;
    writeln!(w, "PairType_MU\t{}", pt[PairType::MU as usize])?;
    writeln!(w, "PairType_UM\t{}", pt[PairType::UM as usize])?;
    writeln!(w, "PairType_MM\t{}", pt[PairType::MM as usize])?;
    writeln!(w, "PairType_NU\t{}", pt[PairType::NU as usize])?;
    writeln!(w, "PairType_UN\t{}", pt[PairType::UN as usize])?;
    writeln!(w, "PairType_NN\t{}", pt[PairType::NN as usize])?;
    writeln!(w, "Unique_Valid_Contacts\t{}", a.unique_contacts)?;
    writeln!(w, "Duplicate_Contacts_DD\t{}", a.duplicate_contacts)?;
    writeln!(w, "Duplicate_Pct\t{:.2}", rep.dup_pct)?;
    writeln!(w, "ChrM_Pct\t{:.2}", rep.chrm_pct)?;
    writeln!(w, "Cis_Contacts\t{}", a.cis_contacts)?;
    writeln!(w, "Cis_Pct\t{:.2}", rep.cis_pct)?;
    writeln!(w, "Trans_Contacts\t{}", a.trans_contacts)?;
    writeln!(w, "Trans_Pct\t{:.2}", rep.trans_pct)?;
    writeln!(w, "Cis_LT_1kb_Total\t{}", a.cis_lt_1k())?;
    writeln!(w, "Cis_LT_1kb_FR_Unligated\t{}", a.cis_lt_1k_fr)?;
    writeln!(w, "Cis_LT_1kb_RF_SelfCircle\t{}", a.cis_lt_1k_rf)?;
    writeln!(w, "Cis_LT_1kb_SameStrand\t{}", a.cis_lt_1k_same)?;
    writeln!(w, "Cis_1kb_10kb\t{}", a.cis_1k_10k)?;
    writeln!(w, "Cis_10kb_20kb\t{}", a.cis_10k_20k)?;
    writeln!(w, "Cis_GE_20kb\t{}", a.cis_ge_20k())?;
    writeln!(w, "Cis_GE_20kb_Pct\t{:.2}", rep.cis_ge_20k_pct)?;
    writeln!(w, "Cis_100kb_1Mb\t{}", a.cis_100k_1m)?;
    writeln!(w, "Cis_GE_1Mb\t{}", a.cis_ge_1m)?;
    if let Some(frip) = rep.hichip_frip {
        writeln!(w, "Anchor_1D_FRiP\t{frip:.4}")?;
    }
    if let Some(tss) = rep.hichip_tss_enrichment {
        writeln!(w, "Anchor_1D_TSS_Enrichment\t{tss:.3}")?;
    }
    writeln!(w, "Elapsed_Secs\t{:.2}", rep.elapsed_secs)?;
    w.flush()?;

    // Write log-binned `P(s)` contact-decay curve (`<prefix>.ps_curve.tsv`)
    let ps_path = Path::new(&format!("{}.ps_curve.tsv", out_prefix.display())).to_path_buf();
    let mut pw = BufWriter::new(File::create(&ps_path).map_err(|e| DrongoError::io_path(&ps_path, e))?);
    writeln!(
        pw,
        "Bin_Start_bp\tBin_End_bp\tBin_Mid_bp\tContacts\tContact_Density_Per_bp\tLog10_Slope"
    )?;
    let mut mids = [0.0_f64; PS_NUM_BINS];
    let mut densities = [0.0_f64; PS_NUM_BINS];
    let tot_cis = a.cis_contacts.max(1) as f64;
    for b in 0..PS_NUM_BINS {
        let s = 10.0_f64.powf(PS_LOG10_MIN + (b as f64) / PS_BINS_PER_DECADE);
        let e = 10.0_f64.powf(PS_LOG10_MIN + ((b + 1) as f64) / PS_BINS_PER_DECADE);
        let width = (e - s).max(1.0);
        mids[b] = (s * e).sqrt();
        densities[b] = (a.ps_counts[b] as f64) / (width * tot_cis);
    }
    for b in 0..PS_NUM_BINS {
        let s = 10.0_f64.powf(PS_LOG10_MIN + (b as f64) / PS_BINS_PER_DECADE).round() as u64;
        let e = 10.0_f64.powf(PS_LOG10_MIN + ((b + 1) as f64) / PS_BINS_PER_DECADE).round() as u64;
        let slope_s = if b > 0
            && b + 1 < PS_NUM_BINS
            && densities[b - 1] > 0.0
            && densities[b + 1] > 0.0
        {
            let dy = densities[b + 1].log10() - densities[b - 1].log10();
            let dx = mids[b + 1].log10() - mids[b - 1].log10();
            format!("{:.3}", dy / dx)
        } else {
            "NA".to_owned()
        };
        writeln!(
            pw,
            "{s}\t{e}\t{:.1}\t{}\t{:.6e}\t{slope_s}",
            mids[b], a.ps_counts[b], densities[b]
        )?;
    }
    pw.flush()?;
    Ok(())
}
