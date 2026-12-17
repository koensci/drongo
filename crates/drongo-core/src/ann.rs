//! Unified zero-copy companion annotation DB reader powered by [`genomics_anno::ann::MmapAnn`]
//! (supporting **both Loris `.lann v1` (`LORISAN1`) AND Spurfowl `.sann v1` (`SPURAN01`)**
//! with reconciled header CRC32, flags, cell-line tail layout, and masked-region discriminants),
//! plus Drongo's `.didx` binding helper ([`bind_ann_to_didx`]) and `drongo build-db` CLI builder
//! ([`build_lann_from_files`]).

pub use genomics_anno::ann::{
    compute_lann_header_crc32, compute_sann_header_crc32, pack_microbial_entry,
    unpack_microbial_kmer, unpack_microbial_taxon, write_lann, write_sann, AnnDbKind,
    AnnSectionEntry, AnnSummary, CellLineGenotype, CellLineRecord, FpSnpRecord, GnomadSnpRecord,
    HotspotRecord, LannBuffers, LannChromRecord, LannHeader, LannSectionTag, MaskedRegionKind,
    MaskedRegionRecord, MicrobialCategory, MicrobialTaxonRecord, MmapAnn, PonSiteRecord,
    RediSiteRecord, SannBuffers, SannChromRecord, SannHeader, SannSectionTag, SpliceFlankRecord,
    StrRef, ANN_VERSION, CELLLINE_FLAG_MSI_HIGH, CELLLINE_SEX_MASK, CELLLINE_SEX_UNKNOWN,
    CELLLINE_SEX_XX, CELLLINE_SEX_XY, FLAG_HAS_CELL_LINES, FLAG_HAS_SECTION_CRC32,
    FP_FLAG_3P_ENRICHED, FP_FLAG_CHRX, GNOMAD_FLAG_COMMON_BAF, GNOMAD_FLAG_INDEL_ANCHOR,
    GNOMAD_FLAG_POP_BALANCED, HOTSPOT_FLAG_CANCER_HOTSPOT, HOTSPOT_FLAG_CIVIC,
    HOTSPOT_FLAG_CLINVAR_PATH, HOTSPOT_FLAG_CUSTOM, HOTSPOT_FLAG_INDEL,
    HOTSPOT_FLAG_TSG_NMD_RESCUE, LANN_FLAG_HAS_MICROBIAL, LANN_FLAG_HAS_SPLICE_FLANKS, LANN_MAGIC,
    MICROBIAL_TAXON_BITS, MICROBIAL_TAXON_MASK, SANN_FLAG_HAS_MICROBIAL, SANN_FLAG_HAS_PON,
    SANN_MAGIC, SECTION_ALIGN, TAXON_SHARED_BACTERIA, TAXON_SHARED_CROSS_SPECIES,
    TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};
pub use genomics_core::seq::{
    for_each_sampled_canonical_kmer as for_each_sampled_kmer, is_informative_kmer,
};

use crate::{DrongoError, Result};
use drongo_index::seq::{base_to_2bit, canonical_chrom_loris, decode_base_2bit};
use drongo_index::MmapDidx;
use flate2::read::MultiGzDecoder;
use genomics_core::container::{align_up, StringPoolBuilder};
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

/// Binding between `.lann`/`.sann` chromosome IDs and `.didx` chromosome IDs, with REF-base spot-check.
#[derive(Clone, Debug)]
pub struct AnnBinding {
    pub ann_to_didx_chrom: Vec<Option<u32>>,
    pub ref_sites_checked: usize,
    pub ref_sites_mismatched: usize,
}

/// Bind an open `.lann`/`.sann` DB to `.didx` by Loris-canonical chromosome names and spot-check REF bases.
pub fn bind_ann_to_didx(ann: &MmapAnn, didx: &MmapDidx) -> Result<AnnBinding> {
    let mut canon_to_didx: FxHashMap<String, u32> = FxHashMap::default();
    for (cid, c) in didx.chroms().iter().enumerate() {
        if c.is_spikein() {
            continue;
        }
        canon_to_didx
            .entry(didx.get_str(c.canonical_name).to_owned())
            .or_insert(cid as u32);
    }

    let ann_to_didx_chrom: Vec<Option<u32>> = ann
        .chrom_canonical_names()
        .iter()
        .map(|cn| canon_to_didx.get(cn).copied())
        .collect();

    let mut checked = 0usize;
    let mut mismatched = 0usize;
    let chroms = didx.chroms();
    for fp in ann.fp_snps().iter().take(200) {
        if let Some(dcid) = ann_to_didx_chrom
            .get(fp.chrom_id as usize)
            .copied()
            .flatten()
        {
            let c = &chroms[dcid as usize];
            if fp.pos >= 1 && fp.pos <= c.length {
                let ref_b = decode_base_2bit(didx.get_base_2bit(dcid, fp.pos - 1));
                checked += 1;
                if ref_b != fp.ref_base() {
                    mismatched += 1;
                }
            }
        }
    }

    Ok(AnnBinding {
        ann_to_didx_chrom,
        ref_sites_checked: checked,
        ref_sites_mismatched: mismatched,
    })
}

/// Configuration for `drongo build-db` (emits strict Loris-compatible `.lann v1` DBs).
#[derive(Clone, Debug)]
pub struct BuildDbConfig {
    pub fasta_path: Option<PathBuf>,
    pub gnomad_path: Option<PathBuf>,
    pub min_gnomad_af: f32,
    pub common_baf_min_af: f32,
    pub fp_snps_path: Option<PathBuf>,
    pub cell_lines_meta_path: Option<PathBuf>,
    pub cell_lines_gt_path: Option<PathBuf>,
    pub microbial_manifest_path: Option<PathBuf>,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
}

impl Default for BuildDbConfig {
    fn default() -> Self {
        Self {
            fasta_path: None,
            gnomad_path: None,
            min_gnomad_af: 1e-3,
            common_baf_min_af: 0.01,
            fp_snps_path: None,
            cell_lines_meta_path: None,
            cell_lines_gt_path: None,
            microbial_manifest_path: None,
            microbial_k: 25,
            microbial_stride_shift: 2, // 25% density for 2x37 bp CUT&RUN sensitivity
        }
    }
}

#[derive(Clone, Debug)]
pub struct BuildDbStats {
    pub file_size_bytes: u64,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub num_microbial_taxa: u32,
    pub num_microbial_kmers: u32,
    pub num_microbial_subtracted_human: u64,
}

fn open_text_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    f.seek(SeekFrom::Start(0))?;
    if n >= 2 && magic == [0x1F, 0x8B] {
        Ok(Box::new(BufReader::with_capacity(
            512 * 1024,
            MultiGzDecoder::new(BufReader::new(f)),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(512 * 1024, f)))
    }
}

/// Compile a strict Loris-compatible `.lann v1` DB (`drongo build-db`) using [`write_lann`].
pub fn build_lann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    let mut pool = StringPoolBuilder::new();
    let mut chrom_names: Vec<String> = Vec::new();
    let mut canon_to_cid: FxHashMap<String, u32> = FxHashMap::default();
    let mut intern_chrom = |raw: &str| -> u32 {
        let canon = canonical_chrom_loris(raw);
        if let Some(&id) = canon_to_cid.get(&canon) {
            return id;
        }
        let id = chrom_names.len() as u32;
        chrom_names.push(raw.trim().to_owned());
        canon_to_cid.insert(canon, id);
        id
    };

    // 1. Optional gnomAD SNPs (TSV or VCF: `chrom pos ref alt af`)
    let mut gnomad_snps: Vec<GnomadSnpRecord> = Vec::new();
    if let Some(ref gp) = cfg.gnomad_path {
        let mut rdr = open_text_maybe_gz(gp)?;
        let mut line = String::new();
        while rdr.read_line(&mut line)? > 0 {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                line.clear();
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() >= 5 && !cols[1].eq_ignore_ascii_case("pos") {
                if let Ok(pos) = cols[1].parse::<u32>() {
                    let is_vcf_info = cols.len() >= 8
                        && cols[7]
                            .split(';')
                            .any(|tok| tok.starts_with("AF=") || tok.starts_with("AF_popmax="));
                    let (ref_s, alt_s, af_opt) = if is_vcf_info {
                        let af = cols[7]
                            .split(';')
                            .find_map(|tok| {
                                tok.strip_prefix("AF_popmax=")
                                    .or_else(|| tok.strip_prefix("AF="))
                            })
                            .and_then(|v| v.split(',').next())
                            .and_then(|v| v.parse::<f32>().ok());
                        (cols[3], cols[4], af)
                    } else {
                        (cols[2], cols[3], cols[4].parse::<f32>().ok())
                    };
                    if ref_s.len() == 1 && alt_s.len() == 1 {
                        if let (Some(af), r2, a2) = (
                            af_opt,
                            base_to_2bit(ref_s.as_bytes()[0]),
                            base_to_2bit(alt_s.as_bytes()[0]),
                        ) {
                            if r2 < 4 && a2 < 4 && r2 != a2 && af >= cfg.min_gnomad_af {
                                let cid = intern_chrom(cols[0]);
                                let flags = if af >= cfg.common_baf_min_af {
                                    GNOMAD_FLAG_COMMON_BAF
                                } else {
                                    0
                                };
                                gnomad_snps.push(GnomadSnpRecord::new(cid, pos, af, r2, a2, flags));
                            }
                        }
                    }
                }
            }
            line.clear();
        }
        gnomad_snps.sort_unstable_by_key(|r| (r.chrom_id, r.pos, r.alleles_flags));
        gnomad_snps.dedup_by_key(|r| (r.chrom_id, r.pos, r.alleles_flags & 0x0F));
    }

    // 2. Optional Fingerprint SNPs + Cell Lines + Genotypes
    let mut fp_snps: Vec<FpSnpRecord> = Vec::new();
    let mut fp_key_to_idx: FxHashMap<(u32, u32), usize> = FxHashMap::default();
    if let Some(ref fpp) = cfg.fp_snps_path {
        let mut rdr = open_text_maybe_gz(fpp)?;
        let mut line = String::new();
        while rdr.read_line(&mut line)? > 0 {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                line.clear();
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() >= 4 && !cols[1].eq_ignore_ascii_case("pos") {
                if let Ok(pos) = cols[1].parse::<u32>() {
                    let r2 = cols[2]
                        .as_bytes()
                        .first()
                        .copied()
                        .map(base_to_2bit)
                        .unwrap_or(4);
                    let a2 = cols[3]
                        .as_bytes()
                        .first()
                        .copied()
                        .map(base_to_2bit)
                        .unwrap_or(4);
                    let maf = cols
                        .get(4)
                        .and_then(|v| v.parse::<f32>().ok())
                        .unwrap_or(0.35);
                    if r2 < 4 && a2 < 4 && r2 != a2 {
                        let cid = intern_chrom(cols[0]);
                        let is_x = canonical_chrom_loris(cols[0]) == "X";
                        let flags = if is_x { FP_FLAG_CHRX } else { 0 };
                        fp_snps.push(FpSnpRecord::new(cid, pos, maf, r2, a2, flags));
                    }
                }
            }
            line.clear();
        }
        fp_snps.sort_unstable_by_key(|r| (r.chrom_id, r.pos));
        fp_snps.dedup_by_key(|r| (r.chrom_id, r.pos));
        for (idx, r) in fp_snps.iter().enumerate() {
            fp_key_to_idx.insert((r.chrom_id, r.pos), idx);
        }
    }

    let mut meta_by_id: FxHashMap<String, (String, String, String)> = FxHashMap::default();
    if let Some(ref mp) = cfg.cell_lines_meta_path {
        let mut rdr = open_text_maybe_gz(mp)?;
        let mut line = String::new();
        let mut hdr_cols: Option<Vec<String>> = None;
        while rdr.read_line(&mut line)? > 0 {
            let s = line.trim();
            if s.is_empty() {
                line.clear();
                continue;
            }
            let sep = if s.contains('\t') { '\t' } else { ',' };
            let cols: Vec<&str> = s.split(sep).map(|x| x.trim().trim_matches('"')).collect();
            if hdr_cols.is_none() {
                hdr_cols = Some(cols.iter().map(|c| c.to_ascii_lowercase()).collect());
                line.clear();
                continue;
            }
            let hc = hdr_cols.as_ref().unwrap();
            let find_col = |names: &[&str]| {
                hc.iter()
                    .position(|h| names.iter().any(|n| h == n))
                    .and_then(|i| cols.get(i))
                    .copied()
                    .unwrap_or("")
            };
            let mid = find_col(&["modelid", "model_id", "depmap_id"]);
            if !mid.is_empty() {
                let name = find_col(&["strippedcelllinename", "celllinename", "name", "cell_line"]);
                let pid = find_col(&["patientid", "patient_id"]);
                let lin = find_col(&["oncotreelineage", "lineage"]);
                meta_by_id.insert(
                    mid.to_owned(),
                    (
                        if name.is_empty() { mid } else { name }.to_owned(),
                        pid.to_owned(),
                        lin.to_owned(),
                    ),
                );
            }
            line.clear();
        }
    }

    let mut cell_lines: Vec<CellLineRecord> = Vec::new();
    let mut gt_blob: Vec<u8> = Vec::new();
    let gt_stride_bytes = align_up(fp_snps.len().div_ceil(4) as u64, 4) as u32;
    if let Some(ref gtp) = cfg.cell_lines_gt_path {
        if !fp_snps.is_empty() {
            let mut rdr = open_text_maybe_gz(gtp)?;
            let mut line = String::new();
            let mut sample_ids: Vec<String> = Vec::new();
            let mut rows: Vec<Vec<u8>> = Vec::new();
            while rdr.read_line(&mut line)? > 0 {
                let s = line.trim();
                if s.is_empty() || s.starts_with('#') {
                    line.clear();
                    continue;
                }
                let cols: Vec<&str> = s.split('\t').collect();
                if sample_ids.is_empty() {
                    for &sid in &cols[4..] {
                        sample_ids.push(sid.to_owned());
                    }
                    rows = vec![vec![0xFFu8; gt_stride_bytes as usize]; sample_ids.len()];
                    line.clear();
                    continue;
                }
                if cols.len() >= 4 + sample_ids.len() {
                    if let Ok(pos) = cols[1].parse::<u32>() {
                        let cid = intern_chrom(cols[0]);
                        if let Some(&fp_idx) = fp_key_to_idx.get(&(cid, pos)) {
                            let b_idx = fp_idx >> 2;
                            let shift = (fp_idx & 3) * 2;
                            for (si, &gt_s) in cols[4..4 + sample_ids.len()].iter().enumerate() {
                                let code: u8 = match gt_s {
                                    "0" | "0/0" | "0|0" => 0,
                                    "1" | "0/1" | "1/0" | "0|1" | "1|0" => 1,
                                    "2" | "1/1" | "1|1" => 2,
                                    _ => 3,
                                };
                                rows[si][b_idx] &= !(0x03 << shift);
                                rows[si][b_idx] |= code << shift;
                            }
                        }
                    }
                }
                line.clear();
            }
            for (si, sid) in sample_ids.into_iter().enumerate() {
                let (name, pid, lin) = meta_by_id
                    .get(&sid)
                    .cloned()
                    .unwrap_or_else(|| (sid.clone(), String::new(), String::new()));
                let off = gt_blob.len() as u32;
                gt_blob.extend_from_slice(&rows[si]);
                cell_lines.push(CellLineRecord::new_lann(
                    pool.push(&sid),
                    pool.push(&name),
                    pool.push(&pid),
                    pool.push(&lin),
                    pool.push(""),
                    off,
                    0,
                ));
            }
        }
    }

    // 3. Optional Microbial / Viral / Spike-In / Vector k-mer panel (human-subtracted, skipping chrEBV)
    let k = cfg.microbial_k.clamp(15, 25) as usize;
    let stride_shift = cfg.microbial_stride_shift.min(12);
    let stride_mask = (1u64 << stride_shift) - 1;
    let mut microbial_taxa: Vec<MicrobialTaxonRecord> = Vec::new();
    let mut microbial_kmers: Vec<u64> = Vec::new();
    let mut subtracted_human = 0u64;

    if let Some(ref mp) = cfg.microbial_manifest_path {
        let base_dir = mp.parent().unwrap_or_else(|| Path::new("."));
        let mut rdr = open_text_maybe_gz(mp)?;
        let mut entries: Vec<(String, MicrobialCategory, String, PathBuf)> = Vec::new();
        let mut line = String::new();
        while rdr.read_line(&mut line)? > 0 {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("Name\t") {
                line.clear();
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() >= 4 {
                if let Some(cat) = MicrobialCategory::parse_label(cols[1]) {
                    let fpath = {
                        let p = PathBuf::from(cols[3]);
                        if p.is_absolute() {
                            p
                        } else {
                            base_dir.join(p)
                        }
                    };
                    entries.push((cols[0].to_owned(), cat, cols[2].to_owned(), fpath));
                }
            }
            line.clear();
        }

        if entries.len() >= (TAXON_SHARED_MYCOPLASMA as usize) {
            return Err(DrongoError::InvalidParam(format!(
                "microbial manifest has {} taxa (max {})",
                entries.len(),
                TAXON_SHARED_MYCOPLASMA - 1
            )));
        }

        let mut kmer_owner: FxHashMap<u64, u16> = FxHashMap::default();
        let mut cat_of_tid: Vec<MicrobialCategory> = Vec::with_capacity(entries.len());
        let mut seq_buf = Vec::with_capacity(1024 * 1024);

        for (tid, (_name, cat, _acc, fpath)) in entries.iter().enumerate() {
            cat_of_tid.push(*cat);
            let mut fr = open_text_maybe_gz(fpath)?;
            let mut l = String::new();
            seq_buf.clear();
            let process_seq = |seq: &[u8], kmer_owner: &mut FxHashMap<u64, u16>| {
                for_each_sampled_kmer(seq, k, stride_mask, |canon| {
                    if !is_informative_kmer(canon, k) {
                        return;
                    }
                    let tc = tid as u16;
                    match kmer_owner.entry(canon) {
                        std::collections::hash_map::Entry::Vacant(v) => {
                            v.insert(tc);
                        }
                        std::collections::hash_map::Entry::Occupied(mut o) => {
                            let prev = *o.get();
                            if prev != tc {
                                let prev_cat = if (prev as usize) < cat_of_tid.len() {
                                    Some(cat_of_tid[prev as usize])
                                } else {
                                    match prev {
                                        TAXON_SHARED_MYCOPLASMA => {
                                            Some(MicrobialCategory::Mycoplasma)
                                        }
                                        TAXON_SHARED_VIRUS => Some(MicrobialCategory::Virus),
                                        TAXON_SHARED_CROSS_SPECIES => {
                                            Some(MicrobialCategory::CrossSpecies)
                                        }
                                        TAXON_SHARED_BACTERIA => {
                                            Some(MicrobialCategory::BacteriaOther)
                                        }
                                        _ => None,
                                    }
                                };
                                if prev_cat == Some(*cat) {
                                    o.insert(cat.shared_taxon_code());
                                } else {
                                    o.insert(u16::MAX);
                                }
                            }
                        }
                    }
                });
            };
            while fr.read_line(&mut l)? > 0 {
                let s = l.trim();
                if s.starts_with('>') {
                    if !seq_buf.is_empty() {
                        process_seq(&seq_buf, &mut kmer_owner);
                        seq_buf.clear();
                    }
                } else {
                    seq_buf.extend_from_slice(s.as_bytes());
                }
                l.clear();
            }
            if !seq_buf.is_empty() {
                process_seq(&seq_buf, &mut kmer_owner);
                seq_buf.clear();
            }
        }
        kmer_owner.retain(|_, &mut v| v != u16::MAX);

        if let Some(ref fa) = cfg.fasta_path {
            let mut fr = open_text_maybe_gz(fa)?;
            let mut l = String::new();
            let mut skip_contig = false;
            seq_buf.clear();
            let sub_seq = |seq: &[u8], kmer_owner: &mut FxHashMap<u64, u16>, cnt: &mut u64| {
                for_each_sampled_kmer(seq, k, stride_mask, |canon| {
                    if kmer_owner.remove(&canon).is_some() {
                        *cnt += 1;
                    }
                });
            };
            while fr.read_line(&mut l)? > 0 {
                let s = l.trim();
                if let Some(rest) = s.strip_prefix('>') {
                    if !skip_contig && !seq_buf.is_empty() {
                        sub_seq(&seq_buf, &mut kmer_owner, &mut subtracted_human);
                    }
                    seq_buf.clear();
                    let cname = rest.split_whitespace().next().unwrap_or("");
                    skip_contig = cname.to_ascii_uppercase().contains("EBV");
                } else if !skip_contig {
                    seq_buf.extend_from_slice(s.as_bytes());
                }
                l.clear();
            }
            if !skip_contig && !seq_buf.is_empty() {
                sub_seq(&seq_buf, &mut kmer_owner, &mut subtracted_human);
            }
        }

        let mut per_taxon_cnt = vec![0u32; entries.len()];
        microbial_kmers.reserve(kmer_owner.len());
        for (canon, tc) in kmer_owner {
            if (tc as usize) < per_taxon_cnt.len() {
                per_taxon_cnt[tc as usize] = per_taxon_cnt[tc as usize].saturating_add(1);
            }
            microbial_kmers.push(pack_microbial_entry(canon, tc));
        }
        microbial_kmers.sort_unstable();

        for (tid, (name, cat, acc, _)) in entries.into_iter().enumerate() {
            microbial_taxa.push(MicrobialTaxonRecord {
                name: pool.push(&name),
                accession: pool.push(&acc),
                category: cat as u32,
                indexed_kmers: per_taxon_cnt[tid],
            });
        }
    }

    let mut chrom_recs: Vec<LannChromRecord> = Vec::with_capacity(chrom_names.len());
    for nm in &chrom_names {
        let cn = canonical_chrom_loris(nm);
        chrom_recs.push(LannChromRecord {
            name: pool.push(nm),
            canonical_name: pool.push(&cn),
            gnomad_offset: 0,
            gnomad_count: 0,
            redi_offset: 0,
            redi_count: 0,
            hotspot_offset: 0,
            hotspot_count: 0,
            fp_offset: 0,
            fp_count: 0,
            mask_offset: 0,
            mask_count: 0,
            flank_offset: 0,
            flank_count: 0,
        });
    }
    {
        let mut i = 0usize;
        while i < gnomad_snps.len() {
            let cid = gnomad_snps[i].chrom_id as usize;
            let s = i;
            while i < gnomad_snps.len() && gnomad_snps[i].chrom_id as usize == cid {
                i += 1;
            }
            chrom_recs[cid].gnomad_offset = s as u32;
            chrom_recs[cid].gnomad_count = (i - s) as u32;
        }
        let mut j = 0usize;
        while j < fp_snps.len() {
            let cid = fp_snps[j].chrom_id as usize;
            let s = j;
            while j < fp_snps.len() && fp_snps[j].chrom_id as usize == cid {
                j += 1;
            }
            chrom_recs[cid].fp_offset = s as u32;
            chrom_recs[cid].fp_count = (j - s) as u32;
        }
    }

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let num_chroms = chrom_recs.len() as u32;
    let num_gnomad_snps = gnomad_snps.len() as u32;
    let num_fp_snps = fp_snps.len() as u32;
    let num_cell_lines = cell_lines.len() as u32;
    let num_microbial_taxa = microbial_taxa.len() as u32;
    let num_microbial_kmers = microbial_kmers.len() as u32;

    let lann_buf = LannBuffers {
        flags: 0,
        gt_stride_bytes,
        string_pool: pool.into_bytes(),
        chroms: chrom_recs,
        gnomad_snps,
        redi_sites: Vec::new(),
        hotspots: Vec::new(),
        fp_snps,
        cell_lines,
        cell_line_genotypes: gt_blob,
        masked_regions: Vec::new(),
        splice_flanks: Vec::new(),
        microbial_k: k as u8,
        microbial_stride_shift: stride_shift,
        microbial_taxa,
        microbial_kmers,
    };
    let written = write_lann(out_path, &lann_buf)?;

    Ok(BuildDbStats {
        file_size_bytes: written,
        num_chroms,
        num_gnomad_snps,
        num_fp_snps,
        num_cell_lines,
        num_microbial_taxa,
        num_microbial_kmers,
        num_microbial_subtracted_human: subtracted_human,
    })
}
