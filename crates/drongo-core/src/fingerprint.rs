//! Zero-BAM chromatin cell-line authentication (DepMap/CCLE), 2-line BIC-penalized
//! cross-contamination mixture deconvolution, VerifyBamID reference-free `Contam_Alpha` MLE,
//! Xi/XTR-immune DNA sex dosage (`chrY` MSY X-degenerate + non-PAR `chrX` + `chrX` het-SNP rescue),
//! Loris-compatible `.fp_sites.tsv.gz`, and cross-assay `cohort-merge` (ATAC + CUT&RUN + ChIP + RNA).

use crate::ann::{AnnBinding, CellLineGenotype, MmapAnn};
use crate::{DrongoError, Result};
use drongo_align::{CigarOp, ReadAlignment};
use drongo_index::format::{BIN_FLAG_BLACKLIST, BIN_FLAG_MSY_XDEG, BIN_FLAG_NON_PAR_X};
use drongo_index::seq::{base_to_2bit, canonical_chrom_loris};
use drongo_index::MmapDidx;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use statrs::function::gamma::ln_gamma;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

/// Per-site strand-resolved base pileup counts (BQ >= 20, MAPQ >= 20, PE-overlap deduplicated)
/// plus native WASP-verified allele counts for ASCA / ASB testing.
#[derive(Copy, Clone, Debug, Default)]
pub struct TrackedSiteCounts {
    pub ref_fwd: u32,
    pub ref_rev: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub wasp_ref: u32,
    pub wasp_alt: u32,
    pub wasp_dropped: u32,
}

impl TrackedSiteCounts {
    #[inline]
    pub const fn ref_total(self) -> u32 {
        self.ref_fwd.saturating_add(self.ref_rev)
    }

    #[inline]
    pub const fn alt_total(self) -> u32 {
        self.alt_fwd.saturating_add(self.alt_rev)
    }

    #[inline]
    pub const fn depth(self) -> u32 {
        self.ref_total().saturating_add(self.alt_total())
    }

    #[inline]
    pub const fn wasp_depth(self) -> u32 {
        self.wasp_ref.saturating_add(self.wasp_alt)
    }

    #[inline]
    pub fn merge_from(&mut self, other: Self) {
        self.ref_fwd = self.ref_fwd.saturating_add(other.ref_fwd);
        self.ref_rev = self.ref_rev.saturating_add(other.ref_rev);
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
        self.wasp_ref = self.wasp_ref.saturating_add(other.wasp_ref);
        self.wasp_alt = self.wasp_alt.saturating_add(other.wasp_alt);
        self.wasp_dropped = self.wasp_dropped.saturating_add(other.wasp_dropped);
    }
}

/// One deduplicatable tracked-site observation collected during Pass 1.
#[derive(Copy, Clone, Debug)]
pub struct SiteObsEvent {
    pub frag_local_idx: u32,
    pub site_idx: u32,
    pub is_alt: bool,
    pub is_rc: bool,
    pub wasp_pass: bool,
}

/// One tracked genomic SNP site mapped to `.didx` coordinates.
#[derive(Copy, Clone, Debug)]
pub struct TrackedSiteMeta {
    /// 0-based contig-local genomic coordinate (`pos_1based - 1`).
    pub pos_0based: u32,
    /// Global site index in `TrackedSiteIndex::sites`.
    pub site_idx: u32,
    /// Index in `ann.fp_snps()`, or `u32::MAX` if gnomAD-only.
    pub fp_idx: u32,
    pub ref_2b: u8,
    pub alt_2b: u8,
    pub maf: f32,
    pub is_chrx_non_par: bool,
}

const SITE_BLOCK_SHIFT: u32 = 16; // 64 kb L1-cache occupancy bitset!

/// Ultra-fast read-only tracked-site index (`.lann`/`.sann` `FpSnps` + common-BAF `GnomadSnps`)
/// with a 6 KB L1-resident 64 kb occupancy bitset so >99% of aligned reads skip in ~0.5 ns!
pub struct TrackedSiteIndex {
    per_chrom: Vec<Vec<TrackedSiteMeta>>,
    /// O(1) lookup table indexed directly by `site_idx`.
    sites_by_idx: Vec<TrackedSiteMeta>,
    /// Global 64 kb occupancy bitset indexed by `(chrom_global_offset + pos_0based) >> 16`.
    block_mask: Vec<u64>,
    pub num_sites: usize,
    pub num_fp_sites: usize,
    pub fp_idx_to_site: Vec<Option<u32>>,
}

impl TrackedSiteIndex {
    pub fn build(didx: &MmapDidx, ann: &MmapAnn, binding: &AnnBinding) -> Self {
        let n_chroms = didx.chroms().len();
        let mut per_chrom: Vec<Vec<TrackedSiteMeta>> = vec![Vec::new(); n_chroms];
        let mut seen: FxHashMap<(u32, u32), usize> = FxHashMap::default();
        let mut all_sites: Vec<(u32, TrackedSiteMeta)> = Vec::new();

        // 1. Add all Fingerprint SNPs first
        let fp_snps = ann.fp_snps();
        let mut fp_idx_to_site = vec![None; fp_snps.len()];
        for (fi, fp) in fp_snps.iter().enumerate() {
            let Some(cid) = binding
                .ann_to_didx_chrom
                .get(fp.chrom_id as usize)
                .copied()
                .flatten()
            else {
                continue;
            };
            if fp.pos == 0 || fp.pos > didx.chroms()[cid as usize].length {
                continue;
            }
            let pos0 = fp.pos - 1;
            let r2 = base_to_2bit(fp.ref_base());
            let a2 = base_to_2bit(fp.alt_base());
            if r2 >= 4 || a2 >= 4 || r2 == a2 {
                continue;
            }
            let is_x_np = didx.chroms()[cid as usize].is_chrx()
                && drongo_index::metadata::is_grch38_chrx_non_par(pos0, pos0 + 1);
            let sidx = all_sites.len() as u32;
            let meta = TrackedSiteMeta {
                pos_0based: pos0,
                site_idx: sidx,
                fp_idx: fi as u32,
                ref_2b: r2,
                alt_2b: a2,
                maf: fp.maf.clamp(0.01, 0.50),
                is_chrx_non_par: is_x_np,
            };
            seen.insert((cid, pos0), all_sites.len());
            fp_idx_to_site[fi] = Some(sidx);
            all_sites.push((cid, meta));
        }

        // 2. Add common-BAF gnomAD SNPs (for ref-free Contam_Alpha, chrX het-SNP rescue, and Phase 3 CNV/WASP)
        for g in ann.gnomad_snps() {
            if !g.is_common_baf() {
                continue;
            }
            let Some(cid) = binding
                .ann_to_didx_chrom
                .get(g.chrom_id as usize)
                .copied()
                .flatten()
            else {
                continue;
            };
            if g.pos == 0 || g.pos > didx.chroms()[cid as usize].length {
                continue;
            }
            let pos0 = g.pos - 1;
            if seen.contains_key(&(cid, pos0)) {
                continue;
            }
            let r2 = base_to_2bit(g.ref_base());
            let a2 = base_to_2bit(g.alt_base());
            if r2 >= 4 || a2 >= 4 || r2 == a2 {
                continue;
            }
            let is_x_np = didx.chroms()[cid as usize].is_chrx()
                && drongo_index::metadata::is_grch38_chrx_non_par(pos0, pos0 + 1);
            let sidx = all_sites.len() as u32;
            let maf = g.af_popmax.min(1.0 - g.af_popmax).clamp(0.01, 0.50);
            let meta = TrackedSiteMeta {
                pos_0based: pos0,
                site_idx: sidx,
                fp_idx: u32::MAX,
                ref_2b: r2,
                alt_2b: a2,
                maf,
                is_chrx_non_par: is_x_np,
            };
            seen.insert((cid, pos0), all_sites.len());
            all_sites.push((cid, meta));
        }

        let max_gpos: usize = didx
            .chroms()
            .iter()
            .map(|c| (c.global_offset as usize).saturating_add(c.length as usize))
            .max()
            .unwrap_or(0);
        let n_blocks = (max_gpos >> SITE_BLOCK_SHIFT) + 2;
        let mut block_mask = vec![0u64; n_blocks.div_ceil(64)];

        let mut sites_by_idx: Vec<TrackedSiteMeta> = Vec::with_capacity(all_sites.len());
        let chroms = didx.chroms();
        for (cid, meta) in &all_sites {
            per_chrom[*cid as usize].push(*meta);
            sites_by_idx.push(*meta);
            let gp = (chroms[*cid as usize].global_offset as usize) + (meta.pos_0based as usize);
            let blk = gp >> SITE_BLOCK_SHIFT;
            block_mask[blk >> 6] |= 1u64 << (blk & 63);
        }
        for v in &mut per_chrom {
            v.sort_unstable_by_key(|m| m.pos_0based);
        }

        Self {
            per_chrom,
            sites_by_idx,
            block_mask,
            num_sites: all_sites.len(),
            num_fp_sites: fp_snps.len(),
            fp_idx_to_site,
        }
    }

    #[inline]
    pub fn sites_on_chrom(&self, chrom_id: usize) -> &[TrackedSiteMeta] {
        self.per_chrom.get(chrom_id).map(|v| v.as_slice()).unwrap_or(&[])
    }

    #[inline]
    pub fn has_any_site_in_range(&self, chrom_global_offset: u32, start: u32, end: u32) -> bool {
        if self.block_mask.is_empty() || end <= start {
            return false;
        }
        let b0 = ((chrom_global_offset as usize) + (start as usize)) >> SITE_BLOCK_SHIFT;
        let b1 = ((chrom_global_offset as usize) + (end.saturating_sub(1) as usize)) >> SITE_BLOCK_SHIFT;
        for b in b0..=b1 {
            let wi = b >> 6;
            if wi < self.block_mask.len() && ((self.block_mask[wi] >> (b & 63)) & 1) != 0 {
                return true;
            }
        }
        false
    }

    #[inline]
    pub fn sites_in_range(&self, chrom_id: u32, start: u32, end: u32) -> &[TrackedSiteMeta] {
        let Some(v) = self.per_chrom.get(chrom_id as usize) else {
            return &[];
        };
        if v.is_empty() || end <= start {
            return &[];
        }
        let lo = v.partition_point(|m| m.pos_0based < start);
        if lo >= v.len() || v[lo].pos_0based >= end {
            return &[];
        }
        let mut hi = lo + 1;
        while hi < v.len() && v[hi].pos_0based < end {
            hi += 1;
        }
        &v[lo..hi]
    }

    /// Extract `(site_idx, base_2b, phred_bq, is_rc)` observations for one aligned read via its exact CIGAR.
    pub fn collect_read_obs(
        &self,
        didx: &MmapDidx,
        aln: &ReadAlignment,
        raw_seq: &[u8],
        raw_qual: &[u8],
        min_bq: u8,
        out: &mut smallvec::SmallVec<[(u32, u8, u8, bool); 8]>,
    ) {
        let c = &didx.chroms()[aln.chrom_id as usize];
        let r_start = aln.pos_0based;
        let r_end = aln.end_0based();
        if !self.has_any_site_in_range(c.global_offset, r_start, r_end) {
            return;
        }
        let sites = self.sites_in_range(aln.chrom_id, r_start, r_end);
        if sites.is_empty() {
            return;
        }
        let qlen = raw_seq.len();
        let mut rpos = r_start;
        let mut qpos = 0usize;
        let mut si = 0usize;

        for &op in &aln.cigar {
            if si >= sites.len() {
                break;
            }
            match op {
                CigarOp::SoftClip(n) | CigarOp::Ins(n) => {
                    qpos += n as usize;
                }
                CigarOp::Del(n) => {
                    rpos += n as u32;
                    while si < sites.len() && sites[si].pos_0based < rpos {
                        si += 1;
                    }
                }
                CigarOp::Match(n) => {
                    let seg_end = rpos + (n as u32);
                    while si < sites.len() && sites[si].pos_0based < seg_end {
                        let s = &sites[si];
                        if s.pos_0based >= rpos {
                            let off = (s.pos_0based - rpos) as usize;
                            let qi = qpos + off;
                            if qi < qlen {
                                let (b2, bq) = if !aln.is_rc {
                                    let b = base_to_2bit(raw_seq[qi]);
                                    let q = raw_qual.get(qi).copied().unwrap_or(b'I').saturating_sub(33);
                                    (b, q)
                                } else {
                                    let ri = qlen - 1 - qi;
                                    let b = base_to_2bit(raw_seq[ri]);
                                    let comp = if b < 4 { 3 - b } else { 4 };
                                    let q = raw_qual.get(ri).copied().unwrap_or(b'I').saturating_sub(33);
                                    (comp, q)
                                };
                                if b2 < 4 && bq >= min_bq {
                                    out.push((s.site_idx, b2, bq, aln.is_rc));
                                }
                            }
                        }
                        si += 1;
                    }
                    rpos = seg_end;
                    qpos += n as usize;
                }
            }
        }
    }

    /// Pile up a concordant read pair onto `counts_map` with exact PE-overlap resolution
    /// (overlapping bases at the same SNP take the higher-BQ mate once; discordant overlaps are skipped!).
    #[allow(clippy::too_many_arguments)]
    pub fn pileup_paired_read(
        &self,
        didx: &MmapDidx,
        r1: &ReadAlignment,
        r1_seq: &[u8],
        r1_qual: &[u8],
        r2: &ReadAlignment,
        r2_seq: &[u8],
        r2_qual: &[u8],
        min_bq: u8,
        counts_map: &mut FxHashMap<u32, TrackedSiteCounts>,
    ) {
        let mut obs1: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        let mut obs2: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, r1, r1_seq, r1_qual, min_bq, &mut obs1);
        self.collect_read_obs(didx, r2, r2_seq, r2_qual, min_bq, &mut obs2);
        if obs1.is_empty() && obs2.is_empty() {
            return;
        }
        // O(1) lookup via `sites_by_idx` for ref/alt check
        let mut record_one = |sidx: u32, b2: u8, is_rc: bool| {
            if let Some(m) = self.sites_by_idx.get(sidx as usize) {
                let entry = counts_map.entry(sidx).or_default();
                if b2 == m.ref_2b {
                    if !is_rc {
                        entry.ref_fwd = entry.ref_fwd.saturating_add(1);
                    } else {
                        entry.ref_rev = entry.ref_rev.saturating_add(1);
                    }
                } else if b2 == m.alt_2b {
                    if !is_rc {
                        entry.alt_fwd = entry.alt_fwd.saturating_add(1);
                    } else {
                        entry.alt_rev = entry.alt_rev.saturating_add(1);
                    }
                }
            }
        };

        // Resolve overlapping PE observations
        for &(s1, b1, q1, rc1) in &obs1 {
            if let Some(&(_, b2, q2, rc2)) = obs2.iter().find(|&&(s2, _, _, _)| s2 == s1) {
                if b1 == b2 {
                    if q1 >= q2 {
                        record_one(s1, b1, rc1);
                    } else {
                        record_one(s1, b2, rc2);
                    }
                }
                // Discordant overlapping mates at the same base -> sequencing error, skip both!
            } else {
                record_one(s1, b1, rc1);
            }
        }
        for &(s2, b2, _, rc2) in &obs2 {
            if !obs1.iter().any(|&(s1, _, _, _)| s1 == s2) {
                record_one(s2, b2, rc2);
            }
        }
    }

    pub fn pileup_single_read(
        &self,
        didx: &MmapDidx,
        aln: &ReadAlignment,
        seq: &[u8],
        qual: &[u8],
        min_bq: u8,
        counts_map: &mut FxHashMap<u32, TrackedSiteCounts>,
    ) {
        let mut obs: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, aln, seq, qual, min_bq, &mut obs);
        if obs.is_empty() {
            return;
        }
        for &(sidx, b2, _, is_rc) in &obs {
            if let Some(m) = self.sites_by_idx.get(sidx as usize) {
                let entry = counts_map.entry(sidx).or_default();
                if b2 == m.ref_2b {
                    if !is_rc {
                        entry.ref_fwd = entry.ref_fwd.saturating_add(1);
                    } else {
                        entry.ref_rev = entry.ref_rev.saturating_add(1);
                    }
                } else if b2 == m.alt_2b {
                    if !is_rc {
                        entry.alt_fwd = entry.alt_fwd.saturating_add(1);
                    } else {
                        entry.alt_rev = entry.alt_rev.saturating_add(1);
                    }
                }
            }
        }
    }

    /// Collect deduplicatable tracked-site observations with exact PE-overlap resolution
    /// and optional selective whole-genome WASP allele-flip verification.
    #[allow(clippy::too_many_arguments)]
    pub fn collect_paired_site_events(
        &self,
        didx: &MmapDidx,
        frag_local_idx: u32,
        r1: &ReadAlignment,
        r1_seq: &[u8],
        r1_qual: &[u8],
        r2: &ReadAlignment,
        r2_seq: &[u8],
        r2_qual: &[u8],
        pair_score: i32,
        pair_second_best: i32,
        pair_mapq: u8,
        min_bq: u8,
        wasp_cfg: Option<(&drongo_align::AlignConfig, &mut drongo_align::AlignScratch)>,
        out_events: &mut Vec<SiteObsEvent>,
    ) {
        let mut obs1: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        let mut obs2: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, r1, r1_seq, r1_qual, min_bq, &mut obs1);
        self.collect_read_obs(didx, r2, r2_seq, r2_qual, min_bq, &mut obs2);
        if obs1.is_empty() && obs2.is_empty() {
            return;
        }
        let mut resolved: smallvec::SmallVec<[(TrackedSiteMeta, bool, bool); 8]> =
            smallvec::SmallVec::new();
        let mut push_one = |sidx: u32, b2: u8, is_rc: bool| {
            if let Some(&m) = self.sites_by_idx.get(sidx as usize) {
                if b2 == m.ref_2b {
                    resolved.push((m, false, is_rc));
                } else if b2 == m.alt_2b {
                    resolved.push((m, true, is_rc));
                }
            }
        };
        for &(s1, b1, q1, rc1) in &obs1 {
            if let Some(&(_, b2, q2, rc2)) = obs2.iter().find(|&&(s2, _, _, _)| s2 == s1) {
                if b1 == b2 {
                    if q1 >= q2 {
                        push_one(s1, b1, rc1);
                    } else {
                        push_one(s1, b2, rc2);
                    }
                }
            } else {
                push_one(s1, b1, rc1);
            }
        }
        for &(s2, b2, _, rc2) in &obs2 {
            if !obs1.iter().any(|&(s1, _, _, _)| s1 == s2) {
                push_one(s2, b2, rc2);
            }
        }
        if resolved.is_empty() {
            return;
        }
        let wasp_pass = match wasp_cfg {
            Some((align_cfg, scratch)) => crate::asca::wasp_verify_paired(
                didx,
                r1,
                r1_seq,
                r2,
                r2_seq,
                pair_score,
                pair_second_best,
                pair_mapq,
                &resolved,
                align_cfg,
                scratch,
            ),
            None => true,
        };
        for (m, is_alt, is_rc) in resolved {
            out_events.push(SiteObsEvent {
                frag_local_idx,
                site_idx: m.site_idx,
                is_alt,
                is_rc,
                wasp_pass,
            });
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn collect_single_site_events(
        &self,
        didx: &MmapDidx,
        frag_local_idx: u32,
        aln: &ReadAlignment,
        seq: &[u8],
        qual: &[u8],
        min_bq: u8,
        wasp_cfg: Option<(&drongo_align::AlignConfig, &mut drongo_align::AlignScratch)>,
        out_events: &mut Vec<SiteObsEvent>,
    ) {
        let mut obs: smallvec::SmallVec<[(u32, u8, u8, bool); 8]> = smallvec::SmallVec::new();
        self.collect_read_obs(didx, aln, seq, qual, min_bq, &mut obs);
        if obs.is_empty() {
            return;
        }
        let mut resolved: smallvec::SmallVec<[(TrackedSiteMeta, bool, bool); 8]> =
            smallvec::SmallVec::new();
        for &(sidx, b2, _, is_rc) in &obs {
            if let Some(&m) = self.sites_by_idx.get(sidx as usize) {
                if b2 == m.ref_2b {
                    resolved.push((m, false, is_rc));
                } else if b2 == m.alt_2b {
                    resolved.push((m, true, is_rc));
                }
            }
        }
        if resolved.is_empty() {
            return;
        }
        let wasp_pass = match wasp_cfg {
            Some((align_cfg, scratch)) => {
                crate::asca::wasp_verify_single(didx, aln, seq, &resolved, align_cfg, scratch)
            }
            None => true,
        };
        for (m, is_alt, is_rc) in resolved {
            out_events.push(SiteObsEvent {
                frag_local_idx,
                site_idx: m.site_idx,
                is_alt,
                is_rc,
                wasp_pass,
            });
        }
    }

    pub fn iter_all_sites(&self) -> impl Iterator<Item = (u32, &TrackedSiteMeta)> {
        self.per_chrom
            .iter()
            .enumerate()
            .flat_map(|(cid, v)| v.iter().map(move |m| (cid as u32, m)))
    }
}

/// Configuration for DNA chromatin cell-line authentication & contamination QC.
#[derive(Clone, Debug)]
pub struct FingerprintConfig {
    /// Minimum depth at a fingerprint SNP (default `3`; auto-relaxes to `1` on shallow CUT&RUN when <30 sites hit).
    pub min_dp: u32,
    /// Minimum depth for high-confidence opposite-homozygote counting (default `6`).
    pub min_hom_dp: u32,
    pub seq_err: f64,
    pub het_rho: f64,
    pub min_sites_for_call: usize,
    pub min_mixture_delta_bic: f64,
    pub min_mixture_loci: usize,
    pub min_mixture_alpha: f64,
    pub top_k: usize,
}

impl Default for FingerprintConfig {
    fn default() -> Self {
        Self {
            min_dp: 3,
            min_hom_dp: 6,
            seq_err: 0.003,
            het_rho: 0.03,
            min_sites_for_call: 15,
            min_mixture_delta_bic: 20.0,
            min_mixture_loci: 4,
            min_mixture_alpha: 0.02,
            top_k: 5,
        }
    }
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum FingerprintStatus {
    ConfirmedMatch,
    SameDonorSubline,
    CrossContaminated,
    NovelOrUnlisted,
    InsufficientCoverage,
}

impl FingerprintStatus {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ConfirmedMatch => "Confirmed_Match",
            Self::SameDonorSubline => "Same_Donor_Subline",
            Self::CrossContaminated => "Cross_Contaminated",
            Self::NovelOrUnlisted => "Novel_or_Unlisted",
            Self::InsufficientCoverage => "Insufficient_Coverage",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CellLineMatch {
    pub cell_line_idx: usize,
    pub model_id: String,
    pub name: String,
    pub patient_id: String,
    pub lineage: String,
    pub synonyms: String,
    pub lod_score: f64,
    pub concordance: f64,
    pub opp_hom_count: usize,
    pub opp_hom_tested: usize,
    pub opp_hom_rate: f64,
    pub sites_compared: usize,
}

#[derive(Clone, Debug)]
pub struct MixtureCall {
    pub primary_model_id: String,
    pub primary_name: String,
    pub contaminant_model_id: String,
    pub contaminant_name: String,
    pub alpha: f64,
    pub mixture_lod: f64,
    pub delta_bic: f64,
    pub supporting_loci: usize,
    pub informative_loci: usize,
}

#[derive(Clone, Debug, Default)]
pub struct RefFreeContamReport {
    pub estimated_alpha: f64,
    pub hom_sites_tested: usize,
    pub hom_sites_with_minor: usize,
    pub mean_hom_minor_frac: f64,
}

/// Xi/XTR-immune DNA genetic sex dosage report.
#[derive(Clone, Debug)]
pub struct DnaSexQcReport {
    pub inferred_sex: &'static str,
    pub auto_frags: u64,
    pub chrx_non_par_frags: u64,
    pub chry_msy_xdeg_frags: u64,
    pub chrx_auto_ratio: f64,
    pub chry_auto_ratio: f64,
    pub chrx_het_snps: usize,
    pub chrx_covered_snps: usize,
    pub chrx_het_rate: f64,
}

impl Default for DnaSexQcReport {
    fn default() -> Self {
        Self {
            inferred_sex: "Uncertain",
            auto_frags: 0,
            chrx_non_par_frags: 0,
            chry_msy_xdeg_frags: 0,
            chrx_auto_ratio: 0.0,
            chry_auto_ratio: 0.0,
            chrx_het_snps: 0,
            chrx_covered_snps: 0,
            chrx_het_rate: 0.0,
        }
    }
}

#[derive(Clone, Debug)]
pub struct SampleFingerprintReport {
    pub status: FingerprintStatus,
    pub effective_min_dp: u32,
    pub sites_covered: usize,
    pub total_fp_snps: usize,
    pub top_matches: Vec<CellLineMatch>,
    pub mixture: Option<MixtureCall>,
    pub ref_free_contam: RefFreeContamReport,
    pub sex_qc: DnaSexQcReport,
}

#[inline]
fn ln_binom_coeff(n: u32, k: u32) -> f64 {
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

#[inline]
fn ln_binom_pmf(k: u32, n: u32, p: f64) -> f64 {
    let pc = p.clamp(1e-9, 1.0 - 1e-9);
    ln_binom_coeff(n, k) + (k as f64) * pc.ln() + ((n - k) as f64) * (1.0 - pc).ln()
}

/// Exact Beta-Binomial log-PMF parameterized by mean `mu` and overdispersion `rho`.
#[inline]
pub fn ln_betabinom_pmf(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
    if rho <= 1e-9 {
        return ln_binom_pmf(k, n, mu);
    }
    let mu_c = mu.clamp(1e-9, 1.0 - 1e-9);
    let m = (1.0 - rho) / rho;
    let a = mu_c * m;
    let b = (1.0 - mu_c) * m;
    ln_binom_coeff(n, k)
        + ln_gamma((k as f64) + a)
        + ln_gamma(((n - k) as f64) + b)
        - ln_gamma((n as f64) + a + b)
        - ln_gamma(a)
        - ln_gamma(b)
        + ln_gamma(a + b)
}

#[inline]
fn log_sum_exp2(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    if !m.is_finite() {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp()).ln()
}

#[inline]
fn log_sum_exp3(a: f64, b: f64, c: f64) -> f64 {
    let m = a.max(b).max(c);
    if !m.is_finite() {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp() + (c - m).exp()).ln()
}

/// Robust overdispersed Beta-Binomial log-likelihood with a 3% uniform LOH/genotyping-error floor
/// (adapted from Spurfowl — immune to DP >= 1000 underflow and single-site LOH/CNA shifts).
#[inline]
fn robust_af_ll(k: u32, n: u32, expected_af: f64, rho: f64) -> f64 {
    let ll_bb = ln_betabinom_pmf(k, n, expected_af, rho);
    let ll_unif = -((n as f64) + 1.0).ln();
    log_sum_exp2((0.97f64).ln() + ll_bb, (0.03f64).ln() + ll_unif)
}

/// Infer Xi/XTR-immune DNA sex directly from pre-aggregated `.didx` 100 kb bin counts
/// (`counts_100k_mq20` for autosomal/non-PAR chrX bins and `counts_100k_mq30` for MSY chrY bins)
/// plus optional non-PAR `chrX` het-SNP rescue. Avoids materializing `Vec<UniqueFragment>` on
/// deep 500M+ Hi-C/Micro-C libraries.
pub fn infer_dna_sex_from_100k_bins(
    didx: &MmapDidx,
    counts_100k_mq20: &[u32],
    counts_100k_mq30: &[u32],
    tracked: Option<&TrackedSiteIndex>,
    site_counts: &[TrackedSiteCounts],
) -> DnaSexQcReport {
    let bins = didx.cnv_bins_100k();
    let chroms = didx.chroms();
    if bins.is_empty() {
        return DnaSexQcReport::default();
    }

    let mut auto_mb = 0.0f64;
    let mut chrx_mb = 0.0f64;
    let mut chry_mb = 0.0f64;
    let mut auto_frags = 0u64;
    let mut chrx_frags = 0u64;
    let mut chry_frags = 0u64;
    for (bi, b) in bins.iter().enumerate() {
        if (b.flags & BIN_FLAG_BLACKLIST) != 0 {
            continue;
        }
        let mfrac = b.mappable_frac();
        if mfrac < 0.25 {
            continue;
        }
        let eff_mb = ((b.end.saturating_sub(b.start)) as f64) * mfrac / 1_000_000.0;
        let c = &chroms[b.chrom_id as usize];
        let c20 = counts_100k_mq20.get(bi).copied().unwrap_or(0) as u64;
        let c30 = counts_100k_mq30.get(bi).copied().unwrap_or(0) as u64;
        if c.is_autosome() && mfrac >= 0.45 {
            auto_mb += eff_mb;
            auto_frags += c20;
        } else if (b.flags & BIN_FLAG_NON_PAR_X) != 0 && mfrac >= 0.45 {
            chrx_mb += eff_mb;
            chrx_frags += c20;
        } else if (b.flags & BIN_FLAG_MSY_XDEG) != 0 {
            chry_mb += eff_mb;
            chry_frags += c30;
        }
    }

    let auto_rate = if auto_mb > 1.0 {
        (auto_frags as f64) / auto_mb
    } else {
        0.0
    };
    let chrx_ratio = if auto_rate > 1e-9 && chrx_mb > 0.5 {
        ((chrx_frags as f64) / chrx_mb) / auto_rate
    } else {
        0.0
    };
    let chry_ratio = if auto_rate > 1e-9 && chry_mb > 0.1 {
        ((chry_frags as f64) / chry_mb) / auto_rate
    } else {
        0.0
    };

    // Non-PAR chrX het-SNP rescue (immune to Xi chromatin condensation in ATAC-seq!)
    let mut chrx_het = 0usize;
    let mut chrx_cov = 0usize;
    if let Some(tr) = tracked {
        for (_, m) in tr.iter_all_sites() {
            if !m.is_chrx_non_par {
                continue;
            }
            let c = site_counts
                .get(m.site_idx as usize)
                .copied()
                .unwrap_or_default();
            let dp = c.depth();
            if dp >= 6 {
                chrx_cov += 1;
                let alt = c.alt_total();
                let r = c.ref_total();
                let vaf = (alt as f64) / (dp as f64);
                if alt >= 2 && r >= 2 && (0.20..=0.80).contains(&vaf) {
                    chrx_het += 1;
                }
            }
        }
    }
    let chrx_het_rate = if chrx_cov > 0 {
        (chrx_het as f64) / (chrx_cov as f64)
    } else {
        0.0
    };

    let inferred_sex = if auto_frags < 500 || auto_mb < 1.0 {
        "Uncertain"
    } else if chry_ratio >= 0.12 && chry_frags >= 5 {
        if chrx_ratio >= 0.85 && chrx_het >= 5 && chrx_het_rate >= 0.08 {
            "XXY_or_Mixed_Sex"
        } else {
            "XY"
        }
    } else if chry_ratio >= 0.05 && chry_frags >= 5 {
        "Mixed_Sex_or_ChrY_Loss"
    } else if chrx_ratio >= 0.70 || (chrx_cov >= 15 && chrx_het_rate >= 0.08) {
        "XX"
    } else if chrx_ratio >= 0.45 {
        "XX_or_X0"
    } else {
        "X0_or_Uncertain"
    };

    DnaSexQcReport {
        inferred_sex,
        auto_frags,
        chrx_non_par_frags: chrx_frags,
        chry_msy_xdeg_frags: chry_frags,
        chrx_auto_ratio: chrx_ratio,
        chry_auto_ratio: chry_ratio,
        chrx_het_snps: chrx_het,
        chrx_covered_snps: chrx_cov,
        chrx_het_rate,
    }
}

/// Infer Xi/XTR-immune DNA sex from `.didx` 100 kb mappability-normalized bins (`BIN_FLAG_MSY_XDEG`,
/// `BIN_FLAG_NON_PAR_X`, autosomal non-blacklist bins) plus optional non-PAR `chrX` het-SNP rescue.
pub fn infer_dna_sex(
    didx: &MmapDidx,
    sorted_frags: &[drongo_align::UniqueFragment],
    tracked: Option<&TrackedSiteIndex>,
    site_counts: &[TrackedSiteCounts],
) -> DnaSexQcReport {
    let bins = didx.cnv_bins_100k();
    let chroms = didx.chroms();
    if bins.is_empty() {
        return DnaSexQcReport::default();
    }

    // Group 100 kb bins by chrom_id for O(N) binning
    let mut bin_ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < bins.len() {
            let cid = bins[i].chrom_id as usize;
            let s = i;
            while i < bins.len() && (bins[i].chrom_id as usize) == cid {
                i += 1;
            }
            if cid < bin_ranges.len() {
                bin_ranges[cid] = (s, i);
            }
        }
    }

    let mut counts_mq20 = vec![0u32; bins.len()];
    let mut counts_mq30 = vec![0u32; bins.len()];
    for fr in sorted_frags {
        let mq = fr.mapq();
        if mq < 20 {
            continue;
        }
        let cid = fr.chrom_id as usize;
        if cid >= bin_ranges.len() {
            continue;
        }
        let (bs, be) = bin_ranges[cid];
        if bs == be {
            continue;
        }
        let mid = fr.start + fr.raw_len() / 2;
        let rel = (mid / 100_000) as usize;
        let bi = bs + rel;
        if bi < be {
            counts_mq20[bi] = counts_mq20[bi].saturating_add(1);
            if mq >= 30 {
                counts_mq30[bi] = counts_mq30[bi].saturating_add(1);
            }
        }
    }

    infer_dna_sex_from_100k_bins(didx, &counts_mq20, &counts_mq30, tracked, site_counts)
}

/// Reference-free VerifyBamID-style 3-component `Contam_Alpha` MLE on homozygous common SNPs.
pub fn estimate_ref_free_contamination(
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    seq_err: f64,
) -> RefFreeContamReport {
    let mut hom_sites: Vec<(u32, u32, f64)> = Vec::new(); // (minor, dp, pop_other_af)
    let mut with_minor = 0usize;
    let mut minor_frac_sum = 0.0f64;

    for (_, m) in tracked.iter_all_sites() {
        if m.is_chrx_non_par {
            continue;
        }
        let c = site_counts
            .get(m.site_idx as usize)
            .copied()
            .unwrap_or_default();
        let dp = c.depth();
        if dp < 10 {
            continue;
        }
        let alt = c.alt_total();
        let vaf = (alt as f64) / (dp as f64);
        let maf = (m.maf as f64).clamp(0.05, 0.50);
        if vaf <= 0.25 {
            if alt >= 2 && vaf >= 0.02 {
                with_minor += 1;
            }
            minor_frac_sum += vaf;
            hom_sites.push((alt, dp, maf));
        } else if vaf >= 0.75 {
            let minor = dp - alt;
            let mf = (minor as f64) / (dp as f64);
            if minor >= 2 && mf >= 0.02 {
                with_minor += 1;
            }
            minor_frac_sum += mf;
            hom_sites.push((minor, dp, 1.0 - maf));
        }
    }

    let n_tested = hom_sites.len();
    if n_tested < 10 {
        return RefFreeContamReport {
            estimated_alpha: 0.0,
            hom_sites_tested: n_tested,
            hom_sites_with_minor: with_minor,
            mean_hom_minor_frac: if n_tested > 0 {
                minor_frac_sum / (n_tested as f64)
            } else {
                0.0
            },
        };
    }

    let eps = seq_err.clamp(0.001, 0.01);
    let eval_ll = |alpha: f64| -> f64 {
        let mut ll = 0.0f64;
        for &(minor, dp, p_other) in &hom_sites {
            let q = 1.0 - p_other;
            // Contaminant genotype at a homozygous host site: 0, 1, or 2 copies of the minor allele
            let p0 = eps;
            let p1 = (0.5 * alpha + (1.0 - 0.5 * alpha) * eps).clamp(eps, 0.5);
            let p2 = (alpha + (1.0 - alpha) * eps).clamp(eps, 0.5);
            let l0 = (q * q).ln() + ln_binom_pmf(minor, dp, p0);
            let l1 = (2.0 * p_other * q).ln() + ln_binom_pmf(minor, dp, p1);
            let l2 = (p_other * p_other).ln() + ln_binom_pmf(minor, dp, p2);
            ll += log_sum_exp3(l0, l1, l2);
        }
        ll
    };

    // Coarse grid over [0.0, 0.50] followed by local refinement
    let mut best_a = 0.0f64;
    let mut best_ll = eval_ll(0.0);
    for step in 1..=50 {
        let a = (step as f64) * 0.01;
        let ll = eval_ll(a);
        if ll > best_ll {
            best_ll = ll;
            best_a = a;
        }
    }
    let lo = (best_a - 0.01).max(0.0);
    let hi = (best_a + 0.01).min(0.50);
    for step in 0..=20 {
        let a = lo + (hi - lo) * (step as f64) / 20.0;
        let ll = eval_ll(a);
        if ll > best_ll {
            best_ll = ll;
            best_a = a;
        }
    }

    // Require meaningful likelihood gain over alpha=0 (prevents noise floor from reporting 0.5%)
    let ll0 = eval_ll(0.0);
    if best_ll - ll0 < 3.0 {
        best_a = 0.0;
    }

    RefFreeContamReport {
        estimated_alpha: best_a,
        hom_sites_tested: n_tested,
        hom_sites_with_minor: with_minor,
        mean_hom_minor_frac: minor_frac_sum / (n_tested as f64),
    }
}

#[derive(Copy, Clone, Debug)]
struct FpObsSite {
    fp_idx: usize,
    k_alt: u32,
    dp: u32,
    ll_homref: f64,
    ll_het: f64,
    ll_homalt: f64,
    ll_null: f64,
    ll_null_bb: f64,
}

/// Authenticate a chromatin DNA library against `.lann`/`.sann` DepMap/CCLE cell lines,
/// run Spurfowl-hardened 2-line BIC mixture deconvolution, VerifyBamID ref-free `Contam_Alpha`,
/// and Xi/XTR-immune DNA sex dosage.
pub fn authenticate_sample(
    didx: &MmapDidx,
    ann: &MmapAnn,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    sorted_frags: &[drongo_align::UniqueFragment],
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    let sex_qc = infer_dna_sex(didx, sorted_frags, Some(tracked), site_counts);
    authenticate_sample_with_sex(ann, tracked, site_counts, sex_qc, cfg)
}

/// Authenticate a sample against a `.lann`/`.sann` cell-line panel using a pre-computed
/// `DnaSexQcReport` (e.g. from streaming 100 kb bins in 3D Hi-C/Micro-C pipelines).
pub fn authenticate_sample_with_sex(
    ann: &MmapAnn,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    sex_qc: DnaSexQcReport,
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    let ref_free_contam = estimate_ref_free_contamination(tracked, site_counts, cfg.seq_err);
    let fp_snps = ann.fp_snps();
    let total_fp_snps = fp_snps.len();
    let cell_lines = ann.cell_lines();

    // Auto-adapt min_dp down to 1 on ultra-shallow libraries (e.g. <200k IgG/HA CUT&RUN)
    let count_at_dp = |min_dp: u32| -> usize {
        tracked
            .fp_idx_to_site
            .iter()
            .filter(|&&opt| {
                opt.is_some_and(|si| {
                    site_counts
                        .get(si as usize)
                        .map_or(0, |c| c.depth())
                        >= min_dp
                })
            })
            .count()
    };
    let effective_min_dp = if count_at_dp(cfg.min_dp) >= cfg.min_sites_for_call.max(30) {
        cfg.min_dp
    } else if cfg.min_dp > 1 && count_at_dp(1) >= cfg.min_sites_for_call {
        1
    } else {
        cfg.min_dp
    };

    let eps = cfg.seq_err.clamp(0.001, 0.01);
    let mut sites: Vec<FpObsSite> = Vec::new();
    for (fi, fp) in fp_snps.iter().enumerate() {
        let Some(sidx) = tracked.fp_idx_to_site[fi] else {
            continue;
        };
        let c = site_counts
            .get(sidx as usize)
            .copied()
            .unwrap_or_default();
        let dp = c.depth();
        if dp < effective_min_dp {
            continue;
        }
        let k = c.alt_total();
        let maf = (fp.maf as f64).clamp(0.05, 0.50);
        let q = 1.0 - maf;

        // Primary LOD log-likelihoods (overdispersed Beta-Binomial + 3% uniform LOH floor)
        let ll_rr = robust_af_ll(k, dp, eps, 0.015);
        let ll_ra = robust_af_ll(k, dp, 0.5, cfg.het_rho);
        let ll_aa = robust_af_ll(k, dp, 1.0 - eps, 0.015);

        let ll_homref = log_sum_exp3((0.985f64).ln() + ll_rr, (0.010f64).ln() + ll_ra, (0.005f64).ln() + ll_aa);
        let ll_het = log_sum_exp3((0.06f64).ln() + ll_rr, (0.88f64).ln() + ll_ra, (0.06f64).ln() + ll_aa);
        let ll_homalt = log_sum_exp3((0.005f64).ln() + ll_rr, (0.010f64).ln() + ll_ra, (0.985f64).ln() + ll_aa);

        let ll_null = log_sum_exp3(
            (q * q).ln() + ll_rr,
            (2.0 * maf * q).ln() + ll_ra,
            (maf * maf).ln() + ll_aa,
        );
        let ll_null_bb = log_sum_exp3(
            (q * q).ln() + robust_af_ll(k, dp, eps, cfg.het_rho),
            (2.0 * maf * q).ln() + robust_af_ll(k, dp, 0.5, cfg.het_rho),
            (maf * maf).ln() + robust_af_ll(k, dp, 1.0 - eps, cfg.het_rho),
        );

        sites.push(FpObsSite {
            fp_idx: fi,
            k_alt: k,
            dp,
            ll_homref,
            ll_het,
            ll_homalt,
            ll_null,
            ll_null_bb,
        });
    }

    let sites_covered = sites.len();
    if sites_covered < cfg.min_sites_for_call || cell_lines.is_empty() {
        return SampleFingerprintReport {
            status: FingerprintStatus::InsufficientCoverage,
            effective_min_dp,
            sites_covered,
            total_fp_snps,
            top_matches: Vec::new(),
            mixture: None,
            ref_free_contam,
            sex_qc,
        };
    }

    let ln10 = 10.0_f64.ln();
    let mut scored: Vec<CellLineMatch> = (0..cell_lines.len())
        .into_par_iter()
        .filter_map(|ci| {
            let mut lod_nat = 0.0f64;
            let mut compared = 0usize;
            let mut concordant = 0usize;
            let mut opp_hom = 0usize;
            let mut opp_tested = 0usize;

            for s in &sites {
                let gt = ann.cell_line_genotype(ci, s.fp_idx);
                let ll = match gt {
                    CellLineGenotype::HomRef => s.ll_homref,
                    CellLineGenotype::Het => s.ll_het,
                    CellLineGenotype::HomAlt => s.ll_homalt,
                    CellLineGenotype::Missing => continue,
                };
                lod_nat += ll - s.ll_null;
                compared += 1;

                let vaf = (s.k_alt as f64) / (s.dp as f64);
                let is_conc_dna = match gt {
                    CellLineGenotype::HomRef => vaf <= 0.15,
                    CellLineGenotype::HomAlt => vaf >= 0.85,
                    CellLineGenotype::Het => s.dp < 6 || (0.10..=0.90).contains(&vaf),
                    CellLineGenotype::Missing => false,
                };
                if is_conc_dna {
                    concordant += 1;
                }
                if s.dp >= cfg.min_hom_dp
                    && matches!(gt, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                {
                    opp_tested += 1;
                    if (gt == CellLineGenotype::HomRef && vaf >= 0.85)
                        || (gt == CellLineGenotype::HomAlt && vaf <= 0.15)
                    {
                        opp_hom += 1;
                    }
                }
            }
            if compared == 0 {
                return None;
            }
            let cl = &cell_lines[ci];
            Some(CellLineMatch {
                cell_line_idx: ci,
                model_id: ann.get_str(cl.model_id).to_owned(),
                name: ann.get_str(cl.name).to_owned(),
                patient_id: ann.get_str(cl.patient_id).to_owned(),
                lineage: ann.get_str(cl.lineage).to_owned(),
                synonyms: ann.get_str(cl.synonyms).to_owned(),
                lod_score: lod_nat / ln10,
                concordance: (concordant as f64) / (compared as f64),
                opp_hom_count: opp_hom,
                opp_hom_tested: opp_tested,
                opp_hom_rate: if opp_tested > 0 {
                    (opp_hom as f64) / (opp_tested as f64)
                } else {
                    0.0
                },
                sites_compared: compared,
            })
        })
        .collect();

    scored.sort_unstable_by(|a, b| {
        b.lod_score
            .total_cmp(&a.lod_score)
            .then_with(|| a.model_id.cmp(&b.model_id))
    });

    // Spurfowl-hardened 2-line cross-contamination mixture deconvolution against top-2 primaries
    let mixture = solve_mixture_top2(ann, &scored, &sites, cfg);
    scored.truncate(cfg.top_k.max(1));

    let min_lod_confirm = if sites_covered >= 30 { 10.0 } else { 5.0 };
    let status = if let Some(top) = scored.first() {
        if mixture.is_some() {
            FingerprintStatus::CrossContaminated
        } else if top.lod_score < min_lod_confirm || top.opp_hom_rate > 0.08 {
            FingerprintStatus::NovelOrUnlisted
        } else if let Some(second) = scored.get(1) {
            if !top.patient_id.is_empty()
                && top.patient_id == second.patient_id
                && (top.lod_score - second.lod_score) < 10.0
            {
                FingerprintStatus::SameDonorSubline
            } else {
                FingerprintStatus::ConfirmedMatch
            }
        } else {
            FingerprintStatus::ConfirmedMatch
        }
    } else {
        FingerprintStatus::NovelOrUnlisted
    };

    SampleFingerprintReport {
        status,
        effective_min_dp,
        sites_covered,
        total_fp_snps,
        top_matches: scored,
        mixture,
        ref_free_contam,
        sex_qc,
    }
}

#[inline]
fn gt_dosage(g: CellLineGenotype) -> Option<f64> {
    match g {
        CellLineGenotype::HomRef => Some(0.0),
        CellLineGenotype::Het => Some(0.5),
        CellLineGenotype::HomAlt => Some(1.0),
        CellLineGenotype::Missing => None,
    }
}

fn solve_mixture_top2(
    ann: &MmapAnn,
    scored: &[CellLineMatch],
    sites: &[FpObsSite],
    cfg: &FingerprintConfig,
) -> Option<MixtureCall> {
    if scored.len() < 2 || sites.len() < 20 {
        return None;
    }
    let eps = cfg.seq_err.clamp(0.001, 0.01);
    let rho = cfg.het_rho;
    let ln10 = 10.0_f64.ln();

    // Check minor-allele homozygous sites on top line BEFORE skipping pure lines
    let top_ci = scored[0].cell_line_idx;
    let top_minor_hom = sites
        .iter()
        .filter(|s| {
            let vaf = (s.k_alt as f64) / (s.dp as f64);
            match ann.cell_line_genotype(top_ci, s.fp_idx) {
                CellLineGenotype::HomRef => s.k_alt >= 2 && vaf >= 0.03,
                CellLineGenotype::HomAlt => (s.dp - s.k_alt) >= 2 && (1.0 - vaf) >= 0.03,
                _ => false,
            }
        })
        .count();
    if scored[0].lod_score >= 10.0
        && scored[0].concordance >= 0.96
        && scored[0].opp_hom_count == 0
        && top_minor_hom < cfg.min_mixture_loci
    {
        return None;
    }

    let n_prim = scored.len().min(2);
    let n_lines = ann.cell_lines().len();
    let mut best: Option<MixtureCall> = None;

    for prim in scored.iter().take(n_prim) {
        if prim.lod_score <= 0.0 {
            continue;
        }
        let cl_a = prim.cell_line_idx;
        // Collect homozygous-of-A sites carrying minor-allele support
        let mut a_hom_minor: Vec<(&FpObsSite, CellLineGenotype)> = Vec::new();
        for s in sites {
            let ga = ann.cell_line_genotype(cl_a, s.fp_idx);
            let vaf = (s.k_alt as f64) / (s.dp as f64);
            match ga {
                CellLineGenotype::HomRef if s.k_alt >= 2 && vaf >= 0.03 => {
                    a_hom_minor.push((s, ga));
                }
                CellLineGenotype::HomAlt if (s.dp - s.k_alt) >= 2 && (1.0 - vaf) >= 0.03 => {
                    a_hom_minor.push((s, ga));
                }
                _ => {}
            }
        }
        if a_hom_minor.len() < cfg.min_mixture_loci {
            continue;
        }

        // Baseline single-line Beta-Binomial LL under the SAME robust_af_ll model
        let mut ll_single_a = 0.0f64;
        let mut ll_null_a = 0.0f64;
        let mut n_a = 0usize;
        for s in sites {
            let Some(da) = gt_dosage(ann.cell_line_genotype(cl_a, s.fp_idx)) else {
                continue;
            };
            let af0 = da.clamp(eps, 1.0 - eps);
            ll_single_a += robust_af_ll(s.k_alt, s.dp, af0, rho);
            ll_null_a += s.ll_null_bb;
            n_a += 1;
        }
        if n_a < 20 {
            continue;
        }
        let bic_pen = 2.0 * (n_a as f64).ln();

        // Screen all DB lines as partner B in parallel!
        let cand_b: Option<MixtureCall> = (0..n_lines)
            .into_par_iter()
            .filter(|&cl_b| cl_b != cl_a)
            .filter_map(|cl_b| {
                // Fast pre-filter: B must explain at least `min_mixture_loci` of A's minor-allele hom sites!
                let mut supporting = 0usize;
                for &(s, ga) in &a_hom_minor {
                    let gb = ann.cell_line_genotype(cl_b, s.fp_idx);
                    if gb != CellLineGenotype::Missing && gb != ga {
                        supporting += 1;
                    }
                }
                if supporting < cfg.min_mixture_loci {
                    return None;
                }

                // Evaluate coarse alpha grid in [0.02, 0.50]
                let eval_pair = |alpha: f64| -> (f64, usize, usize) {
                    let mut ll = 0.0f64;
                    let mut compared = 0usize;
                    let mut informative = 0usize;
                    for s in sites {
                        let Some(da) = gt_dosage(ann.cell_line_genotype(cl_a, s.fp_idx)) else {
                            continue;
                        };
                        let db = gt_dosage(ann.cell_line_genotype(cl_b, s.fp_idx)).unwrap_or(da);
                        if (da - db).abs() > 0.01 && (da == 0.0 || da == 1.0) {
                            informative += 1;
                        }
                        let af = ((1.0 - alpha) * da + alpha * db).clamp(eps, 1.0 - eps);
                        ll += robust_af_ll(s.k_alt, s.dp, af, rho);
                        compared += 1;
                    }
                    (ll, compared, informative)
                };

                let mut best_a = cfg.min_mixture_alpha;
                let mut best_ll = f64::NEG_INFINITY;
                let mut best_inf = 0usize;
                for step in 1..=25 {
                    let a = (step as f64) * 0.02;
                    if a < cfg.min_mixture_alpha {
                        continue;
                    }
                    let (ll, _, inf) = eval_pair(a);
                    if ll > best_ll {
                        best_ll = ll;
                        best_a = a;
                        best_inf = inf;
                    }
                }
                // Refine locally
                let lo = (best_a - 0.02).max(cfg.min_mixture_alpha);
                let hi = (best_a + 0.02).min(0.50);
                for step in 0..=8 {
                    let a = lo + (hi - lo) * (step as f64) / 8.0;
                    let (ll, _, inf) = eval_pair(a);
                    if ll > best_ll {
                        best_ll = ll;
                        best_a = a;
                        best_inf = inf;
                    }
                }

                let delta_bic = 2.0 * (best_ll - ll_single_a) - bic_pen;
                let mix_lod = (best_ll - ll_null_a) / ln10;
                if delta_bic < cfg.min_mixture_delta_bic || mix_lod < 5.0 {
                    return None;
                }
                let cl_b_rec = &ann.cell_lines()[cl_b];
                Some(MixtureCall {
                    primary_model_id: prim.model_id.clone(),
                    primary_name: prim.name.clone(),
                    contaminant_model_id: ann.get_str(cl_b_rec.model_id).to_owned(),
                    contaminant_name: ann.get_str(cl_b_rec.name).to_owned(),
                    alpha: best_a,
                    mixture_lod: mix_lod,
                    delta_bic,
                    supporting_loci: supporting,
                    informative_loci: best_inf,
                })
            })
            .reduce_with(|x, y| {
                if x.delta_bic >= y.delta_bic {
                    x
                } else {
                    y
                }
            });

        if let Some(m) = cand_b {
            if best.as_ref().is_none_or(|b| m.delta_bic > b.delta_bic) {
                best = Some(m);
            }
        }
    }
    best
}

/// Emit 100% Loris-compatible `<prefix>.fp_sites.tsv.gz` (`Chrom\tPos\tGT\tVAF\tDP`) for
/// cross-assay scatter/gather kinship merging (`drongo cohort-merge` AND `loris cohort-merge`).
pub fn write_fp_sites_tsv_gz(
    path: &Path,
    didx: &MmapDidx,
    ann: &MmapAnn,
    tracked: &TrackedSiteIndex,
    site_counts: &[TrackedSiteCounts],
    min_dp: u32,
) -> Result<usize> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(w, "Chrom\tPos\tGT\tVAF\tDP")?;
    let fp_snps = ann.fp_snps();
    let chroms = didx.chroms();
    let mut written = 0usize;

    for (fi, fp) in fp_snps.iter().enumerate() {
        let Some(sidx) = tracked.fp_idx_to_site[fi] else {
            continue;
        };
        let c = site_counts
            .get(sidx as usize)
            .copied()
            .unwrap_or_default();
        let dp = c.depth();
        if dp < min_dp {
            continue;
        }
        let vaf = (c.alt_total() as f64) / (dp as f64);
        let gt_code: u8 = if vaf <= 0.10 {
            0
        } else if (0.20..=0.80).contains(&vaf) {
            1
        } else if vaf >= 0.85 {
            2
        } else {
            continue;
        };
        let cname = ann
            .chrom_names()
            .get(fp.chrom_id as usize)
            .map(String::as_str)
            .unwrap_or_else(|| {
                tracked
                    .iter_all_sites()
                    .find(|(_, m)| m.site_idx == sidx)
                    .map(|(cid, _)| didx.get_str(chroms[cid as usize].name))
                    .unwrap_or("chr1")
            });
        writeln!(w, "{cname}\t{}\t{gt_code}\t{vaf:.4}\t{dp}", fp.pos)?;
        written += 1;
    }
    w.flush()?;
    Ok(written)
}

/// Write human- and machine-readable `<prefix>.fingerprint.tsv`.
pub fn write_fingerprint_tsv(
    path: &Path,
    sample_name: &str,
    rep: &SampleFingerprintReport,
) -> Result<()> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(w, "#Sample\t{sample_name}")?;
    writeln!(w, "#Status\t{}", rep.status.as_str())?;
    writeln!(
        w,
        "#Sites_Covered\t{}/{} (min_dp={})",
        rep.sites_covered, rep.total_fp_snps, rep.effective_min_dp
    )?;
    writeln!(
        w,
        "#RefFree_Contam_Alpha\t{:.4} (hom_tested={} hom_minor={} mean_minor={:.4})",
        rep.ref_free_contam.estimated_alpha,
        rep.ref_free_contam.hom_sites_tested,
        rep.ref_free_contam.hom_sites_with_minor,
        rep.ref_free_contam.mean_hom_minor_frac
    )?;
    writeln!(
        w,
        "#Inferred_Sex\t{} (chrX_ratio={:.3} chrY_ratio={:.4} chrY_MSY_frags={} chrX_het={}/{} [{:.3}])",
        rep.sex_qc.inferred_sex,
        rep.sex_qc.chrx_auto_ratio,
        rep.sex_qc.chry_auto_ratio,
        rep.sex_qc.chry_msy_xdeg_frags,
        rep.sex_qc.chrx_het_snps,
        rep.sex_qc.chrx_covered_snps,
        rep.sex_qc.chrx_het_rate
    )?;
    if let Some(ref mix) = rep.mixture {
        writeln!(
            w,
            "#Mixture_Call\t{} ({}) + {:.1}% {} ({}) | deltaBIC={:.1} LOD={:.1} support={}/{}",
            mix.primary_name,
            mix.primary_model_id,
            mix.alpha * 100.0,
            mix.contaminant_name,
            mix.contaminant_model_id,
            mix.delta_bic,
            mix.mixture_lod,
            mix.supporting_loci,
            mix.informative_loci
        )?;
    } else {
        writeln!(w, "#Mixture_Call\tNone")?;
    }
    writeln!(
        w,
        "Rank\tModel_ID\tCell_Line\tPatient_ID\tLineage\tLOD_Score\tConcordance\tOpp_Hom\tOpp_Hom_Tested\tOpp_Hom_Rate\tSites_Compared"
    )?;
    for (i, m) in rep.top_matches.iter().enumerate() {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}\t{}\t{:.4}\t{}",
            i + 1,
            m.model_id,
            m.name,
            if m.patient_id.is_empty() { "." } else { &m.patient_id },
            if m.lineage.is_empty() { "." } else { &m.lineage },
            m.lod_score,
            m.concordance,
            m.opp_hom_count,
            m.opp_hom_tested,
            m.opp_hom_rate,
            m.sites_compared
        )?;
    }
    w.flush()?;
    Ok(())
}

// ============================================================================
// Cross-Assay Cohort Kinship & Summary (`drongo cohort-merge`, 100% Loris-compat)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SampleGenotypeVector {
    pub sample_name: String,
    pub assay_hint: String,
    pub calls: FxHashMap<u64, (CellLineGenotype, f32, u32)>,
}

#[derive(Clone, Debug)]
pub struct PairwiseKinshipRow {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: usize,
    pub concordant_sites: usize,
    pub concordance: f64,
    pub hom_both_count: usize,
    pub opp_hom_count: usize,
    pub opp_hom_rate: f64,
    pub relationship: &'static str,
}

/// Exact Loris-identical monotonic donor-identity classifier.
pub fn classify_cohort_relationship(
    shared_sites: usize,
    hom_both_count: usize,
    concordance: f64,
    opp_hom_count: usize,
    opp_hom_rate: f64,
) -> &'static str {
    if shared_sites < 20 || hom_both_count == 0 {
        return "Insufficient_Overlap";
    }
    let swap_supported = opp_hom_rate >= 0.05 && (hom_both_count >= 25 || opp_hom_count >= 2);
    if swap_supported || concordance < 0.50 {
        "Distinct"
    } else if opp_hom_rate <= 0.02 && concordance >= 0.88 {
        "Same_Donor_or_CellLine"
    } else {
        "Related_or_Contaminated"
    }
}

/// Read either a Drongo or Loris `.fp_sites.tsv.gz` (or plain TSV) into a `SampleGenotypeVector`.
pub fn read_fp_sites_tsv_gz(
    path: &Path,
    sample_name: impl Into<String>,
    assay_hint: impl Into<String>,
    chrom_intern: &mut FxHashMap<String, u32>,
    min_dp: u32,
) -> Result<SampleGenotypeVector> {
    let f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut rdr = BufReader::with_capacity(256 * 1024, f);
    let buf = rdr.fill_buf().map_err(|e| DrongoError::io_path(path, e))?;
    let is_gz = buf.len() >= 2 && buf[0] == 0x1F && buf[1] == 0x8B;
    let mut br: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(rdr)))
    } else {
        Box::new(rdr)
    };

    let mut calls = FxHashMap::default();
    let mut line = String::new();
    loop {
        line.clear();
        if br.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("Chrom\t") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(chrom), Some(pos_s), Some(gt_s), Some(vaf_s), Some(dp_s)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Ok(pos), Ok(dp)) = (pos_s.parse::<u32>(), dp_s.parse::<u32>()) else {
            continue;
        };
        if dp < min_dp {
            continue;
        }
        let gt = match gt_s {
            "0" => CellLineGenotype::HomRef,
            "1" => CellLineGenotype::Het,
            "2" => CellLineGenotype::HomAlt,
            _ => continue,
        };
        let vaf = vaf_s.parse::<f32>().unwrap_or(0.0);
        let canon = canonical_chrom_loris(chrom);
        let cid = if let Some(&id) = chrom_intern.get(&canon) {
            id
        } else {
            let id = chrom_intern.len() as u32;
            chrom_intern.insert(canon, id);
            id
        };
        let key = ((cid as u64) << 32) | (pos as u64);
        calls.insert(key, (gt, vaf, dp));
    }
    Ok(SampleGenotypeVector {
        sample_name: sample_name.into(),
        assay_hint: assay_hint.into(),
        calls,
    })
}

pub fn compute_cohort_pairwise_kinship(samples: &[SampleGenotypeVector]) -> Vec<PairwiseKinshipRow> {
    (0..samples.len())
        .into_par_iter()
        .map(|i| {
            let a = &samples[i];
            let mut local = Vec::with_capacity(samples.len().saturating_sub(i + 1));
            for b in &samples[i + 1..] {
                let (small, large) = if a.calls.len() <= b.calls.len() {
                    (&a.calls, &b.calls)
                } else {
                    (&b.calls, &a.calls)
                };
                let mut shared = 0usize;
                let mut concordant = 0usize;
                let mut opp_hom = 0usize;
                let mut hom_both = 0usize;
                for (&k, &(ga, _, _)) in small {
                    let Some(&(gb, _, _)) = large.get(&k) else {
                        continue;
                    };
                    if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                        continue;
                    }
                    shared += 1;
                    if ga == gb {
                        concordant += 1;
                    }
                    if matches!(ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                        && matches!(gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                    {
                        hom_both += 1;
                        if ga != gb {
                            opp_hom += 1;
                        }
                    }
                }
                let concordance = if shared > 0 {
                    (concordant as f64) / (shared as f64)
                } else {
                    0.0
                };
                let opp_hom_rate = if hom_both > 0 {
                    (opp_hom as f64) / (hom_both as f64)
                } else {
                    0.0
                };
                let relationship = classify_cohort_relationship(
                    shared,
                    hom_both,
                    concordance,
                    opp_hom,
                    opp_hom_rate,
                );
                local.push(PairwiseKinshipRow {
                    sample_a: a.sample_name.clone(),
                    sample_b: b.sample_name.clone(),
                    shared_sites: shared,
                    concordant_sites: concordant,
                    concordance,
                    hom_both_count: hom_both,
                    opp_hom_count: opp_hom,
                    opp_hom_rate,
                    relationship,
                });
            }
            local
        })
        .collect::<Vec<Vec<PairwiseKinshipRow>>>()
        .into_iter()
        .flatten()
        .collect()
}

/// Summary stats returned by `run_cohort_merge`.
#[derive(Clone, Debug)]
pub struct CohortMergeStats {
    pub num_samples: usize,
    pub num_pairs: usize,
    pub same_donor_pairs: usize,
    pub distinct_pairs: usize,
    pub related_or_contam_pairs: usize,
}

fn read_kv_tsv(path: &Path) -> FxHashMap<String, String> {
    let mut map = FxHashMap::default();
    let Ok(f) = File::open(path) else {
        return map;
    };
    let br = BufReader::new(f);
    for line in br.lines().map_while(std::result::Result::ok) {
        let s = line.trim();
        if s.is_empty() {
            continue;
        }
        let s = s.strip_prefix('#').unwrap_or(s);
        if let Some((k, v)) = s.split_once('\t') {
            map.insert(k.trim().to_owned(), v.trim().to_owned());
        }
    }
    map
}

/// Discover Drongo AND Loris profile outputs across one or more directories/prefixes,
/// compute a unified cross-assay pairwise kinship matrix, and emit `.cohort_kinship.tsv`
/// + `.cohort_summary.tsv`.
pub fn run_cohort_merge(
    inputs: &[PathBuf],
    out_prefix: &Path,
    kinship_min_dp: u32,
) -> Result<CohortMergeStats> {
    if let Some(parent) = out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    // Collect all `*.fp_sites.tsv.gz` (and `.fp_sites.tsv`) files deterministically
    let mut fp_files: Vec<PathBuf> = Vec::new();
    for inp in inputs {
        if inp.is_dir() {
            let mut entries: Vec<PathBuf> = std::fs::read_dir(inp)
                .map_err(|e| DrongoError::io_path(inp, e))?
                .filter_map(|e| e.ok().map(|x| x.path()))
                .collect();
            entries.sort();
            for p in entries {
                if let Some(fname) = p.file_name().and_then(|s| s.to_str()) {
                    if fname.ends_with(".fp_sites.tsv.gz") || fname.ends_with(".fp_sites.tsv") {
                        fp_files.push(p);
                    }
                }
            }
        } else if inp.exists() {
            fp_files.push(inp.clone());
        } else {
            let cand_gz = PathBuf::from(format!("{}.fp_sites.tsv.gz", inp.display()));
            if cand_gz.exists() {
                fp_files.push(cand_gz);
            }
        }
    }
    fp_files.sort();
    fp_files.dedup();

    if fp_files.is_empty() {
        return Err(DrongoError::InvalidParam(
            "no *.fp_sites.tsv.gz files found in cohort-merge inputs".into(),
        ));
    }

    let mut chrom_intern: FxHashMap<String, u32> = FxHashMap::default();
    let mut samples: Vec<SampleGenotypeVector> = Vec::with_capacity(fp_files.len());
    let mut sample_prefixes: Vec<(String, PathBuf, String)> = Vec::with_capacity(fp_files.len());

    for fpath in &fp_files {
        let fname = fpath
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("SAMPLE");
        let stem = fname
            .strip_suffix(".fp_sites.tsv.gz")
            .or_else(|| fname.strip_suffix(".fp_sites.tsv"))
            .unwrap_or(fname)
            .to_owned();
        let prefix = fpath.parent().unwrap_or_else(|| Path::new(".")).join(&stem);
        let cqc_path = PathBuf::from(format!("{}.chromatin_qc.tsv", prefix.display()));
        let assay = if cqc_path.exists() {
            let kv = read_kv_tsv(&cqc_path);
            kv.get("Assay")
                .cloned()
                .unwrap_or_else(|| "Chromatin".to_owned())
        } else {
            "RNA-seq(Loris)".to_owned()
        };
        let gv = read_fp_sites_tsv_gz(fpath, &stem, &assay, &mut chrom_intern, kinship_min_dp)?;
        samples.push(gv);
        sample_prefixes.push((stem, prefix, assay));
    }

    let rows = compute_cohort_pairwise_kinship(&samples);
    let kin_path = PathBuf::from(format!("{}.cohort_kinship.tsv", out_prefix.display()));
    {
        let f = File::create(&kin_path).map_err(|e| DrongoError::io_path(&kin_path, e))?;
        let mut w = BufWriter::new(f);
        writeln!(
            w,
            "Sample_A\tSample_B\tShared_Sites\tConcordant_Sites\tConcordance\tHom_Both\tOpp_Hom\tOpp_Hom_Rate\tRelationship"
        )?;
        for r in &rows {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{}",
                r.sample_a,
                r.sample_b,
                r.shared_sites,
                r.concordant_sites,
                r.concordance,
                r.hom_both_count,
                r.opp_hom_count,
                r.opp_hom_rate,
                r.relationship
            )?;
        }
        w.flush()?;
    }

    let sum_path = PathBuf::from(format!("{}.cohort_summary.tsv", out_prefix.display()));
    {
        let f = File::create(&sum_path).map_err(|e| DrongoError::io_path(&sum_path, e))?;
        let mut w = BufWriter::new(f);
        writeln!(
            w,
            "Sample\tAssay\tFP_Sites_Loaded\tInferred_Sex\tFP_Status\tTop_Cell_Line\tTop_LOD\tMixture\tContam_Alpha\tMycoplasma\tSpikeIn"
        )?;
        for ((stem, prefix, assay), gv) in sample_prefixes.iter().zip(samples.iter()) {
            let fp_kv = read_kv_tsv(&PathBuf::from(format!("{}.fingerprint.tsv", prefix.display())));
            let qc_kv = read_kv_tsv(&PathBuf::from(format!("{}.qc.tsv", prefix.display())));
            let cqc_kv = read_kv_tsv(&PathBuf::from(format!("{}.chromatin_qc.tsv", prefix.display())));

            // Parse top hit row (first non-#, non-header row in .fingerprint.tsv)
            let mut top_line = "NA".to_owned();
            let mut top_lod = "NA".to_owned();
            if let Ok(ff) = File::open(format!("{}.fingerprint.tsv", prefix.display())) {
                for l in BufReader::new(ff).lines().map_while(std::result::Result::ok) {
                    let s = l.trim();
                    if s.is_empty() || s.starts_with('#') || s.starts_with("Rank\t") {
                        continue;
                    }
                    let cols: Vec<&str> = s.split('\t').collect();
                    if cols.len() >= 6 {
                        top_line = format!("{}({})", cols[2], cols[1]);
                        top_lod = cols[5].to_owned();
                    }
                    break;
                }
            }
            let sex = fp_kv
                .get("Inferred_Sex")
                .or_else(|| qc_kv.get("Inferred_Sex"))
                .and_then(|s| s.split_whitespace().next())
                .unwrap_or("NA");
            let fp_st = fp_kv
                .get("Status")
                .or_else(|| qc_kv.get("Cell_Line_Status"))
                .map(String::as_str)
                .unwrap_or("NA");
            let mix = fp_kv
                .get("Mixture_Call")
                .map(String::as_str)
                .unwrap_or("None");
            let calpha = fp_kv
                .get("RefFree_Contam_Alpha")
                .and_then(|s| s.split_whitespace().next())
                .unwrap_or("NA");
            let myco = qc_kv
                .get("Mycoplasma_Status")
                .map(String::as_str)
                .unwrap_or("NA");
            let spike = cqc_kv
                .get("SpikeIn_Species")
                .map(String::as_str)
                .unwrap_or("None");
            writeln!(
                w,
                "{stem}\t{assay}\t{}\t{sex}\t{fp_st}\t{top_line}\t{top_lod}\t{mix}\t{calpha}\t{myco}\t{spike}",
                gv.calls.len()
            )?;
        }
        w.flush()?;
    }

    let same_donor_pairs = rows
        .iter()
        .filter(|r| r.relationship == "Same_Donor_or_CellLine")
        .count();
    let distinct_pairs = rows.iter().filter(|r| r.relationship == "Distinct").count();
    let related_or_contam_pairs = rows
        .iter()
        .filter(|r| r.relationship == "Related_or_Contaminated")
        .count();

    Ok(CohortMergeStats {
        num_samples: samples.len(),
        num_pairs: rows.len(),
        same_donor_pairs,
        distinct_pairs,
        related_or_contam_pairs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cohort_kinship_same_donor_and_swap_detection() {
        let mut intern = FxHashMap::default();
        let dir = tempfile::tempdir().unwrap();
        let p_atac = dir.path().join("S1_ATAC.fp_sites.tsv.gz");
        let p_rna = dir.path().join("S1_RNA.fp_sites.tsv.gz");
        let p_swap = dir.path().join("S2_SWAP.fp_sites.tsv.gz");

        let write_fp = |path: &Path, gts: &[u8]| {
            let f = File::create(path).unwrap();
            let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
            writeln!(w, "Chrom\tPos\tGT\tVAF\tDP").unwrap();
            for (i, &g) in gts.iter().enumerate() {
                let vaf = match g {
                    0 => 0.0,
                    1 => 0.5,
                    _ => 1.0,
                };
                // Mix chr1 (Drongo/UCSC) and 1 (Loris canonical) to verify seamless cross-assay normalization!
                let cname = if path.to_str().unwrap().contains("RNA") {
                    "1"
                } else {
                    "chr1"
                };
                writeln!(w, "{cname}\t{}\t{g}\t{vaf:.4}\t25", 100_000 + i * 1000).unwrap();
            }
            w.flush().unwrap();
        };

        let g1: Vec<u8> = (0..60).map(|i| (i % 3) as u8).collect();
        let mut g_swap = g1.clone();
        for g in &mut g_swap {
            *g = match *g {
                0 => 2,
                2 => 0,
                _ => 1,
            };
        }
        write_fp(&p_atac, &g1);
        write_fp(&p_rna, &g1);
        write_fp(&p_swap, &g_swap);

        let v1 = read_fp_sites_tsv_gz(&p_atac, "S1_ATAC", "ATAC", &mut intern, 5).unwrap();
        let v2 = read_fp_sites_tsv_gz(&p_rna, "S1_RNA", "RNA", &mut intern, 5).unwrap();
        let v3 = read_fp_sites_tsv_gz(&p_swap, "S2_SWAP", "ATAC", &mut intern, 5).unwrap();

        let rows = compute_cohort_pairwise_kinship(&[v1, v2, v3]);
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0].relationship, "Same_Donor_or_CellLine");
        assert!((rows[0].concordance - 1.0).abs() < 1e-6);
        assert_eq!(rows[1].relationship, "Distinct");
        assert_eq!(rows[2].relationship, "Distinct");
    }
}
