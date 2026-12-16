//! 256-way sharded unclipped-5' PCR/optical duplicate collapsing, UMI extraction,
//! compact 16-byte `UniqueFragment` representation, and exact ENCODE complexity metrics
//! (`NRF`, `PBC1`, `PBC2`).

use crate::AssayPreset;
use drongo_index::seq::mix64;
use rustc_hash::FxHashMap;

const NUM_SHARDS: usize = 256;

/// Tn5 insertion shift convention for ATAC-seq / CUT&Tag.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum Tn5ShiftMode {
    /// Classical Buenrostro / Cell Ranger ATAC / `chromap --preset atac` (`+4` on `+` start, `-5` on `-` end in 0-based half-open).
    #[default]
    Classical,
    /// Symmetric `+4/-4` shift (ChromBPNet / 1-bp center inclusive).
    Symmetric,
    /// Disabled (no shift).
    None,
}

impl Tn5ShiftMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "classical" | "standard" | "on" | "true" => Some(Self::Classical),
            "symmetric" | "sym" => Some(Self::Symmetric),
            "none" | "off" | "false" => Some(Self::None),
            _ => None,
        }
    }

    pub const fn for_assay(assay: AssayPreset) -> Self {
        if assay.default_tn5_shift() {
            Self::Classical
        } else {
            Self::None
        }
    }
}

/// Optional UMI extraction mode from FASTQ read headers (matching Spurfowl).
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum UmiMode {
    #[default]
    None,
    ColonSuffix,
    UnderscoreSuffix,
    HeaderTag,
    Auto,
}

impl UmiMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "none" | "off" => Some(Self::None),
            "colon" | "colon-suffix" => Some(Self::ColonSuffix),
            "underscore" | "underscore-suffix" => Some(Self::UnderscoreSuffix),
            "tag" | "header-tag" | "rx" => Some(Self::HeaderTag),
            "auto" => Some(Self::Auto),
            _ => None,
        }
    }
}

/// Extract a 64-bit UMI hash from a FASTQ header line, or `0` if absent.
#[inline]
pub fn extract_umi_hash(header: &[u8], mode: UmiMode) -> u64 {
    if mode == UmiMode::None || header.is_empty() {
        return 0;
    }
    let clean = header.strip_prefix(b"@").unwrap_or(header);
    let umi_slice = match mode {
        UmiMode::None => None,
        UmiMode::HeaderTag => find_header_tag_umi(clean),
        UmiMode::ColonSuffix => find_suffix_umi(clean, b':'),
        UmiMode::UnderscoreSuffix => find_suffix_umi(clean, b'_'),
        UmiMode::Auto => find_header_tag_umi(clean)
            .or_else(|| find_suffix_umi(clean, b'_'))
            .or_else(|| find_suffix_umi(clean, b':')),
    };
    match umi_slice {
        Some(u) => hash_umi_bytes(u),
        None => 0,
    }
}

fn find_header_tag_umi(header: &[u8]) -> Option<&[u8]> {
    for tok in header.split(|&b| b == b' ' || b == b'\t') {
        if let Some(rest) = tok
            .strip_prefix(b"RX:Z:")
            .or_else(|| tok.strip_prefix(b"UMI:Z:"))
        {
            if is_valid_umi(rest) {
                return Some(rest);
            }
        }
    }
    None
}

fn find_suffix_umi(header: &[u8], sep: u8) -> Option<&[u8]> {
    let first_tok = header.split(|&b| b == b' ' || b == b'\t').next()?;
    let idx = first_tok.iter().rposition(|&b| b == sep)?;
    let cand = &first_tok[idx + 1..];
    if is_valid_umi(cand) {
        Some(cand)
    } else {
        None
    }
}

#[inline]
fn is_valid_umi(s: &[u8]) -> bool {
    if s.len() < 4 || s.len() > 24 {
        return false;
    }
    let mut bases = 0usize;
    for &b in s {
        match b {
            b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n' => bases += 1,
            b'+' | b'-' => {}
            _ => return false,
        }
    }
    bases >= 4
}

#[inline]
fn hash_umi_bytes(umi: &[u8]) -> u64 {
    let mut h = 0x9E37_79B9_7F4A_7C15u64;
    for &b in umi {
        let up = b.to_ascii_uppercase();
        h = mix64(h ^ (up as u64));
    }
    if h == 0 { 1 } else { h }
}

/// Canonical 64-bit fragment deduplication key for a paired-end alignment (Picard unclipped 5').
#[inline]
pub fn paired_fragment_key(
    chrom_id: u32,
    r1_unclipped_5p: u32,
    r2_unclipped_5p: u32,
    is_f1r2: bool,
    umi_hash: u64,
) -> u64 {
    let a = ((chrom_id as u64) << 33) | ((r1_unclipped_5p as u64) << 1) | (is_f1r2 as u64);
    let b = ((r2_unclipped_5p as u64) << 1) | 0x8000_0000_0000_0000;
    let base = mix64(a ^ mix64(b));
    if umi_hash != 0 {
        mix64(base ^ umi_hash)
    } else {
        base
    }
}

/// Canonical 64-bit fragment deduplication key for a single-end alignment.
#[inline]
pub fn single_fragment_key(
    chrom_id: u32,
    unclipped_5p: u32,
    is_rc: bool,
    umi_hash: u64,
) -> u64 {
    let a = ((chrom_id as u64) << 33) | ((unclipped_5p as u64) << 1) | (is_rc as u64);
    let base = mix64(a);
    if umi_hash != 0 {
        mix64(base ^ umi_hash)
    } else {
        base
    }
}

/// Summed Phred base quality for ranking duplicate representatives (never alignment score!).
#[inline]
pub fn sum_base_qual(qual: &[u8]) -> u32 {
    let mut s = 0u32;
    for &q in qual {
        s += q.saturating_sub(33) as u32;
    }
    s
}

/// Compact 16-byte unique nuclear fragment retained in memory for tracks, FRiP, QC, CNV & sweep DP.
/// `20M unique fragments == 320 MB`.
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct UniqueFragment {
    pub chrom_id: u16,
    /// Saturating PCR/optical multiplicity (`>= 1`).
    pub dup_count: u16,
    /// 0-based raw fragment start (inclusive).
    pub start: u32,
    /// 0-based raw fragment end (exclusive).
    pub end: u32,
    /// Bit-packed metadata:
    /// - `[0..10]`  `r1_ref_len` (`0..=1023`, left mate aligned ref span)
    /// - `[10..20]` `r2_ref_len` (`0..=1023`, right mate aligned ref span; `0` if SE)
    /// - `[20..26]` `mapq` (`0..=63`)
    /// - `[26]`     `is_se_rc` (SE read is reverse strand)
    /// - `[27]`     `is_f1r2` (PE F1R2 orientation)
    /// - `[28]`     `has_indel`
    /// - `[29..32]` reserved
    pub meta: u32,
}

const _: () = assert!(std::mem::size_of::<UniqueFragment>() == 16);

impl UniqueFragment {
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub const fn new(
        chrom_id: u16,
        start: u32,
        end: u32,
        r1_ref_len: u16,
        r2_ref_len: u16,
        mapq: u8,
        is_se_rc: bool,
        is_f1r2: bool,
        has_indel: bool,
    ) -> Self {
        let l1 = if r1_ref_len > 1023 { 1023 } else { r1_ref_len } as u32;
        let l2 = if r2_ref_len > 1023 { 1023 } else { r2_ref_len } as u32;
        let mq = if mapq > 63 { 63 } else { mapq } as u32;
        let meta = l1
            | (l2 << 10)
            | (mq << 20)
            | ((is_se_rc as u32) << 26)
            | ((is_f1r2 as u32) << 27)
            | ((has_indel as u32) << 28);
        Self {
            chrom_id,
            dup_count: 1,
            start,
            end,
            meta,
        }
    }

    #[inline]
    pub const fn r1_ref_len(self) -> u32 {
        self.meta & 0x3FF
    }

    #[inline]
    pub const fn r2_ref_len(self) -> u32 {
        (self.meta >> 10) & 0x3FF
    }

    #[inline]
    pub const fn is_paired(self) -> bool {
        self.r2_ref_len() > 0
    }

    #[inline]
    pub const fn mapq(self) -> u8 {
        ((self.meta >> 20) & 0x3F) as u8
    }

    #[inline]
    pub const fn is_se_rc(self) -> bool {
        ((self.meta >> 26) & 1) != 0
    }

    #[inline]
    pub const fn is_f1r2(self) -> bool {
        ((self.meta >> 27) & 1) != 0
    }

    #[inline]
    pub const fn has_indel(self) -> bool {
        ((self.meta >> 28) & 1) != 0
    }

    #[inline]
    pub const fn raw_len(self) -> u32 {
        self.end.saturating_sub(self.start)
    }

    /// Return 0-based half-open `[start, end)` after optional Tn5 shift, clamped to `[0, chrom_len]`
    /// and returning `None` if a tiny fragment collapses to `end <= start`.
    #[inline]
    pub fn shifted_interval(self, mode: Tn5ShiftMode, chrom_len: u32) -> Option<(u32, u32)> {
        let (s, e) = match mode {
            Tn5ShiftMode::None => (self.start, self.end),
            Tn5ShiftMode::Classical => {
                if self.is_paired() {
                    (self.start.saturating_add(4), self.end.saturating_sub(5))
                } else if !self.is_se_rc() {
                    (self.start.saturating_add(4), self.end)
                } else {
                    (self.start, self.end.saturating_sub(5))
                }
            }
            Tn5ShiftMode::Symmetric => {
                if self.is_paired() {
                    (self.start.saturating_add(4), self.end.saturating_sub(4))
                } else if !self.is_se_rc() {
                    (self.start.saturating_add(4), self.end)
                } else {
                    (self.start, self.end.saturating_sub(4))
                }
            }
        };
        let sc = s.min(chrom_len);
        let ec = e.min(chrom_len);
        if ec > sc {
            Some((sc, ec))
        } else {
            None
        }
    }

    /// Return 1 or 2 Tn5/fragment 5' cut-site coordinates (0-based) after optional Tn5 shift.
    #[inline]
    pub fn cut_sites(self, mode: Tn5ShiftMode, chrom_len: u32) -> (Option<u32>, Option<u32>) {
        let Some((s, e)) = self.shifted_interval(mode, chrom_len) else {
            return (None, None);
        };
        if self.is_paired() {
            (Some(s), Some(e.saturating_sub(1)))
        } else if !self.is_se_rc() {
            (Some(s), None)
        } else {
            (Some(e.saturating_sub(1)), None)
        }
    }
}

/// Exact ENCODE library complexity metrics computed from fragment multiplicity counts.
#[derive(Copy, Clone, Debug, Default)]
pub struct LibraryComplexity {
    pub total_fragments: u64,
    pub distinct_fragments: u64,
    pub duplicate_fragments: u64,
    /// `M1`: genomic loci with exactly 1 fragment.
    pub m1: u64,
    /// `M2`: genomic loci with exactly 2 fragments.
    pub m2: u64,
    /// Non-Redundant Fraction = `distinct / total`.
    pub nrf: f64,
    /// PCR Bottlenecking Coefficient 1 = `M1 / distinct`.
    pub pbc1: f64,
    /// PCR Bottlenecking Coefficient 2 = `M1 / M2` (capped at `M1` if `M2 == 0`).
    pub pbc2: f64,
}

impl LibraryComplexity {
    pub fn from_fragments(frags: &[UniqueFragment]) -> Self {
        let mut total = 0u64;
        let mut m1 = 0u64;
        let mut m2 = 0u64;
        for f in frags {
            let c = f.dup_count.max(1) as u64;
            total += c;
            if c == 1 {
                m1 += 1;
            } else if c == 2 {
                m2 += 1;
            }
        }
        let distinct = frags.len() as u64;
        let dups = total.saturating_sub(distinct);
        let nrf = if total > 0 {
            (distinct as f64) / (total as f64)
        } else {
            0.0
        };
        let pbc1 = if distinct > 0 {
            (m1 as f64) / (distinct as f64)
        } else {
            0.0
        };
        let pbc2 = if m2 > 0 {
            (m1 as f64) / (m2 as f64)
        } else {
            m1 as f64
        };
        Self {
            total_fragments: total,
            distinct_fragments: distinct,
            duplicate_fragments: dups,
            m1,
            m2,
            nrf,
            pbc1,
            pbc2,
        }
    }
}

/// 256-way sharded streaming duplicate collapser returning either `Unique` (new fragment index)
/// or `Duplicate(existing_frag_idx)` so `UniqueFragment.dup_count` updates in O(1) without
/// simultaneous global hash-table doubling spikes.
pub struct FragmentDeduper {
    shards: Vec<FxHashMap<u64, u32>>,
    pub enabled: bool,
    pub total_fragments: u64,
    pub duplicate_fragments: u64,
    pub umi_tagged_fragments: u64,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum DedupDecision {
    Unique,
    Duplicate(u32),
}

impl FragmentDeduper {
    pub fn new(enabled: bool) -> Self {
        let shards = if enabled {
            (0..NUM_SHARDS).map(|_| FxHashMap::default()).collect()
        } else {
            Vec::new()
        };
        Self {
            shards,
            enabled,
            total_fragments: 0,
            duplicate_fragments: 0,
            umi_tagged_fragments: 0,
        }
    }

    /// Test and record canonical `key`, storing `new_frag_idx` if unique.
    #[inline]
    pub fn insert_or_dup(
        &mut self,
        key: u64,
        new_frag_idx: u32,
        has_umi: bool,
    ) -> DedupDecision {
        self.total_fragments += 1;
        if has_umi {
            self.umi_tagged_fragments += 1;
        }
        if !self.enabled {
            return DedupDecision::Unique;
        }
        let shard_idx = (key >> 56) as usize;
        match self.shards[shard_idx].entry(key) {
            std::collections::hash_map::Entry::Vacant(v) => {
                v.insert(new_frag_idx);
                DedupDecision::Unique
            }
            std::collections::hash_map::Entry::Occupied(o) => {
                self.duplicate_fragments += 1;
                DedupDecision::Duplicate(*o.get())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_unique_fragment_packing_and_tn5_shift() {
        let f = UniqueFragment::new(3, 1000, 1200, 100, 100, 60, false, true, false);
        assert_eq!(f.chrom_id, 3);
        assert_eq!(f.r1_ref_len(), 100);
        assert_eq!(f.r2_ref_len(), 100);
        assert_eq!(f.mapq(), 60);
        assert!(f.is_paired());
        assert!(f.is_f1r2());
        assert!(!f.has_indel());
        assert_eq!(f.shifted_interval(Tn5ShiftMode::Classical, 10_000), Some((1004, 1195)));
        assert_eq!(f.shifted_interval(Tn5ShiftMode::Symmetric, 10_000), Some((1004, 1196)));
        assert_eq!(f.shifted_interval(Tn5ShiftMode::None, 10_000), Some((1000, 1200)));

        // Tiny <=9 bp fragment must safely collapse to None under classical +4/-5 shift
        let tiny = UniqueFragment::new(0, 100, 108, 8, 8, 40, false, true, false);
        assert_eq!(tiny.shifted_interval(Tn5ShiftMode::Classical, 10_000), None);
    }

    #[test]
    fn test_sharded_dedup_and_complexity() {
        let mut dedup = FragmentDeduper::new(true);
        let mut frags = Vec::new();
        let k1 = paired_fragment_key(0, 1000, 1200, true, 0);
        let k2 = paired_fragment_key(0, 2000, 2200, true, 0);
        for &k in &[k1, k1, k2] {
            match dedup.insert_or_dup(k, frags.len() as u32, false) {
                DedupDecision::Unique => {
                    frags.push(UniqueFragment::new(0, 1000, 1200, 100, 100, 60, false, true, false));
                }
                DedupDecision::Duplicate(idx) => {
                    frags[idx as usize].dup_count = frags[idx as usize].dup_count.saturating_add(1);
                }
            }
        }
        let cx = LibraryComplexity::from_fragments(&frags);
        assert_eq!(cx.total_fragments, 3);
        assert_eq!(cx.distinct_fragments, 2);
        assert_eq!(cx.m1, 1);
        assert_eq!(cx.m2, 1);
        assert!((cx.nrf - 2.0 / 3.0).abs() < 1e-6);
        assert!((cx.pbc1 - 0.5).abs() < 1e-6);
        assert!((cx.pbc2 - 1.0).abs() < 1e-6);
    }
}
