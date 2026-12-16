//! Binary `.didx v1` whole-genome minimizer index container format:
//! - 64-byte-aligned zero-copy `bytemuck::Pod` sections
//! - Header + per-section CRC32 verification
//! - 2-bit word-packed genome (`u64`, 32 bases/word) with `4 kb` per-contig padding + `BlockHasN`
//! - Collision-free bijective minimizer hash with interleaved `MinBuckets` (2 DRAM misses!)
//!   and inline singletons (`bit 63 == 0`) + coordinate-sorted `MinPostings` & 1-bit `MinPostingStrands`
//! - Embedded TSS, blacklist, 100 kb / 25 kb CNV+mappability bins, 18 forensic STR loci, and regulatory hotspots

use crate::error::{IndexError, Result};
use crate::seq::{get_2bit_word_val, load_2bit_chunk32, unpack_2bit_words_into};
use bytemuck::{Pod, Zeroable};
use memmap2::Mmap;
use std::fs::File;
use std::path::Path;

pub const DIDX_MAGIC: [u8; 8] = *b"DRONGO01";
pub const DIDX_VERSION: u32 = 1;
pub const SECTION_ALIGN: u64 = 64;
/// Per-contig coordinate & 2-bit sequence padding (bp, multiple of 256) preventing cross-contig bleed.
pub const DEFAULT_CONTIG_PAD_BP: u32 = 4096;
/// Resolution of the `BlockHasN` bitmap (bp per bit -> 96 KB for GRCh38).
pub const BLOCK_HAS_N_SHIFT: u32 = 12; // 4096 bp

pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 0;
pub const FLAG_KEY_LO_U8: u32 = 1 << 1;
pub const FLAG_KEY_LO_U16: u32 = 1 << 2;
pub const FLAG_KEY_LO_U32: u32 = 1 << 3;
pub const FLAG_HAS_TSS: u32 = 1 << 4;
pub const FLAG_HAS_BLACKLIST: u32 = 1 << 5;
pub const FLAG_HASH_MAY_COLLIDE: u32 = 1 << 6;

pub const CHROM_FLAG_AUTOSOME: u32 = 1 << 0;
pub const CHROM_FLAG_CHRX: u32 = 1 << 1;
pub const CHROM_FLAG_CHRY: u32 = 1 << 2;
pub const CHROM_FLAG_CHRM: u32 = 1 << 3;
pub const CHROM_FLAG_ALT_OR_UNPLACED: u32 = 1 << 4;
pub const CHROM_FLAG_SPIKEIN: u32 = 1 << 5;

const _: () = assert!(cfg!(target_endian = "little"));

pub const BIN_FLAG_P_ARM: u32 = 1 << 0;
pub const BIN_FLAG_Q_ARM: u32 = 1 << 1;
pub const BIN_FLAG_BLACKLIST: u32 = 1 << 2;
pub const BIN_FLAG_MSY_XDEG: u32 = 1 << 3;
pub const BIN_FLAG_NON_PAR_X: u32 = 1 << 4;
pub const BIN_FLAG_TSG_FOCAL: u32 = 1 << 5;
pub const BIN_FLAG_ONCO_FOCAL: u32 = 1 << 6;

pub const STR_FLAG_AMEL: u16 = 1 << 0;
pub const STR_FLAG_COMPOUND: u16 = 1 << 1;

pub const HOTSPOT_FLAG_INDEL_WINDOW: u32 = 1 << 0;

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum DidxSectionTag {
    StringPool = 1,
    Chroms = 2,
    GenomeSeq2Bit = 3,
    BlockHasN = 4,
    NRuns = 5,
    MinBucketOffsets = 6,
    MinBuckets = 7,
    MinPostings = 8,
    MinPostingStrands = 9,
    TssSites = 10,
    Blacklist = 11,
    CnvBins100k = 12,
    CnvBins25k = 13,
    StrLoci = 14,
    RegHotspots = 15,
}

impl DidxSectionTag {
    pub const COUNT: usize = 15;

    pub fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::GenomeSeq2Bit),
            4 => Some(Self::BlockHasN),
            5 => Some(Self::NRuns),
            6 => Some(Self::MinBucketOffsets),
            7 => Some(Self::MinBuckets),
            8 => Some(Self::MinPostings),
            9 => Some(Self::MinPostingStrands),
            10 => Some(Self::TssSites),
            11 => Some(Self::Blacklist),
            12 => Some(Self::CnvBins100k),
            13 => Some(Self::CnvBins25k),
            14 => Some(Self::StrLoci),
            15 => Some(Self::RegHotspots),
            _ => None,
        }
    }
}

pub const DIDX_SECTION_ORDER: [DidxSectionTag; DidxSectionTag::COUNT] = [
    DidxSectionTag::StringPool,
    DidxSectionTag::Chroms,
    DidxSectionTag::GenomeSeq2Bit,
    DidxSectionTag::BlockHasN,
    DidxSectionTag::NRuns,
    DidxSectionTag::MinBucketOffsets,
    DidxSectionTag::MinBuckets,
    DidxSectionTag::MinPostings,
    DidxSectionTag::MinPostingStrands,
    DidxSectionTag::TssSites,
    DidxSectionTag::Blacklist,
    DidxSectionTag::CnvBins100k,
    DidxSectionTag::CnvBins25k,
    DidxSectionTag::StrLoci,
    DidxSectionTag::RegHotspots,
];

#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct StrRef {
    pub offset: u32,
    pub len: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct DidxHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub minimizer_k: u16,
    pub minimizer_w: u16,
    pub min_bucket_bits: u16,
    pub hash_bits: u16,
    pub max_occ: u16,
    pub section_count: u16,
    pub contig_pad_bp: u32,
    pub num_chroms: u32,
    pub num_n_runs: u32,
    pub num_tss: u32,
    pub num_blacklist: u32,
    pub num_cnv_bins_100k: u32,
    pub num_cnv_bins_25k: u32,
    pub num_str_loci: u32,
    pub num_reg_hotspots: u32,
    pub total_genome_bases: u64,
    pub total_padded_bases: u64,
    pub num_min_keys: u64,
    pub num_min_postings: u64,
    pub header_crc32: u32,
    pub _reserved: [u32; 7],
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct DidxChromRecord {
    pub name: StrRef,
    pub canonical_name: StrRef,
    pub length: u32,
    /// 0-based padded start offset in `GenomeSeq2Bit` & `global_pos` space (multiple of 256).
    pub global_offset: u32,
    /// 1-based GRCh38 centromere midpoint (`0` if unknown).
    pub centromere_pos: u32,
    pub n_run_offset: u32,
    pub n_run_count: u32,
    pub tss_offset: u32,
    pub tss_count: u32,
    pub flags: u32,
}

impl DidxChromRecord {
    #[inline]
    pub const fn is_autosome(&self) -> bool {
        (self.flags & CHROM_FLAG_AUTOSOME) != 0
    }
    #[inline]
    pub const fn is_chrx(&self) -> bool {
        (self.flags & CHROM_FLAG_CHRX) != 0
    }
    #[inline]
    pub const fn is_chry(&self) -> bool {
        (self.flags & CHROM_FLAG_CHRY) != 0
    }
    #[inline]
    pub const fn is_chrm(&self) -> bool {
        (self.flags & CHROM_FLAG_CHRM) != 0
    }
    #[inline]
    pub const fn is_spikein(&self) -> bool {
        (self.flags & CHROM_FLAG_SPIKEIN) != 0
    }
    #[inline]
    pub const fn is_primary_nuclear(&self) -> bool {
        !self.is_spikein() && (self.is_autosome() || self.is_chrx() || self.is_chry())
    }
}

/// 0-based half-open `[start, end)` N-gap interval in contig-local coordinates.
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct NRunRecord {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
}

/// 0-based TSS annotation extracted from GTF2.2 (for ENCODE TSS enrichment QC).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct TssRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub gene_name: StrRef,
    /// Bit 0: `is_pos_strand`.
    pub flags: u32,
    pub _pad: u32,
}

impl TssRecord {
    #[inline]
    pub const fn is_pos_strand(&self) -> bool {
        (self.flags & 1) != 0
    }
}

/// 0-based half-open `[start, end)` blacklist interval (ENCODE v2 / custom BED).
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct IntervalRecord {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
}

/// 32-byte genomic bin metadata for GC/mappability-corrected DNA CNV, LOH, hom-del, ecDNA & sex dosage.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct CnvBinRecord {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
    /// GC fraction scaled to `0..=65535`.
    pub gc_u16: u16,
    /// Mappable fraction (singleton-minimizer + non-N/non-blacklist) scaled to `0..=65535`.
    pub map_u16: u16,
    pub flags: u32,
    pub gene_label: StrRef,
    pub _pad: u32,
}

impl CnvBinRecord {
    #[inline]
    pub fn gc_frac(&self) -> f64 {
        (self.gc_u16 as f64) / 65535.0
    }
    #[inline]
    pub fn mappable_frac(&self) -> f64 {
        (self.map_u16 as f64) / 65535.0
    }
}

/// 48-byte forensic STR locus descriptor with packed 2-bit left/right anchors.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct StrLocusRecord {
    pub name: StrRef,
    /// Packed 2-bit left flanking anchor (`anchor_len` bases immediately preceding `repeat_start`, LSB-first).
    pub left_anchor_2bit: u64,
    /// Packed 2-bit right flanking anchor (`anchor_len` bases immediately starting at `repeat_end`, LSB-first).
    pub right_anchor_2bit: u64,
    pub chrom_id: u32,
    pub repeat_start: u32,
    pub repeat_end: u32,
    pub ref_repeat_bp: u16,
    pub flags: u16,
    pub motif_offset_bp: i16,
    pub motif_len: u8,
    pub anchor_len: u8,
    pub ref_allele_int: u8,
    pub ref_allele_micro: u8,
    pub _pad: [u8; 2],
}

/// Curated non-coding regulatory mutation hotspot (`TERT` promoter C228T/C250T, etc.).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct RegHotspotRecord {
    pub chrom_id: u32,
    /// 1-based canonical genomic coordinate.
    pub pos_1based: u32,
    pub gene: StrRef,
    pub label: StrRef,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, `[4..]` = `HOTSPOT_FLAG_*`.
    pub alleles_flags: u32,
    pub _pad: u32,
}

const _: () = assert!(std::mem::size_of::<DidxHeader>() == 128);
const _: () = assert!(std::mem::size_of::<SectionEntry>() == 32);
const _: () = assert!(std::mem::size_of::<DidxChromRecord>() == 48);
const _: () = assert!(std::mem::size_of::<NRunRecord>() == 12);
const _: () = assert!(std::mem::size_of::<TssRecord>() == 24);
const _: () = assert!(std::mem::size_of::<IntervalRecord>() == 12);
const _: () = assert!(std::mem::size_of::<CnvBinRecord>() == 32);
const _: () = assert!(std::mem::size_of::<StrLocusRecord>() == 48);
const _: () = assert!(std::mem::size_of::<RegHotspotRecord>() == 32);

/// Inline singleton slot: `bit 63 == 0`, `bit 32 == is_rc`, `bits 0..32 == global_pos`.
#[inline(always)]
pub const fn pack_inline_slot(global_pos: u32, is_rc: bool) -> u64 {
    (global_pos as u64) | ((is_rc as u64) << 32)
}

/// Multi-hit slot: `bit 63 == 1`, `bits 0..36 == posting_offset`, `bits 36..52 == count`, `bit 52 == truncated`.
#[inline(always)]
pub const fn pack_multi_slot(posting_offset: u64, count: u16, truncated: bool) -> u64 {
    (1u64 << 63)
        | (posting_offset & 0xF_FFFF_FFFF)
        | ((count as u64) << 36)
        | ((truncated as u64) << 52)
}

#[inline(always)]
pub const fn is_multi_slot(slot: u64) -> bool {
    (slot >> 63) != 0
}

#[inline(always)]
pub const fn unpack_inline_slot(slot: u64) -> (u32, bool) {
    ((slot & 0xFFFF_FFFF) as u32, ((slot >> 32) & 1) != 0)
}

#[inline(always)]
pub const fn unpack_multi_slot(slot: u64) -> (usize, usize, bool) {
    let offset = (slot & 0xF_FFFF_FFFF) as usize;
    let count = ((slot >> 36) & 0xFFFF) as usize;
    let truncated = ((slot >> 52) & 1) != 0;
    (offset, count, truncated)
}

#[inline]
pub const fn align_up(v: u64, align: u64) -> u64 {
    let rem = v % align;
    if rem == 0 {
        v
    } else {
        v + (align - rem)
    }
}

/// Key-lo storage width inside interleaved `MinBuckets`.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum KeyLoWidth {
    U8,  // 9 bytes/entry: [key_lo: u8, slot: u64_le]
    U16, // 10 bytes/entry: [key_lo: u16_le, slot: u64_le]
    U32, // 12 bytes/entry: [key_lo: u32_le, slot: u64_le]
}

impl KeyLoWidth {
    #[inline]
    pub const fn entry_bytes(self) -> usize {
        match self {
            Self::U8 => 9,
            Self::U16 => 10,
            Self::U32 => 12,
        }
    }

    #[inline]
    pub const fn flag_bit(self) -> u32 {
        match self {
            Self::U8 => FLAG_KEY_LO_U8,
            Self::U16 => FLAG_KEY_LO_U16,
            Self::U32 => FLAG_KEY_LO_U32,
        }
    }
}

/// Zero-copy result of looking up a minimizer hash in `MmapDidx`.
#[derive(Copy, Clone, Debug)]
pub enum MinimizerHits<'a> {
    Inline {
        global_pos: u32,
        is_rc: bool,
    },
    Postings {
        offset: usize,
        positions: &'a [u32],
        strands: &'a [u64],
        truncated: bool,
    },
}

impl<'a> MinimizerHits<'a> {
    #[inline]
    pub fn len(&self) -> usize {
        match self {
            Self::Inline { .. } => 1,
            Self::Postings { positions, .. } => positions.len(),
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn is_truncated(&self) -> bool {
        match self {
            Self::Inline { .. } => false,
            Self::Postings { truncated, .. } => *truncated,
        }
    }

    /// Iterate `(global_pos, is_rc)` for all hits of this minimizer (zero allocation).
    #[inline]
    pub fn for_each(&self, mut f: impl FnMut(u32, bool)) {
        match *self {
            Self::Inline { global_pos, is_rc } => f(global_pos, is_rc),
            Self::Postings {
                offset,
                positions,
                strands,
                ..
            } => {
                for (i, &pos) in positions.iter().enumerate() {
                    let gi = offset + i;
                    let is_rc = ((strands[gi >> 6] >> (gi & 63)) & 1) != 0;
                    f(pos, is_rc);
                }
            }
        }
    }
}

/// Zero-copy memory-mapped `.didx v1` whole-genome index reader.
pub struct MmapDidx {
    mmap: Mmap,
    header: DidxHeader,
    sections: [SectionEntry; DidxSectionTag::COUNT + 1],
    key_lo_width: KeyLoWidth,
    key_lo_bits: u32,
    key_lo_mask: u64,
    /// Precomputed `chrom_global_starts[i] = chroms[i].global_offset` for O(log C) lookup.
    chrom_global_starts: Vec<u32>,
}

impl MmapDidx {
    /// Open and verify header + section table CRC32 of a `.didx v1` file.
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|e| IndexError::io_path(path, e))?;
        #[allow(unsafe_code)]
        let mmap = unsafe { Mmap::map(&file) }.map_err(|e| IndexError::io_path(path, e))?;

        let hdr_len = std::mem::size_of::<DidxHeader>();
        if mmap.len() < hdr_len {
            return Err(IndexError::InvalidIndex("truncated .didx header".into()));
        }
        let header: DidxHeader = *bytemuck::try_from_bytes(&mmap[..hdr_len])
            .map_err(|e| IndexError::InvalidIndex(format!("header cast error: {e}")))?;

        if header.magic != DIDX_MAGIC {
            return Err(IndexError::InvalidIndex(format!(
                "invalid magic {:?} (expected {:?})",
                header.magic, DIDX_MAGIC
            )));
        }
        if header.format_version != DIDX_VERSION {
            return Err(IndexError::InvalidIndex(format!(
                "unsupported .didx version {} (expected {})",
                header.format_version, DIDX_VERSION
            )));
        }
        let sec_count = header.section_count as usize;
        if sec_count != DidxSectionTag::COUNT {
            return Err(IndexError::InvalidIndex(format!(
                "unexpected section count {sec_count} (expected {})",
                DidxSectionTag::COUNT
            )));
        }

        let table_bytes = sec_count * std::mem::size_of::<SectionEntry>();
        let hdr_and_table = hdr_len + table_bytes;
        if mmap.len() < hdr_and_table {
            return Err(IndexError::InvalidIndex("truncated section table".into()));
        }
        let table_slice: &[SectionEntry] =
            bytemuck::try_cast_slice(&mmap[hdr_len..hdr_and_table])
                .map_err(|e| IndexError::InvalidIndex(format!("section table cast error: {e}")))?;

        let mut hdr_zero = header;
        hdr_zero.header_crc32 = 0;
        let mut hasher = crc32fast::Hasher::new();
        hasher.update(bytemuck::bytes_of(&hdr_zero));
        hasher.update(bytemuck::cast_slice(table_slice));
        let computed = hasher.finalize();
        if computed != header.header_crc32 {
            return Err(IndexError::InvalidIndex(format!(
                "header CRC32 mismatch (expected {:#010x}, got {:#010x})",
                header.header_crc32, computed
            )));
        }

        let min_sec_off = align_up(hdr_and_table as u64, SECTION_ALIGN);
        let file_len = mmap.len() as u64;
        let mut sections = [SectionEntry::zeroed(); DidxSectionTag::COUNT + 1];
        let mut seen = [false; DidxSectionTag::COUNT + 1];

        for entry in table_slice {
            if entry.byte_offset % SECTION_ALIGN != 0 {
                return Err(IndexError::InvalidIndex(format!(
                    "section {} offset {} not {SECTION_ALIGN}-byte aligned",
                    entry.tag, entry.byte_offset
                )));
            }
            if entry.byte_offset < min_sec_off {
                return Err(IndexError::InvalidIndex(format!(
                    "section {} overlaps header/table",
                    entry.tag
                )));
            }
            let end = entry
                .byte_offset
                .checked_add(entry.byte_len)
                .ok_or_else(|| IndexError::InvalidIndex("section length overflow".into()))?;
            if end > file_len {
                return Err(IndexError::InvalidIndex(format!(
                    "section {} extends past EOF",
                    entry.tag
                )));
            }
            let tag = DidxSectionTag::from_u32(entry.tag).ok_or_else(|| {
                IndexError::InvalidIndex(format!("unknown section tag {}", entry.tag))
            })?;
            let idx = tag as usize;
            if seen[idx] {
                return Err(IndexError::InvalidIndex(format!(
                    "duplicate section tag {}",
                    entry.tag
                )));
            }
            seen[idx] = true;
            sections[idx] = *entry;
        }
        if seen[1..].iter().any(|&s| !s) {
            return Err(IndexError::InvalidIndex("missing required section".into()));
        }

        let key_lo_width = if (header.flags & FLAG_KEY_LO_U8) != 0 {
            KeyLoWidth::U8
        } else if (header.flags & FLAG_KEY_LO_U16) != 0 {
            KeyLoWidth::U16
        } else if (header.flags & FLAG_KEY_LO_U32) != 0 {
            KeyLoWidth::U32
        } else {
            return Err(IndexError::InvalidIndex("missing key_lo width flag".into()));
        };
        let key_lo_bits = (header.hash_bits as u32).saturating_sub(header.min_bucket_bits as u32);
        let key_lo_mask = if key_lo_bits >= 64 {
            u64::MAX
        } else {
            (1u64 << key_lo_bits) - 1
        };

        let mut didx = Self {
            mmap,
            header,
            sections,
            key_lo_width,
            key_lo_bits,
            key_lo_mask,
            chrom_global_starts: Vec::new(),
        };
        // Validate typed section byte lengths, alignment, and internal slice bounds
        let check_typed = |tag: DidxSectionTag, elem_size: usize| -> Result<()> {
            let e = didx.sections[tag as usize];
            let expected = e
                .elem_count
                .checked_mul(elem_size as u64)
                .ok_or_else(|| IndexError::InvalidIndex(format!("section {tag:?} size overflow")))?;
            if e.byte_len != expected {
                return Err(IndexError::InvalidIndex(format!(
                    "section {tag:?} byte_len={} != elem_count*size={expected}",
                    e.byte_len
                )));
            }
            Ok(())
        };
        check_typed(DidxSectionTag::Chroms, std::mem::size_of::<DidxChromRecord>())?;
        check_typed(DidxSectionTag::GenomeSeq2Bit, std::mem::size_of::<u64>())?;
        check_typed(DidxSectionTag::BlockHasN, std::mem::size_of::<u64>())?;
        check_typed(DidxSectionTag::NRuns, std::mem::size_of::<NRunRecord>())?;
        check_typed(DidxSectionTag::MinBucketOffsets, std::mem::size_of::<u32>())?;
        check_typed(DidxSectionTag::MinBuckets, key_lo_width.entry_bytes())?;
        check_typed(DidxSectionTag::MinPostings, std::mem::size_of::<u32>())?;
        check_typed(DidxSectionTag::MinPostingStrands, std::mem::size_of::<u64>())?;
        check_typed(DidxSectionTag::TssSites, std::mem::size_of::<TssRecord>())?;
        check_typed(DidxSectionTag::Blacklist, std::mem::size_of::<IntervalRecord>())?;
        check_typed(DidxSectionTag::CnvBins100k, std::mem::size_of::<CnvBinRecord>())?;
        check_typed(DidxSectionTag::CnvBins25k, std::mem::size_of::<CnvBinRecord>())?;
        check_typed(DidxSectionTag::StrLoci, std::mem::size_of::<StrLocusRecord>())?;
        check_typed(DidxSectionTag::RegHotspots, std::mem::size_of::<RegHotspotRecord>())?;

        let expected_offsets = (1usize << header.min_bucket_bits) + 1;
        if didx.min_bucket_offsets().len() != expected_offsets {
            return Err(IndexError::InvalidIndex(format!(
                "min_bucket_offsets len {} != expected {expected_offsets}",
                didx.min_bucket_offsets().len()
            )));
        }
        let n_runs_len = didx.n_runs().len();
        let tss_len = didx.tss_sites().len();
        let chroms = didx.chroms();
        if chroms.len() > (u16::MAX as usize) {
            return Err(IndexError::InvalidIndex(format!(
                "chrom count {} exceeds u16::MAX ({})",
                chroms.len(),
                u16::MAX
            )));
        }
        for c in chroms {
            if (c.n_run_offset as usize).saturating_add(c.n_run_count as usize) > n_runs_len {
                return Err(IndexError::InvalidIndex(
                    "chrom n_run range out of bounds".into(),
                ));
            }
            if (c.tss_offset as usize).saturating_add(c.tss_count as usize) > tss_len {
                return Err(IndexError::InvalidIndex(
                    "chrom tss range out of bounds".into(),
                ));
            }
        }

        didx.chrom_global_starts = chroms.iter().map(|c| c.global_offset).collect();
        Ok(didx)
    }

    /// Returns `true` if this `.didx` contains at least one embedded `CHROM_FLAG_SPIKEIN` contig.
    #[inline]
    pub fn has_spikein(&self) -> bool {
        self.chroms().iter().any(|c| c.is_spikein())
    }

    /// Verify per-section CRC32 checksums across the entire file.
    pub fn verify_section_crcs(&self) -> Result<()> {
        if (self.header.flags & FLAG_HAS_SECTION_CRC32) == 0 {
            return Ok(());
        }
        for tag in DIDX_SECTION_ORDER {
            let entry = &self.sections[tag as usize];
            let bytes = self.section_bytes(tag);
            let computed = crc32fast::hash(bytes);
            if computed != entry.crc32 {
                return Err(IndexError::InvalidIndex(format!(
                    "section {:?} CRC32 mismatch (expected {:#010x}, got {:#010x})",
                    tag, entry.crc32, computed
                )));
            }
        }
        Ok(())
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.mmap.len()
    }

    #[inline]
    pub fn header(&self) -> &DidxHeader {
        &self.header
    }

    #[inline]
    pub fn minimizer_k(&self) -> usize {
        self.header.minimizer_k as usize
    }

    #[inline]
    pub fn minimizer_w(&self) -> usize {
        self.header.minimizer_w as usize
    }

    #[inline]
    pub fn hash_bits(&self) -> u32 {
        self.header.hash_bits as u32
    }

    #[inline]
    pub fn key_lo_width(&self) -> KeyLoWidth {
        self.key_lo_width
    }

    #[inline]
    fn section_bytes(&self, tag: DidxSectionTag) -> &[u8] {
        let e = &self.sections[tag as usize];
        let s = e.byte_offset as usize;
        let len = e.byte_len as usize;
        &self.mmap[s..s + len]
    }

    #[inline]
    fn section_slice<T: Pod>(&self, tag: DidxSectionTag) -> &[T] {
        let bytes = self.section_bytes(tag);
        if bytes.is_empty() {
            &[]
        } else {
            bytemuck::cast_slice(bytes)
        }
    }

    #[inline]
    pub fn string_pool(&self) -> &[u8] {
        self.section_bytes(DidxSectionTag::StringPool)
    }

    #[inline]
    pub fn get_str(&self, sref: StrRef) -> &str {
        let pool = self.string_pool();
        let s = sref.offset as usize;
        let e = s.saturating_add(sref.len as usize).min(pool.len());
        std::str::from_utf8(&pool[s..e]).unwrap_or("")
    }

    #[inline]
    pub fn chroms(&self) -> &[DidxChromRecord] {
        self.section_slice(DidxSectionTag::Chroms)
    }

    #[inline]
    pub fn genome_seq_2bit(&self) -> &[u64] {
        self.section_slice(DidxSectionTag::GenomeSeq2Bit)
    }

    #[inline]
    pub fn block_has_n(&self) -> &[u64] {
        self.section_slice(DidxSectionTag::BlockHasN)
    }

    #[inline]
    pub fn n_runs(&self) -> &[NRunRecord] {
        self.section_slice(DidxSectionTag::NRuns)
    }

    #[inline]
    pub fn min_bucket_offsets(&self) -> &[u32] {
        self.section_slice(DidxSectionTag::MinBucketOffsets)
    }

    #[inline]
    pub fn min_buckets_bytes(&self) -> &[u8] {
        self.section_bytes(DidxSectionTag::MinBuckets)
    }

    #[inline]
    pub fn min_postings(&self) -> &[u32] {
        self.section_slice(DidxSectionTag::MinPostings)
    }

    #[inline]
    pub fn min_posting_strands(&self) -> &[u64] {
        self.section_slice(DidxSectionTag::MinPostingStrands)
    }

    #[inline]
    pub fn tss_sites(&self) -> &[TssRecord] {
        self.section_slice(DidxSectionTag::TssSites)
    }

    #[inline]
    pub fn blacklist(&self) -> &[IntervalRecord] {
        self.section_slice(DidxSectionTag::Blacklist)
    }

    #[inline]
    pub fn cnv_bins_100k(&self) -> &[CnvBinRecord] {
        self.section_slice(DidxSectionTag::CnvBins100k)
    }

    #[inline]
    pub fn cnv_bins_25k(&self) -> &[CnvBinRecord] {
        self.section_slice(DidxSectionTag::CnvBins25k)
    }

    #[inline]
    pub fn str_loci(&self) -> &[StrLocusRecord] {
        self.section_slice(DidxSectionTag::StrLoci)
    }

    #[inline]
    pub fn reg_hotspots(&self) -> &[RegHotspotRecord] {
        self.section_slice(DidxSectionTag::RegHotspots)
    }

    /// Resolve a flat `global_pos` to `(chrom_id, local_pos)` in O(log C).
    /// Returns `None` if `global_pos` lies in inter-contig padding.
    #[inline]
    pub fn resolve_global_pos(&self, global_pos: u32) -> Option<(u32, u32)> {
        let idx = self.chrom_global_starts.partition_point(|&s| s <= global_pos);
        if idx == 0 {
            return None;
        }
        let cid = idx - 1;
        let c = &self.chroms()[cid];
        let local = global_pos - c.global_offset;
        if local < c.length {
            Some((cid as u32, local))
        } else {
            None
        }
    }

    /// Fast O(1) check whether any base in `[global_start, global_end)` touches an `N`-containing 4 kb block.
    #[inline]
    pub fn range_may_have_n(&self, global_start: u32, global_end: u32) -> bool {
        if global_end <= global_start {
            return false;
        }
        let bits = self.block_has_n();
        let b0 = (global_start >> BLOCK_HAS_N_SHIFT) as usize;
        let b1 = ((global_end - 1) >> BLOCK_HAS_N_SHIFT) as usize;
        for b in b0..=b1 {
            if let Some(&w) = bits.get(b >> 6) {
                if ((w >> (b & 63)) & 1) != 0 {
                    return true;
                }
            }
        }
        false
    }

    /// Unpack `[local_start, local_start + len)` on `chrom_id` into uppercase ASCII `dst`,
    /// restoring `'N'` inside any overlapping `NRuns`!
    pub fn unpack_chrom_seq_into(
        &self,
        chrom_id: u32,
        local_start: u32,
        len: usize,
        dst: &mut Vec<u8>,
    ) {
        let c = &self.chroms()[chrom_id as usize];
        let clamped_start = local_start.min(c.length);
        let avail = (c.length - clamped_start) as usize;
        let take = len.min(avail);
        let global_start = c.global_offset + clamped_start;
        unpack_2bit_words_into(self.genome_seq_2bit(), global_start as usize, take, dst);

        if take > 0 && c.n_run_count > 0 && self.range_may_have_n(global_start, global_start + take as u32) {
            let runs = &self.n_runs()[c.n_run_offset as usize..(c.n_run_offset + c.n_run_count) as usize];
            let end_pos = clamped_start + take as u32;
            let mut idx = runs.partition_point(|r| r.end <= clamped_start);
            while idx < runs.len() {
                let r = runs[idx];
                if r.start >= end_pos {
                    break;
                }
                let ov_s = r.start.max(clamped_start) - clamped_start;
                let ov_e = r.end.min(end_pos) - clamped_start;
                dst[ov_s as usize..ov_e as usize].fill(b'N');
                idx += 1;
            }
        }
    }

    /// Read a single 2-bit base at `(chrom_id, local_pos)` (`0..=3`, ignoring `N`).
    #[inline]
    pub fn get_base_2bit(&self, chrom_id: u32, local_pos: u32) -> u8 {
        let c = &self.chroms()[chrom_id as usize];
        get_2bit_word_val(self.genome_seq_2bit(), (c.global_offset + local_pos) as usize)
    }

    /// Load up to 32 packed 2-bit bases starting at `global_pos`.
    #[inline(always)]
    pub fn load_2bit_chunk32(&self, global_pos: usize) -> u64 {
        load_2bit_chunk32(self.genome_seq_2bit(), global_pos)
    }

    /// Hoist all read-only `.didx` lookup table slice casts once per read/chunk.
    #[inline]
    pub fn lookup_view(&self) -> DidxLookupView<'_> {
        DidxLookupView {
            offsets: self.min_bucket_offsets(),
            bytes: self.min_buckets_bytes(),
            postings: self.min_postings(),
            strands: self.min_posting_strands(),
            key_lo_width: self.key_lo_width,
            key_lo_bits: self.key_lo_bits,
            key_lo_mask: self.key_lo_mask,
        }
    }

    /// Zero-copy O(1) interleaved-bucket lookup for a minimizer `hash` (2 DRAM misses for singletons).
    #[inline]
    pub fn lookup_minimizer(&self, hash: u64) -> Option<MinimizerHits<'_>> {
        self.lookup_view().lookup_minimizer(hash)
    }
}

/// Pre-cast zero-copy lookup view over `.didx v1` minimizer tables (avoids repeated `bytemuck`
/// section casts inside tight per-minimizer loops, with early-exit sorted `key_lo` scan).
#[derive(Copy, Clone)]
pub struct DidxLookupView<'a> {
    offsets: &'a [u32],
    bytes: &'a [u8],
    postings: &'a [u32],
    strands: &'a [u64],
    key_lo_width: KeyLoWidth,
    key_lo_bits: u32,
    key_lo_mask: u64,
}

impl<'a> DidxLookupView<'a> {
    /// Zero-copy O(1) lookup with early exit on strictly ascending `key_lo` within each bucket.
    #[inline]
    pub fn lookup_minimizer(&self, hash: u64) -> Option<MinimizerHits<'a>> {
        let bucket = (hash >> self.key_lo_bits) as usize;
        let s = self.offsets[bucket] as usize;
        let e = self.offsets[bucket + 1] as usize;
        if s == e {
            return None;
        }
        let target_lo = hash & self.key_lo_mask;
        let bytes = self.bytes;
        let slot = match self.key_lo_width {
            KeyLoWidth::U8 => {
                let t = target_lo as u8;
                let mut found = None;
                let mut off = s * 9;
                for _ in s..e {
                    let k = bytes[off];
                    if k < t {
                        off += 9;
                        continue;
                    }
                    if k == t {
                        found = Some(u64::from_le_bytes(
                            bytes[off + 1..off + 9].try_into().expect("8 bytes"),
                        ));
                    }
                    break;
                }
                found?
            }
            KeyLoWidth::U16 => {
                let t = target_lo as u16;
                let mut found = None;
                let mut off = s * 10;
                for _ in s..e {
                    let k = u16::from_le_bytes([bytes[off], bytes[off + 1]]);
                    if k < t {
                        off += 10;
                        continue;
                    }
                    if k == t {
                        found = Some(u64::from_le_bytes(
                            bytes[off + 2..off + 10].try_into().expect("8 bytes"),
                        ));
                    }
                    break;
                }
                found?
            }
            KeyLoWidth::U32 => {
                let t = target_lo as u32;
                let mut found = None;
                let mut off = s * 12;
                for _ in s..e {
                    let k = u32::from_le_bytes(bytes[off..off + 4].try_into().expect("4 bytes"));
                    if k < t {
                        off += 12;
                        continue;
                    }
                    if k == t {
                        found = Some(u64::from_le_bytes(
                            bytes[off + 4..off + 12].try_into().expect("8 bytes"),
                        ));
                    }
                    break;
                }
                found?
            }
        };

        if !is_multi_slot(slot) {
            let (global_pos, is_rc) = unpack_inline_slot(slot);
            Some(MinimizerHits::Inline { global_pos, is_rc })
        } else {
            let (offset, count, truncated) = unpack_multi_slot(slot);
            Some(MinimizerHits::Postings {
                offset,
                positions: &self.postings[offset..offset + count],
                strands: self.strands,
                truncated,
            })
        }
    }

    /// Branchless 3-phase batched lookup over `.didx v1` to expose memory-level parallelism (MLP)
    /// across the 4.5 GiB bucket table:
    /// - Phase 1: branchless bucket `(start, end)` offset loads into a fixed stack array (`[_; 32]`)
    ///   so the OoO core issues 8–16 DRAM loads concurrently.
    /// - Phase 2: bucket entry `key_lo` scans into stack `slots: [u64; 32]` + bitmask.
    /// - Phase 3: unpack matched inline/posting slots into `out`.
    #[inline]
    pub fn lookup_batch(&self, hashes: &[u64], out: &mut [Option<MinimizerHits<'a>>]) {
        debug_assert_eq!(hashes.len(), out.len());
        const MAX_BATCH: usize = 32;
        let offsets = self.offsets;
        let bytes = self.bytes;
        let shift = self.key_lo_bits;
        let mask = self.key_lo_mask;

        let mut base = 0usize;
        let total = hashes.len();
        while base < total {
            let n = (total - base).min(MAX_BATCH);
            let h_slice = &hashes[base..base + n];
            let o_slice = &mut out[base..base + n];

            // Phase 1: pure branchless offset loads (zero data-dependent branches -> MLP!)
            let mut ranges = [(0u32, 0u32); MAX_BATCH];
            let mut targets = [0u32; MAX_BATCH];
            for i in 0..n {
                let h = h_slice[i];
                let b = (h >> shift) as usize;
                ranges[i] = (offsets[b], offsets[b + 1]);
                targets[i] = (h & mask) as u32;
            }

            // Phase 2: scan bucket entries for the whole batch into stack `slots` + `found_mask`
            let mut slots = [0u64; MAX_BATCH];
            let mut found_mask = 0u32;
            match self.key_lo_width {
                KeyLoWidth::U8 => {
                    for i in 0..n {
                        let (s, e) = (ranges[i].0 as usize, ranges[i].1 as usize);
                        if s == e {
                            continue;
                        }
                        let t = targets[i] as u8;
                        let mut off = s * 9;
                        for _ in s..e {
                            let k = bytes[off];
                            if k < t {
                                off += 9;
                                continue;
                            }
                            if k == t {
                                slots[i] = u64::from_le_bytes(
                                    bytes[off + 1..off + 9].try_into().expect("8 bytes"),
                                );
                                found_mask |= 1u32 << i;
                            }
                            break;
                        }
                    }
                }
                KeyLoWidth::U16 => {
                    for i in 0..n {
                        let (s, e) = (ranges[i].0 as usize, ranges[i].1 as usize);
                        if s == e {
                            continue;
                        }
                        let t = targets[i] as u16;
                        let mut off = s * 10;
                        for _ in s..e {
                            let k = u16::from_le_bytes([bytes[off], bytes[off + 1]]);
                            if k < t {
                                off += 10;
                                continue;
                            }
                            if k == t {
                                slots[i] = u64::from_le_bytes(
                                    bytes[off + 2..off + 10].try_into().expect("8 bytes"),
                                );
                                found_mask |= 1u32 << i;
                            }
                            break;
                        }
                    }
                }
                KeyLoWidth::U32 => {
                    for i in 0..n {
                        let (s, e) = (ranges[i].0 as usize, ranges[i].1 as usize);
                        if s == e {
                            continue;
                        }
                        let t = targets[i];
                        let mut off = s * 12;
                        for _ in s..e {
                            let k = u32::from_le_bytes(
                                bytes[off..off + 4].try_into().expect("4 bytes"),
                            );
                            if k < t {
                                off += 12;
                                continue;
                            }
                            if k == t {
                                slots[i] = u64::from_le_bytes(
                                    bytes[off + 4..off + 12].try_into().expect("8 bytes"),
                                );
                                found_mask |= 1u32 << i;
                            }
                            break;
                        }
                    }
                }
            }

            // Phase 3: unpack matched slots into `o_slice`
            for i in 0..n {
                if (found_mask & (1u32 << i)) == 0 {
                    o_slice[i] = None;
                } else {
                    let slot = slots[i];
                    if !is_multi_slot(slot) {
                        let (global_pos, is_rc) = unpack_inline_slot(slot);
                        o_slice[i] = Some(MinimizerHits::Inline { global_pos, is_rc });
                    } else {
                        let (offset, count, truncated) = unpack_multi_slot(slot);
                        o_slice[i] = Some(MinimizerHits::Postings {
                            offset,
                            positions: &self.postings[offset..offset + count],
                            strands: self.strands,
                            truncated,
                        });
                    }
                }
            }

            base += n;
        }
    }
}
