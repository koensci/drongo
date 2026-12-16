//! Unified zero-copy `memmap2` reader for **Loris `.lann v1` (`LORISAN1`)** AND
//! **Spurfowl `.sann v1` (`SPURAN01`)** companion annotation / DepMap cell-line / microbial DBs,
//! plus strict Loris-compatible `.lann v1` builder (`drongo build-db`).

use crate::{DrongoError, Result};
use bytemuck::{Pod, Zeroable};
use drongo_index::seq::{base_to_2bit, canonical_chrom_loris, decode_base_2bit, mix64};
use drongo_index::MmapDidx;
use flate2::read::MultiGzDecoder;
use memmap2::Mmap;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

pub const LANN_MAGIC: [u8; 8] = *b"LORISAN1";
pub const SANN_MAGIC: [u8; 8] = *b"SPURAN01";
pub const ANN_VERSION: u32 = 1;
pub const SECTION_ALIGN: u64 = 64;

pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 0;
pub const FLAG_HAS_CELL_LINES: u32 = 1 << 1;
pub const FLAG_HAS_SPLICE_FLANKS: u32 = 1 << 2;
pub const FLAG_HAS_MICROBIAL: u32 = 1 << 3;

pub const TAXON_SHARED_MYCOPLASMA: u16 = 0x3FF0;
pub const TAXON_SHARED_VIRUS: u16 = 0x3FF1;
pub const TAXON_SHARED_CROSS_SPECIES: u16 = 0x3FF2;
pub const TAXON_SHARED_BACTERIA: u16 = 0x3FF3;
pub const MICROBIAL_TAXON_MASK: u64 = 0x3FFF;
pub const MICROBIAL_TAXON_BITS: u32 = 14;

pub const GNOMAD_FLAG_COMMON_BAF: u32 = 1 << 4;
pub const FP_FLAG_CHRX: u32 = 1 << 4;

pub const HOTSPOT_FLAG_CLINVAR_PATH: u32 = 1 << 0;
pub const HOTSPOT_FLAG_CANCER_HOTSPOT: u32 = 1 << 1;
pub const HOTSPOT_FLAG_CIVIC: u32 = 1 << 2;
pub const HOTSPOT_FLAG_TSG_NMD_RESCUE: u32 = 1 << 3;
pub const HOTSPOT_FLAG_INDEL: u32 = 1 << 4;

/// Strictly kept in `0..=3` so Loris opens Drongo-built `.lann v1` DBs with zero breakage!
#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum MicrobialCategory {
    Mycoplasma = 0,
    Virus = 1,
    CrossSpecies = 2,
    BacteriaOther = 3,
}

impl MicrobialCategory {
    #[inline]
    pub const fn from_u32(v: u32) -> Self {
        match v {
            0 => Self::Mycoplasma,
            1 => Self::Virus,
            2 => Self::CrossSpecies,
            _ => Self::BacteriaOther,
        }
    }

    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Mycoplasma => "Mycoplasma",
            Self::Virus => "Virus",
            Self::CrossSpecies => "Cross_Species",
            Self::BacteriaOther => "Bacteria_Other",
        }
    }

    #[inline]
    pub const fn shared_taxon_code(self) -> u16 {
        match self {
            Self::Mycoplasma => TAXON_SHARED_MYCOPLASMA,
            Self::Virus => TAXON_SHARED_VIRUS,
            Self::CrossSpecies => TAXON_SHARED_CROSS_SPECIES,
            Self::BacteriaOther => TAXON_SHARED_BACTERIA,
        }
    }

    pub fn parse_label(s: &str) -> Option<Self> {
        let lower = s.trim().to_ascii_lowercase();
        if lower.starts_with("myco") || lower.contains("mollicut") || lower.contains("acholeplasma")
        {
            Some(Self::Mycoplasma)
        } else if lower.starts_with("vir") {
            Some(Self::Virus)
        } else if lower.starts_with("cross")
            || lower.contains("mouse")
            || lower.contains("mus")
            || lower.contains("dros")
            || lower.contains("species")
        {
            Some(Self::CrossSpecies)
        } else if lower.starts_with("bact")
            || lower.starts_with("other")
            || lower.starts_with("spike")
            || lower.starts_with("vector")
            || lower.contains("ecoli")
            || lower.contains("yeast")
        {
            Some(Self::BacteriaOther)
        } else {
            None
        }
    }
}

#[inline]
pub const fn pack_microbial_entry(canon_kmer: u64, taxon_code: u16) -> u64 {
    (canon_kmer << MICROBIAL_TAXON_BITS) | ((taxon_code as u64) & MICROBIAL_TAXON_MASK)
}

#[inline]
pub const fn unpack_microbial_kmer(entry: u64) -> u64 {
    entry >> MICROBIAL_TAXON_BITS
}

#[inline]
pub const fn unpack_microbial_taxon(entry: u64) -> u16 {
    (entry & MICROBIAL_TAXON_MASK) as u16
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct StrRef {
    pub offset: u32,
    pub len: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnSectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

/// Loris `.lann v1` header (96 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct LannHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u16,
    pub _pad0: u16,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_redi_sites: u32,
    pub num_hotspots: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub num_masked_regions: u32,
    pub num_splice_flanks: u32,
    pub gt_stride_bytes: u32,
    pub header_crc32: u32,
    pub num_microbial_taxa: u32,
    pub num_microbial_kmers: u32,
    pub microbial_params: u32,
    pub _reserved: [u32; 6],
}

/// Spurfowl `.sann v1` header (88 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SannHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u32,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_hotspots: u32,
    pub num_pon_sites: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub num_masked_regions: u32,
    pub num_microbial_taxa: u32,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub _pad0: u16,
    pub num_microbial_kmers: u64,
    pub header_crc32: u32,
    pub _reserved: [u32; 5],
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct LannChromRecord {
    pub name: StrRef,
    pub canonical_name: StrRef,
    pub gnomad_offset: u32,
    pub gnomad_count: u32,
    pub redi_offset: u32,
    pub redi_count: u32,
    pub hotspot_offset: u32,
    pub hotspot_count: u32,
    pub fp_offset: u32,
    pub fp_count: u32,
    pub mask_offset: u32,
    pub mask_count: u32,
    pub flank_offset: u32,
    pub flank_count: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SannChromRecord {
    pub name: StrRef,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GnomadSnpRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub af_popmax: f32,
    pub alleles_flags: u32,
}

impl GnomadSnpRecord {
    #[inline]
    pub const fn new(chrom_id: u32, pos: u32, af_popmax: f32, ref_2b: u8, alt_2b: u8, flags: u32) -> Self {
        Self {
            chrom_id,
            pos,
            af_popmax,
            alleles_flags: ((ref_2b as u32) & 0x03) | (((alt_2b as u32) & 0x03) << 2) | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_common_baf(&self) -> bool {
        (self.alleles_flags & GNOMAD_FLAG_COMMON_BAF) != 0
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct HotspotRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_seq: StrRef,
    pub alt_seq: StrRef,
    pub gene_name: StrRef,
    pub label: StrRef,
    pub flags: u32,
    pub _pad: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpSnpRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub maf: f32,
    pub alleles_flags: u32,
}

impl FpSnpRecord {
    #[inline]
    pub const fn new(chrom_id: u32, pos: u32, maf: f32, ref_2b: u8, alt_2b: u8, flags: u32) -> Self {
        Self {
            chrom_id,
            pos,
            maf,
            alleles_flags: ((ref_2b as u32) & 0x03) | (((alt_2b as u32) & 0x03) << 2) | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_chrx(&self) -> bool {
        (self.alleles_flags & FP_FLAG_CHRX) != 0
    }
}

#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CellLineGenotype {
    HomRef = 0,
    Het = 1,
    HomAlt = 2,
    Missing = 3,
}

impl CellLineGenotype {
    #[inline]
    pub const fn from_2bit(v: u8) -> Self {
        match v & 0x03 {
            0 => Self::HomRef,
            1 => Self::Het,
            2 => Self::HomAlt,
            _ => Self::Missing,
        }
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct CellLineRecord {
    pub model_id: StrRef,
    pub name: StrRef,
    pub patient_id: StrRef,
    pub lineage: StrRef,
    pub synonyms: StrRef,
    pub gt_byte_offset: u32,
    pub flags: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MaskedRegionRecord {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
    pub kind: u32,
    pub label: StrRef,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MicrobialTaxonRecord {
    pub name: StrRef,
    pub accession: StrRef,
    pub category: u32,
    pub indexed_kmers: u32,
}

const _: () = assert!(std::mem::size_of::<LannHeader>() == 96);
const _: () = assert!(std::mem::size_of::<SannHeader>() == 88);
const _: () = assert!(std::mem::size_of::<AnnSectionEntry>() == 32);

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum AnnDbKind {
    LannV1,
    SannV1,
}

impl AnnDbKind {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::LannV1 => "Loris .lann v1",
            Self::SannV1 => "Spurfowl .sann v1",
        }
    }
}

/// Zero-copy unified mmap reader supporting BOTH `.lann v1` (Loris) and `.sann v1` (Spurfowl).
pub struct MmapAnn {
    mmap: Mmap,
    kind: AnnDbKind,
    sec_string_pool: AnnSectionEntry,
    sec_chroms: AnnSectionEntry,
    sec_gnomad: AnnSectionEntry,
    sec_hotspots: AnnSectionEntry,
    sec_fp_snps: AnnSectionEntry,
    sec_cell_lines: AnnSectionEntry,
    sec_cell_line_gts: AnnSectionEntry,
    sec_masked_regions: AnnSectionEntry,
    sec_microbial_taxa: AnnSectionEntry,
    sec_microbial_kmers: AnnSectionEntry,
    gt_stride_bytes: usize,
    microbial_k: usize,
    microbial_stride_shift: u8,
    chrom_names: Vec<String>,
    chrom_canon_loris: Vec<String>,
}

impl MmapAnn {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
        #[allow(unsafe_code)]
        let mmap = unsafe { Mmap::map(&file) }.map_err(|e| DrongoError::io_path(path, e))?;
        if mmap.len() < 96 {
            return Err(DrongoError::InvalidAnn("truncated annotation DB header".into()));
        }
        let magic: [u8; 8] = mmap[0..8].try_into().unwrap();
        if magic == LANN_MAGIC {
            Self::open_lann(mmap)
        } else if magic == SANN_MAGIC {
            Self::open_sann(mmap)
        } else {
            Err(DrongoError::InvalidAnn(format!(
                "unrecognized DB magic {:?} (expected LORISAN1 or SPURAN01)",
                magic
            )))
        }
    }

    fn open_lann(mmap: Mmap) -> Result<Self> {
        let header: LannHeader = *bytemuck::try_from_bytes(&mmap[..96])
            .map_err(|e| DrongoError::InvalidAnn(format!("lann header cast error: {e}")))?;
        if header.format_version != ANN_VERSION {
            return Err(DrongoError::InvalidAnn(format!(
                "unsupported .lann version {}",
                header.format_version
            )));
        }
        let sec_count = header.section_count as usize;
        let table_end = 96 + sec_count * std::mem::size_of::<AnnSectionEntry>();
        if mmap.len() < table_end {
            return Err(DrongoError::InvalidAnn("truncated .lann section table".into()));
        }
        let table: &[AnnSectionEntry] = bytemuck::try_cast_slice(&mmap[96..table_end])
            .map_err(|e| DrongoError::InvalidAnn(format!("section table cast error: {e}")))?;

        let mut hdr_zero = header;
        hdr_zero.header_crc32 = 0;
        let mut h = crc32fast::Hasher::new();
        h.update(bytemuck::bytes_of(&hdr_zero));
        h.update(bytemuck::cast_slice(table));
        if h.finalize() != header.header_crc32 {
            return Err(DrongoError::InvalidAnn(".lann header CRC32 mismatch".into()));
        }

        let mut by_tag: FxHashMap<u32, AnnSectionEntry> = FxHashMap::default();
        for &e in table {
            let end = e
                .byte_offset
                .checked_add(e.byte_len)
                .ok_or_else(|| DrongoError::InvalidAnn("section overflow".into()))?;
            if end > mmap.len() as u64 {
                return Err(DrongoError::InvalidAnn("section extends past EOF".into()));
            }
            by_tag.insert(e.tag, e);
        }
        let get = |tag: u32| by_tag.get(&tag).copied().unwrap_or_else(AnnSectionEntry::zeroed);
        let mk = (header.microbial_params & 0xFF) as usize;
        let ms = ((header.microbial_params >> 8) & 0xFF) as u8;

        let mut ann = Self {
            mmap,
            kind: AnnDbKind::LannV1,
            sec_string_pool: get(1),
            sec_chroms: get(2),
            sec_gnomad: get(3),
            sec_hotspots: get(5),
            sec_fp_snps: get(6),
            sec_cell_lines: get(7),
            sec_cell_line_gts: get(8),
            sec_masked_regions: get(9),
            sec_microbial_taxa: get(11),
            sec_microbial_kmers: get(12),
            gt_stride_bytes: header.gt_stride_bytes as usize,
            microbial_k: if mk == 0 { 25 } else { mk },
            microbial_stride_shift: if mk == 0 { 3 } else { ms },
            chrom_names: Vec::new(),
            chrom_canon_loris: Vec::new(),
        };
        let check_sec = |e: AnnSectionEntry, size: usize, align: usize, label: &str| -> Result<()> {
            if e.byte_len == 0 {
                return Ok(());
            }
            if !(e.byte_offset as usize).is_multiple_of(align) {
                return Err(DrongoError::InvalidAnn(format!(
                    ".lann section {label} offset {} not {align}-byte aligned",
                    e.byte_offset
                )));
            }
            if !(e.byte_len as usize).is_multiple_of(size) {
                return Err(DrongoError::InvalidAnn(format!(
                    ".lann section {label} byte_len {} not divisible by {size}",
                    e.byte_len
                )));
            }
            Ok(())
        };
        check_sec(ann.sec_chroms, std::mem::size_of::<LannChromRecord>(), std::mem::align_of::<LannChromRecord>(), "Chroms")?;
        check_sec(ann.sec_gnomad, std::mem::size_of::<GnomadSnpRecord>(), std::mem::align_of::<GnomadSnpRecord>(), "GnomadSnps")?;
        check_sec(ann.sec_hotspots, std::mem::size_of::<HotspotRecord>(), std::mem::align_of::<HotspotRecord>(), "Hotspots")?;
        check_sec(ann.sec_fp_snps, std::mem::size_of::<FpSnpRecord>(), std::mem::align_of::<FpSnpRecord>(), "FpSnps")?;
        check_sec(ann.sec_cell_lines, std::mem::size_of::<CellLineRecord>(), std::mem::align_of::<CellLineRecord>(), "CellLines")?;
        check_sec(ann.sec_masked_regions, std::mem::size_of::<MaskedRegionRecord>(), std::mem::align_of::<MaskedRegionRecord>(), "MaskedRegions")?;
        check_sec(ann.sec_microbial_taxa, std::mem::size_of::<MicrobialTaxonRecord>(), std::mem::align_of::<MicrobialTaxonRecord>(), "MicrobialTaxa")?;
        check_sec(ann.sec_microbial_kmers, std::mem::size_of::<u64>(), std::mem::align_of::<u64>(), "MicrobialKmers")?;

        let recs: &[LannChromRecord] = ann.cast_section(ann.sec_chroms);
        let mut names = Vec::with_capacity(recs.len());
        let mut canons = Vec::with_capacity(recs.len());
        for r in recs {
            let nm = ann.get_str(r.name).to_owned();
            let cn = canonical_chrom_loris(&nm);
            names.push(nm);
            canons.push(cn);
        }
        ann.chrom_names = names;
        ann.chrom_canon_loris = canons;
        Ok(ann)
    }

    fn open_sann(mmap: Mmap) -> Result<Self> {
        let hdr_len = std::mem::size_of::<SannHeader>();
        let header: SannHeader = *bytemuck::try_from_bytes(&mmap[..hdr_len])
            .map_err(|e| DrongoError::InvalidAnn(format!("sann header cast error: {e}")))?;
        if header.format_version != ANN_VERSION {
            return Err(DrongoError::InvalidAnn(format!(
                "unsupported .sann version {}",
                header.format_version
            )));
        }
        let sec_count = header.section_count as usize;
        let table_end = hdr_len + sec_count * std::mem::size_of::<AnnSectionEntry>();
        if mmap.len() < table_end {
            return Err(DrongoError::InvalidAnn("truncated .sann section table".into()));
        }
        let table: &[AnnSectionEntry] = bytemuck::try_cast_slice(&mmap[hdr_len..table_end])
            .map_err(|e| DrongoError::InvalidAnn(format!("section table cast error: {e}")))?;

        let mut hdr_zero = header;
        hdr_zero.header_crc32 = 0;
        let mut h = crc32fast::Hasher::new();
        h.update(bytemuck::bytes_of(&hdr_zero));
        h.update(bytemuck::cast_slice(table));
        if h.finalize() != header.header_crc32 {
            return Err(DrongoError::InvalidAnn(".sann header CRC32 mismatch".into()));
        }

        let mut by_tag: FxHashMap<u32, AnnSectionEntry> = FxHashMap::default();
        for &e in table {
            let end = e
                .byte_offset
                .checked_add(e.byte_len)
                .ok_or_else(|| DrongoError::InvalidAnn("section overflow".into()))?;
            if end > mmap.len() as u64 {
                return Err(DrongoError::InvalidAnn("section extends past EOF".into()));
            }
            by_tag.insert(e.tag, e);
        }
        let get = |tag: u32| by_tag.get(&tag).copied().unwrap_or_else(AnnSectionEntry::zeroed);
        let sec_gts = get(8);
        let n_cl = header.num_cell_lines as usize;
        let min_stride = (header.num_fp_snps as usize).div_ceil(4);
        let stride = if n_cl > 0 && sec_gts.byte_len > 0 && (sec_gts.byte_len as usize).is_multiple_of(n_cl) {
            let inferred = (sec_gts.byte_len as usize) / n_cl;
            if inferred >= min_stride {
                inferred
            } else {
                min_stride
            }
        } else {
            min_stride
        };
        let mut ann = Self {
            mmap,
            kind: AnnDbKind::SannV1,
            sec_string_pool: get(1),
            sec_chroms: get(2),
            sec_gnomad: get(3),
            sec_hotspots: get(4),
            sec_fp_snps: get(6),
            sec_cell_lines: get(7),
            sec_cell_line_gts: sec_gts,
            sec_masked_regions: get(9),
            sec_microbial_taxa: get(10),
            sec_microbial_kmers: get(11),
            gt_stride_bytes: stride,
            microbial_k: if header.microbial_k == 0 {
                25
            } else {
                header.microbial_k as usize
            },
            microbial_stride_shift: header.microbial_stride_shift,
            chrom_names: Vec::new(),
            chrom_canon_loris: Vec::new(),
        };
        let check_sec = |e: AnnSectionEntry, size: usize, align: usize, label: &str| -> Result<()> {
            if e.byte_len == 0 {
                return Ok(());
            }
            if !(e.byte_offset as usize).is_multiple_of(align) {
                return Err(DrongoError::InvalidAnn(format!(
                    ".sann section {label} offset {} not {align}-byte aligned",
                    e.byte_offset
                )));
            }
            if !(e.byte_len as usize).is_multiple_of(size) {
                return Err(DrongoError::InvalidAnn(format!(
                    ".sann section {label} byte_len {} not divisible by {size}",
                    e.byte_len
                )));
            }
            Ok(())
        };
        check_sec(ann.sec_chroms, std::mem::size_of::<SannChromRecord>(), std::mem::align_of::<SannChromRecord>(), "Chroms")?;
        check_sec(ann.sec_gnomad, std::mem::size_of::<GnomadSnpRecord>(), std::mem::align_of::<GnomadSnpRecord>(), "GnomadSnps")?;
        check_sec(ann.sec_hotspots, std::mem::size_of::<HotspotRecord>(), std::mem::align_of::<HotspotRecord>(), "Hotspots")?;
        check_sec(ann.sec_fp_snps, std::mem::size_of::<FpSnpRecord>(), std::mem::align_of::<FpSnpRecord>(), "FpSnps")?;
        check_sec(ann.sec_cell_lines, std::mem::size_of::<CellLineRecord>(), std::mem::align_of::<CellLineRecord>(), "CellLines")?;
        check_sec(ann.sec_masked_regions, std::mem::size_of::<MaskedRegionRecord>(), std::mem::align_of::<MaskedRegionRecord>(), "MaskedRegions")?;
        check_sec(ann.sec_microbial_taxa, std::mem::size_of::<MicrobialTaxonRecord>(), std::mem::align_of::<MicrobialTaxonRecord>(), "MicrobialTaxa")?;
        check_sec(ann.sec_microbial_kmers, std::mem::size_of::<u64>(), std::mem::align_of::<u64>(), "MicrobialKmers")?;

        let recs: &[SannChromRecord] = ann.cast_section(ann.sec_chroms);
        let mut names = Vec::with_capacity(recs.len());
        let mut canons = Vec::with_capacity(recs.len());
        for r in recs {
            let nm = ann.get_str(r.name).to_owned();
            let cn = canonical_chrom_loris(&nm);
            names.push(nm);
            canons.push(cn);
        }
        ann.chrom_names = names;
        ann.chrom_canon_loris = canons;
        Ok(ann)
    }

    #[inline]
    fn bytes_of(&self, e: AnnSectionEntry) -> &[u8] {
        let s = e.byte_offset as usize;
        let len = e.byte_len as usize;
        if len == 0 {
            &[]
        } else {
            &self.mmap[s..s + len]
        }
    }

    #[inline]
    fn cast_section<T: Pod>(&self, e: AnnSectionEntry) -> &[T] {
        let b = self.bytes_of(e);
        if b.is_empty() {
            &[]
        } else {
            bytemuck::cast_slice(b)
        }
    }

    #[inline]
    pub fn kind(&self) -> AnnDbKind {
        self.kind
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.mmap.len()
    }

    #[inline]
    pub fn get_str(&self, sref: StrRef) -> &str {
        let pool = self.bytes_of(self.sec_string_pool);
        let s = sref.offset as usize;
        let e = s.saturating_add(sref.len as usize).min(pool.len());
        std::str::from_utf8(&pool[s..e]).unwrap_or("")
    }

    #[inline]
    pub fn chrom_names(&self) -> &[String] {
        &self.chrom_names
    }

    #[inline]
    pub fn chrom_canon_loris(&self) -> &[String] {
        &self.chrom_canon_loris
    }

    #[inline]
    pub fn gnomad_snps(&self) -> &[GnomadSnpRecord] {
        self.cast_section(self.sec_gnomad)
    }

    #[inline]
    pub fn hotspots(&self) -> &[HotspotRecord] {
        self.cast_section(self.sec_hotspots)
    }

    #[inline]
    pub fn fp_snps(&self) -> &[FpSnpRecord] {
        self.cast_section(self.sec_fp_snps)
    }

    #[inline]
    pub fn cell_lines(&self) -> &[CellLineRecord] {
        self.cast_section(self.sec_cell_lines)
    }

    #[inline]
    pub fn masked_regions(&self) -> &[MaskedRegionRecord] {
        self.cast_section(self.sec_masked_regions)
    }

    #[inline]
    pub fn microbial_taxa(&self) -> &[MicrobialTaxonRecord] {
        self.cast_section(self.sec_microbial_taxa)
    }

    #[inline]
    pub fn microbial_kmers(&self) -> &[u64] {
        self.cast_section(self.sec_microbial_kmers)
    }

    #[inline]
    pub fn microbial_k(&self) -> usize {
        self.microbial_k
    }

    #[inline]
    pub fn microbial_stride_shift(&self) -> u8 {
        self.microbial_stride_shift
    }

    /// Look up packed 2-bit genotype for cell line `ci` at fingerprint SNP `fp_idx`.
    #[inline]
    pub fn cell_line_genotype(&self, ci: usize, fp_idx: usize) -> CellLineGenotype {
        let gt_bytes = self.bytes_of(self.sec_cell_line_gts);
        let row_off = match self.kind {
            AnnDbKind::LannV1 => {
                let Some(cl) = self.cell_lines().get(ci) else {
                    return CellLineGenotype::Missing;
                };
                cl.gt_byte_offset as usize
            }
            AnnDbKind::SannV1 => ci.saturating_mul(self.gt_stride_bytes),
        };
        let byte_idx = row_off + (fp_idx >> 2);
        let Some(&b) = gt_bytes.get(byte_idx) else {
            return CellLineGenotype::Missing;
        };
        CellLineGenotype::from_2bit((b >> ((fp_idx & 3) * 2)) & 0x03)
    }
}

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
        .chrom_canon_loris()
        .iter()
        .map(|cn| canon_to_didx.get(cn).copied())
        .collect();

    let mut checked = 0usize;
    let mut mismatched = 0usize;
    let chroms = didx.chroms();
    for fp in ann.fp_snps().iter().take(200) {
        if let Some(dcid) = ann_to_didx_chrom.get(fp.chrom_id as usize).copied().flatten() {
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

fn align_up(v: u64, align: u64) -> u64 {
    let rem = v % align;
    if rem == 0 {
        v
    } else {
        v + (align - rem)
    }
}

struct StrPool {
    buf: Vec<u8>,
    map: FxHashMap<String, StrRef>,
}

impl StrPool {
    fn new() -> Self {
        let mut s = Self {
            buf: Vec::new(),
            map: FxHashMap::default(),
        };
        s.map.insert(String::new(), StrRef { offset: 0, len: 0 });
        s
    }

    fn push(&mut self, s: &str) -> StrRef {
        if let Some(&r) = self.map.get(s) {
            return r;
        }
        let r = StrRef {
            offset: self.buf.len() as u32,
            len: s.len() as u32,
        };
        self.buf.extend_from_slice(s.as_bytes());
        self.map.insert(s.to_owned(), r);
        r
    }
}

/// Stream sampled canonical k-mers (`(mix64(canon) & stride_mask) == 0`) from an ASCII sequence.
#[inline]
pub fn for_each_sampled_kmer(
    seq: &[u8],
    k: usize,
    stride_mask: u64,
    mut f: impl FnMut(u64),
) {
    if seq.len() < k || k == 0 || k > 25 {
        return;
    }
    let k_mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut valid = 0usize;
    for &b in seq {
        let c = base_to_2bit(b);
        if c >= 4 {
            fwd = 0;
            rc = 0;
            valid = 0;
            continue;
        }
        let cu = c as u64;
        fwd = ((fwd << 2) | cu) & k_mask;
        rc = (rc >> 2) | ((cu ^ 3) << rc_shift);
        valid += 1;
        if valid >= k {
            let canon = fwd.min(rc);
            if (mix64(canon) & stride_mask) == 0 {
                f(canon);
            }
        }
    }
}

/// Complexity filter matching Loris `microbial::is_informative_kmer` (rejects poly-A/homopolymer/dinuc).
#[inline]
pub fn is_informative_kmer(kmer: u64, k: usize) -> bool {
    if !(15..=25).contains(&k) {
        return false;
    }
    let mut base_cnt = [0u32; 4];
    let mut max_run = 0u32;
    let mut cur_run = 0u32;
    let mut prev_b = 4u8;
    let mut trimer_mask = 0u64;
    for i in 0..k {
        let b = ((kmer >> (2 * i)) & 0x03) as u8;
        base_cnt[b as usize] += 1;
        if b == prev_b {
            cur_run += 1;
        } else {
            prev_b = b;
            cur_run = 1;
        }
        max_run = max_run.max(cur_run);
        if i + 3 <= k {
            trimer_mask |= 1u64 << (((kmer >> (2 * i)) & 0x3F) as u32);
        }
    }
    if max_run >= 8 {
        return false;
    }
    let max_single = ((k * 3) / 5) as u32;
    let mut distinct = 0u32;
    for &c in &base_cnt {
        if c > max_single {
            return false;
        }
        if c > 0 {
            distinct += 1;
        }
    }
    if distinct < 3 {
        return false;
    }
    let min_trimers = if k >= 21 { 9 } else { 7 };
    trimer_mask.count_ones() >= min_trimers
}

/// Compile a strict Loris-compatible `.lann v1` DB (`drongo build-db`).
/// Keeps `MicrobialCategory` in `0..=3` and Loris `canonical_name` (`"1"/"X"/"Y"/"MT"`) so BOTH
/// Loris and Drongo open the resulting `.lann` file cleanly!
pub fn build_lann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    let mut pool = StrPool::new();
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
                            .find_map(|tok| tok.strip_prefix("AF_popmax=").or_else(|| tok.strip_prefix("AF=")))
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
                    let r2 = cols[2].as_bytes().first().copied().map(base_to_2bit).unwrap_or(4);
                    let a2 = cols[3].as_bytes().first().copied().map(base_to_2bit).unwrap_or(4);
                    let maf = cols.get(4).and_then(|v| v.parse::<f32>().ok()).unwrap_or(0.35);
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
        // Sort & deduplicate FP SNPs BEFORE building fp_key_to_idx so packed 2-bit genotypes align!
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
                    // Header: Chrom Pos Ref Alt <Model1> <Model2> ...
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
                cell_lines.push(CellLineRecord {
                    model_id: pool.push(&sid),
                    name: pool.push(&name),
                    patient_id: pool.push(&pid),
                    lineage: pool.push(&lin),
                    synonyms: pool.push(""),
                    gt_byte_offset: off,
                    flags: 0,
                });
            }
        }
    }

    // 3. Optional Microbial / Viral / Spike-In / Vector k-mer panel (human-subtracted, skipping chrEBV!)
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
                        if p.is_absolute() { p } else { base_dir.join(p) }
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

        // Collect sampled canonical k-mers from every taxon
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
                                        TAXON_SHARED_MYCOPLASMA => Some(MicrobialCategory::Mycoplasma),
                                        TAXON_SHARED_VIRUS => Some(MicrobialCategory::Virus),
                                        TAXON_SHARED_CROSS_SPECIES => Some(MicrobialCategory::CrossSpecies),
                                        TAXON_SHARED_BACTERIA => Some(MicrobialCategory::BacteriaOther),
                                        _ => None,
                                    }
                                };
                                if prev_cat == Some(*cat) {
                                    o.insert(cat.shared_taxon_code());
                                } else {
                                    o.insert(u16::MAX); // cross-category collision -> drop!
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

        // Subtract human GRCh38 k-mers (skipping chrEBV decoy so EBV stays intact!)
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

    // Build chrom directory records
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
    // Fill gnomAD & FP slice offsets per chrom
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

    // Write 12 sections matching Loris `.lann v1` exactly
    let empty: &[u8] = &[];
    let sections_data: [(u32, &[u8], u64); 12] = [
        (1, &pool.buf, pool.buf.len() as u64),
        (2, bytemuck::cast_slice(&chrom_recs), chrom_recs.len() as u64),
        (3, bytemuck::cast_slice(&gnomad_snps), gnomad_snps.len() as u64),
        (4, empty, 0), // RediSites (DNA has no RNA editing)
        (5, empty, 0), // Hotspots
        (6, bytemuck::cast_slice(&fp_snps), fp_snps.len() as u64),
        (7, bytemuck::cast_slice(&cell_lines), cell_lines.len() as u64),
        (8, &gt_blob, gt_blob.len() as u64),
        (9, empty, 0), // MaskedRegions
        (10, empty, 0), // SpliceFlanks
        (11, bytemuck::cast_slice(&microbial_taxa), microbial_taxa.len() as u64),
        (12, bytemuck::cast_slice(&microbial_kmers), microbial_kmers.len() as u64),
    ];

    let hdr_and_table = (96 + 12 * 32) as u64;
    let mut cursor = align_up(hdr_and_table, SECTION_ALIGN);
    let mut table = Vec::with_capacity(12);
    for &(tag, data, cnt) in &sections_data {
        table.push(AnnSectionEntry {
            tag,
            crc32: crc32fast::hash(data),
            byte_offset: cursor,
            byte_len: data.len() as u64,
            elem_count: cnt,
        });
        cursor = align_up(cursor + data.len() as u64, SECTION_ALIGN);
    }

    let mut flags = FLAG_HAS_SECTION_CRC32;
    if !cell_lines.is_empty() {
        flags |= FLAG_HAS_CELL_LINES;
    }
    if !microbial_kmers.is_empty() {
        flags |= FLAG_HAS_MICROBIAL;
    }

    let mut header = LannHeader {
        magic: LANN_MAGIC,
        format_version: ANN_VERSION,
        flags,
        section_count: 12,
        _pad0: 0,
        num_chroms: chrom_recs.len() as u32,
        num_gnomad_snps: gnomad_snps.len() as u32,
        num_redi_sites: 0,
        num_hotspots: 0,
        num_fp_snps: fp_snps.len() as u32,
        num_cell_lines: cell_lines.len() as u32,
        num_masked_regions: 0,
        num_splice_flanks: 0,
        gt_stride_bytes,
        header_crc32: 0,
        num_microbial_taxa: microbial_taxa.len() as u32,
        num_microbial_kmers: microbial_kmers.len() as u32,
        microbial_params: (k as u32) | ((stride_shift as u32) << 8),
        _reserved: [0; 6],
    };

    let mut h = crc32fast::Hasher::new();
    h.update(bytemuck::bytes_of(&header));
    h.update(bytemuck::cast_slice(&table));
    header.header_crc32 = h.finalize();

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let f = File::create(out_path).map_err(|e| DrongoError::io_path(out_path, e))?;
    let mut w = BufWriter::new(f);
    w.write_all(bytemuck::bytes_of(&header))?;
    w.write_all(bytemuck::cast_slice(&table))?;
    let mut written = hdr_and_table;
    let zeros = [0u8; SECTION_ALIGN as usize];
    for (entry, &(_, data, _)) in table.iter().zip(&sections_data) {
        if entry.byte_offset > written {
            w.write_all(&zeros[..(entry.byte_offset - written) as usize])?;
            written = entry.byte_offset;
        }
        w.write_all(data)?;
        written += data.len() as u64;
    }
    if cursor > written {
        w.write_all(&zeros[..(cursor - written) as usize])?;
        written = cursor;
    }
    w.flush()?;

    Ok(BuildDbStats {
        file_size_bytes: written,
        num_chroms: chrom_recs.len() as u32,
        num_gnomad_snps: gnomad_snps.len() as u32,
        num_fp_snps: fp_snps.len() as u32,
        num_cell_lines: cell_lines.len() as u32,
        num_microbial_taxa: microbial_taxa.len() as u32,
        num_microbial_kmers: microbial_kmers.len() as u32,
        num_microbial_subtracted_human: subtracted_human,
    })
}

/// Silence unused import warning if FxHashSet isn't needed elsewhere in this file.
#[allow(dead_code)]
fn _keep_hashset(_: FxHashSet<u64>) {}
