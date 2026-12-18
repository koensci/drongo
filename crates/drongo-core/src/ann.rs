//! Unified zero-copy companion annotation DB reader & builder powered by
//! [`genomics_anno::ann::MmapAnn`] and [`genomics_anno::build::build_gann_from_files`]:
//! - Emits canonical **`.gann v1` (`GENANN01`)** databases by default (`drongo build-db`).
//! - Transparently reads canonical `.gann v1` (`GENANN01`) as well as legacy Loris `.lann v1`
//!   (`LORISAN1`) and Spurfowl `.sann v1` (`SPURAN01`) files via [`MmapAnn::open`].
//! - Provides Drongo's `.didx` coordinate binding & REF-base spot-check helper ([`bind_ann_to_didx`]).

pub use genomics_anno::ann::{
    compute_gann_header_crc32, compute_lann_header_crc32, compute_sann_header_crc32,
    pack_microbial_entry, unpack_microbial_kmer, unpack_microbial_taxon, write_gann, write_lann,
    write_sann, AnnDbKind, AnnFormat, AnnSectionEntry, AnnSummary, CellLineGenotype,
    CellLineRecord, FpSnpRecord, GannBuffers, GannChromRecord, GannHeader, GannSectionTag,
    GnomadIndelRecord, GnomadSnpRecord, HotspotRecord, LannBuffers, LannChromRecord, LannHeader, LannSectionTag,
    MaskedRegionKind, MaskedRegionRecord, MicrobialCategory, MicrobialTaxonRecord, MmapAnn,
    PonSiteRecord, RediSiteRecord, SannBuffers, SannChromRecord, SannHeader, SannSectionTag,
    SpliceFlankRecord, StrRef, ANN_VERSION, CELLLINE_FLAG_MSI_HIGH, CELLLINE_SEX_MASK,
    CELLLINE_SEX_UNKNOWN, CELLLINE_SEX_XX, CELLLINE_SEX_XY, FLAG_HAS_CELL_LINES,
    FLAG_HAS_SECTION_CRC32, FP_FLAG_3P_ENRICHED, FP_FLAG_CHRX, GANN_FLAG_HAS_MICROBIAL,
    GANN_FLAG_HAS_PON, GANN_FLAG_HAS_REDI_SITES, GANN_FLAG_HAS_SPLICE_FLANKS, GANN_MAGIC,
    GNOMAD_FLAG_COMMON_BAF, GNOMAD_FLAG_INDEL_ANCHOR, GNOMAD_FLAG_POP_BALANCED,
    HOTSPOT_FLAG_CANCER_HOTSPOT, HOTSPOT_FLAG_CIVIC, HOTSPOT_FLAG_CLINVAR_PATH,
    HOTSPOT_FLAG_CUSTOM, HOTSPOT_FLAG_INDEL, HOTSPOT_FLAG_TSG_NMD_RESCUE,
    LANN_FLAG_HAS_MICROBIAL, LANN_FLAG_HAS_SPLICE_FLANKS, LANN_MAGIC, MICROBIAL_TAXON_BITS,
    MICROBIAL_TAXON_MASK, SANN_FLAG_HAS_MICROBIAL, SANN_FLAG_HAS_PON, SANN_MAGIC, SECTION_ALIGN,
    TAXON_SHARED_BACTERIA, TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};
pub use genomics_anno::build::{
    build_gann_from_files, build_gann_from_files_with_hooks, BuildGannConfig, BuildGannHooks,
    BuildGannStats, RawSpliceFlank, DEFAULT_MICROBIAL_K, DEFAULT_MICROBIAL_STRIDE_SHIFT,
};
pub use genomics_core::seq::{
    for_each_sampled_canonical_kmer as for_each_sampled_kmer, is_informative_kmer,
};

use crate::Result;
use drongo_index::seq::decode_base_2bit;
use drongo_index::MmapDidx;
use rustc_hash::FxHashMap;

/// Default [`BuildGannConfig`] tuned for `drongo build-db`:
/// `min_gnomad_af = 1e-3`, `microbial_stride_shift = 2` (25% k-mer density for short CUT&RUN reads),
/// and `include_builtin_grch38_masks = false` (Drongo applies its built-in masks at runtime).
pub fn drongo_build_gann_config() -> BuildGannConfig {
    BuildGannConfig {
        min_gnomad_af: 1e-3,
        common_baf_min_af: 0.01,
        microbial_k: 25,
        microbial_stride_shift: 2,
        include_builtin_grch38_masks: false,
        ..BuildGannConfig::default()
    }
}

/// Binding between `.gann`/`.lann`/`.sann` chromosome IDs and `.didx` chromosome IDs,
/// with REF-base spot-check.
#[derive(Clone, Debug)]
pub struct AnnBinding {
    pub ann_to_didx_chrom: Vec<Option<u32>>,
    pub ref_sites_checked: usize,
    pub ref_sites_mismatched: usize,
}

/// Bind an open `.gann`/`.lann`/`.sann` DB to `.didx` by bare-canonical chromosome names
/// and spot-check REF bases.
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
