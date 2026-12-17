//! `drongo-index`: Whole-genome memory-mapped `.didx v1` minimizer index, 2-bit packed genome
//! with `BlockHasN` + `NRuns`, TSS/blacklist/CNV-bin/STR-locus/regulatory-hotspot metadata,
//! and low-RAM partitioned streaming builder.

#![forbid(unsafe_code)]

pub mod build;
pub mod error;
pub mod format;
pub mod metadata;
pub mod seq;

pub use build::{build_didx_from_files, IndexBuildConfig, IndexBuildStats};
pub use error::{IndexError, Result};
pub use format::{
    CnvBinRecord, DidxChromRecord, DidxHeader, DidxLookupView, DidxSectionTag, IntervalRecord,
    KeyLoWidth, MinimizerHits, MmapDidx, NRunRecord, RegHotspotRecord, SectionEntry,
    StrLocusRecord, StrRef, TssRecord, CHROM_FLAG_ALT_OR_UNPLACED, CHROM_FLAG_AUTOSOME,
    CHROM_FLAG_CHRM, CHROM_FLAG_CHRX, CHROM_FLAG_CHRY, CHROM_FLAG_SPIKEIN, DIDX_MAGIC,
    DIDX_VERSION,
};
