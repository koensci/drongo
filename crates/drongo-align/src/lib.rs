//! `drongo-align`: Pure-Rust, zero-BAM single-pass paired-end chromatin aligner
//! (Wave-0 adapter/poly-G/dovetail trimming, minimizer seeding + PE clustering,
//! 2-bit XOR + `i16` Kogge-Stone banded Gotoh, MAPQ, 256-way sharded unclipped-5' dedup).

#![deny(unsafe_code)]

pub mod adapter;
pub mod dedup;
pub mod gotoh;
pub mod io;
pub mod mapper;

pub use adapter::{
    compute_paired_trim, compute_single_trim, probe_adapter_profile_paired,
    probe_adapter_profile_single, AdapterProfile, PairTrimResult,
};
pub use dedup::{
    extract_umi_hash, paired_fragment_key, single_fragment_key, sum_base_qual, DedupDecision,
    FragmentDeduper, LibraryComplexity, Tn5ShiftMode, UmiMode, UniqueFragment,
};
pub use gotoh::{compute_mapq, AlignConfig, CigarOp};
pub use io::{FastqReader, PairedFastqReader, PairedQualChunk, QualFastqChunk, DEFAULT_CHUNK_SIZE};
pub use mapper::{
    align_paired_reads, align_single_read, AlignScratch, CircularDiscordantPair,
    PairedAlignOutcome, ReadAlignment, SingleAlignOutcome,
};

use std::path::PathBuf;
use thiserror::Error;

pub type Result<T> = std::result::Result<T, AlignError>;

#[derive(Debug, Error)]
pub enum AlignError {
    #[error("index error: {0}")]
    Index(#[from] drongo_index::IndexError),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("I/O error at {path}: {source}")]
    IoPath {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("invalid parameter: {0}")]
    InvalidParam(String),

    #[error("FASTQ parse error: {0}")]
    Parse(String),
}

impl AlignError {
    pub fn io_path(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Self::IoPath {
            path: path.into(),
            source,
        }
    }
}

/// Supported chromatin / DNA assay presets.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum AssayPreset {
    #[default]
    Atac,
    CutRun,
    CutTag,
    Chip,
    Wgs,
}

impl AssayPreset {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "atac" | "atac-seq" | "atacseq" => Some(Self::Atac),
            "cutrun" | "cut&run" | "cut-run" | "cutandrun" => Some(Self::CutRun),
            "cuttag" | "cut&tag" | "cut-tag" | "cutandtag" => Some(Self::CutTag),
            "chip" | "chip-seq" | "chipseq" => Some(Self::Chip),
            "wgs" | "dna" | "input" => Some(Self::Wgs),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Atac => "ATAC",
            Self::CutRun => "CUT&RUN",
            Self::CutTag => "CUT&Tag",
            Self::Chip => "ChIP",
            Self::Wgs => "WGS",
        }
    }

    /// Whether Tn5 `+4/-5` shift is enabled by default for this assay.
    pub const fn default_tn5_shift(self) -> bool {
        matches!(self, Self::Atac | Self::CutTag)
    }

    /// Default maximum concordant fragment insert size (bp).
    pub const fn default_max_insert(self) -> u32 {
        match self {
            Self::Atac => 2000,
            Self::CutRun => 700,
            Self::CutTag | Self::Chip | Self::Wgs => 1000,
        }
    }

    /// Default minimum trimmed read length (bp).
    pub const fn default_min_read_len(self) -> usize {
        match self {
            Self::Atac => 30,
            Self::CutRun | Self::CutTag | Self::Chip | Self::Wgs => 25,
        }
    }

    /// Default minimum MAPQ for retaining nuclear fragments.
    pub const fn default_min_mapq(self) -> u8 {
        match self {
            Self::Atac | Self::Chip => 30,
            Self::CutRun | Self::CutTag | Self::Wgs => 20,
        }
    }

    /// Whether spike-in track normalization should be auto-enabled when spike-in reads are present.
    pub const fn default_auto_spikein_norm(self) -> bool {
        matches!(self, Self::CutRun | Self::CutTag)
    }
}
