//! Flat-buffer recycled streaming FASTQ reader re-exported from [`genomics_core::io::fastq`]
//! (persistent 2-thread parallel R1+R2 gzip decompression without per-wave OS thread spawns),
//! retaining Drongo's `DEFAULT_CHUNK_SIZE = 8_192` so Wave-0 `24,576`-pair adapter profiling
//! and chunk boundaries remain bit-for-bit identical across releases.

pub use genomics_core::io::fastq::{
    split_lane_paths, FastqReader, PairedFastqReader, PairedQualChunk, QualFastqChunk,
};

/// Default records/pairs per parallel chunk (`3 × 8,192 = 24,576` Wave-0 adapter probe).
pub const DEFAULT_CHUNK_SIZE: usize = 8_192;
