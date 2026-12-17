//! Automatic Wave-0 3'-adapter / 2-color NovaSeq poly-G / paired-end dovetail detection
//! and zero-allocation streaming trimming powered by [`genomics_core::adapter`] with
//! [`AdapterConfig::chromatin()`] (`min_trimmed_len = 20`, 14-bp dovetail probes).

pub use genomics_core::adapter::{
    compute_paired_trim, compute_single_trim, find_3p_adapter_pos, AdapterConfig, AdapterProfile,
    PairTrimResult, SingleTrimResult, KNOWN_3P_ADAPTERS, MAX_WAVE0_PROBE,
};

use crate::io::{PairedQualChunk, QualFastqChunk};

/// Default chromatin adapter profile (`min_trimmed_len = 20`, 14-bp dovetail probes).
#[inline]
pub fn chromatin_default_profile() -> AdapterProfile {
    AdapterProfile::with_config(AdapterConfig::chromatin())
}

/// Exact PE read-through dovetail detector using [`AdapterConfig::chromatin()`].
#[inline]
pub fn find_pe_dovetail_len(r1: &[u8], r2: &[u8]) -> Option<usize> {
    genomics_core::adapter::find_pe_dovetail_len_with_config(r1, r2, &AdapterConfig::chromatin())
}

/// Detect and return trimmed length for a 2-color poly-G tail using [`AdapterConfig::chromatin()`].
#[inline]
pub fn trim_polyg_3p_len(seq: &[u8]) -> Option<usize> {
    genomics_core::adapter::trim_polyg_3p_len_with_config(seq, &AdapterConfig::chromatin())
}

/// Deterministically probe Wave-0 paired-end chunks with [`AdapterConfig::chromatin()`].
pub fn probe_adapter_profile_paired(chunks: &[PairedQualChunk]) -> AdapterProfile {
    genomics_core::adapter::probe_adapter_profile_paired(chunks, AdapterConfig::chromatin())
}

/// Deterministically probe Wave-0 single-end chunks with [`AdapterConfig::chromatin()`].
pub fn probe_adapter_profile_single(chunks: &[QualFastqChunk]) -> AdapterProfile {
    genomics_core::adapter::probe_adapter_profile_single(chunks, AdapterConfig::chromatin())
}
