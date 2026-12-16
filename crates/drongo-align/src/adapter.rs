//! Automatic Wave-0 3'-adapter / 2-color NovaSeq poly-G / paired-end dovetail detection
//! and zero-allocation streaming trimming (adapted from Spurfowl for ATAC/CUT&RUN/ChIP).

use crate::io::{PairedQualChunk, QualFastqChunk};
use drongo_index::seq::{base_to_2bit, complement_base, ASCII_NORM};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Maximum fragments deterministically probed during Wave-0 (`-t 1 == -t 16` bit-identical).
pub const MAX_WAVE0_PROBE: usize = 24_576;
/// Minimum surviving biological read length after trimming (bp; 20 bp preserves short TF CUT&RUN footprints).
pub const MIN_TRIMMED_LEN: usize = 20;
/// Minimum exact paired-end dovetail overlap length (bp) to prove read-through.
pub const MIN_PE_DOVETAIL_OV: usize = 20;
/// Minimum 3' poly-G tail length (bp) for 2-color NovaSeq/NextSeq trimming.
pub const MIN_POLYG_LEN: usize = 8;
const MIN_CUSTOM_ADAPTER_COUNT: u64 = 10;

/// Built-in universal 3' sequencing adapter prefixes.
pub const KNOWN_3P_ADAPTERS: &[&[u8]] = &[
    b"CTGTCTCTTATAC",  // Illumina Nextera / Tn5 transposase (ATAC / CUT&Tag)
    b"AGATCGGAAGAGC",  // Illumina TruSeq / Universal (CUT&RUN / ChIP)
    b"TGGAATTCTCGGG",  // Illumina Small RNA
    b"AAGTCGGAGGCCA",  // BGI / MGI DNBSEQ R1
    b"AAGTCGGATCGTAG", // BGI / MGI DNBSEQ R2
];

#[derive(Clone, Debug)]
struct CompiledAdapter {
    finder: memchr::memmem::Finder<'static>,
    full: Vec<u8>,
    check_short_stubs: bool,
}

#[derive(Clone, Debug, Default)]
pub struct AdapterProfile {
    pub probed_fragments: u64,
    pub adapter_hit_fragments: u64,
    pub dovetail_fragments: u64,
    pub polyg_fragments: u64,
    pub adapter_pct: f64,
    pub polyg_pct: f64,
    pub active_known_adapters: Vec<usize>,
    pub detected_r1_adapter: Option<Vec<u8>>,
    pub detected_r2_adapter: Option<Vec<u8>>,
    r1_finders: Vec<CompiledAdapter>,
    r2_finders: Vec<CompiledAdapter>,
}

#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub struct PairTrimResult {
    pub r1_len: usize,
    pub r2_len: usize,
    pub trimmed_dovetail: bool,
    pub trimmed_adapter: bool,
    pub trimmed_polyg: bool,
}

#[inline]
fn encode_12mer(s: &[u8]) -> Option<u32> {
    if s.len() < 12 {
        return None;
    }
    let mut v = 0u32;
    for &b in &s[..12] {
        let c = base_to_2bit(b);
        if c >= 4 {
            return None;
        }
        v = (v << 2) | (c as u32);
    }
    Some(v)
}

fn decode_12mer(v: u32) -> Vec<u8> {
    const LUT: [u8; 4] = *b"ACGT";
    let mut out = Vec::with_capacity(12);
    for shift in (0..12).rev() {
        out.push(LUT[((v >> (2 * shift)) & 3) as usize]);
    }
    out
}

fn is_homopolymer_or_low_complex_12mer(v: u32) -> bool {
    let mut cnt = [0u8; 4];
    for i in 0..12 {
        cnt[((v >> (2 * i)) & 3) as usize] += 1;
    }
    cnt.iter().any(|&c| c >= 10)
}

/// Exact PE read-through dovetail detector: returns fragment length `ov` when `r1[..ov] == revcomp(r2[..ov])`
/// with `>= 92%` identity (removing 1–120+ bp read-through adapter stubs on short ATAC/CUT&RUN fragments).
#[inline]
pub fn find_pe_dovetail_len(r1: &[u8], r2: &[u8]) -> Option<usize> {
    let l1 = r1.len();
    let l2 = r2.len();
    let max_len = l1.max(l2);
    if l1 < MIN_PE_DOVETAIL_OV + 1 || l2 < MIN_PE_DOVETAIL_OV + 1 {
        return None;
    }
    let r2_upper_buf: Option<Vec<u8>> = if r2.iter().any(|&b| b >= b'a') {
        Some(r2.iter().map(|&b| ASCII_NORM[b as usize]).collect())
    } else {
        None
    };
    let r2_scan: &[u8] = r2_upper_buf.as_deref().unwrap_or(r2);
    let probe_len = 14usize.min(l1.min(l2));
    if probe_len < 12 {
        return None;
    }
    let max_pos = l2.saturating_sub(probe_len);
    let probe_offsets: [usize; 2] = [3, 14];
    let mut rc_probe = [0u8; 16];

    for &p_off in &probe_offsets {
        if p_off + probe_len > l1 {
            continue;
        }
        let mut has_n = false;
        for j in 0..probe_len {
            let nb = complement_base(r1[p_off + probe_len - 1 - j]);
            if nb == b'N' {
                has_n = true;
                break;
            }
            rc_probe[j] = nb;
        }
        if has_n {
            continue;
        }
        let b0 = rc_probe[0];
        let bmid = rc_probe[probe_len / 2];
        let blast = rc_probe[probe_len - 1];
        let mut cursor = 0usize;
        let mut hits_checked = 0usize;
        while cursor <= max_pos && hits_checked < 3 {
            let Some(rel) = memchr::memchr(b0, &r2_scan[cursor..=max_pos]) else {
                break;
            };
            let pos = cursor + rel;
            cursor = pos + 1;
            if r2_scan[pos + probe_len - 1] != blast
                || r2_scan[pos + probe_len / 2] != bmid
                || r2_scan[pos..pos + probe_len] != rc_probe[..probe_len]
            {
                continue;
            }
            hits_checked += 1;
            let ov = pos + p_off + probe_len;
            if ov < MIN_PE_DOVETAIL_OV || ov >= max_len || ov > l1.min(l2) {
                continue;
            }
            let max_mm = (ov / 12).max(1);
            let mut mm = 0usize;
            let mut valid = 0usize;
            for i in 0..ov {
                let b1 = ASCII_NORM[r1[i] as usize];
                let b2 = complement_base(r2[ov - 1 - i]);
                if b1 == b'N' || b2 == b'N' {
                    continue;
                }
                valid += 1;
                if b1 != b2 {
                    mm += 1;
                    if mm > max_mm {
                        break;
                    }
                }
            }
            if mm <= max_mm && valid >= (ov * 85) / 100 {
                let edge_n = 8usize.min(ov);
                let mut edge_match = 0usize;
                for k in 0..edge_n {
                    let i = ov - 1 - k;
                    let b1 = ASCII_NORM[r1[i] as usize];
                    let b2 = complement_base(r2[ov - 1 - i]);
                    if b1 != b'N' && b1 == b2 {
                        edge_match += 1;
                    }
                }
                if edge_match >= 6 {
                    return Some(ov);
                }
            }
        }
    }
    None
}

#[inline]
pub fn trim_polyg_3p_len(seq: &[u8]) -> Option<usize> {
    let n = seq.len();
    if n < MIN_TRIMMED_LEN + MIN_POLYG_LEN {
        return None;
    }
    let mut last4_g = 0u8;
    for &b in &seq[n - 4..] {
        if b == b'G' || b == b'g' {
            last4_g += 1;
        }
    }
    if last4_g < 3 {
        return None;
    }
    let mut g_cnt = 0usize;
    let mut best_trim: Option<usize> = None;
    let mut non_g_run = 0usize;
    for i in (0..n).rev() {
        let is_g = seq[i] == b'G' || seq[i] == b'g';
        if is_g {
            g_cnt += 1;
            non_g_run = 0;
            let tail_len = n - i;
            if tail_len >= MIN_POLYG_LEN && g_cnt * 100 >= tail_len * 85 {
                best_trim = Some(i);
            }
        } else {
            non_g_run += 1;
            if non_g_run >= 2 {
                break;
            }
        }
    }
    best_trim.map(|t| t.max(MIN_TRIMMED_LEN)).filter(|&t| t < n)
}

#[inline]
pub fn find_3p_adapter_pos(
    seq: &[u8],
    is_r2: bool,
    profile: &AdapterProfile,
    allow_short_stubs: bool,
) -> Option<usize> {
    let n = seq.len();
    if n < MIN_TRIMMED_LEN + 5 {
        return None;
    }
    let finders = if is_r2 {
        &profile.r2_finders
    } else {
        &profile.r1_finders
    };
    if finders.is_empty() && profile.probed_fragments > 0 {
        return None;
    }
    let raw_search = &seq[MIN_TRIMMED_LEN..];
    let upper_buf: Option<Vec<u8>> = if raw_search.iter().any(|&b| b >= b'a') {
        Some(raw_search.iter().map(|&b| ASCII_NORM[b as usize]).collect())
    } else {
        None
    };
    let search_slice: &[u8] = upper_buf.as_deref().unwrap_or(raw_search);
    let mut best: Option<usize> = None;

    if !finders.is_empty() {
        for ca in finders {
            let adp = &ca.full;
            let mut found_seed_match = false;
            for rel in ca.finder.find_iter(search_slice) {
                let pos = MIN_TRIMMED_LEN + rel;
                let chk = adp.len().min(n - pos);
                let mut matches = 0usize;
                for k in 0..chk {
                    if ASCII_NORM[seq[pos + k] as usize] == adp[k] {
                        matches += 1;
                    }
                }
                if matches * 100 >= chk * 85 {
                    best = Some(best.map_or(pos, |b| b.min(pos)));
                    found_seed_match = true;
                    break;
                }
            }
            if !found_seed_match && allow_short_stubs && ca.check_short_stubs {
                for stub_len in (5..=8).rev() {
                    if n >= MIN_TRIMMED_LEN + stub_len
                        && seq[n - stub_len..].eq_ignore_ascii_case(&adp[..stub_len])
                    {
                        let pos = n - stub_len;
                        best = Some(best.map_or(pos, |b| b.min(pos)));
                        break;
                    }
                }
            }
        }
        return best;
    }

    if profile.probed_fragments == 0 {
        for &adp in KNOWN_3P_ADAPTERS {
            let seed = &adp[..9.min(adp.len())];
            if let Some(rel) = memchr::memmem::find(search_slice, seed) {
                let pos = MIN_TRIMMED_LEN + rel;
                let chk = adp.len().min(n - pos);
                let mut matches = 0usize;
                for k in 0..chk {
                    if ASCII_NORM[seq[pos + k] as usize] == adp[k] {
                        matches += 1;
                    }
                }
                if matches * 100 >= chk * 85 {
                    best = Some(best.map_or(pos, |b| b.min(pos)));
                }
            }
        }
    }
    best
}

pub fn probe_adapter_profile_paired(chunks: &[PairedQualChunk]) -> AdapterProfile {
    let mut prof = AdapterProfile::default();
    let mut known_hits = [0u64; KNOWN_3P_ADAPTERS.len()];
    let mut custom_r1: FxHashMap<u32, u64> = FxHashMap::default();
    let mut custom_r2: FxHashMap<u32, u64> = FxHashMap::default();

    'outer: for ch in chunks {
        for i in 0..ch.len() {
            if prof.probed_fragments >= MAX_WAVE0_PROBE as u64 {
                break 'outer;
            }
            prof.probed_fragments += 1;
            let s1 = ch.r1.seq(i);
            let s2 = ch.r2.seq(i);
            let mut saw_adp = false;
            if let Some(ov) = find_pe_dovetail_len(s1, s2) {
                prof.dovetail_fragments += 1;
                saw_adp = true;
                if ov + 12 <= s1.len() {
                    if let Some(k1) = encode_12mer(&s1[ov..ov + 12]) {
                        if !is_homopolymer_or_low_complex_12mer(k1) {
                            *custom_r1.entry(k1).or_insert(0) += 1;
                        }
                    }
                }
                if ov + 12 <= s2.len() {
                    if let Some(k2) = encode_12mer(&s2[ov..ov + 12]) {
                        if !is_homopolymer_or_low_complex_12mer(k2) {
                            *custom_r2.entry(k2).or_insert(0) += 1;
                        }
                    }
                }
            }
            let u1: SmallVec<[u8; 256]> = s1.iter().map(|b| b.to_ascii_uppercase()).collect();
            let u2: SmallVec<[u8; 256]> = s2.iter().map(|b| b.to_ascii_uppercase()).collect();
            for (ai, &adp) in KNOWN_3P_ADAPTERS.iter().enumerate() {
                let seed = &adp[..9];
                let hit1 = u1.len() >= MIN_TRIMMED_LEN + 9
                    && memchr::memmem::find(&u1[MIN_TRIMMED_LEN..], seed).is_some();
                let hit2 = u2.len() >= MIN_TRIMMED_LEN + 9
                    && memchr::memmem::find(&u2[MIN_TRIMMED_LEN..], seed).is_some();
                if hit1 || hit2 {
                    known_hits[ai] += 1;
                    saw_adp = true;
                }
            }
            if saw_adp {
                prof.adapter_hit_fragments += 1;
            }
            if trim_polyg_3p_len(&u1).is_some() || trim_polyg_3p_len(&u2).is_some() {
                prof.polyg_fragments += 1;
            }
        }
    }
    finalize_adapter_profile(&mut prof, &known_hits, &custom_r1, &custom_r2);
    prof
}

pub fn probe_adapter_profile_single(chunks: &[QualFastqChunk]) -> AdapterProfile {
    let mut prof = AdapterProfile::default();
    let mut known_hits = [0u64; KNOWN_3P_ADAPTERS.len()];
    let empty: FxHashMap<u32, u64> = FxHashMap::default();
    'outer: for ch in chunks {
        for i in 0..ch.len() {
            if prof.probed_fragments >= MAX_WAVE0_PROBE as u64 {
                break 'outer;
            }
            prof.probed_fragments += 1;
            let s = ch.seq(i);
            let u: SmallVec<[u8; 256]> = s.iter().map(|b| b.to_ascii_uppercase()).collect();
            let mut saw_adp = false;
            if u.len() >= MIN_TRIMMED_LEN + 9 {
                for (ai, &adp) in KNOWN_3P_ADAPTERS.iter().enumerate() {
                    if memchr::memmem::find(&u[MIN_TRIMMED_LEN..], &adp[..9]).is_some() {
                        known_hits[ai] += 1;
                        saw_adp = true;
                    }
                }
            }
            if saw_adp {
                prof.adapter_hit_fragments += 1;
            }
            if trim_polyg_3p_len(&u).is_some() {
                prof.polyg_fragments += 1;
            }
        }
    }
    finalize_adapter_profile(&mut prof, &known_hits, &empty, &empty);
    prof
}

fn finalize_adapter_profile(
    prof: &mut AdapterProfile,
    known_hits: &[u64; KNOWN_3P_ADAPTERS.len()],
    custom_r1: &FxHashMap<u32, u64>,
    custom_r2: &FxHashMap<u32, u64>,
) {
    let denom = prof.probed_fragments.max(1) as f64;
    prof.adapter_pct = 100.0 * (prof.adapter_hit_fragments as f64) / denom;
    prof.polyg_pct = 100.0 * (prof.polyg_fragments as f64) / denom;
    let min_known = (prof.probed_fragments / 400).max(5);
    for (ai, &cnt) in known_hits.iter().enumerate() {
        if cnt >= min_known {
            prof.active_known_adapters.push(ai);
        }
    }
    let pick_consensus = |map: &FxHashMap<u32, u64>| -> Option<Vec<u8>> {
        let mut best: Option<(u32, u64)> = None;
        for (&k, &cnt) in map {
            if cnt < MIN_CUSTOM_ADAPTER_COUNT {
                continue;
            }
            if best.is_none_or(|(bk, bc)| cnt > bc || (cnt == bc && k < bk)) {
                best = Some((k, cnt));
            }
        }
        best.map(|(k, _)| decode_12mer(k))
    };
    prof.detected_r1_adapter = pick_consensus(custom_r1);
    prof.detected_r2_adapter = pick_consensus(custom_r2);

    fn push_unique(out: &mut Vec<CompiledAdapter>, adp: &[u8], check_stubs: bool) {
        if adp.len() < 9 {
            return;
        }
        let seed = &adp[..9];
        if out.iter().any(|x| x.full.starts_with(seed)) {
            return;
        }
        out.push(CompiledAdapter {
            finder: memchr::memmem::Finder::new(seed).into_owned(),
            full: adp.to_vec(),
            check_short_stubs: check_stubs,
        });
    }
    let build_list = |custom: Option<&[u8]>| -> Vec<CompiledAdapter> {
        let mut out = Vec::new();
        for &ai in &prof.active_known_adapters {
            push_unique(&mut out, KNOWN_3P_ADAPTERS[ai], true);
        }
        if let Some(c) = custom {
            push_unique(&mut out, c, true);
        }
        if out.is_empty() {
            push_unique(&mut out, KNOWN_3P_ADAPTERS[0], false);
            push_unique(&mut out, KNOWN_3P_ADAPTERS[1], false);
        }
        out
    };
    prof.r1_finders = build_list(prof.detected_r1_adapter.as_deref());
    prof.r2_finders = build_list(prof.detected_r2_adapter.as_deref());
}

#[inline]
pub fn compute_paired_trim(r1: &[u8], r2: &[u8], profile: &AdapterProfile) -> PairTrimResult {
    let mut res = PairTrimResult {
        r1_len: r1.len(),
        r2_len: r2.len(),
        trimmed_dovetail: false,
        trimmed_adapter: false,
        trimmed_polyg: false,
    };
    if let Some(ov) = find_pe_dovetail_len(r1, r2) {
        res.r1_len = res.r1_len.min(ov);
        res.r2_len = res.r2_len.min(ov);
        res.trimmed_dovetail = true;
    }
    if let Some(t1) = trim_polyg_3p_len(&r1[..res.r1_len]) {
        res.r1_len = t1;
        res.trimmed_polyg = true;
    }
    if let Some(t2) = trim_polyg_3p_len(&r2[..res.r2_len]) {
        res.r2_len = t2;
        res.trimmed_polyg = true;
    }
    let allow_stubs = !res.trimmed_dovetail;
    if let Some(p1) = find_3p_adapter_pos(&r1[..res.r1_len], false, profile, allow_stubs) {
        if p1 < res.r1_len {
            res.r1_len = p1;
            res.trimmed_adapter = true;
        }
    }
    if let Some(p2) = find_3p_adapter_pos(&r2[..res.r2_len], true, profile, allow_stubs) {
        if p2 < res.r2_len {
            res.r2_len = p2;
            res.trimmed_adapter = true;
        }
    }
    res
}

#[inline]
pub fn compute_single_trim(r1: &[u8], profile: &AdapterProfile) -> (usize, bool, bool) {
    let mut len = r1.len();
    let mut polyg = false;
    let mut adp = false;
    if let Some(t) = trim_polyg_3p_len(&r1[..len]) {
        len = t;
        polyg = true;
    }
    if let Some(p) = find_3p_adapter_pos(&r1[..len], false, profile, true) {
        if p < len {
            len = p;
            adp = true;
        }
    }
    (len, adp, polyg)
}
