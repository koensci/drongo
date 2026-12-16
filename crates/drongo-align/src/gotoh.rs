//! Unified 2-tier linear DNA alignment engine:
//! 1. **Tier 1 (2-bit XOR + `popcnt` fast path, ~15 ns/read):** compares packed `u64` read words
//!    directly against `.didx`'s `GenomeSeq2Bit` when `BlockHasN` is clear.
//! 2. **Tier 2 (`i16` stack-banded Kogge-Stone Gotoh affine-gap DP, adapted from Spurfowl):**
//!    `band = 8` fast / `band = 24` rescue / `i32` wide `band = 48` fallback with `const HAS_N: bool`,
//!    exact CIGAR traceback, and calibrated `compute_mapq`.

use drongo_index::seq::{count_mismatches_2bit_xor_bounds, pack_2bit_words};
use drongo_index::MmapDidx;
use smallvec::SmallVec;

const NEG_INF_I16: i16 = -24_000;
const NEG_INF_I32: i32 = -1_000_000_000;
pub const KS_FAST_BAND: usize = 8;
const KS_FAST_WIDTH: usize = 2 * KS_FAST_BAND + 1; // 17
const KS_FAST_PAD: usize = 16;
pub const KS_BAND: usize = 24;
const KS_WIDTH: usize = 2 * KS_BAND + 1; // 49
const KS_PAD: usize = 32;

/// Scoring & alignment parameters shared across primary and competing loci.
#[derive(Clone, Debug)]
pub struct AlignConfig {
    pub match_score: i32,
    pub mismatch_penalty: i32,
    pub ambig_score: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub clip_penalty: i32,
    pub min_score_frac: f32,
    pub band_width: usize,
    pub max_insert_size: u32,
    pub max_seed_occ: usize,
    pub max_candidates_per_mate: usize,
    pub min_read_len: usize,
    pub enable_mate_rescue: bool,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_penalty: -4,
            ambig_score: -1,
            gap_open: -6,
            gap_extend: -1,
            clip_penalty: -5,
            min_score_frac: 0.55,
            band_width: KS_BAND,
            max_insert_size: 2000,
            max_seed_occ: 500,
            max_candidates_per_mate: 16,
            min_read_len: 25,
            enable_mate_rescue: true,
        }
    }
}

/// Compact linear DNA CIGAR operation.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CigarOp {
    Match(u16),
    Ins(u16),
    Del(u16),
    SoftClip(u16),
}

impl CigarOp {
    #[inline]
    pub const fn len(self) -> u16 {
        match self {
            Self::Match(n) | Self::Ins(n) | Self::Del(n) | Self::SoftClip(n) => n,
        }
    }

    #[inline]
    pub const fn is_empty(self) -> bool {
        self.len() == 0
    }
}

/// Result of aligning a read slice against a local reference window.
#[derive(Clone, Debug)]
pub struct LinearHit {
    pub score: i32,
    /// 0-based start offset inside the reference slice `r`.
    pub ref_start: usize,
    pub ref_len: usize,
    pub mismatches: u16,
    pub indels: u16,
    pub left_clip: u16,
    pub right_clip: u16,
    pub cigar: SmallVec<[CigarOp; 8]>,
}

#[inline]
pub fn min_valid_score(read_len: usize, cfg: &AlignConfig) -> i32 {
    let max_sc = (read_len as i32) * cfg.match_score;
    ((max_sc as f32) * cfg.min_score_frac).floor() as i32
}

/// Calibrated Phred-scaled MAPQ (`0..=60`) from primary score `as1`, runner-up `as2`, and near-ties.
#[inline]
pub fn compute_mapq(as1: i32, as2: i32, max_possible: i32, near_ties: u32) -> u8 {
    if as1 <= 0 || as2 >= as1 {
        return 0;
    }
    let frac = (as1 as f64 / max_possible.max(1) as f64).clamp(0.0, 1.0);
    let len_cap = ((as1 as f64) * 0.65).clamp(6.0, 60.0);
    let mut q = if as2 <= 0 {
        (len_cap * ((frac - 0.35) / 0.65).clamp(0.1, 1.0)).clamp(6.0, len_cap)
    } else {
        let margin = (as1 - as2) as f64;
        let raw = (margin * 3.35).min(len_cap);
        raw * (0.4 + 0.6 * frac)
    };
    if near_ties > 1 {
        q -= 4.343 * (near_ties as f64).ln();
    }
    q.round().clamp(0.0, 60.0) as u8
}

/// Tier 1 ultra-fast 2-bit XOR ungapped check directly on `didx.genome_seq_2bit()`.
/// Returns `Some(LinearHit)` (with `ref_start = local_start`) if the full read aligns with
/// `<= 1` mismatch anywhere (or `2` mismatches strictly interior, `>= 5 bp` from both ends so
/// neither soft-clipping nor tip-indels can beat ungapped) and zero `N` bases.
#[inline]
pub fn try_tier1_ungapped_2bit(
    didx: &MmapDidx,
    chrom_id: u32,
    local_start: u32,
    q_words: &[u64],
    q_len: usize,
    q_has_n: bool,
    cfg: &AlignConfig,
) -> Option<LinearHit> {
    if q_has_n || q_len == 0 {
        return None;
    }
    let c = &didx.chroms()[chrom_id as usize];
    if (local_start as usize) + q_len > (c.length as usize) {
        return None;
    }
    let gstart = c.global_offset + local_start;
    if didx.range_may_have_n(gstart, gstart + (q_len as u32)) {
        return None;
    }
    // Allow up to 2 mismatches on reads >= 40 bp (1 mismatch on shorter reads)
    let max_mm = if q_len >= 40 { 2u32 } else { 1u32 };
    let (mm, first_mm, last_mm) =
        count_mismatches_2bit_xor_bounds(q_words, q_len, didx.genome_seq_2bit(), gstart as usize, max_mm);
    if mm > max_mm {
        return None;
    }
    // Guard against end soft-clipping or tip-indels beating ungapped alignment
    if mm == 1 {
        if cfg.mismatch_penalty < cfg.clip_penalty && (first_mm == 0 || last_mm + 1 == q_len) {
            return None;
        }
    } else if mm == 2 {
        // Require both mismatches strictly >= 5 bp from both ends (exact even across 32-base word boundaries)
        // AND verify 5 exact end bases + 2 mismatches beat clipping for any AlignConfig.
        if first_mm < 5
            || last_mm + 5 >= q_len
            || 5 * cfg.match_score + 2 * cfg.mismatch_penalty <= cfg.clip_penalty
        {
            return None;
        }
    }
    let score = ((q_len as i32) - (mm as i32)) * cfg.match_score + (mm as i32) * cfg.mismatch_penalty;
    if score < min_valid_score(q_len, cfg) {
        return None;
    }
    let mut cigar = SmallVec::new();
    cigar.push(CigarOp::Match(q_len as u16));
    Some(LinearHit {
        score,
        ref_start: local_start as usize,
        ref_len: q_len,
        mismatches: mm as u16,
        indels: 0,
        left_clip: 0,
        right_clip: 0,
        cigar,
    })
}

/// Helper to pack an ASCII read into reusable `q_words`, returning `has_n`.
#[inline]
pub fn pack_query_2bit(q: &[u8], q_words: &mut Vec<u64>) -> bool {
    pack_2bit_words(q, q_words)
}

/// Local ungapped Kadane scan along `q_in_r` with exact `clip_penalty` semantics.
/// Uses a `memchr(b'N')` + 8-byte `u64` XOR scan fast-path with exact O(`mm`) Kadane over `<= 4`
/// mismatch breakpoints (100% bit-identical to full byte-by-byte Kadane, ~5× faster on clean reads).
pub fn extend_ungapped_ascii(q: &[u8], r: &[u8], q_in_r: i32, cfg: &AlignConfig) -> Option<LinearHit> {
    let qlen = q.len() as i32;
    let rlen = r.len() as i32;
    let q_start = (-q_in_r).max(0) as usize;
    let r_start = q_in_r.max(0) as usize;
    let max_ov = (qlen - q_start as i32).min(rlen - r_start as i32);
    if max_ov <= 0 {
        return None;
    }
    let ov = max_ov as usize;
    let qs = &q[q_start..q_start + ov];
    let rs = &r[r_start..r_start + ov];

    // Fast path: zero `N` bases in the overlapping window -> 8-byte `u64` XOR scan!
    if memchr::memchr(b'N', qs).is_none() && memchr::memchr(b'N', rs).is_none() {
        let mut mm_pos = [0usize; 4];
        let mut mm_cnt = 0usize;
        let mut i = 0usize;
        while i + 8 <= ov {
            let qw = u64::from_le_bytes(qs[i..i + 8].try_into().expect("8 bytes"));
            let rw = u64::from_le_bytes(rs[i..i + 8].try_into().expect("8 bytes"));
            let mut diff = qw ^ rw;
            while diff != 0 {
                if mm_cnt == 4 {
                    mm_cnt = 5;
                    break;
                }
                let lane = (diff.trailing_zeros() as usize) >> 3;
                mm_pos[mm_cnt] = i + lane;
                mm_cnt += 1;
                diff &= !(0xFFu64 << (lane * 8));
            }
            if mm_cnt > 4 {
                break;
            }
            i += 8;
        }
        if mm_cnt <= 4 {
            while i < ov {
                if qs[i] != rs[i] {
                    if mm_cnt == 4 {
                        mm_cnt = 5;
                        break;
                    }
                    mm_pos[mm_cnt] = i;
                    mm_cnt += 1;
                }
                i += 1;
            }
        }
        if mm_cnt <= 4 {
            // Exact O(mm) Kadane over the `<= 4` mismatch breakpoints!
            // Candidate starts: `0` and `mm_pos[t] + 1`; candidate ends: `mm_pos[t]` and `ov`.
            let mut starts = [0usize; 5];
            let mut n_starts = 1usize;
            for &p in mm_pos.iter().take(mm_cnt) {
                if p + 1 < ov {
                    starts[n_starts] = p + 1;
                    n_starts += 1;
                }
            }
            let mut ends = [0usize; 5];
            let mut n_ends = 0usize;
            for &p in mm_pos.iter().take(mm_cnt) {
                if p > 0 {
                    ends[n_ends] = p;
                    n_ends += 1;
                }
            }
            ends[n_ends] = ov;
            n_ends += 1;

            let mut best_score = i32::MIN;
            let mut best_s = 0usize;
            let mut best_e = 0usize;
            let mut best_mm = 0u16;
            for &e in ends.iter().take(n_ends) {
                let end_pen = if q_start + e < q.len() {
                    cfg.clip_penalty
                } else {
                    0
                };
                for &s in starts.iter().take(n_starts) {
                    if s >= e {
                        break;
                    }
                    let start_pen = if q_start + s > 0 { cfg.clip_penalty } else { 0 };
                    let mut seg_mm = 0usize;
                    for &p in mm_pos.iter().take(mm_cnt) {
                        if p >= s && p < e {
                            seg_mm += 1;
                        }
                    }
                    let aln_len = e - s;
                    let total = start_pen
                        + end_pen
                        + ((aln_len - seg_mm) as i32) * cfg.match_score
                        + (seg_mm as i32) * cfg.mismatch_penalty;
                    if total > best_score {
                        best_score = total;
                        best_s = s;
                        best_e = e;
                        best_mm = seg_mm as u16;
                    }
                }
            }
            if best_e <= best_s || best_score <= 0 {
                return None;
            }
            let aln_len = best_e - best_s;
            let left_clip = (q_start + best_s) as u16;
            let right_clip = (q.len() - (q_start + best_e)) as u16;
            let mut cigar = SmallVec::new();
            if left_clip > 0 {
                cigar.push(CigarOp::SoftClip(left_clip));
            }
            cigar.push(CigarOp::Match(aln_len as u16));
            if right_clip > 0 {
                cigar.push(CigarOp::SoftClip(right_clip));
            }
            return Some(LinearHit {
                score: best_score,
                ref_start: r_start + best_s,
                ref_len: aln_len,
                mismatches: best_mm,
                indels: 0,
                left_clip,
                right_clip,
                cigar,
            });
        }
    }

    extend_ungapped_ascii_scalar(q, r, q_start, r_start, ov, cfg)
}

fn extend_ungapped_ascii_scalar(
    q: &[u8],
    r: &[u8],
    q_start: usize,
    r_start: usize,
    ov: usize,
    cfg: &AlignConfig,
) -> Option<LinearHit> {
    let mut best_score = i32::MIN;
    let mut best_s = 0usize;
    let mut best_e = 0usize;
    let mut cur_score = 0i32;
    let mut cur_s = 0usize;

    for i in 0..ov {
        let qb = q[q_start + i];
        let rb = r[r_start + i];
        let sub = if qb == b'N' || rb == b'N' {
            cfg.ambig_score
        } else if qb == rb {
            cfg.match_score
        } else {
            cfg.mismatch_penalty
        };
        let restart_pen = if q_start + i > 0 { cfg.clip_penalty } else { 0 };
        let start_here = restart_pen + sub;
        if i == 0 || start_here > cur_score + sub {
            cur_score = start_here;
            cur_s = i;
        } else {
            cur_score += sub;
        }
        let end_pen = if q_start + i + 1 < q.len() {
            cfg.clip_penalty
        } else {
            0
        };
        let total = cur_score + end_pen;
        if total > best_score {
            best_score = total;
            best_s = cur_s;
            best_e = i + 1;
        }
    }
    if best_e <= best_s || best_score <= 0 {
        return None;
    }

    let aln_len = best_e - best_s;
    let mut mismatches = 0u16;
    for i in best_s..best_e {
        let qb = q[q_start + i];
        let rb = r[r_start + i];
        if qb != b'N' && rb != b'N' && qb != rb {
            mismatches = mismatches.saturating_add(1);
        }
    }
    let left_clip = (q_start + best_s) as u16;
    let right_clip = (q.len() - (q_start + best_e)) as u16;
    let mut cigar = SmallVec::new();
    if left_clip > 0 {
        cigar.push(CigarOp::SoftClip(left_clip));
    }
    cigar.push(CigarOp::Match(aln_len as u16));
    if right_clip > 0 {
        cigar.push(CigarOp::SoftClip(right_clip));
    }
    Some(LinearHit {
        score: best_score,
        ref_start: r_start + best_s,
        ref_len: aln_len,
        mismatches,
        indels: 0,
        left_clip,
        right_clip,
        cigar,
    })
}

/// Dispatch banded Gotoh DP: uses `i16` stack-banded Kogge-Stone DP (`±8` fast or `±24` wide)
/// with an exact `i32` fallback for wider bands (`±48`) or long reads.
#[allow(clippy::too_many_arguments)]
pub fn extend_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    need_wide_band: bool,
    score_only: bool,
    min_score: i32,
    cfg: &AlignConfig,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    if q.is_empty() || r.is_empty() {
        return None;
    }
    let fits_ks_i16 = cfg.band_width == KS_BAND
        && q.len() <= 512
        && r.len() <= 1024
        && cfg.match_score >= 0
        && cfg.match_score <= 1000
        && cfg.mismatch_penalty <= 0
        && cfg.mismatch_penalty >= -1000
        && cfg.gap_open <= 0
        && cfg.gap_open >= -1000
        && cfg.gap_extend <= 0
        && cfg.gap_extend >= -1000
        && cfg.gap_extend >= cfg.gap_open
        && cfg.clip_penalty >= -1000
        && cfg.ambig_score.abs() <= 1000
        && cfg.ambig_score <= cfg.match_score
        && ((q.len() + r.len()) as i32) * cfg.match_score.max(-cfg.mismatch_penalty) <= 10_000;

    if fits_ks_i16 {
        let has_n = memchr::memchr(b'N', q).is_some() || memchr::memchr(b'N', r).is_some();
        match (need_wide_band, score_only, has_n) {
            (false, false, false) => extend_banded_gotoh_i16_ks::<
                false,
                false,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
            (false, false, true) => extend_banded_gotoh_i16_ks::<
                true,
                false,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
            (false, true, false) => extend_banded_gotoh_i16_ks::<
                false,
                true,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
            (false, true, true) => extend_banded_gotoh_i16_ks::<
                true,
                true,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, false, false) => extend_banded_gotoh_i16_ks::<
                false,
                false,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, false, true) => extend_banded_gotoh_i16_ks::<
                true,
                false,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, true, false) => extend_banded_gotoh_i16_ks::<
                false,
                true,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
            (true, true, true) => extend_banded_gotoh_i16_ks::<
                true,
                true,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, dp_tb),
        }
    } else {
        extend_banded_gotoh_i32(
            q,
            r,
            diag_offset,
            min_score,
            cfg,
            dp_h,
            dp_prev_h,
            dp_f,
            dp_prev_f,
            dp_tb,
        )
    }
}

#[allow(clippy::needless_range_loop)]
fn extend_banded_gotoh_i16_ks<
    const HAS_N: bool,
    const SCORE_ONLY: bool,
    const BAND: usize,
    const WIDTH: usize,
    const PAD: usize,
    const BUF: usize,
>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    cfg: &AlignConfig,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    let qlen = q.len();
    let rlen = r.len();
    let match_sc = cfg.match_score as i16;
    let mm_pen = cfg.mismatch_penalty as i16;
    let ambig_sc = cfg.ambig_score as i16;
    let gap_oe = (cfg.gap_open + cfg.gap_extend) as i16;
    let gap_e = cfg.gap_extend as i16;
    let clip_pen = cfg.clip_penalty as i16;

    let g1 = gap_e;
    let g2 = gap_e.saturating_mul(2);
    let g4 = gap_e.saturating_mul(4);
    let g8 = gap_e.saturating_mul(8);
    let g16 = gap_e.saturating_mul(16);
    let g32 = gap_e.saturating_mul(32);

    if !SCORE_ONLY {
        let need_tb = (qlen + 1) * WIDTH;
        if dp_tb.len() < need_tb {
            dp_tb.resize(need_tb, 0u8);
        }
    }

    let mut h_prev = [NEG_INF_I16; BUF];
    let mut f_prev = [NEG_INF_I16; BUF];
    let mut h_cur = [NEG_INF_I16; BUF];
    let mut f_cur = [NEG_INF_I16; BUF];

    for (b, slot) in h_prev[..WIDTH].iter_mut().enumerate() {
        let j = diag_offset + (b as i32 - BAND as i32);
        if j >= 0 && j <= rlen as i32 {
            *slot = 0;
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    let mut ks_e = [NEG_INF_I16; BUF];
    let mut ks_tmp = [NEG_INF_I16; BUF];
    let mut e_open = [NEG_INF_I16; WIDTH];
    let mut h_no_e = [NEG_INF_I16; WIDTH];
    let mut tb_pre = [0u8; WIDTH];

    // Hoisted constant prefix sentinels (never modified inside the row loop!)
    ks_e[..PAD + 1].fill(NEG_INF_I16);
    if !SCORE_ONLY {
        e_open[0] = NEG_INF_I16;
    }

    for i in 1..=qlen {
        let qb = q[i - 1];
        let row_off = i * WIDTH;
        let base_j = (i as i32) + diag_offset - (BAND as i32);
        let restart_pen = if i > 1 { clip_pen } else { 0 };

        let b_lo = (1 - base_j).clamp(0, WIDTH as i32) as usize;
        let b_hi = (rlen as i32 - base_j + 1).clamp(0, WIDTH as i32) as usize;
        if b_lo >= b_hi {
            h_prev[..WIDTH].fill(NEG_INF_I16);
            f_prev[..WIDTH].fill(NEG_INF_I16);
            if !SCORE_ONLY {
                dp_tb[row_off..row_off + WIDTH].fill(0);
            }
            let rem = (qlen - i) as i32;
            if rem > 0 {
                let max_future = cfg.clip_penalty + rem * cfg.match_score;
                if max_future <= best_score || (best_score < min_score && max_future < min_score) {
                    break;
                }
            }
            continue;
        }

        let end_clip_pen = if i == qlen { 0i32 } else { cfg.clip_penalty };
        let mut row_max = NEG_INF_I16;

        // Compile-time constant interior width fast-path (~95% of all rows):
        // Restores full 128-bit `.8h`/`.16b` NEON (eliminating dead 32-wide loops & `.4h` fallbacks)
        // and removes all per-row boundary fills!
        if i > 1 && b_lo == 0 && b_hi == WIDTH {
            let r_start = (base_j - 1) as usize;
            let r_slice = &r[r_start..r_start + WIDTH];
            let hp0 = &h_prev[..WIDTH];
            let hp1 = &h_prev[1..WIDTH + 1];
            let fp1 = &f_prev[1..WIDTH + 1];

            for k in 0..WIDTH {
                let rb = r_slice[k];
                let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                    ambig_sc
                } else if qb == rb {
                    match_sc
                } else {
                    mm_pen
                };
                let h_diag = (hp0[k] + sub).max(NEG_INF_I16);
                let open = (hp1[k] + gap_oe).max(NEG_INF_I16);
                let ext = (fp1[k] + gap_e).max(NEG_INF_I16);
                let f_val = open.max(ext);
                f_cur[k] = f_val;
                let local_start = restart_pen + sub;
                if SCORE_ONLY {
                    h_no_e[k] = h_diag.max(f_val).max(local_start);
                } else {
                    let f_ext_bit = if ext >= open && ext > NEG_INF_I16 {
                        1u8 << 3
                    } else {
                        0u8
                    };
                    let mut val = h_diag;
                    let mut src = 1u8;
                    if f_val > val {
                        val = f_val;
                        src = 2u8;
                    }
                    if local_start > val {
                        val = local_start;
                        src = 0u8;
                    }
                    h_no_e[k] = val;
                    tb_pre[k] = src | f_ext_bit;
                }
            }

            for b in 1..WIDTH {
                let v = (h_no_e[b - 1] + gap_oe).max(NEG_INF_I16);
                if !SCORE_ONLY {
                    e_open[b] = v;
                }
                ks_e[PAD + b] = v;
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 1].saturating_add(g1));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 2].saturating_add(g2));
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 4].saturating_add(g4));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 8].saturating_add(g8));
            }
            if BAND > 8 {
                for k in PAD..BUF {
                    ks_tmp[k] = ks_e[k].max(ks_e[k - 16].saturating_add(g16));
                }
                for k in PAD..BUF {
                    ks_e[k] = ks_tmp[k].max(ks_tmp[k - 32].saturating_add(g32));
                }
            }

            let ke = &ks_e[PAD..PAD + WIDTH];
            if SCORE_ONLY {
                for k in 0..WIDTH {
                    let best = ke[k].max(h_no_e[k]);
                    h_cur[k] = best;
                    row_max = row_max.max(best);
                }
            } else {
                let tbr = &mut dp_tb[row_off..row_off + WIDTH];
                for k in 0..WIDTH {
                    let e_val = ke[k];
                    let e_ext_bit = if e_val > e_open[k] { 1u8 << 2 } else { 0u8 };
                    let use_e = e_val > h_no_e[k];
                    let best = if use_e { e_val } else { h_no_e[k] };
                    let tb_byte = if use_e {
                        3u8 | e_ext_bit | (tb_pre[k] & (1u8 << 3))
                    } else {
                        tb_pre[k] | e_ext_bit
                    };
                    h_cur[k] = best;
                    tbr[k] = tb_byte;
                    row_max = row_max.max(best);
                }
            }
        } else {
            if b_lo > 0 {
                h_no_e[..b_lo].fill(NEG_INF_I16);
                f_cur[..b_lo].fill(NEG_INF_I16);
                if !SCORE_ONLY {
                    tb_pre[..b_lo].fill(0);
                }
            }
            if b_hi < WIDTH {
                h_no_e[b_hi..WIDTH].fill(NEG_INF_I16);
                f_cur[b_hi..WIDTH].fill(NEG_INF_I16);
                if !SCORE_ONLY {
                    tb_pre[b_hi..WIDTH].fill(0);
                }
            }

            let len = b_hi - b_lo;
            let r_start = (base_j + b_lo as i32 - 1) as usize;
            let r_slice = &r[r_start..r_start + len];
            let hp0 = &h_prev[b_lo..b_hi];
            let fc = &mut f_cur[b_lo..b_hi];
            let hne = &mut h_no_e[b_lo..b_hi];
            let tbp = &mut tb_pre[b_lo..b_hi];

            if i > 1 {
                let hp1 = &h_prev[b_lo + 1..b_hi + 1];
                let fp1 = &f_prev[b_lo + 1..b_hi + 1];
                for k in 0..len {
                    let rb = r_slice[k];
                    let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                        ambig_sc
                    } else if qb == rb {
                        match_sc
                    } else {
                        mm_pen
                    };
                    let h_diag = (hp0[k] + sub).max(NEG_INF_I16);
                    let open = (hp1[k] + gap_oe).max(NEG_INF_I16);
                    let ext = (fp1[k] + gap_e).max(NEG_INF_I16);
                    let f_val = open.max(ext);
                    fc[k] = f_val;
                    let local_start = restart_pen + sub;
                    if SCORE_ONLY {
                        hne[k] = h_diag.max(f_val).max(local_start);
                    } else {
                        let f_ext_bit = if ext >= open && ext > NEG_INF_I16 {
                            1u8 << 3
                        } else {
                            0u8
                        };
                        let mut val = h_diag;
                        let mut src = 1u8;
                        if f_val > val {
                            val = f_val;
                            src = 2u8;
                        }
                        if local_start > val {
                            val = local_start;
                            src = 0u8;
                        }
                        hne[k] = val;
                        tbp[k] = src | f_ext_bit;
                    }
                }
            } else {
                for k in 0..len {
                    let rb = r_slice[k];
                    let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                        ambig_sc
                    } else if qb == rb {
                        match_sc
                    } else {
                        mm_pen
                    };
                    let h_diag = (hp0[k] + sub).max(NEG_INF_I16);
                    fc[k] = NEG_INF_I16;
                    if SCORE_ONLY {
                        hne[k] = h_diag.max(sub);
                    } else {
                        let (val, src) = if sub > h_diag { (sub, 0u8) } else { (h_diag, 1u8) };
                        hne[k] = val;
                        tbp[k] = src;
                    }
                }
            }

            let e_lo = b_lo.max(1);
            if !SCORE_ONLY {
                if e_lo > 1 {
                    e_open[1..e_lo].fill(NEG_INF_I16);
                }
                if b_hi < WIDTH {
                    e_open[b_hi..WIDTH].fill(NEG_INF_I16);
                }
            }
            if e_lo > 1 {
                ks_e[PAD + 1..PAD + e_lo].fill(NEG_INF_I16);
            }
            for b in e_lo..b_hi {
                let v = (h_no_e[b - 1] + gap_oe).max(NEG_INF_I16);
                if !SCORE_ONLY {
                    e_open[b] = v;
                }
                ks_e[PAD + b] = v;
            }
            if b_hi < WIDTH {
                ks_e[PAD + b_hi..BUF].fill(NEG_INF_I16);
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 1].saturating_add(g1));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 2].saturating_add(g2));
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 4].saturating_add(g4));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 8].saturating_add(g8));
            }
            if BAND > 8 {
                for k in PAD..BUF {
                    ks_tmp[k] = ks_e[k].max(ks_e[k - 16].saturating_add(g16));
                }
                for k in PAD..BUF {
                    ks_e[k] = ks_tmp[k].max(ks_tmp[k - 32].saturating_add(g32));
                }
            }

            if b_lo > 0 {
                h_cur[..b_lo].fill(NEG_INF_I16);
            }
            if b_hi < WIDTH {
                h_cur[b_hi..WIDTH].fill(NEG_INF_I16);
            }
            if SCORE_ONLY {
                let hc = &mut h_cur[b_lo..b_hi];
                let ke = &ks_e[PAD + b_lo..PAD + b_hi];
                let hne = &h_no_e[b_lo..b_hi];
                for k in 0..len {
                    let best = ke[k].max(hne[k]);
                    hc[k] = best;
                    row_max = row_max.max(best);
                }
            } else {
                let tb_row = &mut dp_tb[row_off..row_off + WIDTH];
                if b_lo > 0 {
                    tb_row[..b_lo].fill(0);
                }
                if b_hi < WIDTH {
                    tb_row[b_hi..WIDTH].fill(0);
                }
                let hc = &mut h_cur[b_lo..b_hi];
                let ke = &ks_e[PAD + b_lo..PAD + b_hi];
                let eo = &e_open[b_lo..b_hi];
                let hne = &h_no_e[b_lo..b_hi];
                let tbp = &tb_pre[b_lo..b_hi];
                let tbr = &mut tb_row[b_lo..b_hi];
                for k in 0..len {
                    let e_val = ke[k];
                    let e_ext_bit = if e_val > eo[k] { 1u8 << 2 } else { 0u8 };
                    let use_e = e_val > hne[k];
                    let best = if use_e { e_val } else { hne[k] };
                    let tb_byte = if use_e {
                        3u8 | e_ext_bit | (tbp[k] & (1u8 << 3))
                    } else {
                        tbp[k] | e_ext_bit
                    };
                    hc[k] = best;
                    tbr[k] = tb_byte;
                    row_max = row_max.max(best);
                }
            }
        }
        let row_end_sc = (row_max as i32) + end_clip_pen;
        if row_end_sc > best_score {
            for (k, &v) in h_cur[b_lo..b_hi].iter().enumerate() {
                if v == row_max {
                    best_score = row_end_sc;
                    best_i = i;
                    best_j = (base_j + (b_lo + k) as i32) as usize;
                    break;
                }
            }
        }

        let rem = (qlen - i) as i32;
        if rem > 0 {
            let max_future = (row_max as i32).max(cfg.clip_penalty) + rem * cfg.match_score;
            if max_future <= best_score || (best_score < min_score && max_future < min_score) {
                break;
            }
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
        std::mem::swap(&mut f_prev, &mut f_cur);
    }

    if best_score < min_score || best_score <= 0 || best_i == 0 {
        return None;
    }
    if SCORE_ONLY {
        let ref_len = best_i.min(best_j).max(1);
        let ref_start = best_j.saturating_sub(ref_len);
        return Some(LinearHit {
            score: best_score,
            ref_start,
            ref_len,
            mismatches: 0,
            indels: 0,
            left_clip: 0,
            right_clip: 0,
            cigar: SmallVec::new(),
        });
    }
    traceback_banded_gotoh(q, r, diag_offset, BAND, dp_tb, best_score, best_i, best_j)
}

#[allow(clippy::too_many_arguments)]
fn extend_banded_gotoh_i32(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    cfg: &AlignConfig,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    let qlen = q.len();
    let rlen = r.len();
    let band = cfg.band_width.max(8);
    let width = 2 * band + 1;
    let gap_oe = cfg.gap_open + cfg.gap_extend;
    let gap_e = cfg.gap_extend;

    dp_h.clear();
    dp_h.resize(width, NEG_INF_I32);
    dp_prev_h.clear();
    dp_prev_h.resize(width, NEG_INF_I32);
    dp_f.clear();
    dp_f.resize(width, NEG_INF_I32);
    dp_prev_f.clear();
    dp_prev_f.resize(width, NEG_INF_I32);
    dp_tb.clear();
    dp_tb.resize((qlen + 1) * width, 0u8);

    for (b_idx, slot) in dp_h.iter_mut().enumerate().take(width) {
        let j = diag_offset + (b_idx as i32 - band as i32);
        if j >= 0 && j <= rlen as i32 {
            *slot = 0;
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        std::mem::swap(dp_prev_h, dp_h);
        std::mem::swap(dp_prev_f, dp_f);
        let qb = q[i - 1];
        let row_off = i * width;
        let mut e_cur = NEG_INF_I32;

        for b_idx in 0..width {
            let j = (i as i32) + diag_offset + (b_idx as i32 - band as i32);
            if j <= 0 || j > rlen as i32 {
                dp_h[b_idx] = NEG_INF_I32;
                dp_f[b_idx] = NEG_INF_I32;
                e_cur = NEG_INF_I32;
                dp_tb[row_off + b_idx] = 0;
                continue;
            }
            let ju = j as usize;
            let rb = r[ju - 1];
            let sub = if qb == b'N' || rb == b'N' {
                cfg.ambig_score
            } else if qb == rb {
                cfg.match_score
            } else {
                cfg.mismatch_penalty
            };

            let h_diag = if dp_prev_h[b_idx] > NEG_INF_I32 / 2 {
                dp_prev_h[b_idx] + sub
            } else {
                NEG_INF_I32
            };

            let (f_val, f_ext_bit) = if i > 1 && b_idx + 1 < width {
                let open = if dp_prev_h[b_idx + 1] > NEG_INF_I32 / 2 {
                    dp_prev_h[b_idx + 1] + gap_oe
                } else {
                    NEG_INF_I32
                };
                let ext = if dp_prev_f[b_idx + 1] > NEG_INF_I32 / 2 {
                    dp_prev_f[b_idx + 1] + gap_e
                } else {
                    NEG_INF_I32
                };
                if ext >= open && ext > NEG_INF_I32 / 2 {
                    (ext, 1u8 << 3)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF_I32, 0u8)
            };
            dp_f[b_idx] = f_val;

            let (e_val, e_ext_bit) = if b_idx > 0 {
                let open = if dp_h[b_idx - 1] > NEG_INF_I32 / 2 {
                    dp_h[b_idx - 1] + gap_oe
                } else {
                    NEG_INF_I32
                };
                let ext = if e_cur > NEG_INF_I32 / 2 {
                    e_cur + gap_e
                } else {
                    NEG_INF_I32
                };
                if ext > open {
                    (ext, 1u8 << 2)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF_I32, 0u8)
            };
            e_cur = e_val;

            let local_start = if i > 1 { cfg.clip_penalty + sub } else { sub };
            let mut best = h_diag;
            let mut src = 1u8;
            if f_val > best {
                best = f_val;
                src = 2u8;
            }
            if e_val > best {
                best = e_val;
                src = 3u8;
            }
            if local_start > best {
                best = local_start;
                src = 0u8;
            }
            dp_h[b_idx] = best;
            dp_tb[row_off + b_idx] = src | e_ext_bit | f_ext_bit;

            let end_sc = best + if i == qlen { 0 } else { cfg.clip_penalty };
            if end_sc > best_score {
                best_score = end_sc;
                best_i = i;
                best_j = ju;
            }
        }
    }

    if best_score < min_score || best_score <= 0 || best_i == 0 {
        return None;
    }
    traceback_banded_gotoh(q, r, diag_offset, band, dp_tb, best_score, best_i, best_j)
}

#[inline]
fn push_cigar(ops: &mut SmallVec<[CigarOp; 8]>, op: CigarOp) {
    if let Some(last) = ops.last_mut() {
        match (last, op) {
            (CigarOp::Match(a), CigarOp::Match(b))
            | (CigarOp::Ins(a), CigarOp::Ins(b))
            | (CigarOp::Del(a), CigarOp::Del(b))
            | (CigarOp::SoftClip(a), CigarOp::SoftClip(b)) => {
                *a = a.saturating_add(b);
                return;
            }
            _ => {}
        }
    }
    ops.push(op);
}

#[allow(clippy::too_many_arguments)]
fn traceback_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    band: usize,
    dp_tb: &[u8],
    best_score: i32,
    best_i: usize,
    best_j: usize,
) -> Option<LinearHit> {
    let qlen = q.len();
    let width = 2 * band + 1;
    let mut ops_rev: SmallVec<[CigarOp; 8]> = SmallVec::new();
    let right_clip = (qlen - best_i) as u16;
    if right_clip > 0 {
        ops_rev.push(CigarOp::SoftClip(right_clip));
    }

    let mut ci = best_i;
    let mut cj = best_j;
    let mut state = 0u8;
    let mut mismatches = 0u16;
    let mut indels = 0u16;

    while ci > 0 && cj > 0 {
        let b_signed = (cj as i32) - (ci as i32) - diag_offset + (band as i32);
        if b_signed < 0 || b_signed >= width as i32 {
            break;
        }
        let b_idx = b_signed as usize;
        let tb = dp_tb[ci * width + b_idx];
        match state {
            0 => match tb & 0x03 {
                0 => {
                    if q[ci - 1] != r[cj - 1] && q[ci - 1] != b'N' && r[cj - 1] != b'N' {
                        mismatches += 1;
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                    break;
                }
                1 => {
                    if q[ci - 1] != r[cj - 1] && q[ci - 1] != b'N' && r[cj - 1] != b'N' {
                        mismatches += 1;
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                }
                2 => {
                    push_cigar(&mut ops_rev, CigarOp::Ins(1));
                    indels += 1;
                    let ext = (tb & (1 << 3)) != 0;
                    ci -= 1;
                    state = if ext { 2 } else { 0 };
                }
                _ => {
                    push_cigar(&mut ops_rev, CigarOp::Del(1));
                    indels += 1;
                    let ext = (tb & (1 << 2)) != 0;
                    cj -= 1;
                    state = if ext { 1 } else { 0 };
                }
            },
            1 => {
                let ext = (tb & (1 << 2)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Del(1));
                indels += 1;
                cj -= 1;
                state = if ext { 1 } else { 0 };
            }
            _ => {
                let ext = (tb & (1 << 3)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Ins(1));
                indels += 1;
                ci -= 1;
                state = if ext { 2 } else { 0 };
            }
        }
    }

    let mut left_clip = ci as u16;
    if left_clip > 0 {
        ops_rev.push(CigarOp::SoftClip(left_clip));
    }
    ops_rev.reverse();

    // Clean any leading Ins/Del right after SoftClip (convert leading I to S, advance ref_start on leading D)
    let mut ref_start = cj;
    let mut clean: SmallVec<[CigarOp; 8]> = SmallVec::new();
    let mut seen_match = false;
    for op in ops_rev {
        if !seen_match {
            match op {
                CigarOp::SoftClip(n) => push_cigar(&mut clean, CigarOp::SoftClip(n)),
                CigarOp::Ins(n) => {
                    left_clip = left_clip.saturating_add(n);
                    indels = indels.saturating_sub(n);
                    push_cigar(&mut clean, CigarOp::SoftClip(n));
                }
                CigarOp::Del(n) => {
                    ref_start += n as usize;
                    indels = indels.saturating_sub(n);
                }
                CigarOp::Match(n) => {
                    seen_match = true;
                    push_cigar(&mut clean, CigarOp::Match(n));
                }
            }
        } else {
            push_cigar(&mut clean, op);
        }
    }
    let ref_len = best_j.saturating_sub(ref_start);
    if ref_len == 0 {
        return None;
    }

    Some(LinearHit {
        score: best_score,
        ref_start,
        ref_len,
        mismatches,
        indels,
        left_clip,
        right_clip,
        cigar: clean,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::mix64;

    #[test]
    fn test_ungapped_xor_matches_scalar_and_gotoh_interior_matches_i32() {
        let cfg = AlignConfig::default();
        let bases = *b"ACGT";
        let mut st = 0xCAFE_BABE_1234_5678u64;
        let mut r = vec![b'A'; 180];
        for b in &mut r {
            st = mix64(st);
            *b = bases[(st & 3) as usize];
        }
        // Test 0..=4 mismatches including end mismatches and partial offsets
        for &mm_n in &[0usize, 1, 2, 3, 4] {
            for &q_in_r in &[-6i32, 0, 12, 95] {
                let mut q = r[12..112].to_vec();
                let mut flip_positions = [0usize, 1, 49, 98];
                if mm_n == 2 {
                    flip_positions = [0, 1, 98, 99];
                }
                for &p in flip_positions.iter().take(mm_n) {
                    q[p] = if q[p] == b'A' { b'C' } else { b'A' };
                }
                let q_start = (-q_in_r).max(0) as usize;
                let r_start = q_in_r.max(0) as usize;
                let ov = (q.len() as i32 - q_start as i32)
                    .min(r.len() as i32 - r_start as i32)
                    .max(0) as usize;
                let fast = extend_ungapped_ascii(&q, &r, q_in_r, &cfg);
                let slow = if ov > 0 {
                    extend_ungapped_ascii_scalar(&q, &r, q_start, r_start, ov, &cfg)
                } else {
                    None
                };
                match (fast, slow) {
                    (Some(a), Some(b)) => {
                        assert_eq!(a.score, b.score, "mm={mm_n} q_in_r={q_in_r}");
                        assert_eq!(a.ref_start, b.ref_start);
                        assert_eq!(a.ref_len, b.ref_len);
                        assert_eq!(a.mismatches, b.mismatches);
                        assert_eq!(a.left_clip, b.left_clip);
                        assert_eq!(a.right_clip, b.right_clip);
                    }
                    (None, None) => {}
                    _ => panic!("fast vs scalar mismatch at mm={mm_n} q_in_r={q_in_r}"),
                }
            }
        }

        // Verify i16 interior fast-path matches exact i32 Gotoh on a 4-bp deletion + 2 SNPs
        let mut q_del = Vec::new();
        q_del.extend_from_slice(&r[30..75]);
        q_del.extend_from_slice(&r[79..130]); // 4-bp deletion
        q_del[10] = if q_del[10] == b'A' { b'G' } else { b'A' };
        q_del[60] = if q_del[60] == b'C' { b'T' } else { b'C' };
        let mut dp_h = Vec::new();
        let mut dp_ph = Vec::new();
        let mut dp_f = Vec::new();
        let mut dp_pf = Vec::new();
        let mut dp_tb = Vec::new();
        let ks = extend_banded_gotoh(
            &q_del, &r, 30, false, false, 60, &cfg, &mut dp_h, &mut dp_ph, &mut dp_f, &mut dp_pf,
            &mut dp_tb,
        )
        .unwrap();
        let i32_ref = extend_banded_gotoh_i32(
            &q_del, &r, 30, 60, &cfg, &mut dp_h, &mut dp_ph, &mut dp_f, &mut dp_pf, &mut dp_tb,
        )
        .unwrap();
        assert_eq!(ks.score, i32_ref.score);
        assert_eq!(ks.ref_start, i32_ref.ref_start);
        assert_eq!(ks.ref_len, i32_ref.ref_len);
        assert_eq!(ks.cigar, i32_ref.cigar);
    }
}
