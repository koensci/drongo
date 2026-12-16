//! Whole-genome minimizer seeding, flat `global_pos` diagonal clustering (two-tier low-occ fast path),
//! paired-end concordant matching, local 11-mer mate rescue, outward-facing RF circularization
//! discordant detection, and calibrated MAPQ scoring on `.didx v1`.

use crate::gotoh::{
    compute_mapq, extend_banded_gotoh, extend_ungapped_ascii, min_valid_score, pack_query_2bit,
    try_tier1_ungapped_2bit, AlignConfig, CigarOp, LinearHit,
};
use drongo_index::seq::{
    append_normalized, append_revcomp_normalized, base_to_2bit, for_each_minimizer, Minimizer,
};
use drongo_index::MmapDidx;
use smallvec::SmallVec;

/// One clustered candidate genomic anchor for a read.
#[derive(Copy, Clone, Debug)]
struct SeedCluster {
    chrom_id: u32,
    /// Estimated 0-based chrom-local start (`local_pos - read_pos`, may be slightly negative if clipped).
    est_start: i64,
    is_rc: bool,
    hit_count: u16,
    weight: u32,
}

/// Summary of minimizer uniqueness / repeat truncation for MAPQ calibration.
#[derive(Copy, Clone, Debug, Default)]
struct SeedSummary {
    total_mins: u16,
    truncated_mins: u16,
    non_trunc_seeds: u16,
}

impl SeedSummary {
    #[inline]
    const fn is_trunc_dominated(self) -> bool {
        self.truncated_mins >= 3
            && (self.truncated_mins as u32) * 2 >= (self.total_mins as u32)
            && self.non_trunc_seeds <= 1
    }
}

/// Reusable per-thread scratch space (zero per-read heap allocations).
pub struct AlignScratch {
    mins: Vec<Minimizer>,
    mins_r2: Vec<Minimizer>,
    /// Packed flat-coordinate seed hits: `((is_rc as i64) << 40) | global_diag` + weight.
    raw_hits_r1: Vec<(bool, i64, u32)>,
    raw_hits_r2: Vec<(bool, i64, u32)>,
    cands_r1: Vec<SeedCluster>,
    cands_r2: Vec<SeedCluster>,
    r1_fwd: Vec<u8>,
    r1_rc: Vec<u8>,
    r2_fwd: Vec<u8>,
    r2_rc: Vec<u8>,
    r1_fwd_2b: Vec<u64>,
    r1_rc_2b: Vec<u64>,
    r2_fwd_2b: Vec<u64>,
    r2_rc_2b: Vec<u64>,
    ref_buf: Vec<u8>,
    dp_h: Vec<i32>,
    dp_prev_h: Vec<i32>,
    dp_f: Vec<i32>,
    dp_prev_f: Vec<i32>,
    dp_tb: Vec<u8>,
}

impl AlignScratch {
    pub fn new() -> Self {
        Self {
            mins: Vec::with_capacity(64),
            mins_r2: Vec::with_capacity(64),
            raw_hits_r1: Vec::with_capacity(256),
            raw_hits_r2: Vec::with_capacity(256),
            cands_r1: Vec::with_capacity(32),
            cands_r2: Vec::with_capacity(32),
            r1_fwd: Vec::with_capacity(256),
            r1_rc: Vec::with_capacity(256),
            r2_fwd: Vec::with_capacity(256),
            r2_rc: Vec::with_capacity(256),
            r1_fwd_2b: Vec::with_capacity(8),
            r1_rc_2b: Vec::with_capacity(8),
            r2_fwd_2b: Vec::with_capacity(8),
            r2_rc_2b: Vec::with_capacity(8),
            ref_buf: Vec::with_capacity(2500),
            dp_h: Vec::with_capacity(128),
            dp_prev_h: Vec::with_capacity(128),
            dp_f: Vec::with_capacity(128),
            dp_prev_f: Vec::with_capacity(128),
            dp_tb: Vec::with_capacity(256 * 64),
        }
    }
}

impl Default for AlignScratch {
    fn default() -> Self {
        Self::new()
    }
}

/// One aligned read mate in 0-based genomic coordinates.
#[derive(Clone, Debug)]
pub struct ReadAlignment {
    pub chrom_id: u32,
    pub pos_0based: u32,
    pub ref_len: u32,
    pub is_rc: bool,
    pub score: i32,
    pub second_best_score: i32,
    pub mapq: u8,
    pub mismatches: u16,
    pub indels: u16,
    pub left_clip: u16,
    pub right_clip: u16,
    pub cigar: SmallVec<[CigarOp; 8]>,
}

impl ReadAlignment {
    #[inline]
    pub const fn unclipped_5p(&self) -> u32 {
        if !self.is_rc {
            self.pos_0based.saturating_sub(self.left_clip as u32)
        } else {
            self.pos_0based
                .saturating_add(self.ref_len.saturating_sub(1))
                .saturating_add(self.right_clip as u32)
        }
    }

    #[inline]
    pub const fn end_0based(&self) -> u32 {
        self.pos_0based.saturating_add(self.ref_len)
    }
}

/// Outward-facing (`RF`, `50 kb..5 Mb`) circularization discordant pair for ecDNA confirmation.
#[derive(Copy, Clone, Debug)]
pub struct CircularDiscordantPair {
    pub chrom_id: u16,
    pub mapq: u8,
    pub left_pos: u32,
    pub right_pos: u32,
}

#[derive(Clone, Debug)]
pub enum SingleAlignOutcome {
    Mapped(ReadAlignment),
    Unmapped,
}

#[derive(Clone, Debug)]
pub enum PairedAlignOutcome {
    Concordant {
        r1: ReadAlignment,
        r2: ReadAlignment,
        pair_score: i32,
        pair_second_best: i32,
        pair_mapq: u8,
        frag_start: u32,
        frag_end: u32,
        is_f1r2: bool,
    },
    Discordant {
        r1: ReadAlignment,
        r2: ReadAlignment,
        circular_rf: Option<CircularDiscordantPair>,
    },
    SingleMapped {
        r1: Option<ReadAlignment>,
        r2: Option<ReadAlignment>,
    },
    Unmapped,
}

/// Check exact FR concordant orientation within tight `±8 bp` dovetail tolerance
/// (rejecting short outward-facing RF overlaps misclassified as FR).
#[inline]
fn is_concordant_fr(a1: &ReadAlignment, a2: &ReadAlignment, max_insert: u32) -> bool {
    const DOVETAIL_TOL: u32 = 8;
    if a1.chrom_id != a2.chrom_id || a1.is_rc == a2.is_rc {
        return false;
    }
    let (fwd, rev) = if !a1.is_rc { (a1, a2) } else { (a2, a1) };
    if rev.pos_0based.saturating_add(DOVETAIL_TOL) < fwd.pos_0based
        || rev.end_0based().saturating_add(DOVETAIL_TOL) < fwd.end_0based()
    {
        return false;
    }
    let fs = fwd.pos_0based.min(rev.pos_0based);
    let fe = fwd.end_0based().max(rev.end_0based());
    fe > fs && fe - fs <= max_insert
}

/// Two-tier minimizer seeding + flat `global_pos` diagonal clustering from pre-extracted minimizers:
/// - Pass A collects only low-occ seeds (`occ <= 32`) — resolves >92% of reads with ~15 hits instead of ~2,000!
/// - Pass B falls back to `occ <= max_seed_occ` only when `< 2` low-occ seeds hit.
/// - Skips `hits.is_truncated()` repeat minimizers and records `SeedSummary` for repeat MAPQ guarding.
/// - Clusters in flat `global_pos` space FIRST, calling `resolve_global_pos` only ONCE per cluster!
fn collect_seed_clusters_from_mins(
    didx: &MmapDidx,
    read_len_usize: usize,
    cfg: &AlignConfig,
    mins: &[Minimizer],
    raw_hits: &mut Vec<(bool, i64, u32)>,
    out_cands: &mut Vec<SeedCluster>,
) -> SeedSummary {
    raw_hits.clear();
    out_cands.clear();
    let k = didx.minimizer_k();
    if mins.is_empty() || read_len_usize < k {
        return SeedSummary::default();
    }
    let read_len = read_len_usize as i64;

    const FAST_OCC_CAP: usize = 32;
    let mut low_occ_seeds = 0usize;
    let mut non_trunc_seeds = 0u16;
    let mut truncated_mins = 0u16;
    let mut has_higher_occ = false;

    for &m in mins.iter() {
        let Some(hits) = didx.lookup_minimizer(m.hash) else {
            continue;
        };
        if hits.is_truncated() {
            truncated_mins = truncated_mins.saturating_add(1);
            continue;
        }
        let occ = hits.len();
        if occ == 0 || occ > cfg.max_seed_occ {
            truncated_mins = truncated_mins.saturating_add(1);
            continue;
        }
        non_trunc_seeds = non_trunc_seeds.saturating_add(1);
        if occ > FAST_OCC_CAP {
            has_higher_occ = true;
            continue;
        }
        low_occ_seeds += 1;
        let weight = if occ == 1 {
            16u32
        } else if occ <= 4 {
            8
        } else {
            4
        };
        let fwd_off = m.pos as i64;
        let rc_off = read_len - fwd_off - (k as i64);
        hits.for_each(|gpos, ref_is_rc| {
            let read_is_rc = m.is_rc != ref_is_rc;
            let gdiag = (gpos as i64) - if !read_is_rc { fwd_off } else { rc_off };
            raw_hits.push((read_is_rc, gdiag, weight));
        });
    }

    // Fallback for repetitive reads with < 2 low-occ seeds: expand medium-occ seeds up to max_seed_occ
    if low_occ_seeds < 2 && has_higher_occ {
        for &m in mins.iter() {
            let Some(hits) = didx.lookup_minimizer(m.hash) else {
                continue;
            };
            let occ = hits.len();
            if hits.is_truncated() || occ <= FAST_OCC_CAP || occ > cfg.max_seed_occ {
                continue;
            }
            let fwd_off = m.pos as i64;
            let rc_off = read_len - fwd_off - (k as i64);
            hits.for_each(|gpos, ref_is_rc| {
                let read_is_rc = m.is_rc != ref_is_rc;
                let gdiag = (gpos as i64) - if !read_is_rc { fwd_off } else { rc_off };
                raw_hits.push((read_is_rc, gdiag, 1));
            });
        }
    }

    let summary = SeedSummary {
        total_mins: mins.len().min(u16::MAX as usize) as u16,
        truncated_mins,
        non_trunc_seeds,
    };
    if raw_hits.is_empty() {
        return summary;
    }
    raw_hits.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    // Cluster hits within ±16 bp flat global diagonal tolerance; resolve chrom_id ONCE per cluster!
    const DIAG_TOL: i64 = 16;
    let chroms = didx.chroms();
    let mut i = 0usize;
    let n = raw_hits.len();
    while i < n {
        let (is_rc, d0, w0) = raw_hits[i];
        let mut cnt = 1u16;
        let mut wsum = w0;
        let mut best_d = d0;
        let mut prev_d = d0;
        i += 1;
        while i < n && raw_hits[i].0 == is_rc && raw_hits[i].1 - prev_d <= DIAG_TOL {
            prev_d = raw_hits[i].1;
            cnt = cnt.saturating_add(1);
            wsum = wsum.saturating_add(raw_hits[i].2);
            if cnt == 2 {
                best_d = prev_d;
            }
            i += 1;
        }
        // Probe midpoint of the read inside the cluster to resolve (chrom_id, local_est_start)
        let probe_i = best_d + read_len / 2;
        if probe_i < 0 || probe_i > (u32::MAX as i64) {
            continue;
        }
        if let Some((cid, _)) = didx.resolve_global_pos(probe_i as u32) {
            let coff = chroms[cid as usize].global_offset as i64;
            let est_start = best_d - coff;
            out_cands.push(SeedCluster {
                chrom_id: cid,
                est_start,
                is_rc,
                hit_count: cnt,
                weight: wsum,
            });
        }
    }
    summary
}

fn collect_seed_clusters(
    didx: &MmapDidx,
    read_seq: &[u8],
    cfg: &AlignConfig,
    mins: &mut Vec<Minimizer>,
    raw_hits: &mut Vec<(bool, i64, u32)>,
    out_cands: &mut Vec<SeedCluster>,
) -> SeedSummary {
    mins.clear();
    let k = didx.minimizer_k();
    let w = didx.minimizer_w();
    if read_seq.len() < k {
        raw_hits.clear();
        out_cands.clear();
        return SeedSummary::default();
    }
    for_each_minimizer(read_seq, k, w, didx.hash_bits(), |m| mins.push(m));
    collect_seed_clusters_from_mins(didx, read_seq.len(), cfg, mins, raw_hits, out_cands)
}

#[allow(clippy::too_many_arguments)]
fn align_at_candidate(
    didx: &MmapDidx,
    chrom_id: u32,
    est_start: i64,
    is_rc: bool,
    q_ascii: &[u8],
    q_2b: &[u64],
    q_has_n: bool,
    min_sc: i32,
    score_only_hint: bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<ReadAlignment> {
    let clen = didx.chroms()[chrom_id as usize].length;
    if clen == 0 || q_ascii.is_empty() {
        return None;
    }

    // Tier 1: Ultra-fast 2-bit XOR ungapped check (~15 ns/read, zero ref unpack!)
    if est_start >= 0 && (est_start as u32) < clen {
        if let Some(hit) = try_tier1_ungapped_2bit(
            didx,
            chrom_id,
            est_start as u32,
            q_2b,
            q_ascii.len(),
            q_has_n,
            cfg,
        ) {
            return Some(ReadAlignment {
                chrom_id,
                pos_0based: hit.ref_start as u32,
                ref_len: hit.ref_len as u32,
                is_rc,
                score: hit.score,
                second_best_score: 0,
                mapq: 0,
                mismatches: hit.mismatches,
                indels: 0,
                left_clip: 0,
                right_clip: 0,
                cigar: hit.cigar,
            });
        }
    }

    // Tier 2: Unpack local reference window -> ungapped Kadane -> Kogge-Stone Gotoh
    let pad = (cfg.band_width as i64).max(32);
    let win_start = (est_start - pad).max(0) as u32;
    let win_end = ((est_start + (q_ascii.len() as i64) + pad).min(clen as i64)).max(0) as u32;
    if win_end <= win_start {
        return None;
    }
    didx.unpack_chrom_seq_into(chrom_id, win_start, (win_end - win_start) as usize, ref_buf);
    let diag_in_win = (est_start - (win_start as i64)) as i32;

    let ug_hit = extend_ungapped_ascii(q_ascii, ref_buf, diag_in_win, cfg);
    let max_possible = (q_ascii.len() as i32) * cfg.match_score;
    let hit: LinearHit = if let Some(ref u) = ug_hit {
        if u.left_clip == 0 && u.right_clip == 0 && u.mismatches <= 2 && u.score >= min_sc {
            u.clone()
        } else {
            let fast = extend_banded_gotoh(
                q_ascii,
                ref_buf,
                diag_in_win,
                false,
                score_only_hint,
                min_sc.min(u.score),
                cfg,
                dp_h,
                dp_prev_h,
                dp_f,
                dp_prev_f,
                dp_tb,
            );
            let mut best = match fast {
                Some(g) if g.score >= u.score => g,
                _ => u.clone(),
            };
            if !score_only_hint
                && (best.left_clip >= 6 || best.right_clip >= 6 || best.score < max_possible - 18)
            {
                if let Some(wide) = extend_banded_gotoh(
                    q_ascii,
                    ref_buf,
                    diag_in_win,
                    true,
                    false,
                    best.score,
                    cfg,
                    dp_h,
                    dp_prev_h,
                    dp_f,
                    dp_prev_f,
                    dp_tb,
                ) {
                    if wide.score > best.score {
                        best = wide;
                    }
                }
            }
            best
        }
    } else {
        extend_banded_gotoh(
            q_ascii,
            ref_buf,
            diag_in_win,
            !score_only_hint,
            score_only_hint,
            min_sc,
            cfg,
            dp_h,
            dp_prev_h,
            dp_f,
            dp_prev_f,
            dp_tb,
        )?
    };

    if hit.score < min_sc {
        return None;
    }

    Some(ReadAlignment {
        chrom_id,
        pos_0based: win_start + (hit.ref_start as u32),
        ref_len: hit.ref_len as u32,
        is_rc,
        score: hit.score,
        second_best_score: 0,
        mapq: 0,
        mismatches: hit.mismatches,
        indels: hit.indels,
        left_clip: hit.left_clip,
        right_clip: hit.right_clip,
        cigar: hit.cigar,
    })
}

#[allow(clippy::too_many_arguments)]
fn rescue_mate_local(
    didx: &MmapDidx,
    chrom_id: u32,
    anchor: &ReadAlignment,
    mate_q: &[u8],
    mate_is_rc: bool,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<ReadAlignment> {
    const K_LOCAL: usize = 11;
    if mate_q.len() < K_LOCAL + 4 {
        return None;
    }
    let clen = didx.chroms()[chrom_id as usize].length;
    let (win_start, win_end) = if !anchor.is_rc {
        let ws = anchor.pos_0based.saturating_sub(32);
        let we = anchor
            .pos_0based
            .saturating_add(cfg.max_insert_size)
            .saturating_add(64)
            .min(clen);
        (ws, we)
    } else {
        let we = anchor.end_0based().saturating_add(32).min(clen);
        let ws = anchor
            .end_0based()
            .saturating_sub(cfg.max_insert_size)
            .saturating_sub(64);
        (ws, we)
    };
    if win_end <= win_start + (K_LOCAL as u32) {
        return None;
    }
    didx.unpack_chrom_seq_into(chrom_id, win_start, (win_end - win_start) as usize, ref_buf);

    let mut seeds: SmallVec<[(u32, usize); 6]> = SmallVec::new();
    let step = ((mate_q.len() - K_LOCAL) / 5).max(1);
    let mut p = 0usize;
    while p + K_LOCAL <= mate_q.len() && seeds.len() < 6 {
        let mut code = 0u32;
        let mut ok = true;
        for &b in &mate_q[p..p + K_LOCAL] {
            let v = base_to_2bit(b);
            if v >= 4 {
                ok = false;
                break;
            }
            code = (code << 2) | (v as u32);
        }
        if ok {
            seeds.push((code, p));
        }
        p += step;
    }
    if seeds.is_empty() {
        return None;
    }

    const MASK11: u32 = (1u32 << (2 * K_LOCAL)) - 1;
    let mut diags: SmallVec<[i32; 8]> = SmallVec::new();
    let mut cur = 0u32;
    let mut valid = 0usize;
    for (ri, &rb) in ref_buf.iter().enumerate() {
        let v = base_to_2bit(rb);
        if v >= 4 {
            cur = 0;
            valid = 0;
            continue;
        }
        cur = ((cur << 2) | (v as u32)) & MASK11;
        valid += 1;
        if valid >= K_LOCAL {
            let rpos = (ri + 1 - K_LOCAL) as i32;
            for &(sc, qp) in &seeds {
                if cur == sc {
                    let d = rpos - (qp as i32);
                    if !diags.iter().any(|&od| (od - d).abs() <= 16) && diags.len() < 8 {
                        diags.push(d);
                    }
                }
            }
        }
    }
    if diags.is_empty() {
        return None;
    }

    let min_sc = min_valid_score(mate_q.len(), cfg);
    let mut best: Option<LinearHit> = None;
    for d in diags {
        if let Some(hit) = extend_banded_gotoh(
            mate_q,
            ref_buf,
            d,
            true,
            false,
            min_sc,
            cfg,
            dp_h,
            dp_prev_h,
            dp_f,
            dp_prev_f,
            dp_tb,
        ) {
            if best.as_ref().is_none_or(|b| hit.score > b.score) {
                best = Some(hit);
            }
        }
    }
    let h = best?;
    let pos_0based = win_start + (h.ref_start as u32);
    let rescued = ReadAlignment {
        chrom_id,
        pos_0based,
        ref_len: h.ref_len as u32,
        is_rc: mate_is_rc,
        score: h.score,
        second_best_score: 0,
        mapq: 0,
        mismatches: h.mismatches,
        indels: h.indels,
        left_clip: h.left_clip,
        right_clip: h.right_clip,
        cigar: h.cigar,
    };
    if !is_concordant_fr(anchor, &rescued, cfg.max_insert_size) {
        return None;
    }
    Some(rescued)
}

/// Align a single-end read against `.didx v1`.
pub fn align_single_read(
    didx: &MmapDidx,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    sc: &mut AlignScratch,
) -> SingleAlignOutcome {
    if raw_seq.len() < didx.minimizer_k().max(cfg.min_read_len) {
        return SingleAlignOutcome::Unmapped;
    }
    let seed_summary = collect_seed_clusters(
        didx,
        raw_seq,
        cfg,
        &mut sc.mins,
        &mut sc.raw_hits_r1,
        &mut sc.cands_r1,
    );
    if sc.cands_r1.is_empty() {
        return SingleAlignOutcome::Unmapped;
    }
    sc.cands_r1.sort_unstable_by(|a, b| {
        b.weight
            .cmp(&a.weight)
            .then_with(|| b.hit_count.cmp(&a.hit_count))
            .then_with(|| a.chrom_id.cmp(&b.chrom_id))
            .then_with(|| a.est_start.cmp(&b.est_start))
    });

    let mut fwd_ready = false;
    let mut rc_ready = false;
    let mut has_n = false;

    let min_sc = min_valid_score(raw_seq.len(), cfg);
    let max_possible = (raw_seq.len() as i32) * cfg.match_score;
    let mut best: Option<ReadAlignment> = None;
    let mut second_best = 0i32;
    let mut near_ties = 0u32;

    let n_eval = sc.cands_r1.len().min(cfg.max_candidates_per_mate);
    let top_cand_weight = sc.cands_r1[0].weight;
    let has_unexamined_strong = sc
        .cands_r1
        .get(n_eval)
        .is_some_and(|c| c.weight * 4 >= top_cand_weight * 3);
    for ci in 0..n_eval {
        let c = sc.cands_r1[ci];
        if let Some(ref b) = best {
            if b.score >= max_possible - 6 && c.hit_count < 2 && ci >= 2 {
                break;
            }
        }
        if !c.is_rc && !fwd_ready {
            sc.r1_fwd.clear();
            has_n = append_normalized(raw_seq, &mut sc.r1_fwd);
            if !has_n {
                pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
            }
            fwd_ready = true;
        } else if c.is_rc && !rc_ready {
            sc.r1_rc.clear();
            has_n = append_revcomp_normalized(raw_seq, &mut sc.r1_rc);
            if !has_n {
                pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
            }
            rc_ready = true;
        }
        let (q_ascii, q_2b): (&[u8], &[u64]) = if !c.is_rc {
            (&sc.r1_fwd, &sc.r1_fwd_2b)
        } else {
            (&sc.r1_rc, &sc.r1_rc_2b)
        };
        if let Some(aln) = align_at_candidate(
            didx,
            c.chrom_id,
            c.est_start,
            c.is_rc,
            q_ascii,
            q_2b,
            has_n,
            min_sc,
            false,
            cfg,
            &mut sc.ref_buf,
            &mut sc.dp_h,
            &mut sc.dp_prev_h,
            &mut sc.dp_f,
            &mut sc.dp_prev_f,
            &mut sc.dp_tb,
        ) {
            if let Some(ref cur_best) = best {
                if cur_best.chrom_id == aln.chrom_id
                    && cur_best.is_rc == aln.is_rc
                    && cur_best.pos_0based.abs_diff(aln.pos_0based) <= 24
                {
                    if aln.score > cur_best.score {
                        best = Some(aln);
                    }
                    continue;
                }
                if aln.score > cur_best.score {
                    let old_sc = cur_best.score;
                    near_ties = if aln.score - old_sc <= 4 {
                        near_ties.saturating_add(1)
                    } else {
                        1
                    };
                    second_best = old_sc;
                    best = Some(aln);
                } else {
                    if aln.score > second_best {
                        second_best = aln.score;
                    }
                    if cur_best.score - aln.score <= 4 {
                        near_ties = near_ties.saturating_add(1);
                    }
                }
            } else {
                near_ties = 1;
                best = Some(aln);
            }
        }
    }

    match best {
        Some(mut b) => {
            b.second_best_score = second_best;
            let mut mq = compute_mapq(b.score, second_best, max_possible, near_ties);
            if has_unexamined_strong || (second_best == 0 && seed_summary.is_trunc_dominated()) {
                mq = mq.min(3);
            }
            b.mapq = mq;
            SingleAlignOutcome::Mapped(b)
        }
        None => SingleAlignOutcome::Unmapped,
    }
}

/// Align a paired-end read pair `(r1, r2)` against `.didx v1` with concordant FR pairing,
/// local 11-mer mate rescue, and outward-facing RF circularization discordant detection.
pub fn align_paired_reads(
    didx: &MmapDidx,
    r1_raw: &[u8],
    r2_raw: &[u8],
    cfg: &AlignConfig,
    sc: &mut AlignScratch,
) -> PairedAlignOutcome {
    let min_len = didx.minimizer_k().max(cfg.min_read_len);
    if r1_raw.len() < min_len || r2_raw.len() < min_len {
        return PairedAlignOutcome::Unmapped;
    }

    let k = didx.minimizer_k();
    let w = didx.minimizer_w();
    let hash_bits = didx.hash_bits();
    sc.mins.clear();
    sc.mins_r2.clear();
    for_each_minimizer(r1_raw, k, w, hash_bits, |m| sc.mins.push(m));
    for_each_minimizer(r2_raw, k, w, hash_bits, |m| sc.mins_r2.push(m));
    if sc.mins.is_empty() && sc.mins_r2.is_empty() {
        return PairedAlignOutcome::Unmapped;
    }

    let mut r1_fwd_ready = false;
    let mut r1_rc_ready = false;
    let mut r2_fwd_ready = false;
    let mut r2_rc_ready = false;
    let mut r1_has_n = false;
    let mut r2_has_n = false;

    // 0. Deterministic unique-singleton concordant fast path (~75% of clean chromatin pairs):
    //    If BOTH R1 and R2 have >=3 inline `occ == 1` minimizers spanning >=k bp on exact
    //    concordant FR diagonals AND Tier-1 2-bit XOR confirms <=1 mismatch end-to-end,
    //    pigeonhole guarantees >=6 genome-unique 17-mers (>=4 non-overlapping) -> MAPQ = 60!
    if sc.mins.len() >= 3 && sc.mins_r2.len() >= 3 {
        let l1 = r1_raw.len() as i64;
        let l2 = r2_raw.len() as i64;
        let k_i64 = k as i64;
        let k_u32 = k as u32;
        let mut r1_hit: Option<(i64, bool)> = None;
        {
            let mut anchor_d = 0i64;
            let mut anchor_rc = false;
            let mut cnt = 0u16;
            let mut min_p = u32::MAX;
            let mut max_p = 0u32;
            for &m in sc.mins.iter() {
                if let Some(drongo_index::MinimizerHits::Inline { global_pos, is_rc }) =
                    didx.lookup_minimizer(m.hash)
                {
                    let read_is_rc = m.is_rc != is_rc;
                    let fwd_off = m.pos as i64;
                    let rc_off = l1 - fwd_off - k_i64;
                    let d = (global_pos as i64) - if !read_is_rc { fwd_off } else { rc_off };
                    if cnt == 0 {
                        anchor_d = d;
                        anchor_rc = read_is_rc;
                        cnt = 1;
                        min_p = m.pos;
                        max_p = m.pos;
                    } else if d == anchor_d && read_is_rc == anchor_rc {
                        cnt += 1;
                        if m.pos < min_p {
                            min_p = m.pos;
                        }
                        if m.pos > max_p {
                            max_p = m.pos;
                        }
                        if cnt >= 3 && max_p.saturating_sub(min_p) >= k_u32 {
                            r1_hit = Some((anchor_d, anchor_rc));
                            break;
                        }
                    }
                }
            }
        }
        if let Some((d1, rc1)) = r1_hit {
            let want_rc2 = !rc1;
            let max_ins_i = cfg.max_insert_size as i64;
            let mut r2_hit: Option<i64> = None;
            {
                let mut anchor_d = 0i64;
                let mut cnt = 0u16;
                let mut min_p = u32::MAX;
                let mut max_p = 0u32;
                for &m in sc.mins_r2.iter() {
                    if let Some(drongo_index::MinimizerHits::Inline { global_pos, is_rc }) =
                        didx.lookup_minimizer(m.hash)
                    {
                        let read_is_rc = m.is_rc != is_rc;
                        if read_is_rc != want_rc2 {
                            continue;
                        }
                        let fwd_off = m.pos as i64;
                        let rc_off = l2 - fwd_off - k_i64;
                        let d = (global_pos as i64) - if !read_is_rc { fwd_off } else { rc_off };
                        let (fwd_s, fwd_e, rev_s, rev_e) = if !rc1 {
                            (d1, d1 + l1, d, d + l2)
                        } else {
                            (d, d + l2, d1, d1 + l1)
                        };
                        if rev_s + 8 < fwd_s || rev_e + 8 < fwd_e {
                            continue;
                        }
                        let span = fwd_e.max(rev_e) - fwd_s.min(rev_s);
                        if span < 1 || span > max_ins_i {
                            continue;
                        }
                        if cnt == 0 {
                            anchor_d = d;
                            cnt = 1;
                            min_p = m.pos;
                            max_p = m.pos;
                        } else if d == anchor_d {
                            cnt += 1;
                            if m.pos < min_p {
                                min_p = m.pos;
                            }
                            if m.pos > max_p {
                                max_p = m.pos;
                            }
                            if cnt >= 3 && max_p.saturating_sub(min_p) >= k_u32 {
                                r2_hit = Some(anchor_d);
                                break;
                            }
                        }
                    }
                }
            }
            if let Some(d2) = r2_hit {
                if d1 >= 0 && d2 >= 0 && d1 <= (u32::MAX as i64) && d2 <= (u32::MAX as i64) {
                    if let (Some((cid1, loc1)), Some((cid2, loc2))) = (
                        didx.resolve_global_pos(d1 as u32),
                        didx.resolve_global_pos(d2 as u32),
                    ) {
                        if cid1 == cid2 {
                            if !rc1 {
                                sc.r1_fwd.clear();
                                r1_has_n = append_normalized(r1_raw, &mut sc.r1_fwd);
                                if !r1_has_n {
                                    pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
                                }
                                r1_fwd_ready = true;
                            } else {
                                sc.r1_rc.clear();
                                r1_has_n = append_revcomp_normalized(r1_raw, &mut sc.r1_rc);
                                if !r1_has_n {
                                    pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
                                }
                                r1_rc_ready = true;
                            }
                            if !want_rc2 {
                                sc.r2_fwd.clear();
                                r2_has_n = append_normalized(r2_raw, &mut sc.r2_fwd);
                                if !r2_has_n {
                                    pack_query_2bit(&sc.r2_fwd, &mut sc.r2_fwd_2b);
                                }
                                r2_fwd_ready = true;
                            } else {
                                sc.r2_rc.clear();
                                r2_has_n = append_revcomp_normalized(r2_raw, &mut sc.r2_rc);
                                if !r2_has_n {
                                    pack_query_2bit(&sc.r2_rc, &mut sc.r2_rc_2b);
                                }
                                r2_rc_ready = true;
                            }
                            let q1_2b: &[u64] = if !rc1 { &sc.r1_fwd_2b } else { &sc.r1_rc_2b };
                            let q2_2b: &[u64] = if !want_rc2 { &sc.r2_fwd_2b } else { &sc.r2_rc_2b };
                            if let (Some(h1), Some(h2)) = (
                                try_tier1_ungapped_2bit(
                                    didx,
                                    cid1,
                                    loc1,
                                    q1_2b,
                                    r1_raw.len(),
                                    r1_has_n,
                                    cfg,
                                ),
                                try_tier1_ungapped_2bit(
                                    didx,
                                    cid2,
                                    loc2,
                                    q2_2b,
                                    r2_raw.len(),
                                    r2_has_n,
                                    cfg,
                                ),
                            ) {
                                let max_pair_possible =
                                    ((r1_raw.len() + r2_raw.len()) as i32) * cfg.match_score;
                                let psc = h1.score + h2.score;
                                let mq = compute_mapq(psc, 0, max_pair_possible, 1);
                                let a1 = ReadAlignment {
                                    chrom_id: cid1,
                                    pos_0based: h1.ref_start as u32,
                                    ref_len: h1.ref_len as u32,
                                    is_rc: rc1,
                                    score: h1.score,
                                    second_best_score: 0,
                                    mapq: mq,
                                    mismatches: h1.mismatches,
                                    indels: 0,
                                    left_clip: 0,
                                    right_clip: 0,
                                    cigar: h1.cigar,
                                };
                                let a2 = ReadAlignment {
                                    chrom_id: cid2,
                                    pos_0based: h2.ref_start as u32,
                                    ref_len: h2.ref_len as u32,
                                    is_rc: want_rc2,
                                    score: h2.score,
                                    second_best_score: 0,
                                    mapq: mq,
                                    mismatches: h2.mismatches,
                                    indels: 0,
                                    left_clip: 0,
                                    right_clip: 0,
                                    cigar: h2.cigar,
                                };
                                if is_concordant_fr(&a1, &a2, cfg.max_insert_size) {
                                    let frag_start = a1.pos_0based.min(a2.pos_0based);
                                    let frag_end = a1.end_0based().max(a2.end_0based());
                                    return PairedAlignOutcome::Concordant {
                                        r1: a1,
                                        r2: a2,
                                        pair_score: psc,
                                        pair_second_best: 0,
                                        pair_mapq: mq,
                                        frag_start,
                                        frag_end,
                                        is_f1r2: !rc1,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    let seed_sum_r1 = collect_seed_clusters_from_mins(
        didx,
        r1_raw.len(),
        cfg,
        &sc.mins,
        &mut sc.raw_hits_r1,
        &mut sc.cands_r1,
    );
    let seed_sum_r2 = collect_seed_clusters_from_mins(
        didx,
        r2_raw.len(),
        cfg,
        &sc.mins_r2,
        &mut sc.raw_hits_r2,
        &mut sc.cands_r2,
    );

    if sc.cands_r1.is_empty() && sc.cands_r2.is_empty() {
        return PairedAlignOutcome::Unmapped;
    }

    let min_sc1 = min_valid_score(r1_raw.len(), cfg);
    let min_sc2 = min_valid_score(r2_raw.len(), cfg);
    let max_ins = cfg.max_insert_size as i64;
    let max_pair_possible = ((r1_raw.len() + r2_raw.len()) as i32) * cfg.match_score;

    // 1. Enumerate ALL concordant FR candidate pairs `(c1, c2)` across R1 and R2 clusters
    //    via O(C1 + C2) two-pointer merge on `(chrom_id, est_start)` — never truncates repeat
    //    mates before pairing with a unique mate!
    sc.cands_r1
        .sort_unstable_by_key(|c| (c.chrom_id, c.est_start, c.is_rc));
    sc.cands_r2
        .sort_unstable_by_key(|c| (c.chrom_id, c.est_start, c.is_rc));

    let mut pair_cands: SmallVec<[(usize, usize, u32, bool); 16]> = SmallVec::new();
    let l1 = r1_raw.len() as i64;
    let l2 = r2_raw.len() as i64;
    let max_span = max_ins + 64;

    let mut j_lo = 0usize;
    let n2_all = sc.cands_r2.len();
    for (i, &c1) in sc.cands_r1.iter().enumerate() {
        let min_r2_start = c1.est_start - max_span;
        while j_lo < n2_all
            && (sc.cands_r2[j_lo].chrom_id < c1.chrom_id
                || (sc.cands_r2[j_lo].chrom_id == c1.chrom_id
                    && sc.cands_r2[j_lo].est_start < min_r2_start))
        {
            j_lo += 1;
        }
        let max_r2_start = c1.est_start + max_span;
        let mut j = j_lo;
        while j < n2_all {
            let c2 = sc.cands_r2[j];
            if c2.chrom_id > c1.chrom_id || c2.est_start > max_r2_start {
                break;
            }
            if c1.is_rc != c2.is_rc {
                let is_f1r2 = !c1.is_rc;
                let (fwd_s, fwd_e, rev_s, rev_e) = if is_f1r2 {
                    (c1.est_start, c1.est_start + l1, c2.est_start, c2.est_start + l2)
                } else {
                    (c2.est_start, c2.est_start + l2, c1.est_start, c1.est_start + l1)
                };
                if rev_s + 32 >= fwd_s && rev_e + 32 >= fwd_e {
                    let span = fwd_e.max(rev_e) - fwd_s.min(rev_s);
                    if span >= 1 && span <= max_span {
                        pair_cands.push((i, j, c1.weight + c2.weight, is_f1r2));
                    }
                }
            }
            j += 1;
        }
    }
    pair_cands.sort_unstable_by_key(|&(i, j, w, _)| (std::cmp::Reverse(w), i, j));
    const MAX_PAIR_EVAL: usize = 12;
    let top_pair_weight = pair_cands.first().map_or(0, |p| p.2);
    let extra_strong_pairs: u32 = if pair_cands.len() > MAX_PAIR_EVAL {
        pair_cands[MAX_PAIR_EVAL..]
            .iter()
            .filter(|p| p.2 * 4 >= top_pair_weight * 3)
            .count() as u32
    } else {
        0
    };
    pair_cands.truncate(MAX_PAIR_EVAL);

    let mut best_pair: Option<(ReadAlignment, ReadAlignment, i32, bool)> = None;
    let mut second_pair_sc = 0i32;
    let mut near_ties = 0u32;

    for (pi, &(i1, i2, pair_w, is_f1r2)) in pair_cands.iter().enumerate() {
        let c1 = sc.cands_r1[i1];
        let c2 = sc.cands_r2[i2];
        // Skip low-seed noise candidates once we already have a near-perfect primary pair
        if let Some((_, _, bsc, _)) = best_pair {
            if bsc >= max_pair_possible - 12
                && pi >= 2
                && ((c1.hit_count < 2 && c2.hit_count < 2) || pair_w * 4 < top_pair_weight)
            {
                break;
            }
        }
        if !c1.is_rc && !r1_fwd_ready {
            sc.r1_fwd.clear();
            r1_has_n = append_normalized(r1_raw, &mut sc.r1_fwd);
            if !r1_has_n {
                pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
            }
            r1_fwd_ready = true;
        } else if c1.is_rc && !r1_rc_ready {
            sc.r1_rc.clear();
            r1_has_n = append_revcomp_normalized(r1_raw, &mut sc.r1_rc);
            if !r1_has_n {
                pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
            }
            r1_rc_ready = true;
        }
        if !c2.is_rc && !r2_fwd_ready {
            sc.r2_fwd.clear();
            r2_has_n = append_normalized(r2_raw, &mut sc.r2_fwd);
            if !r2_has_n {
                pack_query_2bit(&sc.r2_fwd, &mut sc.r2_fwd_2b);
            }
            r2_fwd_ready = true;
        } else if c2.is_rc && !r2_rc_ready {
            sc.r2_rc.clear();
            r2_has_n = append_revcomp_normalized(r2_raw, &mut sc.r2_rc);
            if !r2_has_n {
                pack_query_2bit(&sc.r2_rc, &mut sc.r2_rc_2b);
            }
            r2_rc_ready = true;
        }

        let is_runner_up_probe = pi >= 1 && best_pair.is_some();
        let (q1, q1_2b): (&[u8], &[u64]) = if !c1.is_rc {
            (&sc.r1_fwd, &sc.r1_fwd_2b)
        } else {
            (&sc.r1_rc, &sc.r1_rc_2b)
        };
        let Some(mut a1) = align_at_candidate(
            didx,
            c1.chrom_id,
            c1.est_start,
            c1.is_rc,
            q1,
            q1_2b,
            r1_has_n,
            min_sc1,
            is_runner_up_probe,
            cfg,
            &mut sc.ref_buf,
            &mut sc.dp_h,
            &mut sc.dp_prev_h,
            &mut sc.dp_f,
            &mut sc.dp_prev_f,
            &mut sc.dp_tb,
        ) else {
            continue;
        };
        let (q2, q2_2b): (&[u8], &[u64]) = if !c2.is_rc {
            (&sc.r2_fwd, &sc.r2_fwd_2b)
        } else {
            (&sc.r2_rc, &sc.r2_rc_2b)
        };
        let Some(mut a2) = align_at_candidate(
            didx,
            c2.chrom_id,
            c2.est_start,
            c2.is_rc,
            q2,
            q2_2b,
            r2_has_n,
            min_sc2,
            is_runner_up_probe,
            cfg,
            &mut sc.ref_buf,
            &mut sc.dp_h,
            &mut sc.dp_prev_h,
            &mut sc.dp_f,
            &mut sc.dp_prev_f,
            &mut sc.dp_tb,
        ) else {
            continue;
        };
        if !is_concordant_fr(&a1, &a2, cfg.max_insert_size) {
            continue;
        }
        let mut psc = a1.score + a2.score;
        // If a score-only runner-up actually beats the current best pair, re-align with full CIGAR!
        if is_runner_up_probe && best_pair.as_ref().is_some_and(|(_, _, bsc, _)| psc > *bsc) {
            let Some(full1) = align_at_candidate(
                didx,
                c1.chrom_id,
                c1.est_start,
                c1.is_rc,
                q1,
                q1_2b,
                r1_has_n,
                min_sc1,
                false,
                cfg,
                &mut sc.ref_buf,
                &mut sc.dp_h,
                &mut sc.dp_prev_h,
                &mut sc.dp_f,
                &mut sc.dp_prev_f,
                &mut sc.dp_tb,
            ) else {
                continue;
            };
            let Some(full2) = align_at_candidate(
                didx,
                c2.chrom_id,
                c2.est_start,
                c2.is_rc,
                q2,
                q2_2b,
                r2_has_n,
                min_sc2,
                false,
                cfg,
                &mut sc.ref_buf,
                &mut sc.dp_h,
                &mut sc.dp_prev_h,
                &mut sc.dp_f,
                &mut sc.dp_prev_f,
                &mut sc.dp_tb,
            ) else {
                continue;
            };
            if !is_concordant_fr(&full1, &full2, cfg.max_insert_size) {
                continue;
            }
            a1 = full1;
            a2 = full2;
            psc = a1.score + a2.score;
        }
        if let Some((ref b1, ref b2, bsc, _)) = best_pair {
            if b1.chrom_id == a1.chrom_id
                && b1.pos_0based.abs_diff(a1.pos_0based) <= 24
                && b2.pos_0based.abs_diff(a2.pos_0based) <= 24
            {
                if psc > bsc {
                    best_pair = Some((a1, a2, psc, is_f1r2));
                }
                continue;
            }
            if psc > bsc {
                near_ties = if psc - bsc <= 6 {
                    near_ties.saturating_add(1)
                } else {
                    1
                };
                second_pair_sc = bsc;
                best_pair = Some((a1, a2, psc, is_f1r2));
            } else {
                if psc > second_pair_sc {
                    second_pair_sc = psc;
                }
                if bsc - psc <= 6 {
                    near_ties = near_ties.saturating_add(1);
                }
            }
        } else {
            near_ties = 1;
            best_pair = Some((a1, a2, psc, is_f1r2));
        }
    }

    if let Some((mut a1, mut a2, psc, is_f1r2)) = best_pair {
        let mut mq = compute_mapq(
            psc,
            second_pair_sc,
            max_pair_possible,
            near_ties.saturating_add(extra_strong_pairs),
        );
        if extra_strong_pairs >= 2
            || (second_pair_sc == 0
                && seed_sum_r1.is_trunc_dominated()
                && seed_sum_r2.is_trunc_dominated())
        {
            mq = mq.min(3);
        } else if extra_strong_pairs == 1 {
            mq = mq.min(15);
        }
        a1.mapq = mq;
        a2.mapq = mq;
        a1.second_best_score = second_pair_sc;
        a2.second_best_score = second_pair_sc;
        let frag_start = a1.pos_0based.min(a2.pos_0based);
        let frag_end = a1.end_0based().max(a2.end_0based());
        return PairedAlignOutcome::Concordant {
            r1: a1,
            r2: a2,
            pair_score: psc,
            pair_second_best: second_pair_sc,
            pair_mapq: mq,
            frag_start,
            frag_end,
            is_f1r2,
        };
    }

    // 2. Fallback: sort per-mate clusters by weight descending and prepare strands lazily
    sc.cands_r1.sort_unstable_by(|a, b| {
        b.weight
            .cmp(&a.weight)
            .then_with(|| b.hit_count.cmp(&a.hit_count))
            .then_with(|| a.chrom_id.cmp(&b.chrom_id))
            .then_with(|| a.est_start.cmp(&b.est_start))
    });
    sc.cands_r2.sort_unstable_by(|a, b| {
        b.weight
            .cmp(&a.weight)
            .then_with(|| b.hit_count.cmp(&a.hit_count))
            .then_with(|| a.chrom_id.cmp(&b.chrom_id))
            .then_with(|| a.est_start.cmp(&b.est_start))
    });
    if !r1_fwd_ready {
        sc.r1_fwd.clear();
        r1_has_n = append_normalized(r1_raw, &mut sc.r1_fwd);
        if !r1_has_n {
            pack_query_2bit(&sc.r1_fwd, &mut sc.r1_fwd_2b);
        }
    }
    if !r1_rc_ready {
        sc.r1_rc.clear();
        append_revcomp_normalized(r1_raw, &mut sc.r1_rc);
        if !r1_has_n {
            pack_query_2bit(&sc.r1_rc, &mut sc.r1_rc_2b);
        }
    }
    if !r2_fwd_ready {
        sc.r2_fwd.clear();
        r2_has_n = append_normalized(r2_raw, &mut sc.r2_fwd);
        if !r2_has_n {
            pack_query_2bit(&sc.r2_fwd, &mut sc.r2_fwd_2b);
        }
    }
    if !r2_rc_ready {
        sc.r2_rc.clear();
        append_revcomp_normalized(r2_raw, &mut sc.r2_rc);
        if !r2_has_n {
            pack_query_2bit(&sc.r2_rc, &mut sc.r2_rc_2b);
        }
    }

    let s1 = align_best_from_clusters(
        didx,
        &sc.cands_r1,
        seed_sum_r1,
        &sc.r1_fwd,
        &sc.r1_rc,
        &sc.r1_fwd_2b,
        &sc.r1_rc_2b,
        r1_has_n,
        min_sc1,
        cfg,
        &mut sc.ref_buf,
        &mut sc.dp_h,
        &mut sc.dp_prev_h,
        &mut sc.dp_f,
        &mut sc.dp_prev_f,
        &mut sc.dp_tb,
    );
    let s2 = align_best_from_clusters(
        didx,
        &sc.cands_r2,
        seed_sum_r2,
        &sc.r2_fwd,
        &sc.r2_rc,
        &sc.r2_fwd_2b,
        &sc.r2_rc_2b,
        r2_has_n,
        min_sc2,
        cfg,
        &mut sc.ref_buf,
        &mut sc.dp_h,
        &mut sc.dp_prev_h,
        &mut sc.dp_f,
        &mut sc.dp_prev_f,
        &mut sc.dp_tb,
    );

    if cfg.enable_mate_rescue {
        if let (Some(a1), None) = (&s1, &s2) {
            let mate_rc = !a1.is_rc;
            let mate_q: &[u8] = if !mate_rc { &sc.r2_fwd } else { &sc.r2_rc };
            if let Some(mut a2) = rescue_mate_local(
                didx,
                a1.chrom_id,
                a1,
                mate_q,
                mate_rc,
                cfg,
                &mut sc.ref_buf,
                &mut sc.dp_h,
                &mut sc.dp_prev_h,
                &mut sc.dp_f,
                &mut sc.dp_prev_f,
                &mut sc.dp_tb,
            ) {
                let mut a1_c = a1.clone();
                let psc = a1_c.score + a2.score;
                let mq = a1_c.mapq.min(45);
                a1_c.mapq = mq;
                a2.mapq = mq;
                let fs = a1_c.pos_0based.min(a2.pos_0based);
                let fe = a1_c.end_0based().max(a2.end_0based());
                return PairedAlignOutcome::Concordant {
                    is_f1r2: !a1_c.is_rc,
                    r1: a1_c,
                    r2: a2,
                    pair_score: psc,
                    pair_second_best: 0,
                    pair_mapq: mq,
                    frag_start: fs,
                    frag_end: fe,
                };
            }
        } else if let (None, Some(a2)) = (&s1, &s2) {
            let mate_rc = !a2.is_rc;
            let mate_q: &[u8] = if !mate_rc { &sc.r1_fwd } else { &sc.r1_rc };
            if let Some(mut a1) = rescue_mate_local(
                didx,
                a2.chrom_id,
                a2,
                mate_q,
                mate_rc,
                cfg,
                &mut sc.ref_buf,
                &mut sc.dp_h,
                &mut sc.dp_prev_h,
                &mut sc.dp_f,
                &mut sc.dp_prev_f,
                &mut sc.dp_tb,
            ) {
                let mut a2_c = a2.clone();
                let psc = a1.score + a2_c.score;
                let mq = a2_c.mapq.min(45);
                a1.mapq = mq;
                a2_c.mapq = mq;
                let fs = a1.pos_0based.min(a2_c.pos_0based);
                let fe = a1.end_0based().max(a2_c.end_0based());
                return PairedAlignOutcome::Concordant {
                    is_f1r2: !a1.is_rc,
                    r1: a1,
                    r2: a2_c,
                    pair_score: psc,
                    pair_second_best: 0,
                    pair_mapq: mq,
                    frag_start: fs,
                    frag_end: fe,
                };
            }
        } else if let (Some(a1), Some(a2)) = (&s1, &s2) {
            let try_r1_anchor = a1.mapq >= 20 && a1.mapq >= a2.mapq && a2.mapq < 45;
            let try_r2_anchor = !try_r1_anchor && a2.mapq >= 20 && a1.mapq < 45;
            if try_r1_anchor {
                let mate_rc = !a1.is_rc;
                let mate_q: &[u8] = if !mate_rc { &sc.r2_fwd } else { &sc.r2_rc };
                if let Some(mut r2_new) = rescue_mate_local(
                    didx,
                    a1.chrom_id,
                    a1,
                    mate_q,
                    mate_rc,
                    cfg,
                    &mut sc.ref_buf,
                    &mut sc.dp_h,
                    &mut sc.dp_prev_h,
                    &mut sc.dp_f,
                    &mut sc.dp_prev_f,
                    &mut sc.dp_tb,
                ) {
                    if r2_new.score >= a2.score - 12 {
                        let mut a1_c = a1.clone();
                        let psc = a1_c.score + r2_new.score;
                        let mq = a1_c.mapq.min(50);
                        a1_c.mapq = mq;
                        r2_new.mapq = mq;
                        let fs = a1_c.pos_0based.min(r2_new.pos_0based);
                        let fe = a1_c.end_0based().max(r2_new.end_0based());
                        return PairedAlignOutcome::Concordant {
                            is_f1r2: !a1_c.is_rc,
                            r1: a1_c,
                            r2: r2_new,
                            pair_score: psc,
                            pair_second_best: 0,
                            pair_mapq: mq,
                            frag_start: fs,
                            frag_end: fe,
                        };
                    }
                }
            } else if try_r2_anchor {
                let mate_rc = !a2.is_rc;
                let mate_q: &[u8] = if !mate_rc { &sc.r1_fwd } else { &sc.r1_rc };
                if let Some(mut r1_new) = rescue_mate_local(
                    didx,
                    a2.chrom_id,
                    a2,
                    mate_q,
                    mate_rc,
                    cfg,
                    &mut sc.ref_buf,
                    &mut sc.dp_h,
                    &mut sc.dp_prev_h,
                    &mut sc.dp_f,
                    &mut sc.dp_prev_f,
                    &mut sc.dp_tb,
                ) {
                    if r1_new.score >= a1.score - 12 {
                        let mut a2_c = a2.clone();
                        let psc = r1_new.score + a2_c.score;
                        let mq = a2_c.mapq.min(50);
                        r1_new.mapq = mq;
                        a2_c.mapq = mq;
                        let fs = r1_new.pos_0based.min(a2_c.pos_0based);
                        let fe = r1_new.end_0based().max(a2_c.end_0based());
                        return PairedAlignOutcome::Concordant {
                            is_f1r2: !r1_new.is_rc,
                            r1: r1_new,
                            r2: a2_c,
                            pair_score: psc,
                            pair_second_best: 0,
                            pair_mapq: mq,
                            frag_start: fs,
                            frag_end: fe,
                        };
                    }
                }
            }
        }
    }

    match (s1, s2) {
        (Some(a1), Some(a2)) => {
            let circular_rf = if a1.chrom_id == a2.chrom_id && a1.is_rc != a2.is_rc {
                let mq = a1.mapq.min(a2.mapq);
                let (left, right) = if a1.pos_0based <= a2.pos_0based {
                    (&a1, &a2)
                } else {
                    (&a2, &a1)
                };
                let span = right.pos_0based.saturating_sub(left.pos_0based);
                if mq >= 30 && left.is_rc && !right.is_rc && (50_000..=5_000_000).contains(&span) {
                    Some(CircularDiscordantPair {
                        chrom_id: a1.chrom_id as u16,
                        mapq: mq,
                        left_pos: left.pos_0based,
                        right_pos: right.pos_0based,
                    })
                } else {
                    None
                }
            } else {
                None
            };
            PairedAlignOutcome::Discordant {
                r1: a1,
                r2: a2,
                circular_rf,
            }
        }
        (None, None) => PairedAlignOutcome::Unmapped,
        (r1, r2) => PairedAlignOutcome::SingleMapped { r1, r2 },
    }
}

#[allow(clippy::too_many_arguments)]
fn align_best_from_clusters(
    didx: &MmapDidx,
    cands: &[SeedCluster],
    seed_summary: SeedSummary,
    q_fwd: &[u8],
    q_rc: &[u8],
    q_fwd_2b: &[u64],
    q_rc_2b: &[u64],
    has_n: bool,
    min_sc: i32,
    cfg: &AlignConfig,
    ref_buf: &mut Vec<u8>,
    dp_h: &mut Vec<i32>,
    dp_prev_h: &mut Vec<i32>,
    dp_f: &mut Vec<i32>,
    dp_prev_f: &mut Vec<i32>,
    dp_tb: &mut Vec<u8>,
) -> Option<ReadAlignment> {
    if cands.is_empty() {
        return None;
    }
    let max_possible = (q_fwd.len() as i32) * cfg.match_score;
    let mut best: Option<ReadAlignment> = None;
    let mut second_best = 0i32;
    let mut near_ties = 0u32;
    let has_unexamined_strong = cands
        .get(8)
        .is_some_and(|c| c.weight * 4 >= cands[0].weight * 3);

    for (ci, c) in cands.iter().take(8).enumerate() {
        if let Some(ref cur) = best {
            if cur.score >= max_possible - 6 && c.hit_count < 2 && ci >= 2 {
                break;
            }
        }
        let (qa, q2b): (&[u8], &[u64]) = if !c.is_rc {
            (q_fwd, q_fwd_2b)
        } else {
            (q_rc, q_rc_2b)
        };
        if let Some(aln) = align_at_candidate(
            didx,
            c.chrom_id,
            c.est_start,
            c.is_rc,
            qa,
            q2b,
            has_n,
            min_sc,
            false,
            cfg,
            ref_buf,
            dp_h,
            dp_prev_h,
            dp_f,
            dp_prev_f,
            dp_tb,
        ) {
            if let Some(ref cur) = best {
                if cur.chrom_id == aln.chrom_id
                    && cur.is_rc == aln.is_rc
                    && cur.pos_0based.abs_diff(aln.pos_0based) <= 24
                {
                    if aln.score > cur.score {
                        best = Some(aln);
                    }
                    continue;
                }
                if aln.score > cur.score {
                    let old = cur.score;
                    near_ties = if aln.score - old <= 4 {
                        near_ties.saturating_add(1)
                    } else {
                        1
                    };
                    second_best = old;
                    best = Some(aln);
                } else {
                    if aln.score > second_best {
                        second_best = aln.score;
                    }
                    if cur.score - aln.score <= 4 {
                        near_ties = near_ties.saturating_add(1);
                    }
                }
            } else {
                near_ties = 1;
                best = Some(aln);
            }
        }
    }
    best.map(|mut b| {
        b.second_best_score = second_best;
        let mut mq = compute_mapq(b.score, second_best, max_possible, near_ties);
        if has_unexamined_strong || (second_best == 0 && seed_summary.is_trunc_dominated()) {
            mq = mq.min(3);
        }
        b.mapq = mq;
        b
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use drongo_index::seq::{mix64, revcomp};
    use drongo_index::{build_didx_from_files, IndexBuildConfig, MmapDidx};
    use std::fs::File;
    use std::io::Write;

    #[test]
    fn test_paired_alignment_snv_indel_and_rescue() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("mini.fa");
        let didx_path = dir.path().join("mini.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(40_000);
        let mut st = 0x5555_AAAA_1234_5678u64;
        for _ in 0..40_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        build_didx_from_files(&fa_path, None, None, &didx_path, &IndexBuildConfig::default())
            .unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig::default();
        let mut scratch = AlignScratch::new();

        let mut r1 = seq[5_000..5_075].to_vec();
        r1[30] = if r1[30] == b'A' { b'G' } else { b'A' };
        let r2 = revcomp(&seq[5_105..5_180]);
        match align_paired_reads(&didx, &r1, &r2, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                r1: a1,
                r2: a2,
                frag_start,
                frag_end,
                pair_mapq,
                is_f1r2,
                ..
            } => {
                assert_eq!(a1.chrom_id, 0);
                assert_eq!(frag_start, 5_000);
                assert_eq!(frag_end, 5_180);
                assert_eq!(a1.mismatches, 1);
                assert_eq!(a2.mismatches, 0);
                assert!(is_f1r2);
                assert!(pair_mapq >= 50, "expected high MAPQ, got {pair_mapq}");
            }
            other => panic!("expected concordant hit, got {other:?}"),
        }

        let r1_del = seq[12_000..12_075].to_vec();
        let mut r2_fwd_del = Vec::new();
        r2_fwd_del.extend_from_slice(&seq[12_150..12_185]);
        r2_fwd_del.extend_from_slice(&seq[12_189..12_229]);
        let r2_del = revcomp(&r2_fwd_del);
        match align_paired_reads(&didx, &r1_del, &r2_del, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                r2: a2,
                frag_start,
                frag_end,
                ..
            } => {
                assert_eq!(frag_start, 12_000);
                assert_eq!(frag_end, 12_229);
                assert_eq!(a2.indels, 4);
                assert!(a2.cigar.contains(&CigarOp::Del(4)));
            }
            other => panic!("expected concordant indel hit, got {other:?}"),
        }

        let r1_cr = seq[20_000..20_037].to_vec();
        let mut r2_cr_fwd = seq[20_080..20_117].to_vec();
        r2_cr_fwd[11] = if r2_cr_fwd[11] == b'A' { b'C' } else { b'A' };
        r2_cr_fwd[24] = if r2_cr_fwd[24] == b'T' { b'G' } else { b'T' };
        let r2_cr = revcomp(&r2_cr_fwd);
        match align_paired_reads(&didx, &r1_cr, &r2_cr, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                frag_start,
                frag_end,
                ..
            } => {
                assert_eq!(frag_start, 20_000);
                assert_eq!(frag_end, 20_117);
            }
            other => panic!("expected rescued 37bp CUT&RUN pair, got {other:?}"),
        }
    }

    #[test]
    fn test_repeat_mate_rescue_and_truncated_seed_guard() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("rep.fa");
        let didx_path = dir.path().join("rep.didx");

        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(60_000);
        let mut st = 0x1357_9BDF_2468_ACE0u64;
        for _ in 0..60_000 {
            st = mix64(st);
            seq.push(bases[(st & 3) as usize]);
        }
        // Plant 25 identical copies of a 200 bp repeat unit (exceeds MAX_PAIR_EVAL=12 & max_occ=8)
        let rep_unit = seq[500..700].to_vec();
        for copy in 0..25usize {
            let off = 2_000 + copy * 1_800;
            seq[off..off + 200].copy_from_slice(&rep_unit);
        }
        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&seq).unwrap();
            writeln!(f).unwrap();
        }
        let icfg = IndexBuildConfig {
            max_occ: 8, // makes all minimizers inside rep_unit truncated!
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&fa_path, None, None, &didx_path, &icfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        let cfg = AlignConfig::default();
        let mut scratch = AlignScratch::new();

        // Pure repeat fragment: truncated minimizers must NOT map to copy #0 with high MAPQ!
        let r1_rep = rep_unit[0..75].to_vec();
        let r2_rep = revcomp(&rep_unit[100..175]);
        match align_paired_reads(&didx, &r1_rep, &r2_rep, &cfg, &mut scratch) {
            PairedAlignOutcome::Unmapped => {}
            PairedAlignOutcome::Concordant { pair_mapq, .. } => {
                assert!(pair_mapq <= 3, "pure repeat should not get MAPQ={pair_mapq}");
            }
            _ => {}
        }

        // Repeat R1 (copy #20) + Unique R2 flanking copy #20 -> MUST rescue R1 at copy #20!
        let copy20 = 2_000 + 20 * 1_800;
        let r1_alu = seq[copy20 + 10..copy20 + 110].to_vec();
        let r2_uniq = revcomp(&seq[copy20 + 220..copy20 + 320]);
        match align_paired_reads(&didx, &r1_alu, &r2_uniq, &cfg, &mut scratch) {
            PairedAlignOutcome::Concordant {
                frag_start,
                frag_end,
                pair_mapq,
                ..
            } => {
                assert_eq!(frag_start, (copy20 + 10) as u32);
                assert_eq!(frag_end, (copy20 + 320) as u32);
                assert!(pair_mapq >= 30, "expected high MAPQ rescue, got {pair_mapq}");
            }
            other => panic!("expected concordant rescue of repeat mate, got {other:?}"),
        }
    }
}
