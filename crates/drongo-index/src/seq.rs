//! DNA sequence primitives: 2-bit word packing/unpacking (`u64`, 32 bases/word, LSB-first),
//! fast 64-bit XOR mismatch counting, bijective k-mer hashing (`mix_bits_34/38/42`),
//! 8-wide SWAR + O(n) monotonic-deque canonical minimizer extraction, and chromosome normalization.

use std::collections::VecDeque;

/// Lookup table mapping ASCII byte -> 2-bit DNA value (`A=0, C=1, G=2, T/U=3`, else `0xFF`).
pub const ASCII_TO_2BIT: [u8; 256] = {
    let mut lut = [0xFFu8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut[b'U' as usize] = 3;
    lut[b'u' as usize] = 3;
    lut
};

/// Lookup table mapping 2-bit value (`0..=3`) -> uppercase ASCII base.
pub const TWOBIT_TO_ASCII: [u8; 4] = *b"ACGT";

/// 1 KiB L1-resident LUT unpacking 4 LSB-first 2-bit bases (1 byte) -> 4 uppercase ASCII bases.
pub const BYTE_TO_4ASCII: [[u8; 4]; 256] = {
    let mut lut = [[b'A'; 4]; 256];
    let mut i = 0usize;
    while i < 256 {
        lut[i] = [
            TWOBIT_TO_ASCII[i & 3],
            TWOBIT_TO_ASCII[(i >> 2) & 3],
            TWOBIT_TO_ASCII[(i >> 4) & 3],
            TWOBIT_TO_ASCII[(i >> 6) & 3],
        ];
        i += 1;
    }
    lut
};

/// Lookup table mapping ASCII byte -> uppercase normalized ASCII (`A/C/G/T`, else `N`).
pub const ASCII_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'A';
    lut[b'a' as usize] = b'A';
    lut[b'C' as usize] = b'C';
    lut[b'c' as usize] = b'C';
    lut[b'G' as usize] = b'G';
    lut[b'g' as usize] = b'G';
    lut[b'T' as usize] = b'T';
    lut[b't' as usize] = b'T';
    lut[b'U' as usize] = b'T';
    lut[b'u' as usize] = b'T';
    lut
};

/// Lookup table mapping ASCII byte -> uppercase complement (`A<->T`, `C<->G`, else `N`).
pub const ASCII_RC_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'T';
    lut[b'a' as usize] = b'T';
    lut[b'C' as usize] = b'G';
    lut[b'c' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'g' as usize] = b'C';
    lut[b'T' as usize] = b'A';
    lut[b't' as usize] = b'A';
    lut[b'U' as usize] = b'A';
    lut[b'u' as usize] = b'A';
    lut
};

#[inline]
pub fn base_to_2bit(b: u8) -> u8 {
    ASCII_TO_2BIT[b as usize]
}

#[inline]
pub const fn decode_base_2bit(v: u8) -> u8 {
    TWOBIT_TO_ASCII[(v & 0x03) as usize]
}

#[inline]
pub fn is_ambiguous(b: u8) -> bool {
    ASCII_TO_2BIT[b as usize] == 0xFF
}

#[inline]
pub fn complement_base(b: u8) -> u8 {
    ASCII_RC_NORM[b as usize]
}

/// Append uppercase-normalized sequence (`A/C/G/T/N`) to `dst`. Returns `true` if any `N` was seen.
pub fn append_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let mut has_ambig = false;
    dst.reserve(seq.len());
    for &b in seq {
        let nb = ASCII_NORM[b as usize];
        if nb == b'N' {
            has_ambig = true;
        }
        dst.push(nb);
    }
    has_ambig
}

/// Append uppercase reverse-complemented (`A/C/G/T/N`) sequence to `dst`. Returns `true` if any `N` was seen.
pub fn append_revcomp_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let mut has_ambig = false;
    dst.reserve(seq.len());
    for &b in seq.iter().rev() {
        let cb = ASCII_RC_NORM[b as usize];
        if cb == b'N' {
            has_ambig = true;
        }
        dst.push(cb);
    }
    has_ambig
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    append_revcomp_normalized(seq, &mut out);
    out
}

/// Loris-compatible canonical chromosome normalization (`chr1` -> `1`, `chrX` -> `X`, `chrM`/`MT` -> `MT`).
/// Ensures strict interoperability with Loris `.lann v1` and `.fp_sites.tsv.gz`.
pub fn canonical_chrom_loris(name: &str) -> String {
    let trimmed = name.trim();
    let stripped = if trimmed.len() >= 3 && trimmed[..3].eq_ignore_ascii_case("chr") {
        &trimmed[3..]
    } else {
        trimmed
    };
    if stripped.eq_ignore_ascii_case("M") || stripped.eq_ignore_ascii_case("MT") {
        "MT".to_owned()
    } else if stripped.eq_ignore_ascii_case("X") {
        "X".to_owned()
    } else if stripped.eq_ignore_ascii_case("Y") {
        "Y".to_owned()
    } else {
        stripped.to_owned()
    }
}

/// UCSC-style chromosome normalization (`1..22, X, Y, M/MT` -> `chr1..chr22, chrX, chrY, chrM`).
pub fn canonical_chrom_ucsc(raw: &str) -> String {
    let c = canonical_chrom_loris(raw);
    if c == "MT" {
        "chrM".to_owned()
    } else if c == "X" || c == "Y" || (!c.is_empty() && c.len() <= 2 && c.bytes().all(|b| b.is_ascii_digit())) {
        format!("chr{c}")
    } else {
        raw.trim().to_owned()
    }
}

/// Pack ASCII DNA slice into `u64` words (32 bases/word, LSB-first: base `i` in bits `2*i..2*i+2`).
/// Ambiguous bases (`N`) are packed as `0` (`A`) and tracked separately in `BlockHasN`/`NRuns`.
/// Returns `true` if any ambiguous base was encountered.
pub fn pack_2bit_words(seq: &[u8], out: &mut Vec<u64>) -> bool {
    out.clear();
    let n_words = seq.len().div_ceil(32);
    out.reserve(n_words);
    let mut has_n = false;
    let mut i = 0usize;
    let n = seq.len();
    while i < n {
        let end = (i + 32).min(n);
        let mut word = 0u64;
        for (j, &b) in seq[i..end].iter().enumerate() {
            let v = ASCII_TO_2BIT[b as usize];
            if v >= 4 {
                has_n = true;
            } else {
                word |= (v as u64) << (2 * j);
            }
        }
        out.push(word);
        i = end;
    }
    has_n
}

/// Extract a 2-bit base (`0..=3`) at 0-based `base_pos` inside a `u64` 2-bit packed genome slice.
#[inline(always)]
pub fn get_2bit_word_val(words: &[u64], base_pos: usize) -> u8 {
    let w = words[base_pos >> 5];
    ((w >> ((base_pos & 31) * 2)) & 0x03) as u8
}

/// Extract an uppercase ASCII base (`A/C/G/T`) at 0-based `base_pos`.
#[inline(always)]
pub fn get_2bit_word_ascii(words: &[u64], base_pos: usize) -> u8 {
    TWOBIT_TO_ASCII[get_2bit_word_val(words, base_pos) as usize]
}

/// Unpack `len` bases starting at `base_pos` from `u64`-word 2-bit genome into `dst`,
/// using the 1 KiB L1-resident `BYTE_TO_4ASCII` LUT (4 bases per step).
pub fn unpack_2bit_words_into(words: &[u64], base_pos: usize, len: usize, dst: &mut Vec<u8>) {
    dst.clear();
    dst.reserve(len);
    if len == 0 {
        return;
    }
    let mut pos = base_pos;
    let mut rem = len;
    while rem > 0 {
        let wi = pos >> 5;
        let bo = pos & 31;
        let take = rem.min(32 - bo);
        let mut w = words[wi] >> (bo * 2);
        let mut left = take;
        while left >= 4 {
            dst.extend_from_slice(&BYTE_TO_4ASCII[(w & 0xFF) as usize]);
            w >>= 8;
            left -= 4;
        }
        while left > 0 {
            dst.push(TWOBIT_TO_ASCII[(w & 0x03) as usize]);
            w >>= 2;
            left -= 1;
        }
        pos += take;
        rem -= take;
    }
}

/// Read up to 32 bases (`<= 32`) starting at `base_pos` from `words` as an LSB-first `u64`.
#[inline(always)]
pub fn load_2bit_chunk32(words: &[u64], base_pos: usize) -> u64 {
    let wi = base_pos >> 5;
    let bo = base_pos & 31;
    if bo == 0 {
        words[wi]
    } else {
        let shift = bo * 2;
        let lo = words[wi] >> shift;
        let hi = words.get(wi + 1).copied().unwrap_or(0) << (64 - shift);
        lo | hi
    }
}

/// Count exact 2-bit mismatches between packed query `q_words` (`q_len` bases) and `ref_words`
/// starting at `ref_base_pos` using 64-bit XOR + `popcnt` (32 bases/step), also tracking
/// `(first_mm_pos, last_mm_pos)` in `0..q_len` with zero extra work on matching words.
/// Early-exits as soon as mismatches exceed `max_mm`.
#[inline]
pub fn count_mismatches_2bit_xor_bounds(
    q_words: &[u64],
    q_len: usize,
    ref_words: &[u64],
    ref_base_pos: usize,
    max_mm: u32,
) -> (u32, usize, usize) {
    const EVEN_MASK: u64 = 0x5555_5555_5555_5555;
    let mut mm = 0u32;
    let mut first_mm = usize::MAX;
    let mut last_mm = 0usize;
    let mut rem = q_len;
    let mut rpos = ref_base_pos;
    let mut q_base = 0usize;
    for &qw in q_words {
        if rem == 0 {
            break;
        }
        let rw = load_2bit_chunk32(ref_words, rpos);
        let mut diff = qw ^ rw;
        if rem < 32 {
            let mask = (1u64 << (rem * 2)) - 1;
            diff &= mask;
            rem = 0;
        } else {
            rem -= 32;
            rpos += 32;
        }
        let mm_bits = (diff | (diff >> 1)) & EVEN_MASK;
        if mm_bits != 0 {
            let c = mm_bits.count_ones();
            if mm == 0 {
                first_mm = q_base + ((mm_bits.trailing_zeros() as usize) >> 1);
            }
            last_mm = q_base + (31 - ((mm_bits.leading_zeros() as usize) >> 1));
            mm += c;
            if mm > max_mm {
                return (mm, first_mm, last_mm);
            }
        }
        q_base += 32;
    }
    (mm, first_mm, last_mm)
}

/// Count exact 2-bit mismatches between packed query `q_words` (`q_len` bases) and `ref_words`
/// starting at `ref_base_pos` using 64-bit XOR + `popcnt` (32 bases/step).
/// Early-exits as soon as mismatches exceed `max_mm`.
#[inline]
pub fn count_mismatches_2bit_xor(
    q_words: &[u64],
    q_len: usize,
    ref_words: &[u64],
    ref_base_pos: usize,
    max_mm: u32,
) -> u32 {
    count_mismatches_2bit_xor_bounds(q_words, q_len, ref_words, ref_base_pos, max_mm).0
}

/// Deterministic SplitMix64 finalizer for uniform bit diffusion.
#[inline(always)]
pub const fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Returns `true` if `hash_bits >= 2 * k`, making the k-mer mixer strictly bijective (0 collisions).
#[inline(always)]
pub const fn is_bijective_hash(k: usize, hash_bits: u32) -> bool {
    (2 * k) as u32 <= hash_bits && hash_bits <= 54
}

/// Invertible 34-bit mixer (`k = 17` bijective, zero collisions).
#[inline(always)]
pub const fn mix_bits_34(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 34) - 1;
    x &= MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 13;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 17;
    x
}

/// Invertible 38-bit mixer (`k = 19` bijective, zero collisions).
#[inline(always)]
pub const fn mix_bits_38(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 38) - 1;
    x &= MASK;
    x ^= x >> 19;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 15;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 19;
    x
}

/// Invertible 42-bit mixer (`k = 21` bijective, zero collisions).
#[inline(always)]
pub const fn mix_bits_42(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 42) - 1;
    x &= MASK;
    x ^= x >> 21;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 21;
    x
}

#[inline(always)]
const fn mix_bits_hoisted(mut x: u64, mask: u64, s1: u32, s2: u32) -> u64 {
    x ^= x >> s1;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & mask;
    x ^= x >> s2;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & mask;
    x ^= x >> s1;
    x
}

/// Fast invertible bit-mixer mapping a canonical k-mer into `hash_bits` (`16..=54`) bits.
#[inline(always)]
pub const fn hash_kmer(canon: u64, hash_bits: u32) -> u64 {
    if hash_bits == 34 {
        mix_bits_34(canon)
    } else if hash_bits == 38 {
        mix_bits_38(canon)
    } else if hash_bits == 42 {
        mix_bits_42(canon)
    } else {
        let mask = (1u64 << hash_bits) - 1;
        let s1 = hash_bits / 2;
        let s2 = if s1 > 4 { s1 - 4 } else { 1 };
        mix_bits_hoisted(canon & mask, mask, s1, s2)
    }
}

/// One extracted canonical minimizer with its hash, 0-based position, and strand.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct Minimizer {
    pub hash: u64,
    pub pos: u32,
    pub is_rc: bool,
}

#[inline(always)]
fn pack_min_key(hash: u64, pos: u32, is_rc: bool) -> u64 {
    debug_assert!(pos < 32768);
    (hash << 16) | (((32767 - pos) as u64) << 1) | (is_rc as u64)
}

#[inline(always)]
fn compress_2bit_per_byte(x: u64) -> u64 {
    let x1 = (x | (x >> 6)) & 0x000F_000F_000F_000F;
    let x2 = (x1 | (x1 >> 12)) & 0x0000_00FF_0000_00FF;
    (x2 | (x2 >> 24)) & 0xFFFF
}

#[inline(always)]
fn decode_8_swar(chunk: &[u8; 8]) -> (u64, u64) {
    let raw_le = u64::from_le_bytes(*chunk);
    let raw_be = u64::from_be_bytes(*chunk);
    let v_be = (raw_be >> 1) & 0x0303_0303_0303_0303;
    let code_be = v_be ^ ((v_be >> 1) & 0x0101_0101_0101_0101);
    let p8 = compress_2bit_per_byte(code_be);

    let v_le = (raw_le >> 1) & 0x0303_0303_0303_0303;
    let code_le = v_le ^ ((v_le >> 1) & 0x0101_0101_0101_0101);
    let comp_le = code_le ^ 0x0303_0303_0303_0303;
    let r8 = compress_2bit_per_byte(comp_le);
    (p8, r8)
}

/// Stream all unique canonical minimizers `(hash, pos, is_rc)` from ASCII `seq`, breaking at `N`.
/// Zero heap allocations for all `w <= 60`:
/// - `w == 8` uses 8-wide SWAR with running-min eviction tracking
/// - Any `w <= 60` (including default GRCh38 `w = 10`) uses 8-base SWAR k-mer decoding + stack ring monotonic deque
/// - `w > 60` falls back to a heap `VecDeque`.
pub fn for_each_minimizer(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut f: impl FnMut(Minimizer),
) {
    debug_assert!((5..=27).contains(&k) && k % 2 == 1, "k must be odd in 5..=27");
    debug_assert!(w >= 1);
    if seq.len() < k {
        return;
    }

    let mut start = 0usize;
    let n = seq.len();
    let mut deque_opt: Option<VecDeque<(u64, u32, bool)>> = None;

    while start < n {
        while start < n && is_ambiguous(seq[start]) {
            start += 1;
        }
        let mut end = start;
        while end < n && !is_ambiguous(seq[end]) {
            end += 1;
        }
        if end - start >= k {
            let sub = &seq[start..end];
            if w == 8 && k <= 24 && hash_bits <= 48 && sub.len() >= k + 7 {
                extract_w8_swar(sub, start as u32, k, hash_bits, &mut f);
            } else if w <= 60 && k <= 24 {
                extract_swar_ring_deque(sub, start as u32, k, w, hash_bits, &mut f);
            } else {
                let dq = deque_opt.get_or_insert_with(|| VecDeque::with_capacity(w + 2));
                extract_deque(sub, start as u32, k, w, hash_bits, dq, &mut f);
            }
        }
        start = end;
    }
}

/// Zero-allocation 8-base SWAR k-mer decoder feeding a 64-slot stack monotonic ring deque for any
/// `w <= 60` (accelerates default GRCh38 `w = 10` and removes per-read heap `VecDeque` malloc/free).
fn extract_swar_ring_deque(
    sub: &[u8],
    base_offset: u32,
    k: usize,
    w: usize,
    hash_bits: u32,
    f: &mut impl FnMut(Minimizer),
) {
    const RING_MASK: usize = 63;
    let mut ring = [(0u64, 0u32, false); 64];
    let mut head = 0usize;
    let mut tail = 0usize;

    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let rc_shift2 = 2 * k;
    let mut fwd = 0u64;
    let mut rc = 0u64;

    for &b in &sub[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    let num_kmers = sub.len() - k + 1;
    let w_u32 = w as u32;
    let mut last_emitted_pos = u32::MAX;
    let mut push_kmer = |h: u64, kpos: u32, is_rc: bool| {
        while head != tail {
            let back_idx = tail.wrapping_sub(1) & RING_MASK;
            if ring[back_idx].0 >= h {
                tail = back_idx;
            } else {
                break;
            }
        }
        ring[tail] = (h, kpos, is_rc);
        tail = (tail + 1) & RING_MASK;

        let min_valid_pos = kpos.saturating_sub(w_u32 - 1);
        while head != tail && ring[head].1 < min_valid_pos {
            head = (head + 1) & RING_MASK;
        }
        if (kpos as usize) + 1 >= w || (kpos as usize) + 1 == num_kmers {
            let (mh, mp, mrc) = ring[head];
            let abs_pos = base_offset + mp;
            if abs_pos != last_emitted_pos {
                last_emitted_pos = abs_pos;
                f(Minimizer {
                    hash: mh,
                    pos: abs_pos,
                    is_rc: mrc,
                });
            }
        }
    };

    let mut global_k = 0usize;
    while global_k + 8 <= num_kmers {
        let ch: &[u8; 8] = sub[global_k + k - 1..global_k + k + 7]
            .try_into()
            .expect("8-byte slice");
        let (p8, r8) = decode_8_swar(ch);
        let fw = (fwd << 16) | p8;
        let rw = rc | (r8 << rc_shift2);
        fwd = fw & kmer_mask;
        rc = (rw >> 16) & kmer_mask;

        const SHIFTS: [(u32, u32, usize); 8] = [
            (14, 2, 0),
            (12, 4, 1),
            (10, 6, 2),
            (8, 8, 3),
            (6, 10, 4),
            (4, 12, 5),
            (2, 14, 6),
            (0, 16, 7),
        ];
        for (fs, rs, j) in SHIFTS {
            let fi = (fw >> fs) & kmer_mask;
            let ri = (rw >> rs) & kmer_mask;
            let is_rc = ri < fi;
            let canon = if is_rc { ri } else { fi };
            let h = hash_kmer(canon, hash_bits);
            push_kmer(h, (global_k + j) as u32, is_rc);
        }
        global_k += 8;
    }
    while global_k < num_kmers {
        let c = ASCII_TO_2BIT[sub[global_k + k - 1] as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = hash_kmer(canon, hash_bits);
        push_kmer(h, global_k as u32, is_rc);
        global_k += 1;
    }
}

fn extract_w8_swar(
    sub: &[u8],
    base_offset: u32,
    k: usize,
    hash_bits: u32,
    f: &mut impl FnMut(Minimizer),
) {
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let rc_shift2 = 2 * k;
    let mut fwd = 0u64;
    let mut rc = 0u64;

    for &b in &sub[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    // Process in <= 32,000 bp slices so local_idx fits in 15 bits of `pack_min_key`.
    let num_kmers = sub.len() - k + 1;
    let mut ring = [u64::MAX; 8];
    let mut cur_min = u64::MAX;
    let mut last_emitted_pos = u32::MAX;
    let mut global_k = 0usize;
    let mut slice_base = 0usize;

    while global_k < num_kmers {
        let local_idx = global_k - slice_base;
        if local_idx >= 32_000 {
            // Re-anchor ring timestamps by a multiple of 8 so ring[pos_j & 7] stays phase-aligned!
            let shift = (local_idx - 7) & !7;
            slice_base += shift;
            for slot in &mut ring {
                if *slot != u64::MAX {
                    let h = *slot >> 16;
                    let old_p = 32767 - ((*slot >> 1) & 32767) as u32;
                    let is_rc = (*slot & 1) != 0;
                    let new_p = old_p.saturating_sub(shift as u32);
                    *slot = pack_min_key(h, new_p, is_rc);
                }
            }
            cur_min = (ring[0].min(ring[1]))
                .min(ring[2].min(ring[3]))
                .min((ring[4].min(ring[5])).min(ring[6].min(ring[7])));
        }
        let local_idx = global_k - slice_base;

        if global_k + 8 <= num_kmers && local_idx + 8 < 32_768 {
            let ch: &[u8; 8] = sub[global_k + k - 1..global_k + k + 7]
                .try_into()
                .expect("8-byte slice");
            let (p8, r8) = decode_8_swar(ch);
            let fw = (fwd << 16) | p8;
            let rw = rc | (r8 << rc_shift2);
            fwd = fw & kmer_mask;
            rc = (rw >> 16) & kmer_mask;

            const SHIFTS: [(u32, u32, usize); 8] = [
                (14, 2, 0),
                (12, 4, 1),
                (10, 6, 2),
                (8, 8, 3),
                (6, 10, 4),
                (4, 12, 5),
                (2, 14, 6),
                (0, 16, 7),
            ];
            for (fs, rs, j) in SHIFTS {
                let fi = (fw >> fs) & kmer_mask;
                let ri = (rw >> rs) & kmer_mask;
                let is_rc = ri < fi;
                let canon = if is_rc { ri } else { fi };
                let h = hash_kmer(canon, hash_bits);
                let pos_j = local_idx + j;
                let key = pack_min_key(h, pos_j as u32, is_rc);
                let lane = pos_j & 7;
                let evicted = ring[lane];
                ring[lane] = key;
                if key <= cur_min {
                    cur_min = key;
                } else if evicted == cur_min {
                    cur_min = (ring[0].min(ring[1]))
                        .min(ring[2].min(ring[3]))
                        .min((ring[4].min(ring[5])).min(ring[6].min(ring[7])));
                }
                if global_k + j >= 7 {
                    let best_local = 32767 - ((cur_min >> 1) & 32767) as u32;
                    let abs_pos = base_offset + (slice_base as u32) + best_local;
                    if abs_pos != last_emitted_pos {
                        last_emitted_pos = abs_pos;
                        f(Minimizer {
                            hash: cur_min >> 16,
                            pos: abs_pos,
                            is_rc: (cur_min & 1) != 0,
                        });
                    }
                }
            }
            global_k += 8;
        } else {
            let c = ASCII_TO_2BIT[sub[global_k + k - 1] as usize] as u64;
            fwd = ((fwd << 2) | c) & kmer_mask;
            rc = (rc >> 2) | ((3 ^ c) << rc_shift);
            let is_rc = rc < fwd;
            let canon = if is_rc { rc } else { fwd };
            let h = hash_kmer(canon, hash_bits);
            let key = pack_min_key(h, local_idx as u32, is_rc);
            let lane = local_idx & 7;
            let evicted = ring[lane];
            ring[lane] = key;
            if key <= cur_min {
                cur_min = key;
            } else if evicted == cur_min {
                cur_min = (ring[0].min(ring[1]))
                    .min(ring[2].min(ring[3]))
                    .min((ring[4].min(ring[5])).min(ring[6].min(ring[7])));
            }
            if global_k >= 7 {
                let best_local = 32767 - ((cur_min >> 1) & 32767) as u32;
                let abs_pos = base_offset + (slice_base as u32) + best_local;
                if abs_pos != last_emitted_pos {
                    last_emitted_pos = abs_pos;
                    f(Minimizer {
                        hash: cur_min >> 16,
                        pos: abs_pos,
                        is_rc: (cur_min & 1) != 0,
                    });
                }
            }
            global_k += 1;
        }
    }
}

fn extract_deque(
    sub: &[u8],
    base_offset: u32,
    k: usize,
    w: usize,
    hash_bits: u32,
    deque: &mut VecDeque<(u64, u32, bool)>,
    f: &mut impl FnMut(Minimizer),
) {
    deque.clear();
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut last_emitted_pos = u32::MAX;

    for (i, &b) in sub.iter().enumerate() {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        if i + 1 < k {
            continue;
        }
        let kpos = (i + 1 - k) as u32;
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = hash_kmer(canon, hash_bits);

        // Rightmost tie-breaking: pop any back entry with hash >= h
        while let Some(&(bh, _, _)) = deque.back() {
            if bh >= h {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back((h, kpos, is_rc));

        let min_valid_pos = kpos.saturating_sub((w - 1) as u32);
        while let Some(&(_, fp, _)) = deque.front() {
            if fp < min_valid_pos {
                deque.pop_front();
            } else {
                break;
            }
        }

        if (kpos as usize) + 1 >= w || (i + 1 == sub.len()) {
            if let Some(&(mh, mp, mrc)) = deque.front() {
                let abs_pos = base_offset + mp;
                if abs_pos != last_emitted_pos {
                    last_emitted_pos = abs_pos;
                    f(Minimizer {
                        hash: mh,
                        pos: abs_pos,
                        is_rc: mrc,
                    });
                }
            }
        }
    }
}

/// Stream canonical minimizers directly from a 2-bit packed `u64` contig slice (skipping `n_runs`
/// `[start, end)` intervals in 0-based contig coordinates) without unpacking to ASCII!
#[allow(clippy::too_many_arguments)]
pub fn for_each_minimizer_2bit(
    words: &[u64],
    chrom_global_off: u32,
    chrom_len: u32,
    n_runs: &[(u32, u32)],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut f: impl FnMut(Minimizer),
) {
    if (chrom_len as usize) < k {
        return;
    }
    let mut deque: VecDeque<(u64, u32, bool)> = VecDeque::with_capacity(w + 2);
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);

    let mut seg_start = 0u32;
    let mut run_idx = 0usize;
    while seg_start < chrom_len {
        let seg_end = if run_idx < n_runs.len() {
            let (ns, ne) = n_runs[run_idx];
            if ns <= seg_start {
                seg_start = ne.max(seg_start);
                run_idx += 1;
                continue;
            }
            ns.min(chrom_len)
        } else {
            chrom_len
        };

        if seg_end >= seg_start + (k as u32) {
            deque.clear();
            let mut fwd = 0u64;
            let mut rc = 0u64;
            let mut last_emitted_pos = u32::MAX;
            let seg_len = (seg_end - seg_start) as usize;
            let abs_base = (chrom_global_off + seg_start) as usize;

            for i in 0..seg_len {
                let c = get_2bit_word_val(words, abs_base + i) as u64;
                fwd = ((fwd << 2) | c) & kmer_mask;
                rc = (rc >> 2) | ((3 ^ c) << rc_shift);
                if i + 1 < k {
                    continue;
                }
                let kpos = (i + 1 - k) as u32;
                let is_rc = rc < fwd;
                let canon = if is_rc { rc } else { fwd };
                let h = hash_kmer(canon, hash_bits);

                while let Some(&(bh, _, _)) = deque.back() {
                    if bh >= h {
                        deque.pop_back();
                    } else {
                        break;
                    }
                }
                deque.push_back((h, kpos, is_rc));

                let min_valid_pos = kpos.saturating_sub((w - 1) as u32);
                while let Some(&(_, fp, _)) = deque.front() {
                    if fp < min_valid_pos {
                        deque.pop_front();
                    } else {
                        break;
                    }
                }

                if (kpos as usize) + 1 >= w || (i + 1 == seg_len) {
                    if let Some(&(mh, mp, mrc)) = deque.front() {
                        let local_pos = seg_start + mp;
                        if local_pos != last_emitted_pos {
                            last_emitted_pos = local_pos;
                            f(Minimizer {
                                hash: mh,
                                pos: local_pos,
                                is_rc: mrc,
                            });
                        }
                    }
                }
            }
        }
        seg_start = if run_idx < n_runs.len() {
            let ne = n_runs[run_idx].1;
            run_idx += 1;
            ne
        } else {
            chrom_len
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_2bit_word_pack_unpack_and_xor() {
        let seq = b"ACGTACGTNNTTGGCCAAACCGGTTTACGTACGTACGTACGTACGT";
        let mut words = Vec::new();
        let has_n = pack_2bit_words(seq, &mut words);
        assert!(has_n);
        let mut unpacked = Vec::new();
        unpack_2bit_words_into(&words, 0, seq.len(), &mut unpacked);
        assert_eq!(&unpacked[..8], b"ACGTACGT");
        assert_eq!(&unpacked[8..10], b"AA"); // N packed as A, tracked by NRuns
        assert_eq!(&unpacked[10..], &seq[10..]);

        // Test XOR mismatch count at unaligned offset
        let ref_seq = b"TTTTACGTACGTACGTACGTACGTACGTACGTACGTACGTAAAA";
        let q_seq = b"ACGTACGTCCGTACGTACGTACGTACGTACGTACGT"; // 1 mismatch at idx 8 (A->C)
        let mut rw = Vec::new();
        let mut qw = Vec::new();
        pack_2bit_words(ref_seq, &mut rw);
        pack_2bit_words(q_seq, &mut qw);
        assert_eq!(count_mismatches_2bit_xor(&qw, q_seq.len(), &rw, 4, 5), 1);
        let (mm, first_mm, last_mm) = count_mismatches_2bit_xor_bounds(&qw, q_seq.len(), &rw, 4, 5);
        assert_eq!((mm, first_mm, last_mm), (1, 8, 8));

        // 100-bp read with mismatches at pos 5 and pos 95 (straddling 32-base word boundary 96)
        let r100 = vec![b'A'; 110];
        let mut q100 = vec![b'A'; 100];
        q100[5] = b'C';
        q100[95] = b'G';
        let mut rw100 = Vec::new();
        let mut qw100 = Vec::new();
        pack_2bit_words(&r100, &mut rw100);
        pack_2bit_words(&q100, &mut qw100);
        assert_eq!(count_mismatches_2bit_xor_bounds(&qw100, 100, &rw100, 3, 5), (2, 5, 95));
    }

    #[test]
    fn test_swar_matches_deque_and_2bit() {
        let mut seq = Vec::with_capacity(400);
        let bases = *b"ACGT";
        let mut state = 0x1234_5678_9ABC_DEF0u64;
        for _ in 0..400 {
            state = mix64(state);
            seq.push(bases[(state & 3) as usize]);
        }

        let mut m_swar = Vec::new();
        for_each_minimizer(&seq, 17, 8, 34, |m| m_swar.push(m));

        let mut m_deque = Vec::new();
        let mut dq = VecDeque::new();
        extract_deque(&seq, 0, 17, 8, 34, &mut dq, &mut |m| m_deque.push(m));
        assert_eq!(m_swar, m_deque);

        let mut words = Vec::new();
        pack_2bit_words(&seq, &mut words);
        let mut m_2bit = Vec::new();
        for_each_minimizer_2bit(&words, 0, seq.len() as u32, &[], 17, 8, 34, |m| m_2bit.push(m));
        assert_eq!(m_swar, m_2bit);

        // Also test w=10 ASCII (SWAR stack ring) vs reference deque & 2-bit, plus short len < k + w - 1
        let mut m10_ascii = Vec::new();
        for_each_minimizer(&seq, 17, 10, 34, |m| m10_ascii.push(m));
        let mut m10_deque = Vec::new();
        extract_deque(&seq, 0, 17, 10, 34, &mut dq, &mut |m| m10_deque.push(m));
        assert_eq!(m10_ascii, m10_deque);
        let mut m10_2bit = Vec::new();
        for_each_minimizer_2bit(&words, 0, seq.len() as u32, &[], 17, 10, 34, |m| m10_2bit.push(m));
        assert_eq!(m10_ascii, m10_2bit);
        assert!(!m10_ascii.is_empty());

        let mut short_swar = Vec::new();
        for_each_minimizer(&seq[..22], 17, 10, 34, |m| short_swar.push(m));
        let mut short_dq = Vec::new();
        extract_deque(&seq[..22], 0, 17, 10, 34, &mut dq, &mut |m| short_dq.push(m));
        assert_eq!(short_swar, short_dq);

        // Regression test across the 32,000 bp SWAR ring re-anchor boundary (40 kb sequence)
        let mut long_seq = Vec::with_capacity(40_000);
        let mut st2 = 0xDEAD_BEEF_1234_5678u64;
        for _ in 0..40_000 {
            st2 = mix64(st2);
            long_seq.push(bases[(st2 & 3) as usize]);
        }
        let mut long_swar = Vec::new();
        for_each_minimizer(&long_seq, 17, 8, 34, |m| long_swar.push(m));
        let mut long_deque = Vec::new();
        let mut dq2 = VecDeque::new();
        extract_deque(&long_seq, 0, 17, 8, 34, &mut dq2, &mut |m| long_deque.push(m));
        assert_eq!(long_swar, long_deque, "SWAR w=8 diverged past 32,000 bp re-anchor");
    }

    #[test]
    fn test_bijective_hash_uniqueness() {
        let mut seen = rustc_hash::FxHashSet::default();
        for x in 0..10_000u64 {
            assert!(seen.insert(mix_bits_34(x)));
        }
        seen.clear();
        for x in 0..10_000u64 {
            assert!(seen.insert(mix_bits_38(x)));
        }
    }

    #[test]
    fn test_canonical_chrom() {
        assert_eq!(canonical_chrom_loris("chr1"), "1");
        assert_eq!(canonical_chrom_loris("chrM"), "MT");
        assert_eq!(canonical_chrom_loris("MT"), "MT");
        assert_eq!(canonical_chrom_ucsc("1"), "chr1");
        assert_eq!(canonical_chrom_ucsc("MT"), "chrM");
    }
}
