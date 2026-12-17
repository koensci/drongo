//! DNA sequence primitives re-exported from [`genomics_core::seq`].

pub use genomics_core::seq::{
    append_normalized, append_revcomp_normalized, base_to_2bit,
    canonical_chrom as canonical_chrom_ucsc, canonical_chrom_bare as canonical_chrom_loris,
    complement_base, count_mismatches_2bit_xor, count_mismatches_2bit_xor_bounds, decode_base_2bit,
    for_each_minimizer, for_each_minimizer_2bit, for_each_minimizer_deque,
    for_each_sampled_canonical_kmer, get_2bit_word_ascii, get_2bit_word_val, hash_kmer,
    is_ambiguous, is_bijective_hash, is_informative_kmer, load_2bit_chunk32, mix64, mix_bits_34,
    mix_bits_38, mix_bits_42, pack_2bit_words, revcomp, unpack_2bit_words_into, Minimizer,
    ASCII_NORM, ASCII_RC_NORM, ASCII_TO_2BIT, BYTE_TO_4ASCII, TWOBIT_TO_ASCII,
};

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
        assert_eq!(&unpacked[8..10], b"AA");
        assert_eq!(&unpacked[10..], &seq[10..]);

        let ref_seq = b"TTTTACGTACGTACGTACGTACGTACGTACGTACGTACGTAAAA";
        let q_seq = b"ACGTACGTCCGTACGTACGTACGTACGTACGTACGT";
        let mut rw = Vec::new();
        let mut qw = Vec::new();
        pack_2bit_words(ref_seq, &mut rw);
        pack_2bit_words(q_seq, &mut qw);
        assert_eq!(count_mismatches_2bit_xor(&qw, q_seq.len(), &rw, 4, 5), 1);
        let (mm, first_mm, last_mm) = count_mismatches_2bit_xor_bounds(&qw, q_seq.len(), &rw, 4, 5);
        assert_eq!((mm, first_mm, last_mm), (1, 8, 8));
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
        for_each_minimizer_deque(&seq, 17, 8, 34, |m| m_deque.push(m));
        assert_eq!(m_swar, m_deque);

        let mut words = Vec::new();
        pack_2bit_words(&seq, &mut words);
        let mut m_2bit = Vec::new();
        for_each_minimizer_2bit(&words, 0, seq.len() as u32, &[], 17, 8, 34, |m| {
            m_2bit.push(m)
        });
        assert_eq!(m_swar, m_2bit);

        let mut m10_ascii = Vec::new();
        for_each_minimizer(&seq, 17, 10, 34, |m| m10_ascii.push(m));
        let mut m10_2bit = Vec::new();
        for_each_minimizer_2bit(&words, 0, seq.len() as u32, &[], 17, 10, 34, |m| {
            m10_2bit.push(m)
        });
        assert_eq!(m10_ascii, m10_2bit);
        assert!(!m10_ascii.is_empty());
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
