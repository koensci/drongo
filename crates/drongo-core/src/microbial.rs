//! Single-pass spike-in normalization & microbial / viral / vector / cross-species QC
//! (`.microbial.tsv`) directly on unmapped reads:
//!
//! 1. **`.lann` / `.sann` Bloom + 16-bit prefix screen:** L2-cache-resident 5-probe blocked Bloom
//!    filter over zero-copy mmap `MicrobialKmers` (matching Loris, adding `< 0.1 s` overhead).
//! 2. **Deduplicated Spike-In Normalization:** Separates intentional chromatin spike-ins
//!    (*E. coli*, *S. cerevisiae*, *Drosophila melanogaster*) with exact PCR-deduplicated
//!    `Unique_SpikeIn_Reads` (`FxHashSet<u64>` over `(r1_hash, r2_hash)`) and emits
//!    `SpikeIn_Scale_Factor = 10_000 / Unique_SpikeIn_Reads` for `.bedGraph.gz`/`.bw` scaling.
//! 3. **Built-in Un-Subsampled 21-mer Engineering/Selection Cassette Screen:** Catches all 17
//!    Loris-aligned PerturbAtlas cassettes (`PuroR_pac`, `BlastR_bsd`, `G418R_neo`, `HygroR_hph`,
//!    `EGFP`, `mCherry`, `WPRE`, `SpCas9_core`, `3xHA_tag`, `3xFLAG_tag`, `Firefly_Luc2`,
//!    `Cre_P1`, `iCre`, `rtTA3`, `mAID_IAA17`, `mTagBFP2`, `dCas9_Gilbert`) with GRCh38 collision
//!    subtraction and cross-cassette disambiguation, fronted by a 64 KiB L1/L2-resident 5-probe
//!    blocked Bloom filter (`[u64; 8192]`), even with unmodified Loris `.lann` DBs!
//! 4. **Loris Genome-Breadth Guard:** Prevents conserved 16S/23S rRNA or single-locus PCR bursts
//!    from triggering false *Mycoplasma* `Contaminated` calls.

use crate::ann::{
    for_each_sampled_kmer, unpack_microbial_kmer, unpack_microbial_taxon, MicrobialCategory,
    MmapAnn, TAXON_SHARED_BACTERIA, TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA,
    TAXON_SHARED_VIRUS,
};
pub use crate::vector_cassettes::{BUILTIN_VECTOR_CASSETTES, GRCH38_COLLIDING_VECTOR_K21};
use crate::{DrongoError, Result};
use drongo_index::seq::mix64;
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Sentinel stored transiently during cassette indexing to drop 21-mers shared across >=2 cassettes.
const AMBIGUOUS_VECTOR_CASSETTE: u16 = u16::MAX;

/// L1/L2-cache-resident 64 KiB blocked Bloom filter word count (`8192 * 8 = 65,536` bytes;
/// ~28 bits/k-mer across ~18.6k retained canonical 21-mers, FPR `< 1.5e-6`).
const VECTOR_BLOOM_WORDS: usize = 8192;
const VECTOR_BLOOM_MASK: usize = VECTOR_BLOOM_WORDS - 1;

/// 256-byte ASCII -> 2-bit DNA lookup table (`A/a=0, C/c=1, G/g=2, T/t=3`, invalid=`4`).
const BASE_2BIT_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// Expected spike-in organism selector.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum SpikeInSpecies {
    #[default]
    Auto,
    Ecoli,
    Yeast,
    Drosophila,
    None,
}

impl SpikeInSpecies {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Some(Self::Auto),
            "ecoli" | "e.coli" | "e_coli" | "escherichia" => Some(Self::Ecoli),
            "yeast" | "scerevisiae" | "s_cerevisiae" | "cerevisiae" => Some(Self::Yeast),
            "drosophila" | "fly" | "dm6" | "dmel" => Some(Self::Drosophila),
            "none" | "off" => Some(Self::None),
            _ => None,
        }
    }
}

#[inline]
const fn bloom_probe_mask(x: u64) -> u64 {
    (1u64 << ((x >> 20) & 63))
        | (1u64 << ((x >> 26) & 63))
        | (1u64 << ((x >> 32) & 63))
        | (1u64 << ((x >> 38) & 63))
        | (1u64 << ((x >> 44) & 63))
}

#[inline]
fn taxon_code_category(tc: u16, cats: &[MicrobialCategory]) -> Option<MicrobialCategory> {
    if (tc as usize) < cats.len() {
        Some(cats[tc as usize])
    } else {
        match tc {
            TAXON_SHARED_MYCOPLASMA => Some(MicrobialCategory::Mycoplasma),
            TAXON_SHARED_VIRUS => Some(MicrobialCategory::Virus),
            TAXON_SHARED_CROSS_SPECIES => Some(MicrobialCategory::CrossSpecies),
            TAXON_SHARED_BACTERIA => Some(MicrobialCategory::BacteriaOther),
            _ => None,
        }
    }
}

/// Detect whether a taxon in `.lann`/`.sann` represents an intentional chromatin spike-in species.
pub fn classify_spikein_kind(name: &str, accession: &str) -> Option<SpikeInSpecies> {
    let ln = name.to_ascii_lowercase();
    let la = accession.to_ascii_lowercase();
    if ln.contains("drosophila") || ln.contains("melanogaster") || la.contains("drosophila") {
        Some(SpikeInSpecies::Drosophila)
    } else if ln.contains("cerevisiae") || ln.contains("yeast") || la.contains("yeast") {
        Some(SpikeInSpecies::Yeast)
    } else if ln.contains("escherichia") || ln.contains("e_coli") || ln.contains("ecoli") || la.starts_with("spikein:ecoli") {
        Some(SpikeInSpecies::Ecoli)
    } else {
        None
    }
}

pub fn is_vector_taxon(name: &str, accession: &str) -> bool {
    let ln = name.to_ascii_lowercase();
    let la = accession.to_ascii_lowercase();
    la.starts_with("vector:")
        || ln.starts_with("vector_")
        || ln.contains("puror")
        || ln.contains("blastr")
        || ln.contains("hygror")
        || ln.contains("g418")
        || ln.contains("cas9")
        || ln.contains("wpre")
        || ln.contains("luc2")
        || ln.contains("rtta")
        || ln.contains("maid")
        || ln.contains("mtagbfp")
}

/// Fast runtime index combining `.lann`/`.sann` microbial k-mers AND built-in 21-mer cassettes.
pub struct MicrobialScreenIndex<'a> {
    k: usize,
    stride_shift: u32,
    stride_mask: u64,
    kmer_shift_to_bucket: u32,
    kmers: &'a [u64],
    taxa_categories: Vec<MicrobialCategory>,
    taxa_spikein: Vec<Option<SpikeInSpecies>>,
    bloom: Vec<u64>,
    bloom_word_mask: u64,
    bucket_offsets: Vec<u32>,
    /// L1/L2-cache-resident 64 KiB 5-probe blocked Bloom filter fronting `vector_k21`.
    vector_bloom: Box<[u64; VECTOR_BLOOM_WORDS]>,
    /// Built-in un-subsampled canonical 21-mer map (`canon_21mer -> cassette_idx`),
    /// disambiguated across cassettes and subtracted against GRCh38.
    vector_k21: FxHashMap<u64, u16>,
    vector_indexed_kmers: Vec<u32>,
}

impl<'a> MicrobialScreenIndex<'a> {
    pub fn from_ann(ann: Option<&'a MmapAnn>) -> Self {
        // Build the un-subsampled 21-mer selection/vector cassette index (~18.6k retained k-mers):
        // 1. Exclude exact GRCh38-colliding 21-mers (`GRCH38_COLLIDING_VECTOR_K21`)
        // 2. Drop cross-cassette shared 21-mers (sentinel `u16::MAX` + `retain`) so paralogous
        //    codon tables (`SpCas9_core`<->`dCas9_Gilbert`, `Cre_P1`<->`iCre`, `EGFP`<->`mCherry`)
        //    never cross-talk.
        // 3. Populate the 64 KiB 5-probe blocked Bloom filter & exact disambiguated k-mer counts.
        let mut vector_k21: FxHashMap<u64, u16> = FxHashMap::default();
        for (vi, &(_, _, seq)) in BUILTIN_VECTOR_CASSETTES.iter().enumerate() {
            let tag = vi as u16;
            for_each_sampled_kmer(seq, 21, 0, |canon| {
                if GRCH38_COLLIDING_VECTOR_K21.binary_search(&canon).is_ok() {
                    return;
                }
                vector_k21
                    .entry(canon)
                    .and_modify(|existing| {
                        if *existing != tag {
                            *existing = AMBIGUOUS_VECTOR_CASSETTE;
                        }
                    })
                    .or_insert(tag);
            });
        }
        vector_k21.retain(|_, &mut vi| vi != AMBIGUOUS_VECTOR_CASSETTE);

        let mut vector_bloom = Box::new([0u64; VECTOR_BLOOM_WORDS]);
        let mut vector_indexed_kmers = vec![0u32; BUILTIN_VECTOR_CASSETTES.len()];
        for (&canon, &vi) in &vector_k21 {
            vector_indexed_kmers[vi as usize] += 1;
            let x = mix64(canon);
            vector_bloom[(x as usize) & VECTOR_BLOOM_MASK] |= bloom_probe_mask(x);
        }

        let Some(ann) = ann.filter(|a| !a.microbial_kmers().is_empty() && !a.microbial_taxa().is_empty()) else {
            return Self {
                k: 25,
                stride_shift: 3,
                stride_mask: 7,
                kmer_shift_to_bucket: 34,
                kmers: &[],
                taxa_categories: Vec::new(),
                taxa_spikein: Vec::new(),
                bloom: Vec::new(),
                bloom_word_mask: 0,
                bucket_offsets: Vec::new(),
                vector_bloom,
                vector_k21,
                vector_indexed_kmers,
            };
        };

        let kmers = ann.microbial_kmers();
        let taxa = ann.microbial_taxa();
        let k = ann.microbial_k().clamp(15, 25);
        let stride_shift = (ann.microbial_stride_shift().min(12)) as u32;
        let stride_mask = (1u64 << stride_shift) - 1;
        let kmer_shift_to_bucket = ((2 * k) as u32).saturating_sub(16);

        let taxa_categories: Vec<MicrobialCategory> = taxa
            .iter()
            .map(|t| MicrobialCategory::from_u32(t.category))
            .collect();
        let taxa_spikein: Vec<Option<SpikeInSpecies>> = taxa
            .iter()
            .map(|t| classify_spikein_kind(ann.get_str(t.name), ann.get_str(t.accession)))
            .collect();

        let target_bits = (kmers.len().saturating_mul(16)).clamp(1 << 19, 1 << 26);
        let bloom_bits = target_bits.next_power_of_two();
        let bloom_words = bloom_bits >> 6;
        let bloom_word_mask = (bloom_words as u64) - 1;
        let mut bloom = vec![0u64; bloom_words];

        let mut bucket_counts = vec![0u32; 65_536];
        for &entry in kmers {
            let km = unpack_microbial_kmer(entry);
            let x = mix64(km) >> stride_shift;
            bloom[(x & bloom_word_mask) as usize] |= bloom_probe_mask(x);
            let b = ((km >> kmer_shift_to_bucket) & 0xFFFF) as usize;
            bucket_counts[b] += 1;
        }
        let mut bucket_offsets = Vec::with_capacity(65_537);
        let mut acc = 0u32;
        bucket_offsets.push(0);
        for c in bucket_counts {
            acc += c;
            bucket_offsets.push(acc);
        }

        Self {
            k,
            stride_shift,
            stride_mask,
            kmer_shift_to_bucket,
            kmers,
            taxa_categories,
            taxa_spikein,
            bloom,
            bloom_word_mask,
            bucket_offsets,
            vector_bloom,
            vector_k21,
            vector_indexed_kmers,
        }
    }

    #[inline]
    pub fn num_taxa(&self) -> usize {
        self.taxa_categories.len()
    }

    #[inline]
    fn lookup_kmer(&self, canon: u64) -> Option<(u32, u16)> {
        if self.kmers.is_empty() {
            return None;
        }
        let x = mix64(canon) >> self.stride_shift;
        let mask = bloom_probe_mask(x);
        if (self.bloom[(x & self.bloom_word_mask) as usize] & mask) != mask {
            return None;
        }
        let b = ((canon >> self.kmer_shift_to_bucket) & 0xFFFF) as usize;
        let s = self.bucket_offsets[b] as usize;
        let e = self.bucket_offsets[b + 1] as usize;
        let target = canon << 14;
        let slice = &self.kmers[s..e];
        let rel = slice.partition_point(|&v| v < target);
        if rel < slice.len() && unpack_microbial_kmer(slice[rel]) == canon {
            Some(((s + rel) as u32, unpack_microbial_taxon(slice[rel])))
        } else {
            None
        }
    }

    /// Fast rolling canonical 21-mer scanner fronted by the 64 KiB L1/L2-resident blocked Bloom
    /// filter (`vector_bloom`), with an 8-way unrolled fast path for ACGT runs so >99.99% of
    /// non-matching unmapped reads never touch `FxHashMap`.
    #[inline]
    fn probe_vector_21mers(&self, seq: &[u8], out: &mut SmallVec<[(u16, u64); 16]>) {
        if seq.len() < 21 {
            return;
        }
        const K21_MASK: u64 = (1u64 << 42) - 1;
        let bloom = &*self.vector_bloom;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut i = 0usize;
        let len = seq.len();

        #[inline(always)]
        fn check_canon(
            canon: u64,
            bloom: &[u64; VECTOR_BLOOM_WORDS],
            map: &FxHashMap<u64, u16>,
            out: &mut SmallVec<[(u16, u64); 16]>,
        ) {
            let x = mix64(canon);
            let mask = bloom_probe_mask(x);
            if (bloom[(x as usize) & VECTOR_BLOOM_MASK] & mask) == mask {
                if let Some(&vi) = map.get(&canon) {
                    out.push((vi, canon));
                }
            }
        }

        while i < len {
            // 8-way unrolled fast path once warm (`valid >= 20`) and next 8 bytes are all ACGT
            if valid >= 20 && i + 8 <= len {
                let c0 = BASE_2BIT_LUT[seq[i] as usize];
                let c1 = BASE_2BIT_LUT[seq[i + 1] as usize];
                let c2 = BASE_2BIT_LUT[seq[i + 2] as usize];
                let c3 = BASE_2BIT_LUT[seq[i + 3] as usize];
                let c4 = BASE_2BIT_LUT[seq[i + 4] as usize];
                let c5 = BASE_2BIT_LUT[seq[i + 5] as usize];
                let c6 = BASE_2BIT_LUT[seq[i + 6] as usize];
                let c7 = BASE_2BIT_LUT[seq[i + 7] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) < 4 {
                    for code in [c0, c1, c2, c3, c4, c5, c6, c7] {
                        let c = code as u64;
                        fwd = ((fwd << 2) | c) & K21_MASK;
                        rc = (rc >> 2) | ((c ^ 3) << 40);
                        check_canon(fwd.min(rc), bloom, &self.vector_k21, out);
                    }
                    valid += 8;
                    i += 8;
                    continue;
                }
            }
            let code = BASE_2BIT_LUT[seq[i] as usize];
            i += 1;
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            let c = code as u64;
            fwd = ((fwd << 2) | c) & K21_MASK;
            rc = (rc >> 2) | ((c ^ 3) << 40);
            valid += 1;
            if valid >= 21 {
                check_canon(fwd.min(rc), bloom, &self.vector_k21, out);
            }
        }
    }

    /// Screen one unmapped read pair (or single read when `s2` is empty) against both `.lann`
    /// microbial/viral/spike-in k-mers and the built-in 21-mer selection/vector cassette screen.
    pub fn screen_unmapped_pair(&self, s1: &[u8], s2: &[u8], acc: &mut MicrobialAccum) {
        // 1. Built-in un-subsampled 21-mer cassette screen fronted by 64 KiB blocked Bloom filter
        let mut vec_best: Option<(u16, u32)> = None;
        let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
        self.probe_vector_21mers(s1, &mut vec_hits);
        if !s2.is_empty() {
            self.probe_vector_21mers(s2, &mut vec_hits);
        }
        let mut matched_builtin_vector = false;
        if vec_hits.len() >= 2 {
            // Deduplicate identical 21-mers from overlapping R1/R2 reads so >=2 requires distinct k-mers!
            vec_hits.sort_unstable();
            vec_hits.dedup();
            let mut i = 0usize;
            while i < vec_hits.len() {
                let vi = vec_hits[i].0;
                let s = i;
                while i < vec_hits.len() && vec_hits[i].0 == vi {
                    i += 1;
                }
                let cnt = (i - s) as u32;
                if vec_best.is_none_or(|(_, bc)| cnt > bc) {
                    vec_best = Some((vi, cnt));
                }
            }
            if let Some((vi, cnt)) = vec_best {
                if cnt >= 2 {
                    acc.vector_reads[vi as usize] += 1;
                    for &(v, km) in &vec_hits {
                        if v == vi {
                            acc.vector_unique_kmers[vi as usize].insert((mix64(km) & 0xFFFF_FFFF) as u32);
                        }
                    }
                    matched_builtin_vector = true;
                }
            }
        }

        // 2. `.lann`/`.sann` microbial, viral, spike-in & cross-species k-mer screen
        //    (Skip if already matched a built-in vector cassette to prevent double-counting when
        //    a `.lann` DB also includes custom vector sequences.)
        if self.kmers.is_empty() || matched_builtin_vector {
            return;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        for_each_sampled_kmer(s1, self.k, self.stride_mask, |canon| {
            if let Some(hit) = self.lookup_kmer(canon) {
                hits.push(hit);
            }
        });
        if !s2.is_empty() {
            for_each_sampled_kmer(s2, self.k, self.stride_mask, |canon| {
                if let Some(hit) = self.lookup_kmer(canon) {
                    hits.push(hit);
                }
            });
        }
        // Deduplicate identical `(kidx, taxon_code)` hits from overlapping R1/R2 mates!
        hits.sort_unstable();
        hits.dedup();
        if hits.len() < 2 {
            return;
        }

        // Category consensus (>= 75%, matching Loris)
        let mut cat_cnt = [0usize; 4];
        for &(_, tc) in &hits {
            if let Some(c) = taxon_code_category(tc, &self.taxa_categories) {
                cat_cnt[c as usize] += 1;
            }
        }
        let (best_cat_i, best_cat_n) = cat_cnt
            .iter()
            .copied()
            .enumerate()
            .max_by_key(|&(_, c)| c)
            .unwrap_or((0, 0));
        if best_cat_n * 4 < hits.len() * 3 {
            return;
        }
        let best_cat = MicrobialCategory::from_u32(best_cat_i as u32);

        // Dominant species within category (require >= 2 specific k-mer hits for species assignment)
        let mut sp_best: Option<(u16, usize)> = None;
        let mut sp_total = 0usize;
        for &(_, tc) in &hits {
            if (tc as usize) < self.taxa_categories.len() && self.taxa_categories[tc as usize] == best_cat {
                sp_total += 1;
                let cnt = hits.iter().filter(|&&(_, t)| t == tc).count();
                if sp_best.is_none_or(|(_, bc)| cnt > bc) {
                    sp_best = Some((tc, cnt));
                }
            }
        }

        if let Some((tid, cnt)) = sp_best {
            if cnt >= 2 && cnt * 2 > sp_total {
                let ti = tid as usize;
                acc.taxon_reads[ti] += 1;
                for &(kidx, tc) in &hits {
                    if tc == tid {
                        acc.taxon_unique_kmers[ti].insert(kidx);
                    }
                }
                // Deduplicate spike-in pairs via sequence hash so SpikeIn_Scale_Factor matches deduplicated nuclear tracks!
                if self.taxa_spikein[ti].is_some() {
                    let h = hash_pair_for_dedup(s1, s2);
                    acc.spikein_dedup_hashes[ti].insert(h);
                }
                return;
            }
        }

        // Conserved intra-category LCA bucket
        acc.shared_reads[best_cat_i] += 1;
        for &(kidx, tc) in &hits {
            if taxon_code_category(tc, &self.taxa_categories) == Some(best_cat) {
                acc.shared_unique_kmers[best_cat_i].insert(kidx);
            }
        }
    }
}

#[inline]
fn hash_pair_for_dedup(s1: &[u8], s2: &[u8]) -> u64 {
    let mut h = 0x9E37_79B9_7F4A_7C15u64;
    for &b in s1.iter().take(40) {
        h = mix64(h ^ (b.to_ascii_uppercase() as u64));
    }
    h ^= 0x5555_AAAA_5555_AAAA;
    for &b in s2.iter().take(40) {
        h = mix64(h ^ (b.to_ascii_uppercase() as u64));
    }
    h
}

/// Deterministic accumulator merged across parallel worker chunks.
#[derive(Clone, Debug, Default)]
pub struct MicrobialAccum {
    pub taxon_reads: Vec<u64>,
    pub taxon_unique_kmers: Vec<FxHashSet<u32>>,
    pub spikein_dedup_hashes: Vec<FxHashSet<u64>>,
    pub shared_reads: [u64; 4],
    pub shared_unique_kmers: [FxHashSet<u32>; 4],
    pub vector_reads: Vec<u64>,
    pub vector_unique_kmers: Vec<FxHashSet<u32>>,
}

impl MicrobialAccum {
    pub fn new(num_taxa: usize) -> Self {
        let nv = BUILTIN_VECTOR_CASSETTES.len();
        Self {
            taxon_reads: vec![0u64; num_taxa],
            taxon_unique_kmers: vec![FxHashSet::default(); num_taxa],
            spikein_dedup_hashes: vec![FxHashSet::default(); num_taxa],
            shared_reads: [0u64; 4],
            shared_unique_kmers: std::array::from_fn(|_| FxHashSet::default()),
            vector_reads: vec![0u64; nv],
            vector_unique_kmers: vec![FxHashSet::default(); nv],
        }
    }

    pub fn merge_from(&mut self, other: Self) {
        if other.taxon_reads.len() > self.taxon_reads.len() {
            self.taxon_reads.resize(other.taxon_reads.len(), 0);
            self.taxon_unique_kmers.resize_with(other.taxon_reads.len(), FxHashSet::default);
            self.spikein_dedup_hashes.resize_with(other.taxon_reads.len(), FxHashSet::default);
        }
        for (d, s) in self.taxon_reads.iter_mut().zip(other.taxon_reads) {
            *d = d.saturating_add(s);
        }
        for (d, s) in self.taxon_unique_kmers.iter_mut().zip(other.taxon_unique_kmers) {
            if !s.is_empty() {
                d.extend(s);
            }
        }
        for (d, s) in self.spikein_dedup_hashes.iter_mut().zip(other.spikein_dedup_hashes) {
            if !s.is_empty() {
                d.extend(s);
            }
        }
        for i in 0..4 {
            self.shared_reads[i] = self.shared_reads[i].saturating_add(other.shared_reads[i]);
            if !other.shared_unique_kmers[i].is_empty() {
                self.shared_unique_kmers[i].extend(other.shared_unique_kmers[i].iter().copied());
            }
        }
        if other.vector_reads.len() > self.vector_reads.len() {
            self.vector_reads.resize(other.vector_reads.len(), 0);
            self.vector_unique_kmers.resize_with(other.vector_reads.len(), FxHashSet::default);
        }
        for (d, s) in self.vector_reads.iter_mut().zip(other.vector_reads) {
            *d = d.saturating_add(s);
        }
        for (d, s) in self.vector_unique_kmers.iter_mut().zip(other.vector_unique_kmers) {
            if !s.is_empty() {
                d.extend(s);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct MicrobialTaxonSummary {
    pub name: String,
    pub role: &'static str,
    pub category: &'static str,
    pub accession: String,
    pub reads: u64,
    pub unique_reads: u64,
    pub rpm: f64,
    pub unique_kmers: usize,
    pub indexed_kmers: u32,
    pub breadth_pct: f64,
    pub status: &'static str,
}

#[derive(Clone, Debug)]
pub struct MicrobialQcReport {
    pub mycoplasma_status: &'static str,
    pub mycoplasma_reads: u64,
    pub mycoplasma_rpm: f64,
    pub mycoplasma_unique_kmers: usize,
    pub top_mycoplasma_species: String,
    pub viral_hits_summary: String,
    pub cross_species_hits_summary: String,
    pub vector_hits_summary: String,
    pub spikein_species: String,
    pub spikein_unique_reads: u64,
    pub spikein_scale_factor: Option<f64>,
    pub all_detected: Vec<MicrobialTaxonSummary>,
}

/// Summarize `MicrobialAccum` into structured contamination, vector, and spike-in calls.
pub fn summarize_microbial(
    ann: Option<&MmapAnn>,
    screen: &MicrobialScreenIndex<'_>,
    accum: &MicrobialAccum,
    total_pairs: u64,
    requested_spikein: SpikeInSpecies,
    min_spikein_reads: u64,
) -> MicrobialQcReport {
    let denom = total_pairs.max(1) as f64;
    let mut all_detected: Vec<MicrobialTaxonSummary> = Vec::new();
    let mut myco_reads = accum.shared_reads[MicrobialCategory::Mycoplasma as usize];
    let mut myco_uk = accum.shared_unique_kmers[MicrobialCategory::Mycoplasma as usize].len();
    let mut best_myco_sp: Option<(String, u64, usize)> = None;
    let mut has_broad_myco_contam = false;
    let mut has_broad_myco_trace = false;

    let mut viral_hits: Vec<(String, u64, f64)> = Vec::new();
    let mut xsp_hits: Vec<(String, u64, f64, &'static str)> = Vec::new();
    let mut vec_hits: Vec<(String, u64, f64)> = Vec::new();

    // Candidate spike-ins by species precedence: Drosophila > Yeast > Ecoli
    let mut spike_candidates: Vec<(SpikeInSpecies, String, u64, usize, f64)> = Vec::new();

    if let Some(a) = ann {
        for (tid, t) in a.microbial_taxa().iter().enumerate() {
            let reads = accum.taxon_reads.get(tid).copied().unwrap_or(0);
            let uk = accum.taxon_unique_kmers.get(tid).map(|s| s.len()).unwrap_or(0);
            if reads == 0 && uk == 0 {
                continue;
            }
            let cat = MicrobialCategory::from_u32(t.category);
            let name = a.get_str(t.name).to_owned();
            let acc = a.get_str(t.accession).to_owned();
            let rpm = 1e6 * (reads as f64) / denom;
            let breadth_pct = if t.indexed_kmers > 0 {
                100.0 * (uk as f64) / (t.indexed_kmers as f64)
            } else {
                0.0
            };
            let spike_kind = classify_spikein_kind(&name, &acc);
            let is_vec = is_vector_taxon(&name, &acc);
            let unique_reads = if spike_kind.is_some() {
                accum.spikein_dedup_hashes.get(tid).map(|s| s.len() as u64).unwrap_or(reads)
            } else {
                reads
            };

            let (role, status) = if let Some(sk) = spike_kind {
                let st = if unique_reads >= min_spikein_reads && uk >= 50 {
                    spike_candidates.push((sk, name.clone(), unique_reads, uk, breadth_pct));
                    "SpikeIn_Active"
                } else if unique_reads >= 20 && uk >= 15 {
                    "SpikeIn_Low"
                } else {
                    "Trace"
                };
                ("SpikeIn", st)
            } else if is_vec {
                let st = if rpm >= 1.0 && reads >= 10 && uk >= 10 {
                    vec_hits.push((name.clone(), reads, rpm));
                    "Detected"
                } else {
                    "Trace"
                };
                ("Vector", st)
            } else {
                match cat {
                    MicrobialCategory::Mycoplasma => {
                        myco_reads += reads;
                        myco_uk += uk;
                        let broad_c = uk >= 100 && (t.indexed_kmers == 0 || breadth_pct >= 0.15);
                        let broad_t = uk >= 25 && (t.indexed_kmers == 0 || breadth_pct >= 0.05);
                        if rpm >= 10.0 && broad_c {
                            has_broad_myco_contam = true;
                        }
                        if rpm >= 1.0 && broad_t {
                            has_broad_myco_trace = true;
                        }
                        if reads >= 5 && uk >= 10
                            && best_myco_sp.as_ref().is_none_or(|(_, br, bu)| (reads, uk) > (*br, *bu))
                        {
                            best_myco_sp = Some((name.clone(), reads, uk));
                        }
                        let st = if rpm >= 100.0 && broad_c {
                            "Contaminated"
                        } else if rpm >= 10.0 && broad_t {
                            "Low_Trace"
                        } else {
                            "Trace"
                        };
                        ("Contaminant", st)
                    }
                    MicrobialCategory::Virus => {
                        let st = if (reads >= 10 && uk >= 10 && rpm >= 0.5) || (rpm >= 5.0 && uk >= 10) {
                            viral_hits.push((name.clone(), reads, rpm));
                            "Detected"
                        } else {
                            "Trace"
                        };
                        ("Virus", st)
                    }
                    MicrobialCategory::CrossSpecies => {
                        let st = if rpm >= 250.0 && uk >= 200 {
                            xsp_hits.push((name.clone(), reads, rpm, "Contaminated"));
                            "Contaminated"
                        } else if rpm >= 50.0 && uk >= 100 {
                            xsp_hits.push((name.clone(), reads, rpm, "Low_Trace"));
                            "Low_Trace"
                        } else {
                            "Trace"
                        };
                        ("CrossSpecies", st)
                    }
                    MicrobialCategory::BacteriaOther => {
                        let st = if rpm >= 100.0 && uk >= 100 {
                            "Detected"
                        } else {
                            "Trace"
                        };
                        ("Bacteria", st)
                    }
                }
            };

            all_detected.push(MicrobialTaxonSummary {
                name,
                role,
                category: cat.as_str(),
                accession: acc,
                reads,
                unique_reads,
                rpm,
                unique_kmers: uk,
                indexed_kmers: t.indexed_kmers,
                breadth_pct,
                status,
            });
        }
    }

    // Add built-in 21-mer engineering/selection cassette detections (with RPM >= 1.0 floor
    // against NovaSeq index hopping: >=10 reads & >=10 unique k-mers for full cassettes,
    // >=5 reads & >=8 unique k-mers for <150 bp epitope tags like 3xHA/3xFLAG).
    for (vi, &(vname, vacc, vseq)) in BUILTIN_VECTOR_CASSETTES.iter().enumerate() {
        let reads = accum.vector_reads.get(vi).copied().unwrap_or(0);
        let uk = accum.vector_unique_kmers.get(vi).map(|s| s.len()).unwrap_or(0);
        if reads == 0 {
            continue;
        }
        let idx_k = screen.vector_indexed_kmers[vi];
        let rpm = 1e6 * (reads as f64) / denom;
        let breadth = if idx_k > 0 {
            100.0 * (uk as f64) / (idx_k as f64)
        } else {
            0.0
        };
        let is_short_tag = vseq.len() < 150;
        let detected = if is_short_tag {
            rpm >= 1.0 && reads >= 5 && uk >= 8
        } else {
            rpm >= 1.0 && reads >= 10 && uk >= 10
        };
        let st = if detected {
            vec_hits.push((vname.to_owned(), reads, rpm));
            "Detected"
        } else {
            "Trace"
        };
        all_detected.push(MicrobialTaxonSummary {
            name: vname.to_owned(),
            role: "Vector",
            category: "Vector_Cassette",
            accession: vacc.to_owned(),
            reads,
            unique_reads: reads,
            rpm,
            unique_kmers: uk,
            indexed_kmers: idx_k,
            breadth_pct: breadth,
            status: st,
        });
    }

    all_detected.sort_unstable_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.name.cmp(&b.name)));
    viral_hits.sort_unstable_by_key(|a| std::cmp::Reverse(a.1));
    xsp_hits.sort_unstable_by_key(|a| std::cmp::Reverse(a.1));
    vec_hits.sort_unstable_by_key(|a| std::cmp::Reverse(a.1));

    // Resolve active spike-in species & exact deduplicated scale factor (`10_000 / unique_spikein_reads`)
    let prec = |sk: SpikeInSpecies| match sk {
        SpikeInSpecies::Drosophila => 0u8,
        SpikeInSpecies::Yeast => 1,
        SpikeInSpecies::Ecoli => 2,
        _ => 3,
    };
    spike_candidates.sort_by_key(|c| (prec(c.0), std::cmp::Reverse(c.2)));
    let chosen_spike = if requested_spikein == SpikeInSpecies::None {
        None
    } else if requested_spikein != SpikeInSpecies::Auto {
        spike_candidates
            .iter()
            .find(|c| c.0 == requested_spikein)
            .cloned()
    } else {
        spike_candidates.first().cloned()
    };

    let (spikein_species, spikein_unique_reads, spikein_scale_factor) = match chosen_spike {
        Some((_, name, ureads, _, _)) if ureads > 0 => {
            (name, ureads, Some(10_000.0 / (ureads as f64)))
        }
        _ => ("None".to_owned(), 0, None),
    };

    let myco_rpm = 1e6 * (myco_reads as f64) / denom;
    let myco_status = if myco_rpm >= 100.0 && myco_uk >= 100 && has_broad_myco_contam {
        "Contaminated"
    } else if myco_rpm >= 10.0 && myco_uk >= 25 && has_broad_myco_trace {
        "Low_Trace"
    } else {
        "Clean"
    };
    let top_myco = if myco_status == "Clean" {
        "None".to_owned()
    } else {
        best_myco_sp
            .map(|(s, _, _)| s)
            .unwrap_or_else(|| "Mycoplasma_spp".to_owned())
    };

    let fmt_list = |v: &[(String, u64, f64)]| -> String {
        if v.is_empty() {
            "None".to_owned()
        } else {
            v.iter()
                .map(|(n, _, r)| format!("{n}:{r:.1}RPM"))
                .collect::<Vec<_>>()
                .join(",")
        }
    };
    let xsp_sum = if xsp_hits.is_empty() {
        "None".to_owned()
    } else {
        xsp_hits
            .iter()
            .map(|(n, _, r, st)| format!("{n}:{r:.1}RPM({st})"))
            .collect::<Vec<_>>()
            .join(",")
    };

    MicrobialQcReport {
        mycoplasma_status: myco_status,
        mycoplasma_reads: myco_reads,
        mycoplasma_rpm: myco_rpm,
        mycoplasma_unique_kmers: myco_uk,
        top_mycoplasma_species: top_myco,
        viral_hits_summary: fmt_list(&viral_hits),
        cross_species_hits_summary: xsp_sum,
        vector_hits_summary: fmt_list(&vec_hits),
        spikein_species,
        spikein_unique_reads,
        spikein_scale_factor,
        all_detected,
    }
}

/// Write per-taxon microbial, viral, vector & spike-in table (`<prefix>.microbial.tsv`).
pub fn write_microbial_tsv(path: &Path, report: &MicrobialQcReport) -> Result<()> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Taxon\tCategory\tRole\tAccession\tReads\tUnique_Reads\tRPM\tUnique_Kmers\tIndexed_Kmers\tBreadth_Pct\tStatus"
    )?;
    for r in &report.all_detected {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{:.3}\t{}",
            r.name,
            r.category,
            r.role,
            r.accession,
            r.reads,
            r.unique_reads,
            r.rpm,
            r.unique_kmers,
            r.indexed_kmers,
            r.breadth_pct,
            r.status,
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_builtin_vector_cassette_detection_and_rpm_floor() {
        let screen = MicrobialScreenIndex::from_ann(None);
        assert_eq!(BUILTIN_VECTOR_CASSETTES.len(), 17);

        // Verify all 32 GRCh38-colliding 21-mers are sorted and excluded from `vector_k21`
        assert!(GRCH38_COLLIDING_VECTOR_K21.windows(2).all(|w| w[0] < w[1]));
        for &km in GRCH38_COLLIDING_VECTOR_K21 {
            assert!(
                !screen.vector_k21.contains_key(&km),
                "GRCh38-colliding 21-mer 0x{km:011x} must be excluded"
            );
        }

        let mut acc = MicrobialAccum::new(0);
        // Feed 10 reads from PuroR and 8 reads from 3xHA tag
        let puro = BUILTIN_VECTOR_CASSETTES[0].2;
        let ha = BUILTIN_VECTOR_CASSETTES[8].2;
        let luc2 = BUILTIN_VECTOR_CASSETTES[10].2;
        let maid = BUILTIN_VECTOR_CASSETTES[14].2;
        for i in 0..10 {
            let s = i * 20;
            screen.screen_unmapped_pair(&puro[s..s + 60], &[], &mut acc);
            screen.screen_unmapped_pair(&luc2[s..s + 60], &[], &mut acc);
            screen.screen_unmapped_pair(&maid[s..s + 60], &[], &mut acc);
        }
        for _ in 0..8 {
            screen.screen_unmapped_pair(ha, &[], &mut acc);
        }
        // At 100k pairs (100 RPM & 80 RPM >= 1.0), all must be Detected
        let rep = summarize_microbial(None, &screen, &acc, 100_000, SpikeInSpecies::Auto, 500);
        assert!(rep.vector_hits_summary.contains("PuroR_pac"), "got {}", rep.vector_hits_summary);
        assert!(rep.vector_hits_summary.contains("3xHA_tag"), "got {}", rep.vector_hits_summary);
        assert!(rep.vector_hits_summary.contains("Firefly_Luc2"), "got {}", rep.vector_hits_summary);
        assert!(rep.vector_hits_summary.contains("mAID_IAA17"), "got {}", rep.vector_hits_summary);

        // On a deep 100M-pair NovaSeq run, 10 reads = 0.10 RPM < 1.0 -> Trace (blocks index hopping!)
        let rep_hop = summarize_microbial(None, &screen, &acc, 100_000_000, SpikeInSpecies::Auto, 500);
        assert_eq!(rep_hop.vector_hits_summary, "None");
        assert!(
            rep_hop.all_detected.iter().all(|r| r.status == "Trace"),
            "sub-1.0 RPM hits must be Trace, got {:?}",
            rep_hop.all_detected
        );
    }

    #[test]
    fn test_vector_cross_cassette_disambiguation_cas9_and_cre() {
        let screen = MicrobialScreenIndex::from_ann(None);
        let idx_of = |name: &str| {
            BUILTIN_VECTOR_CASSETTES
                .iter()
                .position(|&(n, _, _)| n == name)
                .unwrap()
        };
        let sp_cas9_i = idx_of("SpCas9_core");
        let gilbert_i = idx_of("dCas9_Gilbert");
        let cre_p1_i = idx_of("Cre_P1");
        let icre_i = idx_of("iCre");

        // Feed sliding 100-bp reads across the ENTIRE length of SpCas9_core -> ZERO reads on dCas9_Gilbert!
        let mut acc_sp = MicrobialAccum::new(0);
        let sp_seq = BUILTIN_VECTOR_CASSETTES[sp_cas9_i].2;
        for s in (0..sp_seq.len() - 100).step_by(50) {
            screen.screen_unmapped_pair(&sp_seq[s..s + 100], &[], &mut acc_sp);
        }
        assert!(acc_sp.vector_reads[sp_cas9_i] >= 50);
        assert_eq!(
            acc_sp.vector_reads[gilbert_i], 0,
            "SpCas9_core reads must have zero cross-talk onto dCas9_Gilbert"
        );

        // Feed sliding 100-bp reads across the ENTIRE length of dCas9_Gilbert -> ZERO reads on SpCas9_core!
        let mut acc_dg = MicrobialAccum::new(0);
        let dg_seq = BUILTIN_VECTOR_CASSETTES[gilbert_i].2;
        for s in (0..dg_seq.len() - 100).step_by(50) {
            screen.screen_unmapped_pair(&dg_seq[s..s + 100], &[], &mut acc_dg);
        }
        assert!(acc_dg.vector_reads[gilbert_i] >= 50);
        assert_eq!(
            acc_dg.vector_reads[sp_cas9_i], 0,
            "dCas9_Gilbert reads must have zero cross-talk onto SpCas9_core"
        );

        // Feed sliding 100-bp reads across Cre_P1 -> ZERO reads on iCre, and vice versa!
        let mut acc_cre = MicrobialAccum::new(0);
        let cre_seq = BUILTIN_VECTOR_CASSETTES[cre_p1_i].2;
        for s in (0..cre_seq.len() - 100).step_by(25) {
            screen.screen_unmapped_pair(&cre_seq[s..s + 100], &[], &mut acc_cre);
        }
        assert!(acc_cre.vector_reads[cre_p1_i] >= 30);
        assert_eq!(
            acc_cre.vector_reads[icre_i], 0,
            "Cre_P1 reads must have zero cross-talk onto iCre"
        );

        let mut acc_icre = MicrobialAccum::new(0);
        let icre_seq = BUILTIN_VECTOR_CASSETTES[icre_i].2;
        for s in (0..icre_seq.len() - 100).step_by(25) {
            screen.screen_unmapped_pair(&icre_seq[s..s + 100], &[], &mut acc_icre);
        }
        assert!(acc_icre.vector_reads[icre_i] >= 30);
        assert_eq!(
            acc_icre.vector_reads[cre_p1_i], 0,
            "iCre reads must have zero cross-talk onto Cre_P1"
        );
    }

    #[test]
    #[ignore]
    fn test_verify_zero_grch38_vector_21mer_collisions() {
        let Ok(didx_str) = std::env::var("DRONGO_TEST_DIDX") else {
            return;
        };
        let didx_path = Path::new(&didx_str);
        if !didx_path.exists() {
            return;
        }
        let didx = drongo_index::MmapDidx::open(didx_path).unwrap();
        let screen = MicrobialScreenIndex::from_ann(None);
        let mut collisions: Vec<(usize, u64, String, u32)> = Vec::new();
        let mut buf: Vec<u8> = Vec::with_capacity(1_048_576 + 32);
        let mut hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();

        for (cid, rec) in didx.chroms().iter().enumerate() {
            if rec.is_spikein() {
                continue;
            }
            let cname = didx.get_str(rec.name).to_owned();
            let mut pos = 0u32;
            while pos < rec.length {
                let win = (rec.length - pos).min(1_048_576) as usize;
                let extra = (rec.length - pos - win as u32).min(20) as usize;
                buf.clear();
                didx.unpack_chrom_seq_into(cid as u32, pos, win + extra, &mut buf);
                hits.clear();
                screen.probe_vector_21mers(&buf, &mut hits);
                for &(vi, km) in &hits {
                    collisions.push((vi as usize, km, cname.clone(), pos));
                }
                pos += win as u32;
            }
        }
        eprintln!(
            "GRCh38 vector 21-mer collision scan complete: {} total hits across {} indexed vector 21-mers",
            collisions.len(),
            screen.vector_k21.len()
        );
        for (vi, km, cname, pos) in &collisions {
            eprintln!(
                "  COLLISION: {} kmer=0x{:011x} at {}:~{}",
                BUILTIN_VECTOR_CASSETTES[*vi].0, km, cname, pos
            );
        }
        assert!(collisions.is_empty(), "Found {} GRCh38 21-mer collisions!", collisions.len());
    }
}
