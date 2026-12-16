//! Low-RAM partitioned streaming builder for `.didx v1` whole-genome minimizer indexes.
//!
//! Builds GRCh38 (`~3.10 Gb`, `k=17, w=10`) in `< 2.2 GB` peak RAM by:
//! 1. Streaming FASTA directly into 2-bit `u64` words (`776 MB`) + `BlockHasN` + `NRuns` + 25 kb GC stats.
//! 2. Partitioning the bijective minimizer hash space into 16 shards (processed in 4-shard waves,
//!    strictly sorted by `(hash, global_pos, strand)` via 63-bit packing) and streaming `MinBuckets`,
//!    `MinPostings`, and `MinPostingStrands` into temporary files with running CRC32s.
//! 3. Computing per-bin singleton-minimizer mappability (`CnvBins25k` / `CnvBins100k`) directly
//!    from the index build and assembling the final 64-byte-aligned `.didx v1` file.

use crate::error::{IndexError, Result};
use crate::format::{
    align_up, pack_inline_slot, pack_multi_slot, CnvBinRecord, DidxChromRecord, DidxHeader,
    DidxSectionTag, IntervalRecord, KeyLoWidth, NRunRecord, RegHotspotRecord, SectionEntry,
    StrLocusRecord, StrRef, TssRecord, BIN_FLAG_BLACKLIST, BIN_FLAG_MSY_XDEG, BIN_FLAG_NON_PAR_X,
    BIN_FLAG_ONCO_FOCAL, BIN_FLAG_P_ARM, BIN_FLAG_Q_ARM, BIN_FLAG_TSG_FOCAL, BLOCK_HAS_N_SHIFT,
    CHROM_FLAG_ALT_OR_UNPLACED, CHROM_FLAG_AUTOSOME, CHROM_FLAG_CHRM, CHROM_FLAG_CHRX,
    CHROM_FLAG_CHRY, CHROM_FLAG_SPIKEIN, DEFAULT_CONTIG_PAD_BP, DIDX_MAGIC, DIDX_SECTION_ORDER,
    DIDX_VERSION, FLAG_HAS_BLACKLIST, FLAG_HAS_SECTION_CRC32, FLAG_HAS_TSS, FLAG_HASH_MAY_COLLIDE,
    HOTSPOT_FLAG_INDEL_WINDOW, SECTION_ALIGN, STR_FLAG_AMEL, STR_FLAG_COMPOUND,
};
use crate::metadata::{
    grch38_centromere, is_grch38_chrx_non_par, is_grch38_chry_msy_xdeg, BUILTIN_CNV_DRIVERS,
    BUILTIN_REG_HOTSPOTS, BUILTIN_STR_LOCI_GRCH38,
};
use crate::seq::{
    base_to_2bit, canonical_chrom_loris, for_each_minimizer_2bit, get_2bit_word_val,
    is_bijective_hash, ASCII_TO_2BIT,
};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

/// Configuration for `drongo index`.
#[derive(Clone, Debug)]
pub struct IndexBuildConfig {
    /// Minimizer k-mer size (odd, `5..=21`, default `17`).
    pub minimizer_k: usize,
    /// Minimizer window size (`1..=64`, default `10`).
    pub minimizer_w: usize,
    /// Maximum postings retained per multi-hit minimizer (default `500`).
    pub max_occ: u16,
    /// Per-contig coordinate/sequence padding in bp (multiple of 256, default `4096`).
    pub contig_pad_bp: u32,
    /// Embed GRCh38 biological metadata (centromeres, MSY sex mask, drivers, 18 STRs, regulatory hotspots).
    pub embed_grch38_metadata: bool,
    /// Optional override to force 16-partition u64-packed streaming even on small genomes (for testing).
    pub force_partitioned: bool,
    /// Optional spike-in genomes `(species_label, fasta_path)` for competitive combined target+spike-in alignment.
    pub spikein_fastas: Vec<(String, PathBuf)>,
    /// Optional contig prefixes inside the primary FASTA to classify as `CHROM_FLAG_SPIKEIN` (e.g. `["dm6_", "ecoli_"]`).
    pub spikein_prefixes: Vec<String>,
}

impl Default for IndexBuildConfig {
    fn default() -> Self {
        Self {
            minimizer_k: 17,
            minimizer_w: 10,
            max_occ: 500,
            contig_pad_bp: DEFAULT_CONTIG_PAD_BP,
            embed_grch38_metadata: true,
            force_partitioned: false,
            spikein_fastas: Vec::new(),
            spikein_prefixes: Vec::new(),
        }
    }
}

/// Summary statistics returned by `build_didx_from_files`.
#[derive(Clone, Debug)]
pub struct IndexBuildStats {
    pub file_size_bytes: u64,
    pub num_chroms: u32,
    pub total_genome_bases: u64,
    pub num_min_keys: u64,
    pub num_min_postings: u64,
    pub num_singleton_keys: u64,
    pub num_tss: u32,
    pub num_blacklist: u32,
    pub num_cnv_bins_100k: u32,
    pub num_cnv_bins_25k: u32,
    pub num_str_loci: u32,
    pub num_reg_hotspots: u32,
    pub min_bucket_bits: u16,
    pub hash_bits: u16,
    pub key_lo_width: KeyLoWidth,
}

struct StringPoolBuilder {
    bytes: Vec<u8>,
    intern: FxHashMap<String, StrRef>,
}

impl StringPoolBuilder {
    fn new() -> Self {
        let mut s = Self {
            bytes: Vec::with_capacity(64 * 1024),
            intern: FxHashMap::default(),
        };
        // Reserve offset 0 len 0 for empty string
        s.intern.insert(String::new(), StrRef { offset: 0, len: 0 });
        s
    }

    fn push(&mut self, s: &str) -> StrRef {
        if s.is_empty() {
            return StrRef { offset: 0, len: 0 };
        }
        if let Some(&r) = self.intern.get(s) {
            return r;
        }
        let offset = self.bytes.len() as u32;
        let len = s.len() as u32;
        self.bytes.extend_from_slice(s.as_bytes());
        let r = StrRef { offset, len };
        self.intern.insert(s.to_owned(), r);
        r
    }
}

fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = File::open(path).map_err(|e| IndexError::io_path(path, e))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(|e| IndexError::io_path(path, e))?;
    f.seek(SeekFrom::Start(0))
        .map_err(|e| IndexError::io_path(path, e))?;
    if n >= 2 && magic == [0x1F, 0x8B] {
        Ok(Box::new(BufReader::with_capacity(
            512 * 1024,
            MultiGzDecoder::new(BufReader::with_capacity(512 * 1024, f)),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(512 * 1024, f)))
    }
}

struct RawChromInfo {
    name: String,
    canon: String,
    is_spikein: bool,
    length: u32,
    global_offset: u32,
    n_runs: Vec<(u32, u32)>,
    bin25k_start: usize,
    bin25k_gc: Vec<u32>,
    bin25k_valid: Vec<u32>,
}

fn classify_chrom_flags(canon: &str) -> u32 {
    if canon == "X" {
        CHROM_FLAG_CHRX
    } else if canon == "Y" {
        CHROM_FLAG_CHRY
    } else if canon == "MT" {
        CHROM_FLAG_CHRM
    } else if let Ok(n) = canon.parse::<u32>() {
        if (1..=22).contains(&n) {
            CHROM_FLAG_AUTOSOME
        } else {
            CHROM_FLAG_ALT_OR_UNPLACED
        }
    } else {
        CHROM_FLAG_ALT_OR_UNPLACED
    }
}

struct LoadedFasta2Bit {
    chroms: Vec<RawChromInfo>,
    genome_words: Vec<u64>,
    block_has_n: Vec<u64>,
    total_genome_bases: u64,
    total_non_n_bases: u64,
}

/// Stream target FASTA (+ optional spike-in FASTAs) directly into 2-bit `u64` words + `BlockHasN` + `NRuns` + 25 kb GC stats.
fn load_fasta_to_2bit(
    fasta_path: &Path,
    contig_pad_bp: u32,
    spikein_fastas: &[(String, PathBuf)],
    spikein_prefixes: &[String],
) -> Result<LoadedFasta2Bit> {
    let mut chroms: Vec<RawChromInfo> = Vec::new();
    let mut genome_words: Vec<u64> = Vec::new();
    let mut block_has_n: Vec<u64> = Vec::new();

    let mut cur_name: Option<String> = None;
    let mut cur_is_spikein = false;
    let mut cur_spikein_label: Option<String> = None;
    let mut cur_global_off: u32 = 0;
    let mut cur_len: u32 = 0;
    let mut cur_n_runs: Vec<(u32, u32)> = Vec::new();
    let mut in_n_run = false;
    let mut n_run_start = 0u32;
    let mut cur_word = 0u64;
    let mut cur_word_bases = 0usize;
    let mut bin25k_gc: Vec<u32> = Vec::new();
    let mut bin25k_valid: Vec<u32> = Vec::new();
    let mut total_bins_25k = 0usize;
    let mut total_genome_bases = 0u64;
    let mut total_non_n_bases = 0u64;

    let set_block_has_n = |bits: &mut Vec<u64>, global_pos: u32| {
        let block = (global_pos >> BLOCK_HAS_N_SHIFT) as usize;
        let wi = block >> 6;
        if bits.len() <= wi {
            bits.resize(wi + 1, 0);
        }
        bits[wi] |= 1u64 << (block & 63);
    };

    #[allow(clippy::too_many_arguments)]
    let finish_chrom = |cur_name: &mut Option<String>,
                        cur_is_spikein: &mut bool,
                        cur_spikein_label: &mut Option<String>,
                        cur_global_off: u32,
                        cur_len: &mut u32,
                        cur_n_runs: &mut Vec<(u32, u32)>,
                        in_n_run: &mut bool,
                        n_run_start: u32,
                        cur_word: &mut u64,
                        cur_word_bases: &mut usize,
                        bin25k_gc: &mut Vec<u32>,
                        bin25k_valid: &mut Vec<u32>,
                        total_bins_25k: &mut usize,
                        genome_words: &mut Vec<u64>,
                        chroms: &mut Vec<RawChromInfo>|
     -> Result<u32> {
        let Some(name) = cur_name.take() else {
            return Ok(cur_global_off);
        };
        let is_sp = *cur_is_spikein;
        let sp_label = cur_spikein_label.take();
        *cur_is_spikein = false;
        if *in_n_run {
            cur_n_runs.push((n_run_start, *cur_len));
            *in_n_run = false;
        }
        if *cur_word_bases > 0 {
            genome_words.push(*cur_word);
            *cur_word = 0;
            *cur_word_bases = 0;
        }
        let end_pos = (cur_global_off as u64) + (*cur_len as u64);
        let next_off_u64 = align_up(end_pos + (contig_pad_bp as u64), 256);
        if next_off_u64 > (u32::MAX as u64) {
            return Err(IndexError::InvalidParam(format!(
                "padded genome size ({next_off_u64} bp) exceeds 4.29 Gb u32 coordinate limit (use .lann k-mer screening for gigabase secondary genomes)"
            )));
        }
        let target_words = (next_off_u64 / 32) as usize;
        if genome_words.len() < target_words {
            genome_words.resize(target_words, 0);
        }

        if chroms.len() >= (u16::MAX as usize) {
            return Err(IndexError::InvalidParam(format!(
                "contig count exceeds u16::MAX ({})",
                u16::MAX
            )));
        }

        let canon = if is_sp {
            sp_label.unwrap_or_else(|| "spikein".to_owned())
        } else {
            canonical_chrom_loris(&name)
        };
        let b_start = *total_bins_25k;
        *total_bins_25k += bin25k_gc.len();
        chroms.push(RawChromInfo {
            name,
            canon,
            is_spikein: is_sp,
            length: *cur_len,
            global_offset: cur_global_off,
            n_runs: std::mem::take(cur_n_runs),
            bin25k_start: b_start,
            bin25k_gc: std::mem::take(bin25k_gc),
            bin25k_valid: std::mem::take(bin25k_valid),
        });
        *cur_len = 0;
        Ok(next_off_u64 as u32)
    };

    // Build ordered list of (optional_spikein_label, fasta_path)
    let mut fasta_inputs: Vec<(Option<String>, &Path)> = Vec::with_capacity(1 + spikein_fastas.len());
    fasta_inputs.push((None, fasta_path));
    for (lbl, sp_path) in spikein_fastas {
        let clean = lbl.trim().to_ascii_lowercase();
        if clean.is_empty() {
            return Err(IndexError::InvalidParam(
                "spike-in label must not be empty (expected <label>=<fasta>)".into(),
            ));
        }
        fasta_inputs.push((Some(clean), sp_path.as_path()));
    }

    let mut line = Vec::with_capacity(256);
    for (fixed_sp_label, fpath) in fasta_inputs {
        let mut reader = open_maybe_gz(fpath)?;
        loop {
            line.clear();
            let n = reader.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            while line.last().is_some_and(|&b| b == b'\n' || b == b'\r') {
                line.pop();
            }
            if line.is_empty() {
                continue;
            }
            if line[0] == b'>' {
                cur_global_off = finish_chrom(
                    &mut cur_name,
                    &mut cur_is_spikein,
                    &mut cur_spikein_label,
                    cur_global_off,
                    &mut cur_len,
                    &mut cur_n_runs,
                    &mut in_n_run,
                    n_run_start,
                    &mut cur_word,
                    &mut cur_word_bases,
                    &mut bin25k_gc,
                    &mut bin25k_valid,
                    &mut total_bins_25k,
                    &mut genome_words,
                    &mut chroms,
                )?;
                let hdr = std::str::from_utf8(&line[1..])
                    .map_err(|e| IndexError::Parse(format!("non-UTF8 FASTA header: {e}")))?
                    .trim();
                let raw_cname = hdr.split_whitespace().next().unwrap_or("");
                if raw_cname.is_empty() {
                    return Err(IndexError::Parse("empty FASTA contig name".into()));
                }
                if let Some(ref lbl) = fixed_sp_label {
                    cur_name = Some(format!("{lbl}:{raw_cname}"));
                    cur_is_spikein = true;
                    cur_spikein_label = Some(lbl.clone());
                } else if let Some(pref) = spikein_prefixes.iter().find(|p| !p.is_empty() && raw_cname.starts_with(p.as_str())) {
                    let stem = pref
                        .trim_end_matches(['_', ':', '-'])
                        .to_ascii_lowercase();
                    cur_name = Some(raw_cname.to_owned());
                    cur_is_spikein = true;
                    cur_spikein_label = Some(if stem.is_empty() { "spikein".to_owned() } else { stem });
                } else {
                    cur_name = Some(raw_cname.to_owned());
                    cur_is_spikein = false;
                    cur_spikein_label = None;
                }
                continue;
            }
            if cur_name.is_none() {
                return Err(IndexError::Parse(
                    "FASTA sequence data before first '>' header".into(),
                ));
            }

            for &b in &line {
                if b.is_ascii_whitespace() {
                    continue;
                }
                let pos = cur_len;
                let gpos_u64 = (cur_global_off as u64) + (pos as u64);
                if gpos_u64 > (u32::MAX as u64) {
                    return Err(IndexError::InvalidParam(format!(
                        "combined genome size exceeds 4.29 Gb u32 coordinate limit at {gpos_u64} bp"
                    )));
                }
                let bin_idx = (pos / 25_000) as usize;
                if bin25k_gc.len() <= bin_idx {
                    bin25k_gc.resize(bin_idx + 1, 0);
                    bin25k_valid.resize(bin_idx + 1, 0);
                }
                let v = ASCII_TO_2BIT[b as usize];
                if v >= 4 {
                    if !in_n_run {
                        in_n_run = true;
                        n_run_start = pos;
                    }
                    set_block_has_n(&mut block_has_n, gpos_u64 as u32);
                } else {
                    if in_n_run {
                        cur_n_runs.push((n_run_start, pos));
                        in_n_run = false;
                    }
                    cur_word |= (v as u64) << (2 * cur_word_bases);
                    bin25k_valid[bin_idx] += 1;
                    if v == 1 || v == 2 {
                        bin25k_gc[bin_idx] += 1;
                    }
                    total_non_n_bases += 1;
                }
                cur_word_bases += 1;
                if cur_word_bases == 32 {
                    genome_words.push(cur_word);
                    cur_word = 0;
                    cur_word_bases = 0;
                }
                cur_len = cur_len
                    .checked_add(1)
                    .ok_or_else(|| IndexError::Parse("contig exceeds u32 length".into()))?;
                total_genome_bases += 1;
            }
        }
        cur_global_off = finish_chrom(
            &mut cur_name,
            &mut cur_is_spikein,
            &mut cur_spikein_label,
            cur_global_off,
            &mut cur_len,
            &mut cur_n_runs,
            &mut in_n_run,
            n_run_start,
            &mut cur_word,
            &mut cur_word_bases,
            &mut bin25k_gc,
            &mut bin25k_valid,
            &mut total_bins_25k,
            &mut genome_words,
            &mut chroms,
        )?;
    }

    let final_padded = cur_global_off as u64;

    if chroms.is_empty() {
        return Err(IndexError::Parse("FASTA file contains no contigs".into()));
    }

    // Ensure block_has_n covers the full padded genome
    let needed_blocks = ((final_padded as usize) >> BLOCK_HAS_N_SHIFT) + 1;
    let needed_words = needed_blocks.div_ceil(64);
    if block_has_n.len() < needed_words {
        block_has_n.resize(needed_words, 0);
    }

    Ok(LoadedFasta2Bit {
        chroms,
        genome_words,
        block_has_n,
        total_genome_bases,
        total_non_n_bases,
    })
}

fn parse_gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    for part in attrs.split(';') {
        let tok = part.trim();
        let Some(after) = tok.strip_prefix(key) else {
            continue;
        };
        let first = after.as_bytes().first().copied()?;
        if !first.is_ascii_whitespace() && first != b'=' {
            continue;
        }
        let rest = after.trim_start();
        if let Some(q) = rest.strip_prefix('"') {
            let end = q.find('"')?;
            return Some(&q[..end]);
        } else if let Some(rest) = rest.strip_prefix('=') {
            return Some(rest.trim().trim_matches('"'));
        }
    }
    None
}

/// Extract unique `(chrom_id, tss_pos_0based, is_pos_strand, gene_name)` from a GTF2.2 file.
fn parse_gtf_tss(
    gtf_path: &Path,
    canon_to_cid: &FxHashMap<String, u32>,
    chrom_lens: &[u32],
    pool: &mut StringPoolBuilder,
) -> Result<Vec<TssRecord>> {
    let mut reader = open_maybe_gz(gtf_path)?;
    let mut seen: FxHashSet<(u32, u32, bool)> = FxHashSet::default();
    let mut out: Vec<TssRecord> = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let mut cols = s.split('\t');
        let (
            Some(seqname),
            Some(_src),
            Some(feat),
            Some(start_s),
            Some(end_s),
            Some(_score),
            Some(strand_s),
            Some(_frame),
            Some(attrs),
        ) = (
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
        )
        else {
            continue;
        };
        if feat != "transcript" {
            continue;
        }
        let canon = canonical_chrom_loris(seqname);
        let Some(&cid) = canon_to_cid.get(&canon) else {
            continue;
        };
        let (Ok(st), Ok(en)) = (start_s.parse::<u32>(), end_s.parse::<u32>()) else {
            continue;
        };
        let is_pos = strand_s != "-";
        let tss = if is_pos {
            st.saturating_sub(1)
        } else {
            en.saturating_sub(1)
        };
        if tss >= chrom_lens[cid as usize] {
            continue;
        }
        if !seen.insert((cid, tss, is_pos)) {
            continue;
        }
        let gname = parse_gtf_attr(attrs, "gene_name")
            .or_else(|| parse_gtf_attr(attrs, "gene_id"))
            .unwrap_or(".");
        let gene_name = pool.push(gname);
        out.push(TssRecord {
            chrom_id: cid,
            pos: tss,
            gene_name,
            flags: u32::from(is_pos),
            _pad: 0,
        });
    }

    out.sort_unstable_by_key(|t| (t.chrom_id, t.pos, t.flags));
    Ok(out)
}

/// Load & merge 0-based half-open BED blacklist intervals per chromosome.
fn parse_blacklist_bed(
    bed_path: &Path,
    canon_to_cid: &FxHashMap<String, u32>,
    chrom_lens: &[u32],
) -> Result<Vec<IntervalRecord>> {
    let mut reader = open_maybe_gz(bed_path)?;
    let mut raw: Vec<IntervalRecord> = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track") || s.starts_with("browser")
        {
            continue;
        }
        let mut cols = s.split('\t');
        let (Some(chrom), Some(st_s), Some(en_s)) = (cols.next(), cols.next(), cols.next()) else {
            continue;
        };
        let canon = canonical_chrom_loris(chrom);
        let Some(&cid) = canon_to_cid.get(&canon) else {
            continue;
        };
        let (Ok(st), Ok(en)) = (st_s.parse::<u32>(), en_s.parse::<u32>()) else {
            continue;
        };
        let clen = chrom_lens[cid as usize];
        let s_clamped = st.min(clen);
        let e_clamped = en.min(clen);
        if e_clamped > s_clamped {
            raw.push(IntervalRecord {
                chrom_id: cid,
                start: s_clamped,
                end: e_clamped,
            });
        }
    }
    raw.sort_unstable_by_key(|r| (r.chrom_id, r.start, r.end));
    let mut merged: Vec<IntervalRecord> = Vec::with_capacity(raw.len());
    for r in raw {
        if let Some(last) = merged.last_mut() {
            if last.chrom_id == r.chrom_id && r.start <= last.end {
                last.end = last.end.max(r.end);
                continue;
            }
        }
        merged.push(r);
    }
    Ok(merged)
}

/// Streaming writer that tracks exact byte length and running CRC32 into a temp file.
struct CrcTempWriter {
    writer: BufWriter<File>,
    hasher: crc32fast::Hasher,
    bytes_written: u64,
}

impl CrcTempWriter {
    fn new(dir: &Path) -> Result<Self> {
        let f = tempfile::tempfile_in(dir)?;
        Ok(Self {
            writer: BufWriter::with_capacity(1024 * 1024, f),
            hasher: crc32fast::Hasher::new(),
            bytes_written: 0,
        })
    }

    #[inline]
    fn write_all(&mut self, data: &[u8]) -> Result<()> {
        self.writer.write_all(data)?;
        self.hasher.update(data);
        self.bytes_written += data.len() as u64;
        Ok(())
    }

    fn finish(mut self) -> Result<(File, u64, u32)> {
        self.writer.flush()?;
        let mut f = self.writer.into_inner().map_err(|e| e.into_error())?;
        f.seek(SeekFrom::Start(0))?;
        Ok((f, self.bytes_written, self.hasher.finalize()))
    }
}

struct StrandBitWriter {
    out: CrcTempWriter,
    cur_word: u64,
    cur_bit: u32,
    total_words: u64,
}

impl StrandBitWriter {
    fn new(dir: &Path) -> Result<Self> {
        Ok(Self {
            out: CrcTempWriter::new(dir)?,
            cur_word: 0,
            cur_bit: 0,
            total_words: 0,
        })
    }

    #[inline]
    fn push(&mut self, is_rc: bool) -> Result<()> {
        if is_rc {
            self.cur_word |= 1u64 << self.cur_bit;
        }
        self.cur_bit += 1;
        if self.cur_bit == 64 {
            self.out.write_all(&self.cur_word.to_le_bytes())?;
            self.cur_word = 0;
            self.cur_bit = 0;
            self.total_words += 1;
        }
        Ok(())
    }

    fn finish(mut self) -> Result<(File, u64, u32, u64)> {
        if self.cur_bit > 0 {
            self.out.write_all(&self.cur_word.to_le_bytes())?;
            self.total_words += 1;
        }
        let words = self.total_words;
        let (f, bytes, crc) = self.out.finish()?;
        Ok((f, bytes, crc, words))
    }
}

#[inline]
fn write_bucket_entry(
    w: &mut CrcTempWriter,
    width: KeyLoWidth,
    key_lo: u64,
    slot: u64,
) -> Result<()> {
    let sb = slot.to_le_bytes();
    match width {
        KeyLoWidth::U8 => {
            let mut buf = [0u8; 9];
            buf[0] = key_lo as u8;
            buf[1..9].copy_from_slice(&sb);
            w.write_all(&buf)
        }
        KeyLoWidth::U16 => {
            let mut buf = [0u8; 10];
            buf[0..2].copy_from_slice(&(key_lo as u16).to_le_bytes());
            buf[2..10].copy_from_slice(&sb);
            w.write_all(&buf)
        }
        KeyLoWidth::U32 => {
            let mut buf = [0u8; 12];
            buf[0..4].copy_from_slice(&(key_lo as u32).to_le_bytes());
            buf[4..12].copy_from_slice(&sb);
            w.write_all(&buf)
        }
    }
}

fn overlap_len_with_intervals(intervals: &[IntervalRecord], start: u32, end: u32) -> u32 {
    if intervals.is_empty() || end <= start {
        return 0;
    }
    let mut idx = intervals.partition_point(|iv| iv.end <= start);
    let mut total = 0u32;
    while idx < intervals.len() {
        let iv = intervals[idx];
        if iv.start >= end {
            break;
        }
        let s = iv.start.max(start);
        let e = iv.end.min(end);
        if e > s {
            total += e - s;
        }
        idx += 1;
    }
    total
}

fn build_str_loci(
    chroms: &[RawChromInfo],
    canon_to_cid: &FxHashMap<String, u32>,
    genome_words: &[u64],
    pool: &mut StringPoolBuilder,
) -> Vec<StrLocusRecord> {
    const ANCHOR_LEN: u8 = 12;
    let mut out = Vec::new();
    for spec in BUILTIN_STR_LOCI_GRCH38 {
        let Some(&cid) = canon_to_cid.get(spec.chrom) else {
            continue;
        };
        let c = &chroms[cid as usize];
        if spec.repeat_start < (ANCHOR_LEN as u32) || spec.repeat_end + (ANCHOR_LEN as u32) > c.length {
            continue;
        }
        let mut left_2bit = 0u64;
        let l_base = (c.global_offset + spec.repeat_start - (ANCHOR_LEN as u32)) as usize;
        for i in 0..(ANCHOR_LEN as usize) {
            let v = get_2bit_word_val(genome_words, l_base + i) as u64;
            left_2bit |= v << (2 * i);
        }
        let mut right_2bit = 0u64;
        let r_base = (c.global_offset + spec.repeat_end) as usize;
        for i in 0..(ANCHOR_LEN as usize) {
            let v = get_2bit_word_val(genome_words, r_base + i) as u64;
            right_2bit |= v << (2 * i);
        }
        let ref_bp = (spec.repeat_end - spec.repeat_start) as u16;
        let expected_bp = if spec.motif_len > 0 {
            (spec.ref_allele_int as i32) * (spec.motif_len as i32) + (spec.ref_allele_micro as i32)
        } else {
            ref_bp as i32
        };
        let motif_offset_bp = ((ref_bp as i32) - expected_bp) as i16;
        let mut flags = 0u16;
        if spec.is_amel {
            flags |= STR_FLAG_AMEL;
        }
        if spec.is_compound {
            flags |= STR_FLAG_COMPOUND;
        }
        let name = pool.push(spec.name);
        out.push(StrLocusRecord {
            name,
            left_anchor_2bit: left_2bit,
            right_anchor_2bit: right_2bit,
            chrom_id: cid,
            repeat_start: spec.repeat_start,
            repeat_end: spec.repeat_end,
            ref_repeat_bp: ref_bp,
            flags,
            motif_offset_bp,
            motif_len: spec.motif_len,
            anchor_len: ANCHOR_LEN,
            ref_allele_int: spec.ref_allele_int,
            ref_allele_micro: spec.ref_allele_micro,
            _pad: [0; 2],
        });
    }
    out
}

fn build_reg_hotspots(
    chroms: &[RawChromInfo],
    canon_to_cid: &FxHashMap<String, u32>,
    pool: &mut StringPoolBuilder,
) -> Vec<RegHotspotRecord> {
    let mut out = Vec::new();
    for hs in BUILTIN_REG_HOTSPOTS {
        let Some(&cid) = canon_to_cid.get(hs.chrom) else {
            continue;
        };
        if hs.pos_1based == 0 || hs.pos_1based > chroms[cid as usize].length {
            continue;
        }
        let r2 = base_to_2bit(hs.ref_base).min(3) as u32;
        let a2 = base_to_2bit(hs.alt_base).min(3) as u32;
        let flags = if hs.is_indel_window {
            HOTSPOT_FLAG_INDEL_WINDOW << 4
        } else {
            0
        };
        out.push(RegHotspotRecord {
            chrom_id: cid,
            pos_1based: hs.pos_1based,
            gene: pool.push(hs.gene),
            label: pool.push(hs.label),
            alleles_flags: r2 | (a2 << 2) | flags,
            _pad: 0,
        });
    }
    out.sort_unstable_by_key(|h| (h.chrom_id, h.pos_1based));
    out
}

/// Build a `.didx v1` whole-genome minimizer index from a reference FASTA (+ optional GTF & blacklist BED).
pub fn build_didx_from_files(
    fasta_path: &Path,
    gtf_path: Option<&Path>,
    blacklist_path: Option<&Path>,
    out_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    if !(5..=21).contains(&cfg.minimizer_k) || cfg.minimizer_k.is_multiple_of(2) {
        return Err(IndexError::InvalidParam(format!(
            "invalid minimizer k={} (expected odd integer in 5..=21)",
            cfg.minimizer_k
        )));
    }
    if cfg.minimizer_w == 0 || cfg.minimizer_w > 64 {
        return Err(IndexError::InvalidParam(format!(
            "invalid minimizer w={} (expected 1..=64)",
            cfg.minimizer_w
        )));
    }
    if cfg.max_occ == 0 {
        return Err(IndexError::InvalidParam("max_occ must be >= 1".into()));
    }
    if cfg.contig_pad_bp < 256 || !cfg.contig_pad_bp.is_multiple_of(256) {
        return Err(IndexError::InvalidParam(
            "contig_pad_bp must be a multiple of 256 and >= 256".into(),
        ));
    }

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let tmp_dir = out_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));

    // 1. Stream FASTA into 2-bit genome + BlockHasN + NRuns + 25 kb GC stats
    let LoadedFasta2Bit {
        chroms: raw_chroms,
        genome_words,
        block_has_n,
        total_genome_bases,
        total_non_n_bases,
    } = load_fasta_to_2bit(
        fasta_path,
        cfg.contig_pad_bp,
        &cfg.spikein_fastas,
        &cfg.spikein_prefixes,
    )?;
    let total_padded_bases = (genome_words.len() as u64) * 32;

    let mut pool = StringPoolBuilder::new();
    let mut canon_to_cid: FxHashMap<String, u32> = FxHashMap::default();
    let mut chrom_lens: Vec<u32> = Vec::with_capacity(raw_chroms.len());
    for (i, c) in raw_chroms.iter().enumerate() {
        if !c.is_spikein {
            canon_to_cid.entry(c.canon.clone()).or_insert(i as u32);
        }
        chrom_lens.push(c.length);
    }

    // 2. Optional GTF TSS sites & Blacklist intervals
    let tss_sites = if let Some(gp) = gtf_path {
        parse_gtf_tss(gp, &canon_to_cid, &chrom_lens, &mut pool)?
    } else {
        Vec::new()
    };
    let blacklist = if let Some(bp) = blacklist_path {
        parse_blacklist_bed(bp, &canon_to_cid, &chrom_lens)?
    } else {
        Vec::new()
    };

    // 3. Choose collision-free hash_bits, bucket_bits B, and KeyLoWidth
    let k = cfg.minimizer_k;
    let w = cfg.minimizer_w;
    let hash_bits = ((2 * k) as u32).max(24);
    let est_occ = (total_non_n_bases.saturating_mul(2)) / ((w + 1) as u64);
    let est_keys = (est_occ / 2).max(1024);
    let target_buckets = (est_keys / 4).max(1 << 12);
    let mut min_bucket_bits = (64 - target_buckets.leading_zeros()).clamp(12, 26);
    if min_bucket_bits > hash_bits {
        min_bucket_bits = hash_bits;
    }
    let key_lo_bits = hash_bits - min_bucket_bits;
    let key_lo_width = if key_lo_bits <= 8 {
        KeyLoWidth::U8
    } else if key_lo_bits <= 16 {
        KeyLoWidth::U16
    } else {
        KeyLoWidth::U32
    };
    let key_lo_mask = if key_lo_bits >= 64 {
        u64::MAX
    } else {
        (1u64 << key_lo_bits) - 1
    };
    let num_buckets = 1usize << min_bucket_bits;

    // 4. Partitioned streaming minimizer table construction
    let total_bins_25k: usize = raw_chroms.iter().map(|c| c.bin25k_gc.len()).sum();
    let mut bin25k_singleton_mins = vec![0u32; total_bins_25k];
    let mut bin25k_total_mins = vec![0u32; total_bins_25k];
    let chrom_global_starts: Vec<u32> = raw_chroms.iter().map(|c| c.global_offset).collect();
    let map_global_to_bin25k = |gpos: u32| -> Option<usize> {
        let idx = chrom_global_starts.partition_point(|&s| s <= gpos);
        if idx == 0 {
            return None;
        }
        let c = &raw_chroms[idx - 1];
        let local = gpos - c.global_offset;
        let b = (local / 25_000) as usize;
        if b < c.bin25k_gc.len() {
            Some(c.bin25k_start + b)
        } else {
            None
        }
    };

    let (use_u64_packed, num_parts, part_bits, wave_size): (bool, usize, u32, usize) =
        if !cfg.force_partitioned && total_genome_bases <= 50_000_000 {
            (false, 1, 0, 1)
        } else if hash_bits <= 34 {
            (true, 16, 4, 4) // 30-bit rem_hash + 32-bit gpos + 1-bit strand = 63 bits!
        } else {
            (false, 64, 6, 4) // 64 shards for k=19/21
        };
    let part_shift = hash_bits - part_bits;
    debug_assert!(!use_u64_packed || part_shift <= 31);

    let mut bucket_offsets: Vec<u32> = vec![0u32; num_buckets + 1];
    let mut tmp_buckets = CrcTempWriter::new(tmp_dir)?;
    let mut tmp_postings = CrcTempWriter::new(tmp_dir)?;
    let mut tmp_strands = StrandBitWriter::new(tmp_dir)?;

    let mut cur_bucket_idx: usize = 0;
    let mut num_min_keys: u64 = 0;
    let mut num_singleton_keys: u64 = 0;
    let mut num_min_postings: u64 = 0;
    let max_occ = cfg.max_occ as usize;

    let emit_hash_run = |hash: u64,
                             run: &[(u32, bool)],
                             bucket_offsets: &mut [u32],
                             cur_bucket_idx: &mut usize,
                             tmp_buckets: &mut CrcTempWriter,
                             tmp_postings: &mut CrcTempWriter,
                             tmp_strands: &mut StrandBitWriter,
                             num_min_keys: &mut u64,
                             num_singleton_keys: &mut u64,
                             num_min_postings: &mut u64,
                             bin25k_singleton_mins: &mut [u32],
                             bin25k_total_mins: &mut [u32]|
     -> Result<()> {
        let bucket = (hash >> key_lo_bits) as usize;
        while *cur_bucket_idx < bucket {
            *cur_bucket_idx += 1;
            bucket_offsets[*cur_bucket_idx] = *num_min_keys as u32;
        }
        let key_lo = hash & key_lo_mask;
        if run.len() == 1 {
            let (gpos, is_rc) = run[0];
            let slot = pack_inline_slot(gpos, is_rc);
            write_bucket_entry(tmp_buckets, key_lo_width, key_lo, slot)?;
            *num_min_keys += 1;
            *num_singleton_keys += 1;
            if let Some(bi) = map_global_to_bin25k(gpos) {
                bin25k_singleton_mins[bi] = bin25k_singleton_mins[bi].saturating_add(1);
                bin25k_total_mins[bi] = bin25k_total_mins[bi].saturating_add(1);
            }
        } else {
            let keep = run.len().min(max_occ);
            let truncated = run.len() > max_occ;
            let slot = pack_multi_slot(*num_min_postings, keep as u16, truncated);
            write_bucket_entry(tmp_buckets, key_lo_width, key_lo, slot)?;
            *num_min_keys += 1;
            for &(gpos, is_rc) in &run[..keep] {
                tmp_postings.write_all(&gpos.to_le_bytes())?;
                tmp_strands.push(is_rc)?;
                if let Some(bi) = map_global_to_bin25k(gpos) {
                    bin25k_total_mins[bi] = bin25k_total_mins[bi].saturating_add(1);
                }
            }
            for &(gpos, _) in &run[keep..] {
                if let Some(bi) = map_global_to_bin25k(gpos) {
                    bin25k_total_mins[bi] = bin25k_total_mins[bi].saturating_add(1);
                }
            }
            *num_min_postings += keep as u64;
        }
        Ok(())
    };

    if use_u64_packed {
        let rem_mask: u64 = if part_shift >= 64 {
            u64::MAX
        } else {
            (1u64 << part_shift) - 1
        };
        let mut run_buf: Vec<(u32, bool)> = Vec::with_capacity(max_occ + 16);

        let mut wave_start = 0usize;
        while wave_start < num_parts {
            let wave_end = (wave_start + wave_size).min(num_parts);
            let wave_n = wave_end - wave_start;

            // Parallel scan across chromosomes; collect only shards in [wave_start, wave_end)
            let per_chrom_shards: Vec<Vec<Vec<u64>>> = raw_chroms
                .par_iter()
                .map(|c| {
                    let mut local: Vec<Vec<u64>> = (0..wave_n).map(|_| Vec::new()).collect();
                    for_each_minimizer_2bit(
                        &genome_words,
                        c.global_offset,
                        c.length,
                        &c.n_runs,
                        k,
                        w,
                        hash_bits,
                        |m| {
                            let part = if part_bits == 0 {
                                0
                            } else {
                                (m.hash >> part_shift) as usize
                            };
                            if part >= wave_start && part < wave_end {
                                let rem = m.hash & rem_mask;
                                let gpos = c.global_offset + m.pos;
                                // Strictly sorts by (rem_hash, global_pos, strand)!
                                let packed = (rem << 33) | ((gpos as u64) << 1) | (m.is_rc as u64);
                                local[part - wave_start].push(packed);
                            }
                        },
                    );
                    local
                })
                .collect();

            // Merge per shard, sort, and stream into temp files one shard at a time
            let mut merged_shards: Vec<Vec<u64>> = (0..wave_n)
                .map(|wi| {
                    let cap: usize = per_chrom_shards.iter().map(|v| v[wi].len()).sum();
                    Vec::with_capacity(cap)
                })
                .collect();
            for mut chrom_v in per_chrom_shards {
                for (wi, mut v) in chrom_v.drain(..).enumerate() {
                    merged_shards[wi].append(&mut v);
                }
            }

            for (wi, mut shard) in merged_shards.into_iter().enumerate() {
                let part = wave_start + wi;
                shard.par_sort_unstable();
                let mut i = 0usize;
                let n = shard.len();
                let part_prefix = if part_bits == 0 {
                    0u64
                } else {
                    (part as u64) << part_shift
                };
                while i < n {
                    let rem_h = shard[i] >> 33;
                    run_buf.clear();
                    while i < n && (shard[i] >> 33) == rem_h {
                        let v = shard[i];
                        let gpos = ((v >> 1) & 0xFFFF_FFFF) as u32;
                        let is_rc = (v & 1) != 0;
                        run_buf.push((gpos, is_rc));
                        i += 1;
                    }
                    let full_hash = part_prefix | rem_h;
                    emit_hash_run(
                        full_hash,
                        &run_buf,
                        &mut bucket_offsets,
                        &mut cur_bucket_idx,
                        &mut tmp_buckets,
                        &mut tmp_postings,
                        &mut tmp_strands,
                        &mut num_min_keys,
                        &mut num_singleton_keys,
                        &mut num_min_postings,
                        &mut bin25k_singleton_mins,
                        &mut bin25k_total_mins,
                    )?;
                }
            }

            wave_start = wave_end;
        }
    } else {
        // k = 19 or k = 21: exact (hash: u64, pos_strand: u32+bool) using (u64, u64) per occurrence
        let mut run_buf: Vec<(u32, bool)> = Vec::with_capacity(max_occ + 16);
        let mut wave_start = 0usize;
        while wave_start < num_parts {
            let wave_end = (wave_start + wave_size).min(num_parts);
            let wave_n = wave_end - wave_start;

            let per_chrom_shards: Vec<Vec<Vec<(u64, u64)>>> = raw_chroms
                .par_iter()
                .map(|c| {
                    let mut local: Vec<Vec<(u64, u64)>> = (0..wave_n).map(|_| Vec::new()).collect();
                    for_each_minimizer_2bit(
                        &genome_words,
                        c.global_offset,
                        c.length,
                        &c.n_runs,
                        k,
                        w,
                        hash_bits,
                        |m| {
                            let part = if part_bits == 0 {
                                0
                            } else {
                                (m.hash >> part_shift) as usize
                            };
                            if part >= wave_start && part < wave_end {
                                let gpos = c.global_offset + m.pos;
                                let ps = ((gpos as u64) << 1) | (m.is_rc as u64);
                                local[part - wave_start].push((m.hash, ps));
                            }
                        },
                    );
                    local
                })
                .collect();

            let mut merged_shards: Vec<Vec<(u64, u64)>> = (0..wave_n)
                .map(|wi| {
                    let cap: usize = per_chrom_shards.iter().map(|v| v[wi].len()).sum();
                    Vec::with_capacity(cap)
                })
                .collect();
            for mut chrom_v in per_chrom_shards {
                for (wi, mut v) in chrom_v.drain(..).enumerate() {
                    merged_shards[wi].append(&mut v);
                }
            }

            for mut shard in merged_shards {
                shard.par_sort_unstable();
                let mut i = 0usize;
                let n = shard.len();
                while i < n {
                    let h = shard[i].0;
                    run_buf.clear();
                    while i < n && shard[i].0 == h {
                        let ps = shard[i].1;
                        run_buf.push(((ps >> 1) as u32, (ps & 1) != 0));
                        i += 1;
                    }
                    emit_hash_run(
                        h,
                        &run_buf,
                        &mut bucket_offsets,
                        &mut cur_bucket_idx,
                        &mut tmp_buckets,
                        &mut tmp_postings,
                        &mut tmp_strands,
                        &mut num_min_keys,
                        &mut num_singleton_keys,
                        &mut num_min_postings,
                        &mut bin25k_singleton_mins,
                        &mut bin25k_total_mins,
                    )?;
                }
            }
            wave_start = wave_end;
        }
    }

    // Fill trailing bucket offsets up to num_buckets
    while cur_bucket_idx < num_buckets {
        cur_bucket_idx += 1;
        bucket_offsets[cur_bucket_idx] = num_min_keys as u32;
    }

    let (buckets_file, buckets_bytes, buckets_crc) = tmp_buckets.finish()?;
    let (postings_file, postings_bytes, postings_crc) = tmp_postings.finish()?;
    let (strands_file, strands_bytes, strands_crc, strands_words) = tmp_strands.finish()?;

    // 5. Build Chroms, NRuns, CnvBins25k, CnvBins100k, StrLoci, RegHotspots
    let mut n_runs_flat: Vec<NRunRecord> = Vec::new();
    let mut chrom_records: Vec<DidxChromRecord> = Vec::with_capacity(raw_chroms.len());

    // Precompute per-chrom TSS ranges
    let mut tss_off_cnt = vec![(0u32, 0u32); raw_chroms.len()];
    {
        let mut i = 0usize;
        while i < tss_sites.len() {
            let cid = tss_sites[i].chrom_id as usize;
            let s = i;
            while i < tss_sites.len() && tss_sites[i].chrom_id as usize == cid {
                i += 1;
            }
            tss_off_cnt[cid] = (s as u32, (i - s) as u32);
        }
    }

    // Precompute per-chrom blacklist slices
    let mut bl_ranges = vec![(0usize, 0usize); raw_chroms.len()];
    {
        let mut i = 0usize;
        while i < blacklist.len() {
            let cid = blacklist[i].chrom_id as usize;
            let s = i;
            while i < blacklist.len() && blacklist[i].chrom_id as usize == cid {
                i += 1;
            }
            bl_ranges[cid] = (s, i);
        }
    }

    for (cid, c) in raw_chroms.iter().enumerate() {
        let nr_off = n_runs_flat.len() as u32;
        for &(s, e) in &c.n_runs {
            n_runs_flat.push(NRunRecord {
                chrom_id: cid as u32,
                start: s,
                end: e,
            });
        }
        let nr_cnt = (n_runs_flat.len() as u32) - nr_off;
        let flags = if c.is_spikein {
            CHROM_FLAG_SPIKEIN
        } else {
            classify_chrom_flags(&c.canon)
        };
        let centromere_pos = if !c.is_spikein && cfg.embed_grch38_metadata {
            grch38_centromere(&c.canon)
        } else {
            0
        };
        let (tss_offset, tss_count) = tss_off_cnt[cid];
        chrom_records.push(DidxChromRecord {
            name: pool.push(&c.name),
            canonical_name: pool.push(&c.canon),
            length: c.length,
            global_offset: c.global_offset,
            centromere_pos,
            n_run_offset: nr_off,
            n_run_count: nr_cnt,
            tss_offset,
            tss_count,
            flags,
        });
    }

    // Build 25 kb and 100 kb CNV/mappability bins on primary nuclear chromosomes (or all if small test genome)
    let mut cnv_bins_25k: Vec<CnvBinRecord> = Vec::with_capacity(total_bins_25k);
    let mut cnv_bins_100k: Vec<CnvBinRecord> = Vec::with_capacity(total_bins_25k / 4 + 32);
    let has_primary = chrom_records.iter().any(|c| c.is_primary_nuclear());

    for (cid, c) in raw_chroms.iter().enumerate() {
        let crec = &chrom_records[cid];
        if crec.is_spikein() || (has_primary && !crec.is_primary_nuclear()) {
            continue;
        }
        let (bl_s, bl_e) = bl_ranges[cid];
        let c_bl = &blacklist[bl_s..bl_e];

        let make_bin = |start: u32,
                            end: u32,
                            gc_bp: u32,
                            valid_bp: u32,
                            sing_m: u32,
                            tot_m: u32,
                            pool: &mut StringPoolBuilder|
         -> CnvBinRecord {
            let span = end.saturating_sub(start).max(1);
            let bl_ov = overlap_len_with_intervals(c_bl, start, end);
            let gc_frac = if valid_bp > 0 {
                (gc_bp as f64) / (valid_bp as f64)
            } else {
                0.0
            };
            let non_n_frac = (valid_bp as f64) / (span as f64);
            let non_bl_frac = (span.saturating_sub(bl_ov) as f64) / (span as f64);
            let uniq_frac = if tot_m > 0 {
                (sing_m as f64) / (tot_m as f64)
            } else {
                0.0
            };
            let map_frac = (non_n_frac * non_bl_frac * uniq_frac).clamp(0.0, 1.0);
            let mut flags = 0u32;
            if crec.centromere_pos > 0 {
                let mid = start + span / 2;
                if mid < crec.centromere_pos {
                    flags |= BIN_FLAG_P_ARM;
                } else {
                    flags |= BIN_FLAG_Q_ARM;
                }
            }
            if bl_ov * 2 >= span {
                flags |= BIN_FLAG_BLACKLIST;
            }
            if cfg.embed_grch38_metadata {
                if crec.is_chry() && is_grch38_chry_msy_xdeg(start, end) {
                    flags |= BIN_FLAG_MSY_XDEG;
                }
                if crec.is_chrx() && is_grch38_chrx_non_par(start, end) {
                    flags |= BIN_FLAG_NON_PAR_X;
                }
            }
            let mut gene_label = StrRef { offset: 0, len: 0 };
            if cfg.embed_grch38_metadata {
                for &(dc, ds, de, dg, is_tsg) in BUILTIN_CNV_DRIVERS {
                    if dc == c.canon && start < de && end > ds {
                        gene_label = pool.push(dg);
                        flags |= if is_tsg {
                            BIN_FLAG_TSG_FOCAL
                        } else {
                            BIN_FLAG_ONCO_FOCAL
                        };
                        break;
                    }
                }
            }
            CnvBinRecord {
                chrom_id: cid as u32,
                start,
                end,
                gc_u16: (gc_frac.clamp(0.0, 1.0) * 65535.0).round() as u16,
                map_u16: (map_frac * 65535.0).round() as u16,
                flags,
                gene_label,
                _pad: 0,
            }
        };

        let n25 = c.bin25k_gc.len();
        for bi in 0..n25 {
            let st = (bi as u32) * 25_000;
            let en = (st + 25_000).min(c.length);
            let gbi = c.bin25k_start + bi;
            cnv_bins_25k.push(make_bin(
                st,
                en,
                c.bin25k_gc[bi],
                c.bin25k_valid[bi],
                bin25k_singleton_mins[gbi],
                bin25k_total_mins[gbi],
                &mut pool,
            ));
        }
        let mut bi = 0usize;
        while bi < n25 {
            let end_bi = (bi + 4).min(n25);
            let st = (bi as u32) * 25_000;
            let en = ((end_bi as u32) * 25_000).min(c.length);
            let mut gc_sum = 0u32;
            let mut val_sum = 0u32;
            let mut sing_sum = 0u32;
            let mut tot_sum = 0u32;
            for j in bi..end_bi {
                gc_sum += c.bin25k_gc[j];
                val_sum += c.bin25k_valid[j];
                sing_sum += bin25k_singleton_mins[c.bin25k_start + j];
                tot_sum += bin25k_total_mins[c.bin25k_start + j];
            }
            cnv_bins_100k.push(make_bin(st, en, gc_sum, val_sum, sing_sum, tot_sum, &mut pool));
            bi = end_bi;
        }
    }

    let str_loci = if cfg.embed_grch38_metadata {
        build_str_loci(&raw_chroms, &canon_to_cid, &genome_words, &mut pool)
    } else {
        Vec::new()
    };
    let reg_hotspots = if cfg.embed_grch38_metadata {
        build_reg_hotspots(&raw_chroms, &canon_to_cid, &mut pool)
    } else {
        Vec::new()
    };

    // 6. Assemble final 64-byte-aligned .didx v1 file
    let string_bytes: &[u8] = &pool.bytes;
    let chroms_bytes: &[u8] = bytemuck::cast_slice(&chrom_records);
    let genome_bytes: &[u8] = bytemuck::cast_slice(&genome_words);
    let block_n_bytes: &[u8] = bytemuck::cast_slice(&block_has_n);
    let n_runs_bytes: &[u8] = bytemuck::cast_slice(&n_runs_flat);
    let boff_bytes: &[u8] = bytemuck::cast_slice(&bucket_offsets);
    let tss_bytes: &[u8] = bytemuck::cast_slice(&tss_sites);
    let bl_bytes: &[u8] = bytemuck::cast_slice(&blacklist);
    let b100_bytes: &[u8] = bytemuck::cast_slice(&cnv_bins_100k);
    let b25_bytes: &[u8] = bytemuck::cast_slice(&cnv_bins_25k);
    let str_bytes: &[u8] = bytemuck::cast_slice(&str_loci);
    let hs_bytes: &[u8] = bytemuck::cast_slice(&reg_hotspots);

    let sec_specs: [(DidxSectionTag, u64, u64, u32); DidxSectionTag::COUNT] = [
        (
            DidxSectionTag::StringPool,
            string_bytes.len() as u64,
            string_bytes.len() as u64,
            crc32fast::hash(string_bytes),
        ),
        (
            DidxSectionTag::Chroms,
            chroms_bytes.len() as u64,
            chrom_records.len() as u64,
            crc32fast::hash(chroms_bytes),
        ),
        (
            DidxSectionTag::GenomeSeq2Bit,
            genome_bytes.len() as u64,
            genome_words.len() as u64,
            crc32fast::hash(genome_bytes),
        ),
        (
            DidxSectionTag::BlockHasN,
            block_n_bytes.len() as u64,
            block_has_n.len() as u64,
            crc32fast::hash(block_n_bytes),
        ),
        (
            DidxSectionTag::NRuns,
            n_runs_bytes.len() as u64,
            n_runs_flat.len() as u64,
            crc32fast::hash(n_runs_bytes),
        ),
        (
            DidxSectionTag::MinBucketOffsets,
            boff_bytes.len() as u64,
            bucket_offsets.len() as u64,
            crc32fast::hash(boff_bytes),
        ),
        (
            DidxSectionTag::MinBuckets,
            buckets_bytes,
            num_min_keys,
            buckets_crc,
        ),
        (
            DidxSectionTag::MinPostings,
            postings_bytes,
            num_min_postings,
            postings_crc,
        ),
        (
            DidxSectionTag::MinPostingStrands,
            strands_bytes,
            strands_words,
            strands_crc,
        ),
        (
            DidxSectionTag::TssSites,
            tss_bytes.len() as u64,
            tss_sites.len() as u64,
            crc32fast::hash(tss_bytes),
        ),
        (
            DidxSectionTag::Blacklist,
            bl_bytes.len() as u64,
            blacklist.len() as u64,
            crc32fast::hash(bl_bytes),
        ),
        (
            DidxSectionTag::CnvBins100k,
            b100_bytes.len() as u64,
            cnv_bins_100k.len() as u64,
            crc32fast::hash(b100_bytes),
        ),
        (
            DidxSectionTag::CnvBins25k,
            b25_bytes.len() as u64,
            cnv_bins_25k.len() as u64,
            crc32fast::hash(b25_bytes),
        ),
        (
            DidxSectionTag::StrLoci,
            str_bytes.len() as u64,
            str_loci.len() as u64,
            crc32fast::hash(str_bytes),
        ),
        (
            DidxSectionTag::RegHotspots,
            hs_bytes.len() as u64,
            reg_hotspots.len() as u64,
            crc32fast::hash(hs_bytes),
        ),
    ];

    let hdr_and_table = (std::mem::size_of::<DidxHeader>()
        + DidxSectionTag::COUNT * std::mem::size_of::<SectionEntry>()) as u64;
    let mut cursor = align_up(hdr_and_table, SECTION_ALIGN);
    let mut table = Vec::with_capacity(DidxSectionTag::COUNT);
    for (i, &(tag, byte_len, elem_count, crc32)) in sec_specs.iter().enumerate() {
        debug_assert_eq!(tag, DIDX_SECTION_ORDER[i]);
        table.push(SectionEntry {
            tag: tag as u32,
            crc32,
            byte_offset: cursor,
            byte_len,
            elem_count,
        });
        cursor = align_up(cursor + byte_len, SECTION_ALIGN);
    }

    let mut flags = FLAG_HAS_SECTION_CRC32 | key_lo_width.flag_bit();
    if !tss_sites.is_empty() {
        flags |= FLAG_HAS_TSS;
    }
    if !blacklist.is_empty() {
        flags |= FLAG_HAS_BLACKLIST;
    }
    if !is_bijective_hash(k, hash_bits) {
        flags |= FLAG_HASH_MAY_COLLIDE;
    }

    let mut header = DidxHeader {
        magic: DIDX_MAGIC,
        format_version: DIDX_VERSION,
        flags,
        minimizer_k: k as u16,
        minimizer_w: w as u16,
        min_bucket_bits: min_bucket_bits as u16,
        hash_bits: hash_bits as u16,
        max_occ: cfg.max_occ,
        section_count: DidxSectionTag::COUNT as u16,
        contig_pad_bp: cfg.contig_pad_bp,
        num_chroms: chrom_records.len() as u32,
        num_n_runs: n_runs_flat.len() as u32,
        num_tss: tss_sites.len() as u32,
        num_blacklist: blacklist.len() as u32,
        num_cnv_bins_100k: cnv_bins_100k.len() as u32,
        num_cnv_bins_25k: cnv_bins_25k.len() as u32,
        num_str_loci: str_loci.len() as u32,
        num_reg_hotspots: reg_hotspots.len() as u32,
        total_genome_bases,
        total_padded_bases,
        num_min_keys,
        num_min_postings,
        header_crc32: 0,
        _reserved: [0; 7],
    };

    let mut hdr_hasher = crc32fast::Hasher::new();
    hdr_hasher.update(bytemuck::bytes_of(&header));
    hdr_hasher.update(bytemuck::cast_slice(&table));
    header.header_crc32 = hdr_hasher.finalize();

    let out_file = File::create(out_path).map_err(|e| IndexError::io_path(out_path, e))?;
    let mut out = BufWriter::with_capacity(4 * 1024 * 1024, out_file);
    out.write_all(bytemuck::bytes_of(&header))?;
    out.write_all(bytemuck::cast_slice(&table))?;
    let mut written = hdr_and_table;

    let pad_zeros = [0u8; SECTION_ALIGN as usize];
    let write_padded_slice = |out: &mut BufWriter<File>, written: &mut u64, target_off: u64, data: &[u8]| -> Result<()> {
        if target_off > *written {
            let pad = (target_off - *written) as usize;
            out.write_all(&pad_zeros[..pad])?;
            *written = target_off;
        }
        out.write_all(data)?;
        *written += data.len() as u64;
        Ok(())
    };
    let copy_padded_file = |out: &mut BufWriter<File>, written: &mut u64, target_off: u64, mut f: File, expected: u64| -> Result<()> {
        if target_off > *written {
            let pad = (target_off - *written) as usize;
            out.write_all(&pad_zeros[..pad])?;
            *written = target_off;
        }
        let copied = std::io::copy(&mut f, out)?;
        if copied != expected {
            return Err(IndexError::InvalidIndex(format!(
                "temp section size mismatch (copied {copied}, expected {expected})"
            )));
        }
        *written += copied;
        Ok(())
    };

    write_padded_slice(&mut out, &mut written, table[0].byte_offset, string_bytes)?;
    write_padded_slice(&mut out, &mut written, table[1].byte_offset, chroms_bytes)?;
    write_padded_slice(&mut out, &mut written, table[2].byte_offset, genome_bytes)?;
    write_padded_slice(&mut out, &mut written, table[3].byte_offset, block_n_bytes)?;
    write_padded_slice(&mut out, &mut written, table[4].byte_offset, n_runs_bytes)?;
    write_padded_slice(&mut out, &mut written, table[5].byte_offset, boff_bytes)?;
    copy_padded_file(&mut out, &mut written, table[6].byte_offset, buckets_file, buckets_bytes)?;
    copy_padded_file(&mut out, &mut written, table[7].byte_offset, postings_file, postings_bytes)?;
    copy_padded_file(&mut out, &mut written, table[8].byte_offset, strands_file, strands_bytes)?;
    write_padded_slice(&mut out, &mut written, table[9].byte_offset, tss_bytes)?;
    write_padded_slice(&mut out, &mut written, table[10].byte_offset, bl_bytes)?;
    write_padded_slice(&mut out, &mut written, table[11].byte_offset, b100_bytes)?;
    write_padded_slice(&mut out, &mut written, table[12].byte_offset, b25_bytes)?;
    write_padded_slice(&mut out, &mut written, table[13].byte_offset, str_bytes)?;
    write_padded_slice(&mut out, &mut written, table[14].byte_offset, hs_bytes)?;

    if cursor > written {
        let pad = (cursor - written) as usize;
        out.write_all(&pad_zeros[..pad])?;
        written = cursor;
    }
    out.flush()?;

    Ok(IndexBuildStats {
        file_size_bytes: written,
        num_chroms: chrom_records.len() as u32,
        total_genome_bases,
        num_min_keys,
        num_min_postings,
        num_singleton_keys,
        num_tss: tss_sites.len() as u32,
        num_blacklist: blacklist.len() as u32,
        num_cnv_bins_100k: cnv_bins_100k.len() as u32,
        num_cnv_bins_25k: cnv_bins_25k.len() as u32,
        num_str_loci: str_loci.len() as u32,
        num_reg_hotspots: reg_hotspots.len() as u32,
        min_bucket_bits: min_bucket_bits as u16,
        hash_bits: hash_bits as u16,
        key_lo_width,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::format::{MinimizerHits, MmapDidx};
    use crate::seq::{for_each_minimizer, mix64};
    use std::io::Write;

    #[test]
    fn test_build_and_open_didx_roundtrip() {
        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("test.fa");
        let gtf_path = dir.path().join("test.gtf");
        let bl_path = dir.path().join("test.bed");
        let didx_path = dir.path().join("test.didx");

        // Build a synthetic 2-contig genome with an N-gap and a duplicated 200 bp block
        let bases = *b"ACGT";
        let mut s1 = Vec::with_capacity(60_000);
        let mut st = 0xDEAD_BEEF_CAFE_BABEu64;
        for i in 0..60_000 {
            if (10_000..10_500).contains(&i) {
                s1.push(b'N');
            } else {
                st = mix64(st);
                s1.push(bases[(st & 3) as usize]);
            }
        }
        // Duplicate 200 bp from 2000..2200 into 40_000..40_200 to test multi-hit postings
        let dup = s1[2000..2200].to_vec();
        s1[40_000..40_200].copy_from_slice(&dup);

        let mut s2 = Vec::with_capacity(30_000);
        for _ in 0..30_000 {
            st = mix64(st);
            s2.push(bases[(st & 3) as usize]);
        }

        {
            let mut f = File::create(&fa_path).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&s1).unwrap();
            writeln!(f).unwrap();
            writeln!(f, ">chr2").unwrap();
            f.write_all(&s2).unwrap();
            writeln!(f).unwrap();
        }
        {
            let mut f = File::create(&gtf_path).unwrap();
            writeln!(
                f,
                "chr1\tGENCODE\ttranscript\t5001\t8000\t.\t+\t.\tgene_id \"G1\"; gene_name \"SOX2\";"
            )
            .unwrap();
            writeln!(
                f,
                "chr2\tGENCODE\ttranscript\t2001\t4000\t.\t-\t.\tgene_id \"G2\"; gene_name \"MYC\";"
            )
            .unwrap();
        }
        {
            let mut f = File::create(&bl_path).unwrap();
            writeln!(f, "chr1\t25000\t30000").unwrap();
        }

        let cfg = IndexBuildConfig {
            minimizer_k: 17,
            minimizer_w: 10,
            max_occ: 500,
            contig_pad_bp: 4096,
            embed_grch38_metadata: true,
            ..IndexBuildConfig::default()
        };
        let stats =
            build_didx_from_files(&fa_path, Some(&gtf_path), Some(&bl_path), &didx_path, &cfg)
                .unwrap();
        assert_eq!(stats.num_chroms, 2);
        assert_eq!(stats.total_genome_bases, 90_000);
        assert_eq!(stats.num_tss, 2);
        assert_eq!(stats.num_blacklist, 1);

        let didx = MmapDidx::open(&didx_path).unwrap();
        didx.verify_section_crcs().unwrap();
        assert_eq!(didx.chroms().len(), 2);
        assert_eq!(didx.get_str(didx.chroms()[0].name), "chr1");
        assert_eq!(didx.get_str(didx.chroms()[0].canonical_name), "1");

        // Verify N-gap unpacking and BlockHasN
        let mut buf = Vec::new();
        didx.unpack_chrom_seq_into(0, 9_990, 520, &mut buf);
        assert_eq!(&buf[..10], &s1[9_990..10_000]);
        assert!(buf[10..510].iter().all(|&b| b == b'N'));
        assert_eq!(&buf[510..], &s1[10_500..10_510]);
        assert!(didx.range_may_have_n(
            didx.chroms()[0].global_offset + 10_000,
            didx.chroms()[0].global_offset + 10_050
        ));
        assert!(!didx.range_may_have_n(
            didx.chroms()[0].global_offset + 100,
            didx.chroms()[0].global_offset + 200
        ));

        // Verify every minimizer from a read in the unique region hits inline at exact pos
        let read = &s1[5_000..5_100];
        let mut hits_found = 0usize;
        for_each_minimizer(read, 17, 10, didx.hash_bits(), |m| {
            let h = didx.lookup_minimizer(m.hash).expect("minimizer present");
            match h {
                MinimizerHits::Inline { global_pos, is_rc } => {
                    assert_eq!(didx.resolve_global_pos(global_pos), Some((0, 5_000 + m.pos)));
                    assert_eq!(is_rc, m.is_rc);
                    hits_found += 1;
                }
                MinimizerHits::Postings { .. } => {
                    hits_found += 1;
                }
            }
        });
        assert!(hits_found >= 10);

        // Verify duplicated 200 bp region resolves to BOTH 2000..2200 and 40000..40200 in coordinate order
        let dup_read = &s1[2_020..2_120];
        let mut saw_both = false;
        for_each_minimizer(dup_read, 17, 10, didx.hash_bits(), |m| {
            let h = didx.lookup_minimizer(m.hash).expect("dup minimizer present");
            if let MinimizerHits::Postings { positions, .. } = h {
                assert!(positions.windows(2).all(|w| w[0] < w[1]), "postings sorted");
                let mut locs = Vec::new();
                h.for_each(|gp, _| {
                    if let Some((cid, lp)) = didx.resolve_global_pos(gp) {
                        locs.push((cid, lp));
                    }
                });
                if locs.contains(&(0, 2_020 + m.pos)) && locs.contains(&(0, 40_020 + m.pos)) {
                    saw_both = true;
                }
            }
        });
        assert!(saw_both, "expected multi-hit postings for duplicated block");

        // Verify 16-partition u64-packed mode yields identical keys & postings
        let didx_part_path = dir.path().join("test_part.didx");
        let cfg_part = IndexBuildConfig {
            force_partitioned: true,
            ..cfg
        };
        let stats_part =
            build_didx_from_files(&fa_path, Some(&gtf_path), Some(&bl_path), &didx_part_path, &cfg_part)
                .unwrap();
        assert_eq!(stats_part.num_min_keys, stats.num_min_keys);
        assert_eq!(stats_part.num_min_postings, stats.num_min_postings);
        assert_eq!(stats_part.num_singleton_keys, stats.num_singleton_keys);
        let didx_part = MmapDidx::open(&didx_part_path).unwrap();
        didx_part.verify_section_crcs().unwrap();
        assert_eq!(didx_part.min_buckets_bytes(), didx.min_buckets_bytes());
        assert_eq!(didx_part.min_postings(), didx.min_postings());
        assert_eq!(didx_part.min_posting_strands(), didx.min_posting_strands());
    }

    #[test]
    fn test_combined_target_and_spikein_didx() {
        let dir = tempfile::tempdir().unwrap();
        let target_fa = dir.path().join("target.fa");
        let ecoli_fa = dir.path().join("ecoli.fa");
        let dm6_fa = dir.path().join("dm6.fa");
        let didx_path = dir.path().join("combined.didx");

        let make_seq = |seed: u64, len: usize| -> Vec<u8> {
            let bases = *b"ACGT";
            let mut st = seed;
            (0..len)
                .map(|_| {
                    st = crate::seq::mix64(st);
                    bases[(st & 3) as usize]
                })
                .collect()
        };
        {
            let mut f = File::create(&target_fa).unwrap();
            writeln!(f, ">chr1").unwrap();
            f.write_all(&make_seq(11, 30_000)).unwrap();
            writeln!(f, "\n>chrX").unwrap();
            f.write_all(&make_seq(22, 30_000)).unwrap();
        }
        {
            let mut f = File::create(&ecoli_fa).unwrap();
            writeln!(f, ">NC_000913.3").unwrap();
            f.write_all(&make_seq(33, 20_000)).unwrap();
            writeln!(f).unwrap();
        }
        {
            // Intentionally collide with target contig name `chrX`!
            let mut f = File::create(&dm6_fa).unwrap();
            writeln!(f, ">chrX").unwrap();
            f.write_all(&make_seq(44, 20_000)).unwrap();
            writeln!(f).unwrap();
        }
        let cfg = IndexBuildConfig {
            embed_grch38_metadata: false,
            spikein_fastas: vec![
                ("ecoli".to_owned(), ecoli_fa),
                ("dm6".to_owned(), dm6_fa),
            ],
            ..IndexBuildConfig::default()
        };
        build_didx_from_files(&target_fa, None, None, &didx_path, &cfg).unwrap();
        let didx = MmapDidx::open(&didx_path).unwrap();
        didx.verify_section_crcs().unwrap();
        assert!(didx.has_spikein());
        assert_eq!(didx.chroms().len(), 4);
        assert!(!didx.chroms()[0].is_spikein());
        assert!(didx.chroms()[1].is_chrx() && !didx.chroms()[1].is_spikein());
        assert!(didx.chroms()[2].is_spikein());
        assert_eq!(didx.get_str(didx.chroms()[2].name), "ecoli:NC_000913.3");
        assert_eq!(didx.get_str(didx.chroms()[2].canonical_name), "ecoli");
        assert!(didx.chroms()[3].is_spikein() && !didx.chroms()[3].is_chrx());
        assert_eq!(didx.get_str(didx.chroms()[3].name), "dm6:chrX");
        assert_eq!(didx.get_str(didx.chroms()[3].canonical_name), "dm6");
        // Spike-in contigs must NOT produce CNV bins
        assert!(didx.cnv_bins_25k().iter().all(|b| b.chrom_id < 2));
        assert!(didx.cnv_bins_100k().iter().all(|b| b.chrom_id < 2));
    }
}
