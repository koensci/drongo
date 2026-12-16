//! Flat-buffer recycled streaming FASTQ reader (`QualFastqChunk`, zero per-read heap allocations)
//! supporting plain `.fastq`, `.fastq.gz` (`zlib-ng`), comma-separated multi-lane paths,
//! `--interleaved` paired-end streams, and `-` stdin (adapted from Spurfowl).

use crate::dedup::{extract_umi_hash, UmiMode};
use crate::{AlignError, Result};
use flate2::read::MultiGzDecoder;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};

/// Default records/pairs per parallel chunk.
pub const DEFAULT_CHUNK_SIZE: usize = 8_192;

/// Flat-buffer FASTQ chunk sharing a single `offsets` vector between `seqs` and `quals`.
#[derive(Clone, Debug, Default)]
pub struct QualFastqChunk {
    pub seqs: Vec<u8>,
    pub quals: Vec<u8>,
    pub offsets: Vec<u32>,
    pub name_hashes: Vec<u64>,
    pub umi_hashes: Vec<u64>,
}

#[inline]
fn hash_read_name(header_line: &[u8]) -> u64 {
    let mut s = header_line.strip_prefix(b"@").unwrap_or(header_line);
    if let Some(ws) = memchr::memchr2(b' ', b'\t', s) {
        s = &s[..ws];
    }
    if s.len() >= 2 && s[s.len() - 2] == b'/' && (s[s.len() - 1] == b'1' || s[s.len() - 1] == b'2')
    {
        s = &s[..s.len() - 2];
    }
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in s {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

impl QualFastqChunk {
    pub fn with_capacity(max_records: usize, store_umis: bool) -> Self {
        let mut offsets = Vec::with_capacity(max_records + 1);
        offsets.push(0);
        Self {
            seqs: Vec::with_capacity(max_records * 100),
            quals: Vec::with_capacity(max_records * 100),
            offsets,
            name_hashes: Vec::with_capacity(max_records),
            umi_hashes: if store_umis {
                Vec::with_capacity(max_records)
            } else {
                Vec::new()
            },
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.seqs.clear();
        self.quals.clear();
        self.offsets.clear();
        self.offsets.push(0);
        self.name_hashes.clear();
        self.umi_hashes.clear();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn seq(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.seqs[s..e]
    }

    #[inline]
    pub fn qual(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.quals[s..e]
    }

    #[inline]
    pub fn umi(&self, idx: usize) -> u64 {
        self.umi_hashes.get(idx).copied().unwrap_or(0)
    }
}

/// Flat-buffer paired-end chunk pair `(r1, r2)`.
#[derive(Clone, Debug, Default)]
pub struct PairedQualChunk {
    pub chunk_id: u64,
    pub r1: QualFastqChunk,
    pub r2: QualFastqChunk,
}

impl PairedQualChunk {
    pub fn with_capacity(max_pairs: usize, store_umis: bool) -> Self {
        Self {
            chunk_id: 0,
            r1: QualFastqChunk::with_capacity(max_pairs, store_umis),
            r2: QualFastqChunk::with_capacity(max_pairs, false),
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.r1.clear_for_reuse();
        self.r2.clear_for_reuse();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.r1.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.r1.is_empty()
    }
}

pub fn split_lane_paths(path: &Path) -> Vec<PathBuf> {
    let s = path.to_string_lossy();
    if s == "-" {
        return vec![PathBuf::from("-")];
    }
    if s.contains(',') {
        s.split(',')
            .map(str::trim)
            .filter(|p| !p.is_empty())
            .map(PathBuf::from)
            .collect()
    } else {
        vec![path.to_path_buf()]
    }
}

fn open_fastq_stream(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    if path == Path::new("-") {
        let mut stdin = BufReader::with_capacity(512 * 1024, io::stdin());
        let buf = stdin.fill_buf()?;
        let is_gz = buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b;
        if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                512 * 1024,
                MultiGzDecoder::new(stdin),
            )))
        } else {
            Ok(Box::new(stdin))
        }
    } else {
        // Single-open buffered peek so FIFOs / named pipes / bash `<(...)` work cleanly!
        let f = File::open(path).map_err(|e| AlignError::io_path(path, e))?;
        let mut reader = BufReader::with_capacity(512 * 1024, f);
        let buf = reader
            .fill_buf()
            .map_err(|e| AlignError::io_path(path, e))?;
        let is_gz = buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b;
        if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                512 * 1024,
                MultiGzDecoder::new(reader),
            )))
        } else {
            Ok(Box::new(reader))
        }
    }
}

pub struct FastqReader {
    pending: VecDeque<PathBuf>,
    current: Option<Box<dyn BufRead + Send>>,
    umi_mode: UmiMode,
    line_buf: Vec<u8>,
}

impl FastqReader {
    pub fn open(path: &Path, umi_mode: UmiMode) -> Result<Self> {
        let lanes = split_lane_paths(path);
        if lanes.is_empty() {
            return Err(AlignError::InvalidParam("empty FASTQ path".into()));
        }
        let mut pending: VecDeque<PathBuf> = lanes.into();
        let first = pending.pop_front().unwrap();
        let current = Some(open_fastq_stream(&first)?);
        Ok(Self {
            pending,
            current,
            umi_mode,
            line_buf: Vec::with_capacity(512),
        })
    }

    fn read_line_into_scratch(&mut self, allow_next_lane: bool) -> Result<bool> {
        loop {
            let reader = match self.current.as_mut() {
                Some(r) => r,
                None => return Ok(false),
            };
            self.line_buf.clear();
            let n = reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                if allow_next_lane {
                    if let Some(next_path) = self.pending.pop_front() {
                        self.current = Some(open_fastq_stream(&next_path)?);
                        continue;
                    }
                }
                self.current = None;
                return Ok(false);
            }
            while self.line_buf.last().is_some_and(|&b| b == b'\n' || b == b'\r') {
                self.line_buf.pop();
            }
            return Ok(true);
        }
    }

    #[inline]
    fn read_header_fast(
        &mut self,
        chunk: &mut QualFastqChunk,
        record_umi: bool,
        allow_next_lane: bool,
    ) -> Result<bool> {
        loop {
            let reader = match self.current.as_mut() {
                Some(r) => r,
                None => return Ok(false),
            };
            let avail = reader.fill_buf()?;
            if avail.is_empty() {
                if allow_next_lane {
                    if let Some(next_path) = self.pending.pop_front() {
                        self.current = Some(open_fastq_stream(&next_path)?);
                        continue;
                    }
                }
                self.current = None;
                return Ok(false);
            }
            if let Some(nl) = memchr::memchr(b'\n', avail) {
                let mut end = nl;
                if end > 0 && avail[end - 1] == b'\r' {
                    end -= 1;
                }
                if end == 0 {
                    reader.consume(nl + 1);
                    continue;
                }
                let line = &avail[..end];
                if line[0] != b'@' {
                    let msg = String::from_utf8_lossy(line).into_owned();
                    reader.consume(nl + 1);
                    return Err(AlignError::Parse(format!(
                        "expected FASTQ '@' header, got {msg:?}"
                    )));
                }
                chunk.name_hashes.push(hash_read_name(line));
                if record_umi && self.umi_mode != UmiMode::None {
                    chunk.umi_hashes.push(extract_umi_hash(line, self.umi_mode));
                }
                reader.consume(nl + 1);
                return Ok(true);
            }
            // Fallback for lines crossing the 512 KiB BufReader boundary or missing trailing '\n'
            if !self.read_line_into_scratch(allow_next_lane)? {
                return Ok(false);
            }
            if self.line_buf.is_empty() {
                continue;
            }
            if self.line_buf.first() != Some(&b'@') {
                return Err(AlignError::Parse(format!(
                    "expected FASTQ '@' header, got {:?}",
                    String::from_utf8_lossy(&self.line_buf)
                )));
            }
            chunk.name_hashes.push(hash_read_name(&self.line_buf));
            if record_umi && self.umi_mode != UmiMode::None {
                chunk
                    .umi_hashes
                    .push(extract_umi_hash(&self.line_buf, self.umi_mode));
            }
            return Ok(true);
        }
    }

    #[inline]
    fn read_line_append_to(&mut self, dst: &mut Vec<u8>) -> Result<Option<usize>> {
        let reader = match self.current.as_mut() {
            Some(r) => r,
            None => return Ok(None),
        };
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            self.current = None;
            return Ok(None);
        }
        if let Some(nl) = memchr::memchr(b'\n', avail) {
            let mut end = nl;
            if end > 0 && avail[end - 1] == b'\r' {
                end -= 1;
            }
            dst.extend_from_slice(&avail[..end]);
            reader.consume(nl + 1);
            return Ok(Some(end));
        }
        if !self.read_line_into_scratch(false)? {
            return Ok(None);
        }
        let len = self.line_buf.len();
        dst.extend_from_slice(&self.line_buf);
        Ok(Some(len))
    }

    #[inline]
    fn skip_plus_line(&mut self) -> Result<()> {
        let reader = match self.current.as_mut() {
            Some(r) => r,
            None => return Err(AlignError::Parse("truncated FASTQ '+' separator line".into())),
        };
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            self.current = None;
            return Err(AlignError::Parse("truncated FASTQ '+' separator line".into()));
        }
        if let Some(nl) = memchr::memchr(b'\n', avail) {
            let mut end = nl;
            if end > 0 && avail[end - 1] == b'\r' {
                end -= 1;
            }
            if end == 0 || avail[0] != b'+' {
                let msg = String::from_utf8_lossy(&avail[..end]).into_owned();
                reader.consume(nl + 1);
                return Err(AlignError::Parse(format!(
                    "expected FASTQ '+' separator, got {msg:?}"
                )));
            }
            reader.consume(nl + 1);
            return Ok(());
        }
        if !self.read_line_into_scratch(false)? {
            return Err(AlignError::Parse("truncated FASTQ '+' separator line".into()));
        }
        if self.line_buf.first() != Some(&b'+') {
            return Err(AlignError::Parse(format!(
                "expected FASTQ '+' separator, got {:?}",
                String::from_utf8_lossy(&self.line_buf)
            )));
        }
        Ok(())
    }

    pub fn read_into_chunk(&mut self, chunk: &mut QualFastqChunk, record_umi: bool) -> Result<bool> {
        self.read_into_chunk_opt(chunk, record_umi, true)
    }

    fn read_into_chunk_opt(
        &mut self,
        chunk: &mut QualFastqChunk,
        record_umi: bool,
        allow_next_lane: bool,
    ) -> Result<bool> {
        if !self.read_header_fast(chunk, record_umi, allow_next_lane)? {
            return Ok(false);
        }

        let seq_len = self
            .read_line_append_to(&mut chunk.seqs)?
            .ok_or_else(|| AlignError::Parse("truncated FASTQ sequence line".into()))?;

        self.skip_plus_line()?;

        let qual_len = self
            .read_line_append_to(&mut chunk.quals)?
            .ok_or_else(|| AlignError::Parse("truncated FASTQ quality line".into()))?;
        if qual_len != seq_len {
            return Err(AlignError::Parse(format!(
                "FASTQ seq len ({seq_len}) != qual len ({qual_len})"
            )));
        }
        let new_off = u32::try_from(chunk.seqs.len())
            .map_err(|_| AlignError::Parse("FASTQ chunk exceeds 4 GiB offset limit".into()))?;
        chunk.offsets.push(new_off);
        Ok(true)
    }

    pub fn fill_chunk(&mut self, chunk: &mut QualFastqChunk, max_records: usize) -> Result<bool> {
        chunk.clear_for_reuse();
        let record_umi = self.umi_mode != UmiMode::None;
        for _ in 0..max_records {
            if !self.read_into_chunk(chunk, record_umi)? {
                break;
            }
        }
        Ok(!chunk.is_empty())
    }
}

pub enum PairedFastqReader {
    Separate { r1: FastqReader, r2: FastqReader },
    Interleaved { stream: FastqReader },
}

impl PairedFastqReader {
    pub fn open_separate(r1_path: &Path, r2_path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Ok(Self::Separate {
            r1: FastqReader::open(r1_path, umi_mode)?,
            r2: FastqReader::open(r2_path, UmiMode::None)?,
        })
    }

    pub fn open_interleaved(path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Ok(Self::Interleaved {
            stream: FastqReader::open(path, umi_mode)?,
        })
    }

    pub fn fill_chunk(
        &mut self,
        pair_chunk: &mut PairedQualChunk,
        chunk_id: u64,
        max_pairs: usize,
    ) -> Result<bool> {
        pair_chunk.clear_for_reuse();
        pair_chunk.chunk_id = chunk_id;
        match self {
            Self::Separate { r1, r2 } => {
                let (res1, res2) = std::thread::scope(|s| {
                    let h2 = s.spawn(|| r2.fill_chunk(&mut pair_chunk.r2, max_pairs));
                    let res1 = r1.fill_chunk(&mut pair_chunk.r1, max_pairs);
                    let res2 = h2.join().expect("R2 reader thread panicked");
                    (res1, res2)
                });
                let _ = res1?;
                let _ = res2?;
                if pair_chunk.r1.len() != pair_chunk.r2.len() {
                    return Err(AlignError::Parse(format!(
                        "R1 ({}) and R2 ({}) FASTQ files have mismatched read counts",
                        pair_chunk.r1.len(),
                        pair_chunk.r2.len()
                    )));
                }
                if pair_chunk.r1.name_hashes != pair_chunk.r2.name_hashes {
                    let bad_idx = pair_chunk
                        .r1
                        .name_hashes
                        .iter()
                        .zip(&pair_chunk.r2.name_hashes)
                        .position(|(a, b)| a != b)
                        .unwrap_or(0);
                    return Err(AlignError::Parse(format!(
                        "R1 and R2 FASTQ read names are out of sync at chunk {chunk_id} pair {bad_idx}"
                    )));
                }
            }
            Self::Interleaved { stream } => {
                let rec_umi = stream.umi_mode != UmiMode::None;
                for pi in 0..max_pairs {
                    if !stream.read_into_chunk_opt(&mut pair_chunk.r1, rec_umi, true)? {
                        break;
                    }
                    if !stream.read_into_chunk_opt(&mut pair_chunk.r2, false, false)? {
                        return Err(AlignError::Parse(
                            "interleaved FASTQ ended after R1 without matching R2".into(),
                        ));
                    }
                    if pair_chunk.r1.name_hashes[pi] != pair_chunk.r2.name_hashes[pi] {
                        return Err(AlignError::Parse(format!(
                            "interleaved FASTQ R1 and R2 read names out of sync at chunk {chunk_id} pair {pi}"
                        )));
                    }
                }
            }
        }
        Ok(!pair_chunk.is_empty())
    }

    /// Fill an entire wave of paired chunks using a single OS thread scope for R1/R2
    /// parallel decompression, amortizing thread-spawn overhead across `buf.len()` chunks.
    pub fn fill_wave(
        &mut self,
        buf: &mut [PairedQualChunk],
        chunk_id: &mut u64,
        max_pairs: usize,
    ) -> Result<usize> {
        match self {
            Self::Separate { r1, r2 } => {
                let (mut r1_slots, mut r2_slots): (
                    Vec<&mut QualFastqChunk>,
                    Vec<&mut QualFastqChunk>,
                ) = buf.iter_mut().map(|c| (&mut c.r1, &mut c.r2)).unzip();
                let (res1, res2): (Result<usize>, Result<usize>) = std::thread::scope(|s| {
                    let h2 = s.spawn(|| -> Result<usize> {
                        let mut n = 0usize;
                        for slot in &mut r2_slots {
                            if !r2.fill_chunk(slot, max_pairs)? {
                                break;
                            }
                            n += 1;
                        }
                        Ok(n)
                    });
                    let res1 = (|| -> Result<usize> {
                        let mut n = 0usize;
                        for slot in &mut r1_slots {
                            if !r1.fill_chunk(slot, max_pairs)? {
                                break;
                            }
                            n += 1;
                        }
                        Ok(n)
                    })();
                    let res2 = h2.join().expect("R2 reader thread panicked");
                    (res1, res2)
                });
                let n1 = res1?;
                let n2 = res2?;
                if n1 != n2 {
                    return Err(AlignError::Parse(format!(
                        "R1 ({n1} chunks) and R2 ({n2} chunks) FASTQ files have mismatched read counts"
                    )));
                }
                for slot in &mut buf[..n1] {
                    slot.chunk_id = *chunk_id;
                    if slot.r1.len() != slot.r2.len() {
                        return Err(AlignError::Parse(format!(
                            "R1 ({}) and R2 ({}) FASTQ files have mismatched read counts",
                            slot.r1.len(),
                            slot.r2.len()
                        )));
                    }
                    if slot.r1.name_hashes != slot.r2.name_hashes {
                        let bad_idx = slot
                            .r1
                            .name_hashes
                            .iter()
                            .zip(&slot.r2.name_hashes)
                            .position(|(a, b)| a != b)
                            .unwrap_or(0);
                        let cid = *chunk_id;
                        return Err(AlignError::Parse(format!(
                            "R1 and R2 FASTQ read names are out of sync at chunk {cid} pair {bad_idx}"
                        )));
                    }
                    *chunk_id += 1;
                }
                Ok(n1)
            }
            Self::Interleaved { .. } => {
                let mut filled = 0usize;
                for slot in buf.iter_mut() {
                    if !self.fill_chunk(slot, *chunk_id, max_pairs)? {
                        break;
                    }
                    *chunk_id += 1;
                    filled += 1;
                }
                Ok(filled)
            }
        }
    }
}
