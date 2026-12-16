//! Drop-in downstream track emission from coordinate-sorted `UniqueFragment`s:
//! - BGZF-compressed 5-column `.fragments.bed.gz` (`chrom \t start \t end \t . \t dup_count`)
//! - Optional 6-column BEDTools `.bedpe.gz`
//! - Exact O(N) event-sweep `.bedGraph.gz` & BigWig v4 (`.bw`) supporting `fragment` or `cutsite`
//!   signal modes and `cpm | spikein | raw` normalization.

use crate::bgzf::BgzfWriter;
use crate::bigwig::{write_bigwig, BedGraphInterval, ChromBedGraph};
use crate::{DrongoError, Result};
use drongo_align::{Tn5ShiftMode, UniqueFragment};
use drongo_index::MmapDidx;
use flate2::Compression;
use rayon::prelude::*;
use std::fs::File;
use std::io::BufWriter;
use std::path::Path;

#[inline]
fn push_u32_ascii(out: &mut Vec<u8>, mut v: u32) {
    let mut buf = [0u8; 10];
    let mut i = 10usize;
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&buf[i..]);
}

#[inline]
fn push_u64_ascii(out: &mut Vec<u8>, mut v: u64) {
    let mut buf = [0u8; 20];
    let mut i = 20usize;
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&buf[i..]);
}

#[inline]
fn push_f32_4dp_ascii(out: &mut Vec<u8>, val: f32) {
    if val.is_finite() && (0.0..1e14).contains(&val) {
        let scaled = ((val as f64) * 10_000.0).round_ties_even() as u64;
        let int_part = scaled / 10_000;
        let frac = (scaled % 10_000) as u32;
        push_u64_ascii(out, int_part);
        out.push(b'.');
        out.push(b'0' + ((frac / 1000) % 10) as u8);
        out.push(b'0' + ((frac / 100) % 10) as u8);
        out.push(b'0' + ((frac / 10) % 10) as u8);
        out.push(b'0' + (frac % 10) as u8);
    } else {
        use std::io::Write as _;
        let _ = write!(out, "{val:.4}");
    }
}

/// Signal mode for `.bedGraph.gz` and `.bw` coverage tracks.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum SignalMode {
    /// Full fragment coverage `[shifted_start, shifted_end)`.
    #[default]
    Fragment,
    /// 5' Tn5/fragment insertion cut sites (`±cut_pad` bp around each 5' end; default 1 bp).
    CutSite,
}

impl SignalMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "fragment" | "frag" | "full" => Some(Self::Fragment),
            "cutsite" | "cut" | "tn5" | "5p" => Some(Self::CutSite),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Fragment => "fragment",
            Self::CutSite => "cutsite",
        }
    }
}

/// Track normalization mode (`cpm` default — safe against accidental contamination rescaling).
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum TrackNormMode {
    #[default]
    Cpm,
    SpikeIn,
    Raw,
    Auto,
}

impl TrackNormMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "cpm" => Some(Self::Cpm),
            "spikein" | "spike-in" | "spike_in" => Some(Self::SpikeIn),
            "raw" | "none" => Some(Self::Raw),
            "auto" => Some(Self::Auto),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Cpm => "cpm",
            Self::SpikeIn => "spikein",
            Self::Raw => "raw",
            Self::Auto => "auto",
        }
    }
}

/// Write coordinate-sorted BGZF-compressed 5-column `.fragments.bed.gz`
/// (`chrom \t start \t end \t . \t dup_count`), directly compatible with `MACS3 -f BEDPE`,
/// `Signac`, `ArchR`, `bedtools`, and `tabix -p bed`.
/// Uses deterministic parallel per-chrom formatting + parallel 64 KiB BGZF block compression.
pub fn write_fragments_bed_gz(
    path: &Path,
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    tn5_mode: Tn5ShiftMode,
) -> Result<u64> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BgzfWriter::new(BufWriter::with_capacity(2 * 1024 * 1024, f), Compression::fast());
    let chroms = didx.chroms();

    // Slice per chromosome for parallel formatting (strictly deterministic chrom order!)
    let mut chrom_slices: Vec<(usize, usize, usize)> = Vec::new();
    let mut i = 0usize;
    let n = sorted_frags.len();
    while i < n {
        let cid = sorted_frags[i].chrom_id as usize;
        let s_idx = i;
        while i < n && (sorted_frags[i].chrom_id as usize) == cid {
            i += 1;
        }
        if !chroms[cid].is_spikein() {
            chrom_slices.push((cid, s_idx, i));
        }
    }

    let formatted: Vec<(Vec<u8>, u64)> = chrom_slices
        .par_iter()
        .map(|&(cid, s_idx, e_idx)| {
            let cname = didx.get_str(chroms[cid].name).as_bytes();
            let clen = chroms[cid].length;
            let slice = &sorted_frags[s_idx..e_idx];
            let mut out = Vec::with_capacity(slice.len() * 28);
            let mut count = 0u64;
            if tn5_mode == Tn5ShiftMode::None {
                for fr in slice {
                    if fr.end <= fr.start {
                        continue;
                    }
                    out.extend_from_slice(cname);
                    out.push(b'\t');
                    push_u32_ascii(&mut out, fr.start);
                    out.push(b'\t');
                    push_u32_ascii(&mut out, fr.end);
                    out.extend_from_slice(b"\t.\t");
                    push_u32_ascii(&mut out, fr.dup_count as u32);
                    out.push(b'\n');
                    count += 1;
                }
            } else {
                let mut tmp_shifted: Vec<(u32, u32, u16)> = Vec::with_capacity(slice.len());
                for fr in slice {
                    if let Some((s, e)) = fr.shifted_interval(tn5_mode, clen) {
                        tmp_shifted.push((s, e, fr.dup_count));
                    }
                }
                // Full tuple sort guarantees strict `-t 1 == -t 16` determinism on equal spans
                tmp_shifted.sort_unstable();
                for &(s, e, dup) in &tmp_shifted {
                    out.extend_from_slice(cname);
                    out.push(b'\t');
                    push_u32_ascii(&mut out, s);
                    out.push(b'\t');
                    push_u32_ascii(&mut out, e);
                    out.extend_from_slice(b"\t.\t");
                    push_u32_ascii(&mut out, dup as u32);
                    out.push(b'\n');
                    count += 1;
                }
            }
            (out, count)
        })
        .collect();

    let mut written = 0u64;
    for (bytes, cnt) in formatted {
        w.write_all_parallel(&bytes)?;
        written += cnt;
    }

    w.finish()?;
    Ok(written)
}

/// Build exact per-chromosome non-overlapping bedGraph intervals in parallel using an O(N log N)
/// `(pos, ±1)` event sweep over `sorted_frags`, scaled by `scale_factor`.
pub fn build_bedgraph_tracks(
    didx: &MmapDidx,
    sorted_frags: &[UniqueFragment],
    tn5_mode: Tn5ShiftMode,
    signal_mode: SignalMode,
    scale_factor: f64,
) -> Vec<ChromBedGraph> {
    let chroms = didx.chroms();
    // Precompute per-chromosome fragment slice ranges
    let mut ranges = vec![(0usize, 0usize); chroms.len()];
    {
        let mut i = 0usize;
        while i < sorted_frags.len() {
            let cid = sorted_frags[i].chrom_id as usize;
            let s = i;
            while i < sorted_frags.len() && (sorted_frags[i].chrom_id as usize) == cid {
                i += 1;
            }
            ranges[cid] = (s, i);
        }
    }

    let scale = scale_factor as f32;
    // Exclude spike-in contigs from nuclear bedGraph/BigWig tracks and assign contiguous 0..N BigWig chrom IDs
    let target_cids: Vec<usize> = (0..chroms.len())
        .filter(|&cid| !chroms[cid].is_spikein())
        .collect();
    target_cids
        .into_par_iter()
        .enumerate()
        .map(|(bw_id, cid)| {
            let c = &chroms[cid];
            let cname = didx.get_str(c.name).to_owned();
            let clen = c.length;
            let (rs, re) = ranges[cid];
            let slice = &sorted_frags[rs..re];
            if slice.is_empty() {
                return ChromBedGraph {
                    chrom_id: bw_id as u32,
                    name: cname,
                    length: clen,
                    intervals: Vec::new(),
                };
            }

            let mut events: Vec<(u32, i32)> = Vec::with_capacity(slice.len() * 2);
            match signal_mode {
                SignalMode::Fragment => {
                    for fr in slice {
                        if let Some((s, e)) = fr.shifted_interval(tn5_mode, clen) {
                            events.push((s, 1));
                            events.push((e, -1));
                        }
                    }
                }
                SignalMode::CutSite => {
                    for fr in slice {
                        let (c1, c2) = fr.cut_sites(tn5_mode, clen);
                        if let Some(p) = c1 {
                            if p < clen {
                                events.push((p, 1));
                                events.push((p + 1, -1));
                            }
                        }
                        if let Some(p) = c2 {
                            if p < clen {
                                events.push((p, 1));
                                events.push((p + 1, -1));
                            }
                        }
                    }
                }
            }
            events.sort_unstable_by_key(|&(pos, _)| pos);

            let mut intervals: Vec<BedGraphInterval> = Vec::with_capacity(slice.len());
            let mut cur_depth: i32 = 0;
            let mut prev_pos: u32 = 0;
            let mut idx = 0usize;
            while idx < events.len() {
                let pos = events[idx].0;
                if cur_depth > 0 && pos > prev_pos {
                    let val = (cur_depth as f32) * scale;
                    if let Some(last) = intervals.last_mut() {
                        if last.end == prev_pos && (last.value - val).abs() < 1e-6 {
                            last.end = pos;
                        } else {
                            intervals.push(BedGraphInterval {
                                start: prev_pos,
                                end: pos,
                                value: val,
                            });
                        }
                    } else {
                        intervals.push(BedGraphInterval {
                            start: prev_pos,
                            end: pos,
                            value: val,
                        });
                    }
                }
                while idx < events.len() && events[idx].0 == pos {
                    cur_depth += events[idx].1;
                    idx += 1;
                }
                prev_pos = pos;
            }

            ChromBedGraph {
                chrom_id: bw_id as u32,
                name: cname,
                length: clen,
                intervals,
            }
        })
        .collect()
}

/// Write a BGZF-compressed (valid gzip + `tabix -p bed`-compatible) 4-column `.bedGraph.gz`
/// directly compatible with `SEACR` and `bedtools`, using parallel per-chrom ASCII formatting
/// and parallel 64 KiB BGZF block compression.
pub fn write_bedgraph_gz(path: &Path, tracks: &[ChromBedGraph]) -> Result<u64> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BgzfWriter::new(BufWriter::with_capacity(2 * 1024 * 1024, f), Compression::fast());

    let formatted: Vec<(Vec<u8>, u64)> = tracks
        .par_iter()
        .map(|tr| {
            if tr.intervals.is_empty() {
                return (Vec::new(), 0);
            }
            let cname = tr.name.as_bytes();
            let mut out = Vec::with_capacity(tr.intervals.len() * 32);
            for iv in &tr.intervals {
                out.extend_from_slice(cname);
                out.push(b'\t');
                push_u32_ascii(&mut out, iv.start);
                out.push(b'\t');
                push_u32_ascii(&mut out, iv.end);
                out.push(b'\t');
                push_f32_4dp_ascii(&mut out, iv.value);
                out.push(b'\n');
            }
            let cnt = tr.intervals.len() as u64;
            (out, cnt)
        })
        .collect();

    let mut count = 0u64;
    for (bytes, cnt) in formatted {
        if !bytes.is_empty() {
            w.write_all_parallel(&bytes)?;
            count += cnt;
        }
    }
    w.finish()?;
    Ok(count)
}

/// Write a pure-Rust BigWig v4 `.bw` track directly compatible with `LanceOtron`, `IGV`, and `deepTools`.
pub fn write_bigwig_track(path: &Path, tracks: &[ChromBedGraph]) -> Result<()> {
    write_bigwig(path, tracks)
}
