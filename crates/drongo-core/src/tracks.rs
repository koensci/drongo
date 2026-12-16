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
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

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
            let cname = didx.get_str(chroms[cid].name);
            let clen = chroms[cid].length;
            let slice = &sorted_frags[s_idx..e_idx];
            let mut out = String::with_capacity(slice.len() * 28);
            let mut count = 0u64;
            use std::fmt::Write as _;
            if tn5_mode == Tn5ShiftMode::None {
                for fr in slice {
                    if fr.end <= fr.start {
                        continue;
                    }
                    let _ = writeln!(out, "{cname}\t{}\t{}\t.\t{}", fr.start, fr.end, fr.dup_count);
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
                    let _ = writeln!(out, "{cname}\t{s}\t{e}\t.\t{dup}");
                    count += 1;
                }
            }
            (out.into_bytes(), count)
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

/// Write a gzipped 4-column `.bedGraph.gz` directly compatible with `SEACR` and `bedtools`.
pub fn write_bedgraph_gz(path: &Path, tracks: &[ChromBedGraph]) -> Result<u64> {
    let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::with_capacity(
        1024 * 1024,
        GzEncoder::new(f, Compression::fast()),
    );
    let mut line_buf = String::with_capacity(96);
    let mut count = 0u64;
    for tr in tracks {
        for iv in &tr.intervals {
            line_buf.clear();
            use std::fmt::Write as _;
            let _ = writeln!(line_buf, "{}\t{}\t{}\t{:.4}", tr.name, iv.start, iv.end, iv.value);
            w.write_all(line_buf.as_bytes())?;
            count += 1;
        }
    }
    w.flush()?;
    Ok(count)
}

/// Write a pure-Rust BigWig v4 `.bw` track directly compatible with `LanceOtron`, `IGV`, and `deepTools`.
pub fn write_bigwig_track(path: &Path, tracks: &[ChromBedGraph]) -> Result<()> {
    write_bigwig(path, tracks)
}
