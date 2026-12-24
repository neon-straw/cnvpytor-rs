//! BigWig v4 fixed-step tracks. Keep the .pytor chromosome order, including
//! contigs without data, and preserve NaNs and the full width of the last bin.
use std::fs::OpenOptions;
use std::io::{self, BufWriter, Seek, SeekFrom, Write};
use std::path::Path;

use crate::{Error, Result};
use flate2::{Compression, write::ZlibEncoder};

const MAGIC: u32 = 0x888f_fc26;
const BUFFER: usize = 32768;
const VALUES: usize = (BUFFER - 24) / 4;
const FANOUT: usize = 64;
const MAX_LEVELS: u64 = 10;
const SUMMARY: u64 = 64 + 24 * MAX_LEVELS;
const TREE: u64 = SUMMARY + 40;

macro_rules! put {
    ($out:expr, $($v:expr),+ $(,)?) => {{
        $( $out.write_all(&$v.to_le_bytes())?; )+
    }}
}

/// libBigWig `updateStats()` sum term: `(double)(span * val)` with `span` a `uint32_t`.
#[inline]
fn update_sum_data(span: u32, value: f32) -> f64 {
    f64::from(value * span as f32)
}

/// The pinned Apple Silicon libBigWig build contracts the multiply and add
/// in updateStats. The x86_64 baseline rounds the product separately.
#[inline]
fn add_squared(acc: f64, span: u32, value: f32) -> f64 {
    let square = f64::from(value).powi(2);
    if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
        square.mul_add(f64::from(span), acc)
    } else {
        acc + square * f64::from(span)
    }
}

#[derive(Clone, Copy)]
struct Block {
    first: (u32, u32),
    last: (u32, u32),
    offset: u64,
    length: u64,
}

fn compress(
    out: &mut (impl Write + Seek),
    blocks: &mut Vec<Block>,
    data: &[u8],
    first: (u32, u32),
    last: (u32, u32),
) -> io::Result<()> {
    let offset = out.stream_position()?;
    let mut stream = ZlibEncoder::new(&mut *out, Compression::default());
    stream.write_all(data)?;
    stream.finish()?;
    blocks.push(Block {
        first,
        last,
        offset,
        length: out.stream_position()? - offset,
    });
    Ok(())
}

// R-tree children use absolute offsets. Emit the root first and patch the
// child offsets after each subtree has been laid out.
fn node(out: &mut (impl Write + Seek), blocks: &[Block]) -> io::Result<()> {
    let mut group = 1usize;
    while blocks.len().div_ceil(group) > FANOUT {
        group *= FANOUT;
    }
    let count = blocks.len().div_ceil(group);
    put!(out, u16::from(group == 1), count as u16);
    let table = out.stream_position()?;
    let mut end = table + 24 * count as u64;
    for (i, chunk) in blocks.chunks(group).enumerate() {
        let a = chunk[0];
        let b = chunk[chunk.len() - 1];
        if group != 1 {
            out.seek(SeekFrom::Start(table + 24 * i as u64))?;
        }
        put!(out, a.first.0, a.first.1, b.last.0, b.last.1);
        if group == 1 {
            put!(out, a.offset, a.length);
        } else {
            put!(out, end);
            out.seek(SeekFrom::Start(end))?;
            node(out, chunk)?;
            end = out.stream_position()?;
        }
    }
    Ok(())
}

fn index(out: &mut (impl Write + Seek), blocks: &[Block], slot: u32) -> io::Result<u64> {
    let offset = out.stream_position()?;
    let first = blocks[0].first;
    let last = blocks[blocks.len() - 1].last;
    put!(
        out,
        0x2468_ace0u32,
        FANOUT as u32,
        blocks.len() as u64,
        first.0,
        first.1,
        last.0,
        last.1,
        offset,
        slot,
        0u32
    );
    node(out, blocks)?;
    Ok(offset)
}

fn chromosome_tree(out: &mut impl Write, chroms: &[(String, u32)]) -> io::Result<()> {
    let width = chroms.iter().map(|p| p.0.len()).max().unwrap_or(0);
    let count =
        u16::try_from(chroms.len()).map_err(|_| io::Error::other("too many BigWig chromosomes"))?;
    put!(
        out,
        0x78ca_8c91u32,
        u32::from(count),
        width as u32,
        8u32,
        u64::from(count),
        0u64,
        1u16,
        count
    );
    let padding = vec![0; width];
    for (id, (name, len)) in chroms.iter().enumerate() {
        out.write_all(name.as_bytes())?;
        out.write_all(&padding[name.len()..])?;
        put!(out, id as u32, len);
    }
    Ok(())
}

fn encode(
    out: &mut (impl Write + Seek),
    chroms: &[(String, u32)],
    bin: u32,
    signals: &[Option<Vec<f32>>],
) -> io::Result<()> {
    out.seek(SeekFrom::Start(TREE))?;
    chromosome_tree(out, chroms)?;
    let data = out.stream_position()?;
    let sections: usize = signals
        .iter()
        .flatten()
        .map(|v| v.len().div_ceil(VALUES))
        .sum();
    put!(out, sections as u64);
    let mut blocks = Vec::with_capacity(sections);
    let mut buf = Vec::with_capacity(BUFFER);
    let mut bases = 0u64;
    let (mut min, mut max) = (f64::MAX, f64::MIN_POSITIVE);
    let (mut sum, mut squares) = (0f64, 0f64);
    for (id, signal) in signals.iter().enumerate() {
        let Some(signal) = signal else { continue };
        let id = id as u32;
        let mut start = 0u32;
        for chunk in signal.chunks(VALUES) {
            let end = u32::try_from(u64::from(start) + chunk.len() as u64 * u64::from(bin))
                .map_err(|_| io::Error::other("BigWig coordinate overflow"))?;
            buf.clear();
            put!(buf, id, start, end, bin, bin, 3u16, chunk.len() as u16);
            for &value in chunk {
                put!(buf, value);
                // libBigWig updateStats uses mutually exclusive branches.
                // A new minimum never updates the running maximum.
                let observed = f64::from(value);
                if observed < min {
                    min = observed;
                } else if observed > max {
                    max = observed;
                }
                sum += update_sum_data(bin, value);
                squares = add_squared(squares, bin, value);
            }
            bases += u64::from(end - start);
            compress(out, &mut blocks, &buf, (id, start), (id, end))?;
            start = end;
        }
    }
    let full_index = index(out, &blocks, 1)?;
    let mut levels = Vec::new();
    let mut previous = 0;
    let max_length = chroms.iter().map(|c| c.1).max().unwrap_or(0);
    let mut resolution = bin.saturating_mul(16).min(max_length);
    for _ in 0..MAX_LEVELS {
        let width = (resolution / bin).max(1) as usize;
        let zoom_data = out.stream_position()?;
        put!(out, 0u32);
        blocks.clear();
        buf.clear();
        let mut first = (0, 0);
        let mut last = (0, 0);
        let last_signal = signals
            .iter()
            .rposition(|s| s.as_ref().is_some_and(|v| !v.is_empty()));
        for (id, signal) in signals.iter().enumerate() {
            let Some(signal) = signal else { continue };
            let id = id as u32;
            let mut start = 0;
            let mut values = signal.as_slice();
            while !values.is_empty() {
                // libBigWig checks capacity before extending a partial record.
                // The last slot of each block therefore receives just one bin.
                let full = buf.len() + 64 >= BUFFER;
                let n = if full { 1 } else { width.min(values.len()) };
                let (chunk, rest) = values.split_at(n);
                values = rest;
                let span = chunk.len() as u32 * bin;
                let end = start + span;
                if buf.is_empty() {
                    first = (id, start);
                }
                last = (id, end);
                let (mut lo, mut hi) = (chunk[0], chunk[0]);
                let (mut total, mut squared) = (0f64, 0f64);
                for &value in chunk {
                    if value < lo {
                        lo = value;
                    }
                    if value > hi {
                        hi = value;
                    }
                    total += update_sum_data(bin, value);
                    squared = add_squared(squared, bin, value);
                }
                // P0 libBigWig commits sums when the following interval starts.
                // The last zoom record retains the zero-initialized fields.
                if full || (last_signal == Some(id as usize) && values.is_empty()) {
                    total = 0.;
                    squared = 0.;
                }
                put!(
                    buf,
                    id,
                    start,
                    end,
                    span,
                    lo,
                    hi,
                    (total as f32),
                    (squared as f32)
                );
                if full {
                    compress(out, &mut blocks, &buf, first, last)?;
                    buf.clear();
                }
                start = end;
            }
        }
        if !buf.is_empty() {
            compress(out, &mut blocks, &buf, first, last)?;
        }
        if blocks.len() == previous {
            break;
        }
        let end = out.stream_position()?;
        out.seek(SeekFrom::Start(zoom_data))?;
        put!(out, blocks.len() as u32);
        out.seek(SeekFrom::Start(end))?;
        let zoom_index = index(out, &blocks, 1024)?;
        levels.push((resolution, zoom_data, zoom_index));
        previous = blocks.len();
        if previous == 1 {
            break;
        }
        let Some(next) = resolution.checked_mul(4).filter(|&v| v <= max_length) else {
            break;
        };
        resolution = next;
    }
    put!(out, MAGIC);
    out.rewind()?;
    put!(
        out,
        MAGIC,
        4u16,
        levels.len() as u16,
        TREE,
        data,
        full_index,
        0u32,
        0u64,
        SUMMARY,
        BUFFER as u32,
        0u64
    );
    for (resolution, data, index) in levels {
        put!(out, resolution, 0u32, data, index);
    }
    out.seek(SeekFrom::Start(SUMMARY))?;
    put!(out, bases, min, max, sum, squares);
    out.flush()
}

/// pyBigWig has written its header when validation of the first interval fails.
pub(super) fn write_empty(path: &Path, chroms: &[(String, u32)]) -> io::Result<()> {
    let mut out = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?);
    out.seek(SeekFrom::Start(TREE))?;
    chromosome_tree(&mut out, chroms)?;
    let data = out.stream_position()?;
    put!(out, 0u64, MAGIC);
    out.rewind()?;
    put!(
        out,
        MAGIC,
        4u16,
        0u16,
        TREE,
        data,
        0u64,
        0u32,
        0u64,
        SUMMARY,
        BUFFER as u32,
        0u64
    );
    out.seek(SeekFrom::Start(SUMMARY))?;
    put!(out, 0u64, f64::MAX, f64::MIN_POSITIVE, 0f64, 0f64);
    out.flush()
}

pub(super) fn write(
    path: &Path,
    chroms: &[(String, u32)],
    bin: u32,
    signals: &[Option<Vec<f32>>],
) -> Result<()> {
    if !signals.iter().flatten().any(|v| !v.is_empty()) {
        return Ok(());
    }
    if bin == 0 || signals.len() != chroms.len() {
        return Err(Error::Format("invalid fixed-step track".into()));
    }
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(Error::Io)?;
    encode(&mut BufWriter::new(file), chroms, bin, signals).map_err(Error::Io)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn scratch_bw(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join("bigwig-tests");
        let _ = std::fs::create_dir_all(&dir);
        dir.join(format!("{name}-{}.bw", std::process::id()))
    }

    fn summary_sum_squared(raw: &[u8]) -> u64 {
        let offset = u64::from_le_bytes(raw[44..52].try_into().unwrap()) as usize;
        u64::from_le_bytes(raw[offset + 32..offset + 40].try_into().unwrap())
    }

    #[test]
    fn decreasing_signal_retains_libbigwig_initial_maximum() {
        let mut out = std::io::Cursor::new(Vec::new());
        encode(
            &mut out,
            &[("chr1".into(), 1000)],
            500,
            &[Some(vec![1., 0.25])],
        )
        .unwrap();
        let raw = out.into_inner();
        let max = SUMMARY as usize + 16;
        assert_eq!(raw[max..max + 8], f64::MIN_POSITIVE.to_le_bytes());
    }

    #[test]
    fn header_sum_squared_matches_partition_gc() {
        // P0 jb-single-info, his_rd_p_500_partition_GC.bw.
        let path = scratch_bw("sum-squared");
        let chroms = vec![
            ("chr1".into(), 4000),
            ("chr2".into(), 2500),
            ("chrX".into(), 1000),
        ];
        let values = vec![
            Some(vec![
                0., 1.72398, 1.674124, 1.234815, 1.58662, 1.025855, 0.995415, 1.903678,
            ]),
            Some(vec![0., 1.829336, 2.416586, 1.181378, 1.433999]),
            Some(vec![0., 1.115638]),
        ];
        write(&path, &chroms, 500, &values).unwrap();
        let raw = std::fs::read(&path).unwrap();
        let expected = if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
            0x40cc_adca_57b1_2b1a
        } else {
            0x40cc_adca_57b1_2b19
        };
        assert_eq!(summary_sum_squared(&raw), expected);
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn all_empty_signal_columns_skip_file_creation() {
        let path = scratch_bw("empty");
        let chroms = vec![("chr1".to_string(), 500), ("chr2".to_string(), 500)];
        let values: Vec<Option<Vec<f32>>> = vec![None, Some(vec![])];
        write(&path, &chroms, 500, &values).unwrap();
        assert!(!path.exists());
    }
}
