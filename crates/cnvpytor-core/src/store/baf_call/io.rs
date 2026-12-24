//! HDF5 reads/writes for BAF calling.

use hdf5::File;

use crate::calling::Gaps;
use crate::genome;
use crate::{Error, Result};

use super::super::analysis::{histogram, read_vector};
use super::super::map_h5;
use super::super::reference::Resources;
use super::super::snp::Selection;
use super::math::segments_code;
use super::models::{ScoredCall, SegmentEvent};
use super::suffix::{rd_suffix, snp_suffix, stat_suffix};

pub fn rd_chromosomes(file: &File) -> Result<Vec<String>> {
    super::super::read_fixed_ascii_column(file, "rd_chromosomes")?
        .ok_or_else(|| Error::Format("rd_chromosomes missing".into()))
}

pub fn read_rd_stat(
    file: &File,
    bin: i64,
    kind: genome::ChromosomeKind,
    use_gc: bool,
) -> Result<Option<[f64; 6]>> {
    let key = format!("rd_stat_{bin}{}", stat_suffix(kind, use_gc));
    if !file.link_exists(&key) {
        return Ok(None);
    }
    let v = read_vector(file, &key)?;
    if v.len() != 6 {
        return Err(Error::Format(format!("invalid {key} length")));
    }
    let mut stat = [0.; 6];
    stat.copy_from_slice(&v);
    Ok(Some(stat))
}

pub fn read_rd_histogram(
    file: &File,
    chrom: &str,
    bin: i64,
    use_gc: bool,
    rd_mask: bool,
) -> Result<(Vec<f64>, bool)> {
    let name = format!("his_rd_p_{chrom}_{bin}{}", rd_suffix(use_gc, rd_mask));
    histogram(file, &name)
}

/// Combined `calls_2d` / segment suffix: SNP and RD mask flags are OR-ed.
pub fn calls_2d_suffix(sel: Selection, use_gc: bool, rd_mask: bool) -> String {
    let mask = sel.mask || rd_mask;
    format!(
        "{}{}",
        snp_suffix(Selection { mask, ..sel }),
        rd_suffix(use_gc, mask)
    )
}

pub fn segments_decode(code: &[u32]) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    let mut cur = Vec::new();
    for &v in code {
        if v == u32::MAX {
            if !cur.is_empty() {
                out.push(cur);
                cur = Vec::new();
            }
        } else {
            cur.push(v as usize);
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

pub fn snp_likelihood_2d_exists(file: &File, chrom: &str, bin: i64, sel: Selection) -> bool {
    let sfx = snp_suffix(sel);
    file.link_exists(&format!("snp_likelihood_{chrom}_{bin}{sfx}_call_2d"))
}

pub fn snp_baf_exists(file: &File, chrom: &str, bin: i64, sel: Selection) -> bool {
    let suffix = snp_suffix(sel);
    if sel.phase {
        let key = format!("snp_readc_01_{chrom}_{bin}{suffix}");
        file.link_exists(&key)
    } else {
        let key = format!("snp_baf_{chrom}_{bin}{suffix}");
        file.link_exists(&key)
    }
}

pub fn read_snp_counts(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let sfx = snp_suffix(sel);
    let c01 = read_vector(file, &format!("snp_bafc_01_{chrom}_{bin}{sfx}"))?;
    let c10 = read_vector(file, &format!("snp_bafc_10_{chrom}_{bin}{sfx}"))?;
    let c11 = read_vector(file, &format!("snp_bafc_11_{chrom}_{bin}{sfx}"))?;
    Ok((c01, c10, c11))
}

pub fn read_snp_reads_phased(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let sfx = snp_suffix(sel);
    let r01 = read_vector(file, &format!("snp_readc_01_{chrom}_{bin}{sfx}"))?;
    let r10 = read_vector(file, &format!("snp_readc_10_{chrom}_{bin}{sfx}"))?;
    Ok((r01, r10))
}

/// P-mask fraction per RD bin (`root.py` `call_baf`).
pub fn p_mask_per_bin(
    _file: &File,
    resources: &Resources,
    rd_chroms: &[String],
    chrom: &str,
    rd_bins: usize,
    bin_size: i64,
) -> Result<Option<Vec<f64>>> {
    let labels = super::super::analysis::list_suffix_members(&resources.mask, "_mask")?;
    let label = labels
        .iter()
        .find(|l| genome::rd_chromosome_name(rd_chroms, l) == Some(chrom));
    let Some(label) = label else {
        return Ok(None);
    };
    let raw = resources.read_mask(label)?;
    let intervals = mask_decompress(&raw);
    let mut p = vec![0.; rd_bins];
    for (start, end) in intervals {
        let p1 = start as f64 / bin_size as f64;
        let p2 = end as f64 / bin_size as f64;
        let p1i = p1.floor() as isize;
        let p2i = p2.floor() as isize;
        let p1f = p1 - p1.floor();
        let p2f = p2 - p2.floor();
        if p2i > p1i {
            if p1i >= 0 && (p1i as usize) < rd_bins {
                p[p1i as usize] += 1. - p1f;
            }
            if p2i >= 0 && (p2i as usize) < rd_bins {
                p[p2i as usize] += p2f;
            }
            for pix in (p1i + 1)..p2i {
                if pix >= 0 && (pix as usize) < rd_bins {
                    p[pix as usize] = 1.;
                }
            }
        } else if p1i >= 0 && (p1i as usize) < rd_bins {
            p[p1i as usize] += p2f - p1f;
        }
    }
    Ok(Some(p))
}

fn mask_decompress(cmask: &[u32]) -> Vec<(u32, u32)> {
    let mut pos = Vec::new();
    let mut s = 0u32;
    for &i in cmask {
        s = s.wrapping_add(i);
        pos.push(s);
    }
    pos.as_chunks::<2>()
        .0
        .iter()
        .map(|pair| (pair[0], pair[1]))
        .collect()
}

pub fn gc_gaps(resources: &Resources, rd_chroms: &[String], chrom: &str) -> Result<Option<Gaps>> {
    let labels = super::super::analysis::list_suffix_members(&resources.gc, "_gc")?;
    let label = labels
        .into_iter()
        .find(|l| genome::rd_chromosome_name(rd_chroms, l) == Some(chrom));
    let Some(label) = label else {
        return Ok(None);
    };
    let gc = resources.read_gc(&label)?;
    Ok(Some(Gaps::new(&gc)?))
}

pub fn gc_fractions(gaps: &Gaps, bin_size: i64, seg: &[usize]) -> (f64, f64) {
    if seg.is_empty() {
        return (-1., -1.);
    }
    let len = gaps.counts.len();
    let start = seg[0] as i64 * bin_size / 100;
    let end = (seg[seg.len() - 1] as i64 + 1) * bin_size / 100;
    let size = 100 * (end - start);
    if size <= 0 {
        return (-1., -1.);
    }
    let start_i = start.max(0) as usize;
    let end_i = end.max(0) as usize;
    let gc_sum: i64 = gaps.counts[start_i.min(len)..end_i.min(len)].iter().sum();
    let p_n = (size - gc_sum) as f64 / size as f64;
    let mut size_bins = 0i64;
    let mut gc_bins = 0i64;
    for &bin in seg {
        size_bins += bin_size;
        let b0 = (bin as i64 * bin_size / 100).max(0) as usize;
        let b1 = ((bin as i64 + 1) * bin_size / 100).max(0) as usize;
        let b1 = b1.min(len);
        if b0 < b1 {
            gc_bins += gaps.counts[b0..b1].iter().sum::<i64>();
        }
    }
    let p_ns = if size_bins > 0 {
        (size_bins - gc_bins) as f64 / size_bins as f64
    } else {
        -1.
    };
    (p_n, p_ns)
}

pub fn write_rd_level(
    file: &File,
    bin: i64,
    use_gc: bool,
    _rd_mask: bool,
    mean: f64,
    std: f64,
) -> Result<()> {
    let key = format!("rd_level_{bin}{}", rd_suffix(use_gc, false));
    if mean == 0. && std == 0. {
        return write_vector(file, &key, &[0_i64, 0]);
    }
    write_f64_pair(file, &key, mean, std)
}

fn write_f64_pair(file: &File, key: &str, a: f64, b: f64) -> Result<()> {
    super::super::unlink_if_dataset(file, key)?;
    file.new_dataset::<f64>()
        .shape(2)
        .deflate(9)
        .create(key)
        .map_err(map_h5)?
        .write_raw(&[a, b])
        .map_err(map_h5)?;
    Ok(())
}

pub fn write_segments_2d(
    file: &File,
    chrom: &str,
    bin: i64,
    use_gc: bool,
    rd_mask: bool,
    phased: bool,
    segments: &[Vec<usize>],
) -> Result<()> {
    let code = segments_code(segments);
    let rd = rd_suffix(use_gc, rd_mask);
    let key = if phased {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_segments_2d_phased")
    } else {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_segments_2d")
    };
    write_vector(file, &key, &code)
}

#[allow(clippy::too_many_arguments)]
pub fn write_call_2d(
    file: &File,
    chrom: &str,
    bin: i64,
    use_gc: bool,
    rd_mask: bool,
    phased: bool,
    level: &[f64],
    error: &[f64],
) -> Result<()> {
    let rd = rd_suffix(use_gc, rd_mask);
    let key = if phased {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_call_2d_phased")
    } else {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_call_2d")
    };
    let mut flat = Vec::with_capacity(level.len() * 2);
    flat.extend(level.iter().map(|&v| v as f32));
    flat.extend(error.iter().map(|&v| v as f32));
    write_f32_matrix(file, &key, 2, level.len(), &flat)
}

pub fn write_snp_segments_2d(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    phased: bool,
    segments: &[Vec<usize>],
) -> Result<()> {
    let code = segments_code(segments);
    let sfx = snp_suffix(sel);
    let key = if phased {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_segments_2d_phased")
    } else {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_segments_2d")
    };
    write_vector(file, &key, &code)
}

#[allow(clippy::too_many_arguments)]
pub fn write_snp_call_2d(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    phased: bool,
    payload: &[f32],
    rows: usize,
    cols: usize,
) -> Result<()> {
    let sfx = snp_suffix(sel);
    let key = if phased {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_call_2d_phased")
    } else {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_call_2d")
    };
    write_f32_matrix(file, &key, rows, cols, payload)
}

pub fn write_flipped_bins_2d(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    bins: &[usize],
) -> Result<()> {
    let sfx = snp_suffix(sel);
    let key = format!("snp_{chrom}_{bin}{sfx}_call_2d_flipped_bins");
    let data: Vec<f32> = bins.iter().map(|&b| b as f32).collect();
    write_vector(file, &key, &data)
}

// P0 replaces this signal even when an empty group occupies the path.
// Preserve groups containing unrelated links or attributes.
fn clear_empty_call_group(file: &File, key: &str) -> Result<()> {
    if file.link_exists(key)
        && let Ok(group) = file.group(key)
        && group.member_names().map_err(map_h5)?.is_empty()
        && group.attr_names().map_err(map_h5)?.is_empty()
    {
        file.unlink(key).map_err(map_h5)?;
    }
    Ok(())
}

pub fn save_calls_2d(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    use_gc: bool,
    rd_mask: bool,
    calls: &[ScoredCall],
) -> Result<()> {
    let sfx = calls_2d_suffix(sel, use_gc, rd_mask);
    let key = format!("calls_2d_{chrom}_{bin}{sfx}");
    if calls.is_empty() {
        clear_empty_call_group(file, &key)?;
        return write_vector::<f64>(file, &key, &[]);
    }
    let mut rows = Vec::new();
    for call in calls {
        let netype = if call.etype == "duplication" {
            1.
        } else if call.etype == "deletion" {
            -1.
        } else {
            0.
        };
        let mut item = vec![
            20.,
            netype,
            call.event.start as f64,
            call.event.end as f64,
            call.event.size as f64,
            call.cnv,
            call.pval,
            call.lh_del,
            call.lh_loh,
            call.lh_dup,
            call.event.q0,
            call.bins as f64,
            call.event.baf,
            call.pval,
            call.event.baf_pval,
            call.event.segment as f64,
            call.event.hets as f64,
            call.event.homs as f64,
            call.event.p_n,
            call.event.p_ns,
            call.event.p_p,
        ];
        let mut models: Vec<[f64; 5]> = call.models.iter().copied().take(10).collect();
        if sel.phase {
            while models.len() < 10 {
                models.push([0.; 5]);
            }
        }
        for m in &models {
            item.extend_from_slice(m);
        }
        rows.push(item);
    }
    let cols = rows[0].len();
    if rows.iter().any(|row| row.len() != cols) {
        return Err(Error::SnpInput(format!(
            "ValueError: setting an array element with a sequence. The requested array has an inhomogeneous shape after 1 dimensions. The detected shape was ({},) + inhomogeneous part.",
            calls.len()
        )));
    }
    let flat: Vec<f64> = rows.into_iter().flatten().collect();
    clear_empty_call_group(file, &key)?;
    write_f64_matrix(file, &key, calls.len(), cols, &flat)
}

#[derive(Clone, Debug)]
pub struct StoredCall {
    pub segment: usize,
    pub start: i64,
    pub end: i64,
    pub bins: usize,
    pub baf: f64,
}

pub fn read_calls_2d(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    use_gc: bool,
    rd_mask: bool,
) -> Result<Vec<StoredCall>> {
    let key = format!(
        "calls_2d_{chrom}_{bin}{}",
        calls_2d_suffix(sel, use_gc, rd_mask)
    );
    if !file.link_exists(&key) {
        return Ok(Vec::new());
    }
    let ds = file.dataset(&key).map_err(map_h5)?;
    let shape = ds.shape();
    let dims = shape.as_slice();
    if dims.first() == Some(&0) {
        return Ok(Vec::new());
    }
    if dims.len() != 2 || dims[1] < 21 {
        return Err(Error::Format(format!("invalid calls table {key}")));
    }
    let rows = dims[0];
    let cols = dims[1];
    let raw = ds.read_raw::<f64>().map_err(map_h5)?;
    let mut calls = Vec::with_capacity(rows);
    for r in 0..rows {
        let base = r * cols;
        let row = &raw[base..base + cols];
        calls.push(StoredCall {
            segment: row[15] as usize,
            start: row[2] as i64,
            end: row[3] as i64,
            bins: row[11] as usize,
            baf: row[12],
        });
    }
    Ok(calls)
}

pub fn read_f32_matrix_rows(file: &File, key: &str) -> Result<Option<(usize, usize, Vec<f32>)>> {
    if !file.link_exists(key) {
        return Ok(None);
    }
    let ds = file.dataset(key).map_err(map_h5)?;
    let shape = ds.shape();
    let dims = shape.as_slice();
    if dims.len() != 2 {
        return Err(Error::Format(format!("expected 2D dataset {key}")));
    }
    let rows = dims[0];
    let cols = dims[1];
    let raw = ds.read_raw::<f32>().map_err(map_h5)?;
    Ok(Some((rows, cols, raw)))
}

pub fn write_segments_baf(
    file: &File,
    chrom: &str,
    bin: i64,
    use_gc: bool,
    rd_mask: bool,
    phased: bool,
    segments: &[Vec<usize>],
) -> Result<()> {
    let code = segments_code(segments);
    let rd = rd_suffix(use_gc, rd_mask);
    let key = if phased {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_segments_baf_phased")
    } else {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_segments_baf")
    };
    write_vector(file, &key, &code)
}

#[allow(clippy::too_many_arguments)]
pub fn write_call_baf(
    file: &File,
    chrom: &str,
    bin: i64,
    use_gc: bool,
    rd_mask: bool,
    phased: bool,
    level: &[f64],
    error: &[f64],
) -> Result<()> {
    let rd = rd_suffix(use_gc, rd_mask);
    let key = if phased {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_call_baf_phased")
    } else {
        format!("his_rd_p_{chrom}_{bin}_partition{rd}_mosaic_call_baf")
    };
    let mut flat = Vec::with_capacity(level.len() * 2);
    flat.extend(level.iter().map(|&v| v as f32));
    flat.extend(error.iter().map(|&v| v as f32));
    write_f32_matrix(file, &key, 2, level.len(), &flat)
}

pub fn write_snp_segments_baf(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    phased: bool,
    segments: &[Vec<usize>],
) -> Result<()> {
    let code = segments_code(segments);
    let sfx = snp_suffix(sel);
    let key = if phased {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_segments_baf_phased")
    } else {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_segments_baf")
    };
    write_vector(file, &key, &code)
}

#[allow(clippy::too_many_arguments)]
pub fn write_snp_call_baf(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    phased: bool,
    payload: &[f32],
    rows: usize,
    cols: usize,
) -> Result<()> {
    let sfx = snp_suffix(sel);
    let key = if phased {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_call_baf_phased")
    } else {
        format!("snp_likelihood_{chrom}_{bin}{sfx}_call_baf")
    };
    write_f32_matrix(file, &key, rows, cols, payload)
}

pub fn write_flipped_bins(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    bins: &[usize],
) -> Result<()> {
    let sfx = snp_suffix(sel);
    let key = format!("snp_{chrom}_{bin}{sfx}_call_baf_flipped_bins");
    let data: Vec<f32> = bins.iter().map(|&b| b as f32).collect();
    write_vector(file, &key, &data)
}

pub fn save_calls_baf(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    _use_gc: bool,
    rd_mask: bool,
    calls: &[ScoredCall],
) -> Result<()> {
    let sfx = snp_suffix(Selection {
        mask: sel.mask || rd_mask,
        ..sel
    });
    let key = format!("calls_baf_{chrom}_{bin}{sfx}");
    let mut rows = Vec::new();
    for call in calls {
        let netype = if call.etype == "duplication" {
            1.
        } else if call.etype == "deletion" {
            -1.
        } else {
            0.
        };
        let mut item = vec![
            20.,
            netype,
            call.event.start as f64,
            call.event.end as f64,
            call.event.size as f64,
            call.cnv,
            call.pval,
            call.lh_del,
            call.lh_loh,
            call.lh_dup,
            call.event.q0,
            call.bins as f64,
            call.event.baf,
            call.pval,
            call.event.baf_pval,
            call.event.segment as f64,
            call.event.hets as f64,
            call.event.homs as f64,
            call.event.p_n,
            call.event.p_ns,
            call.event.p_p,
        ];
        for m in call.models.iter().take(10) {
            item.extend_from_slice(m);
        }
        rows.push(item);
    }
    let flat: Vec<f64> = rows.into_iter().flatten().collect();
    let cols = if calls.is_empty() {
        0
    } else {
        flat.len() / calls.len()
    };
    write_f64_matrix(file, &key, calls.len(), cols, &flat)
}

fn write_vector<T: hdf5::H5Type>(file: &File, key: &str, values: &[T]) -> Result<()> {
    super::super::unlink_if_dataset(file, key)?;
    if values.is_empty() {
        file.new_dataset::<T>()
            .shape(0)
            .chunk(1024)
            .deflate(9)
            .create(key)
            .map_err(map_h5)?;
        return Ok(());
    }
    file.new_dataset::<T>()
        .shape(values.len())
        .deflate(9)
        .create(key)
        .map_err(map_h5)?
        .write_raw(values)
        .map_err(map_h5)?;
    Ok(())
}

fn write_f32_matrix(file: &File, key: &str, rows: usize, cols: usize, data: &[f32]) -> Result<()> {
    super::super::unlink_if_dataset(file, key)?;
    file.new_dataset::<f32>()
        .shape((rows, cols))
        .deflate(9)
        .create(key)
        .map_err(map_h5)?
        .write_raw(data)
        .map_err(map_h5)?;
    Ok(())
}

fn write_f64_matrix(file: &File, key: &str, rows: usize, cols: usize, data: &[f64]) -> Result<()> {
    super::super::unlink_if_dataset(file, key)?;
    if rows == 0 {
        file.new_dataset::<f64>()
            .shape((0, 0))
            .create(key)
            .map_err(map_h5)?;
        return Ok(());
    }
    file.new_dataset::<f64>()
        .shape((rows, cols))
        .deflate(9)
        .create(key)
        .map_err(map_h5)?
        .write_raw(data)
        .map_err(map_h5)?;
    Ok(())
}

/// Collect segment-level globals for autosomal multi-bin segments.
pub fn segment_q0(
    qrd_p: &[f64],
    qrd_u: &[f64],
    seg: &[usize],
    snp_hets: u64,
    snp_homs: u64,
) -> (f64, u64, u64) {
    let mut q0 = 0.;
    let mut srdp = 0.;
    for &bin in seg {
        if bin < qrd_p.len() {
            srdp += qrd_p[bin];
            q0 += qrd_p[bin] - qrd_u[bin];
        }
    }
    let q0 = if srdp > 0. { q0 / srdp } else { 0. };
    (q0, snp_hets, snp_homs)
}

#[allow(clippy::too_many_arguments)]
pub fn build_event(
    chrom: &str,
    bin_size: i64,
    seg: &[usize],
    i: usize,
    baf: f64,
    baf_p: f64,
    q0: f64,
    p_n: f64,
    p_ns: f64,
    p_p: f64,
    hets: u64,
    homs: u64,
) -> SegmentEvent {
    SegmentEvent {
        chrom: chrom.to_string(),
        start: seg[0] as i64 * bin_size + 1,
        end: seg[seg.len() - 1] as i64 * bin_size + bin_size,
        size: (seg[seg.len() - 1] as i64 - seg[0] as i64 + 1) * bin_size,
        baf,
        baf_pval: baf_p,
        q0,
        p_n,
        p_ns,
        p_p,
        hets,
        homs,
        segment: i,
    }
}

#[cfg(test)]
mod partial_bin_tests {
    use super::*;

    #[test]
    fn segments_decode_roundtrip() {
        let code = segments_code(&[vec![1, 2], vec![5]]);
        let decoded = segments_decode(&code);
        assert_eq!(decoded, vec![vec![1, 2], vec![5]]);
    }

    #[test]
    fn calls_2d_suffix_merges_mask_flags() {
        use super::super::super::snp::Selection;
        let s = calls_2d_suffix(
            Selection {
                mask: false,
                id: false,
                phase: false,
            },
            true,
            true,
        );
        assert_eq!(s, "_mask_GC_mask");
    }

    #[test]
    fn gc_fractions_clip_counts_but_preserve_the_full_segment_size() {
        let gaps = Gaps {
            counts: vec![100; 26],
            distance: vec![0; 26],
        };
        assert_eq!(
            gc_fractions(&gaps, 500, &[0, 1, 2, 3, 4, 5]),
            (400. / 3000., 400. / 3000.)
        );
        assert_eq!(gc_fractions(&gaps, 500, &[6]), (1., 1.));
    }
}
