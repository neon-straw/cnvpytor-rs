//! P0 `call_2d` / `call_2d_phased` joint RD+BAF caller.

use std::collections::HashMap;

use hdf5::File;

use crate::genome::{self, ChromosomeKind};
use crate::{Error, Result};

use super::super::reference::Resources;
use super::super::snp::Context;
use super::Options;
use super::io;
use super::likelihood;
use super::models::{self, ScoredCall};
use super::norm;
use super::segment;

// NumPy in-place addition permits broadcasting a single RHS element,
// but never enlarges the destination.
fn add_counts(dst: &mut [f64], src: &[f64]) -> Result<()> {
    let (n, m) = (dst.len(), src.len());
    if n == m {
        for (a, b) in dst.iter_mut().zip(src) {
            *a += b;
        }
    } else if let [value] = src {
        for a in dst {
            *a += value;
        }
    } else if n == 1 {
        return Err(Error::SnpInput(format!(
            "ValueError: non-broadcastable output operand with shape (1,) doesn't match the broadcast shape ({m},)"
        )));
    } else {
        return Err(Error::SnpInput(format!(
            "ValueError: operands could not be broadcast together with shapes ({n},) ({m},) ({n},) "
        )));
    }
    Ok(())
}

fn bin_value(values: &[f64], i: usize) -> Result<f64> {
    values.get(i).copied().ok_or_else(|| {
        Error::SnpInput(format!(
            "IndexError: index {i} is out of bounds for axis 0 with size {}",
            values.len()
        ))
    })
}

/// Pinned `Root.call_2d` / `call_2d_phased`.
pub fn call(
    ctx: &Context<'_>,
    bins: &[i64],
    opts: &Options,
    genome_norm_pct: Option<f64>,
    rows: &mut Vec<String>,
) -> Result<()> {
    let resources = Resources::open(ctx.root, ctx.data)?;
    let file = File::open_rw(ctx.root).map_err(super::super::map_h5)?;
    let rd_names = io::rd_chromosomes(&file)?;
    let gc_labels = gc_map(&resources, &rd_names)?;
    let mask_ok = mask_map(&resources, &rd_names)?;

    let max_cn = if opts.negative_max_cn { 0 } else { opts.max_cn };

    for &bin_size in bins {
        let overlap_min = opts.overlap.unwrap_or(0.05 * bin_size as f64 / 3e9);
        let min_count = opts.min_count.unwrap_or((bin_size / 10_000) as usize);

        let mut gstat_rd0 = Vec::new();
        let mut gstat_rd_all = Vec::new();
        let mut gstat_rd = Vec::new();
        let mut gstat_baf = Vec::new();
        let mut gstat_error = Vec::new();
        let mut gstat_lh = Vec::new();
        let mut gstat_rc = Vec::new();
        let mut gstat_n = Vec::new();
        let mut gstat_event = Vec::new();
        let mut gstat_baf_rd_n = Vec::new();
        let mut gstat_segments: Vec<Vec<usize>> = Vec::new();
        let mut gstat_chroms: Vec<String> = Vec::new();
        let mut total_bins = 0usize;
        let mut rd_cache: HashMap<String, Vec<f64>> = HashMap::new();
        let mut calls_by_chrom: HashMap<String, Vec<ScoredCall>> = HashMap::new();

        for chrom in &rd_names {
            if !ctx.chroms.is_empty() && !ctx.chroms.iter().any(|c| c == chrom) {
                continue;
            }
            let has_gc = gc_labels.contains_key(chrom);
            if opts.use_gc && !has_gc {
                continue;
            }
            if opts.rd_mask && !mask_ok.contains_key(chrom) {
                continue;
            }
            let marker_ok = if opts.selection.phase {
                let sfx = super::suffix::snp_suffix(opts.selection);
                file.link_exists(&format!("snp_readc_01_{chrom}_{bin_size}{sfx}"))
            } else {
                io::snp_baf_exists(&file, chrom, bin_size, opts.selection)
            };
            if !marker_ok {
                continue;
            }
            let kind = genome::classify(resources.build, chrom);
            let Some(stat) = io::read_rd_stat(&file, bin_size, kind, opts.use_gc)? else {
                continue;
            };
            let (rd, single) =
                io::read_rd_histogram(&file, chrom, bin_size, opts.use_gc, opts.rd_mask)?;
            if rd.is_empty() {
                continue;
            }
            if genome_norm_pct.is_some() && !opts.selection.phase {
                rd_cache.insert(chrom.clone(), rd.clone());
            }
            let (qrd_p, _) =
                super::super::analysis::histogram(&file, &format!("his_rd_p_{chrom}_{bin_size}"))?;
            let (qrd_u, _) =
                super::super::analysis::histogram(&file, &format!("his_rd_u_{chrom}_{bin_size}"))?;
            (ctx.log)(
                "root",
                "INFO",
                &format!(
                    "Calculating 2d calls using bin size {bin_size} for chromosome '{chrom}'."
                ),
            );

            let rd_std = stat[5];
            let p_per_bin =
                io::p_mask_per_bin(&file, &resources, &rd_names, chrom, rd.len(), bin_size)?;
            let gaps = if has_gc {
                io::gc_gaps(&resources, &rd_names, chrom)?
            } else {
                None
            };

            if opts.selection.phase {
                run_phased_chrom(
                    &file,
                    chrom,
                    bin_size,
                    opts,
                    min_count,
                    overlap_min,
                    &rd,
                    &qrd_p,
                    &qrd_u,
                    rd_std,
                    single,
                    kind == ChromosomeKind::Autosome,
                    p_per_bin.as_deref(),
                    gaps.as_ref(),
                    &mut gstat_rd0,
                    &mut gstat_rd_all,
                    &mut gstat_rd,
                    &mut gstat_baf,
                    &mut gstat_error,
                    &mut gstat_rc,
                    &mut gstat_n,
                    &mut gstat_event,
                    ctx,
                )?;
            } else {
                run_unphased_chrom(
                    &file,
                    chrom,
                    bin_size,
                    opts,
                    min_count,
                    overlap_min,
                    &rd,
                    &qrd_p,
                    &qrd_u,
                    rd_std,
                    single,
                    kind == ChromosomeKind::Autosome,
                    p_per_bin.as_deref(),
                    gaps.as_ref(),
                    &mut gstat_rd0,
                    &mut gstat_rd_all,
                    &mut gstat_rd,
                    &mut gstat_baf,
                    &mut gstat_error,
                    &mut gstat_lh,
                    &mut gstat_n,
                    &mut gstat_event,
                    &mut gstat_baf_rd_n,
                    &mut gstat_segments,
                    &mut gstat_chroms,
                    &mut total_bins,
                    ctx,
                )?;
            }
        }

        let chrom_refs: Vec<&str> = gstat_chroms.iter().map(String::as_str).collect();
        let (fitm, fits) = if opts.selection.phase {
            norm::fit_rd_normal(&gstat_rd0, &gstat_rd_all, ctx.log)
        } else {
            norm::fit_rd_normal_gnp(
                &gstat_rd0,
                &gstat_rd_all,
                &gstat_baf,
                &gstat_baf_rd_n,
                &gstat_segments,
                &chrom_refs,
                genome_norm_pct,
                total_bins,
                &rd_cache,
                ctx.log,
            )
        };

        if gstat_rd0.is_empty() && gstat_rd_all.is_empty() {
            return Err(crate::Error::SnpInput(
                "ValueError: zero-size array to reduction operation minimum which has no identity"
                    .into(),
            ));
        }
        io::write_rd_level(&file, bin_size, opts.use_gc, opts.rd_mask, fitm, fits)?;
        (ctx.log)(
            "root",
            "INFO",
            &format!("Detecting event type for {} events!", gstat_rd.len()),
        );

        super::validate_models(opts, gstat_rd.len())?;
        let scored = if opts.selection.phase {
            models::score_phased(
                &gstat_rd,
                &gstat_error,
                &gstat_rc,
                &gstat_baf,
                &gstat_n,
                &gstat_event,
                fitm,
                max_cn,
                opts.min_cell,
                opts.threshold,
                opts.event.kind(),
                bin_size,
            )
        } else {
            models::score_unphased(
                &gstat_rd,
                &gstat_error,
                &gstat_lh,
                &gstat_baf,
                &gstat_n,
                &gstat_event,
                fitm,
                max_cn,
                opts.min_cell,
                opts.threshold,
                opts.event.kind(),
                bin_size,
            )
        };

        for call in scored {
            rows.push(super::format_call(&call, bin_size)?);
            calls_by_chrom
                .entry(call.event.chrom.clone())
                .or_default()
                .push(call);
        }

        if opts.selection.phase {
            for (chrom, chrom_calls) in calls_by_chrom {
                io::save_calls_2d(
                    &file,
                    &chrom,
                    bin_size,
                    opts.selection,
                    opts.use_gc,
                    opts.rd_mask,
                    &chrom_calls,
                )?;
            }
        } else {
            for chrom in &rd_names {
                let chrom_calls = calls_by_chrom.remove(chrom).unwrap_or_default();
                io::save_calls_2d(
                    &file,
                    chrom,
                    bin_size,
                    opts.selection,
                    opts.use_gc,
                    opts.rd_mask,
                    &chrom_calls,
                )?;
            }
        }
        file.flush().map_err(super::super::map_h5)?;
    }
    Ok(())
}

fn gc_map(resources: &Resources, rd_names: &[String]) -> Result<HashMap<String, String>> {
    Ok(
        super::super::analysis::list_suffix_members(&resources.gc, "_gc")?
            .into_iter()
            .filter_map(|label| {
                genome::rd_chromosome_name(rd_names, &label).map(|rd| (rd.to_string(), label))
            })
            .collect(),
    )
}

fn mask_map(resources: &Resources, rd_names: &[String]) -> Result<HashMap<String, bool>> {
    Ok(
        super::super::analysis::list_suffix_members(&resources.mask, "_mask")?
            .into_iter()
            .filter_map(|label| {
                genome::rd_chromosome_name(rd_names, &label).map(|rd| (rd.to_string(), true))
            })
            .collect(),
    )
}

#[allow(clippy::too_many_arguments)]
fn run_unphased_chrom(
    file: &File,
    chrom: &str,
    bin_size: i64,
    opts: &Options,
    min_count: usize,
    overlap_min: f64,
    rd: &[f64],
    qrd_p: &[f64],
    qrd_u: &[f64],
    rd_std: f64,
    single: bool,
    is_auto: bool,
    p_per_bin: Option<&[f64]>,
    gaps: Option<&crate::calling::Gaps>,
    gstat_rd0: &mut Vec<f64>,
    gstat_rd_all: &mut Vec<f64>,
    gstat_rd: &mut Vec<f64>,
    gstat_baf: &mut Vec<f64>,
    gstat_error: &mut Vec<f64>,
    gstat_lh: &mut Vec<Vec<f64>>,
    gstat_n: &mut Vec<usize>,
    gstat_event: &mut Vec<models::SegmentEvent>,
    gstat_baf_rd_n: &mut Vec<(f64, f64, usize)>,
    gstat_segments: &mut Vec<Vec<usize>>,
    gstat_chroms: &mut Vec<String>,
    total_bins: &mut usize,
    ctx: &Context,
) -> Result<()> {
    let snp_lh = likelihood::load_rows_combined(
        file,
        chrom,
        bin_size,
        opts.selection,
        opts.use_hom,
        ctx.log,
    )?;
    let (mut c01, c10, c11) = io::read_snp_counts(file, chrom, bin_size, opts.selection)?;
    add_counts(&mut c01, &c10)?;
    let mut counts = c01.clone();
    if opts.use_hom {
        add_counts(&mut counts, &c11)?;
    }
    let bins = rd.len().min(snp_lh.len());
    let mut segments = Vec::new();
    let mut level = Vec::new();
    let mut likelihood = Vec::new();
    for i in 0..bins {
        let count = bin_value(&counts, i)?;
        let lh_sum: f64 = snp_lh[i].iter().sum();
        if count >= min_count as f64 && lh_sum > 0. && rd[i].is_finite() {
            segments.push(vec![i]);
            level.push(rd[i]);
            likelihood.push(snp_lh[i].clone());
        }
    }
    if segments.len() < 5 {
        return Ok(());
    }
    let error = segment::typed_bin_errors(&level, rd_std, single);
    let seg = segment::combined_unphased(level, error, likelihood, segments, overlap_min);
    if seg.invalid_adjacent {
        eprintln!(
            "cnvpytor/root.py:3040: RuntimeWarning: invalid value encountered in divide\n  likelihood[i] = nlh / np.sum(nlh)"
        );
    }
    (ctx.log)(
        "root",
        "INFO",
        &format!("Second stage. Number of segments: {}.", seg.adjacent_count),
    );

    if seg.likelihood.iter().flatten().any(|v| v.is_nan()) {
        if !seg.invalid_adjacent {
            eprintln!(
                "cnvpytor/root.py:3091: RuntimeWarning: invalid value encountered in divide\n  likelihood[i] = nlh / np.sum(nlh)"
            );
        }
        return Err(crate::Error::SnpInput(
            "IndexError: index 0 is out of bounds for axis 0 with size 0".into(),
        ));
    }
    for (i, seg_bins) in seg.segments.iter().enumerate() {
        if seg_bins.len() <= 1 {
            continue;
        }
        let lh = &seg.likelihood[i];
        let (baf_mean, baf_p) = models::SegmentEvent::baf_stats_unphased(lh);
        let mut hets = 0u64;
        let mut homs = 0u64;
        for &bin in seg_bins {
            gstat_rd_all.push(rd[bin]);
            if baf_mean <= opts.threshold && is_auto {
                gstat_rd0.push(rd[bin]);
            }
            hets += c01[bin] as u64;
            homs += bin_value(&c11, bin)? as u64;
        }
        let (q0, _, _) = io::segment_q0(qrd_p, qrd_u, seg_bins, hets, homs);
        let (p_n, p_ns) = gaps
            .map(|g| io::gc_fractions(g, bin_size, seg_bins))
            .unwrap_or((-1., -1.));
        let p_p = mask_mean(p_per_bin, seg_bins);
        gstat_baf_rd_n.push((baf_mean, seg.level[i], seg_bins.len()));
        *total_bins += seg_bins.len();
        gstat_rd.push(seg.level[i]);
        gstat_error.push(seg.error[i]);
        gstat_baf.push(baf_mean);
        gstat_lh.push(lh.clone());
        gstat_n.push(seg_bins.len());
        gstat_segments.push(seg_bins.clone());
        gstat_chroms.push(chrom.to_string());
        gstat_event.push(io::build_event(
            chrom, bin_size, seg_bins, i, baf_mean, baf_p, q0, p_n, p_ns, p_p, hets, homs,
        ));
    }

    io::write_segments_2d(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        false,
        &seg.segments,
    )?;
    io::write_call_2d(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        false,
        &seg.level,
        &seg.error,
    )?;
    io::write_snp_segments_2d(file, chrom, bin_size, opts.selection, false, &seg.segments)?;
    let flat: Vec<f32> = seg.likelihood.iter().flatten().map(|&v| v as f32).collect();
    let cols = seg.likelihood.first().map(|r| r.len()).unwrap_or(0);
    io::write_snp_call_2d(
        file,
        chrom,
        bin_size,
        opts.selection,
        false,
        &flat,
        seg.likelihood.len(),
        cols,
    )?;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn run_phased_chrom(
    file: &File,
    chrom: &str,
    bin_size: i64,
    opts: &Options,
    min_count: usize,
    overlap_min: f64,
    rd: &[f64],
    qrd_p: &[f64],
    qrd_u: &[f64],
    rd_std: f64,
    single: bool,
    is_auto: bool,
    p_per_bin: Option<&[f64]>,
    gaps: Option<&crate::calling::Gaps>,
    gstat_rd0: &mut Vec<f64>,
    gstat_rd_all: &mut Vec<f64>,
    gstat_rd: &mut Vec<f64>,
    gstat_baf: &mut Vec<f64>,
    gstat_error: &mut Vec<f64>,
    gstat_rc: &mut Vec<(u64, u64)>,
    gstat_n: &mut Vec<usize>,
    gstat_event: &mut Vec<models::SegmentEvent>,
    ctx: &Context,
) -> Result<()> {
    let (mut c01, c10, c11) = io::read_snp_counts(file, chrom, bin_size, opts.selection)?;
    add_counts(&mut c01, &c10)?;
    let mut counts = c01.clone();
    if opts.use_hom {
        add_counts(&mut counts, &c11)?;
    }
    let (r01, r10) = io::read_snp_reads_phased(file, chrom, bin_size, opts.selection)?;
    let bins = rd.len().min(r01.len());
    let mut segments = Vec::new();
    let mut level = Vec::new();
    let mut rcounts = Vec::new();
    for i in 0..bins {
        let count = bin_value(&counts, i)?;
        if count >= min_count as f64 && rd[i].is_finite() && (bin_value(&r10, i)? + r01[i]) > 0. {
            segments.push(vec![i]);
            level.push(rd[i]);
            rcounts.push((r10[i] as u64, r01[i] as u64));
        }
    }
    if segments.len() < 5 {
        return Ok(());
    }
    let error = segment::typed_bin_errors(&level, rd_std, single);
    let seg = segment::combined_phased(level, error, rcounts, segments, overlap_min, true);
    (ctx.log)(
        "root",
        "INFO",
        &format!("Second stage. Number of segments: {}.", seg.adjacent_count),
    );

    for (i, seg_bins) in seg.segments.iter().enumerate() {
        if !is_auto || seg_bins.len() <= 1 {
            continue;
        }
        let rc = seg.rcounts[i];
        let (baf_mean, baf_p) = models::SegmentEvent::baf_stats_phased(rc);
        let mut hets = 0u64;
        let mut homs = 0u64;
        for &bin in seg_bins {
            gstat_rd_all.push(rd[bin]);
            if baf_mean.abs() <= opts.threshold {
                gstat_rd0.push(rd[bin]);
            }
            hets += c01[bin] as u64;
            homs += bin_value(&c11, bin)? as u64;
        }
        let (q0, _, _) = io::segment_q0(qrd_p, qrd_u, seg_bins, hets, homs);
        let (p_n, p_ns) = gaps
            .map(|g| io::gc_fractions(g, bin_size, seg_bins))
            .unwrap_or((-1., -1.));
        let p_p = mask_mean(p_per_bin, seg_bins);
        gstat_rd.push(seg.level[i]);
        gstat_error.push(seg.error[i]);
        gstat_baf.push(baf_mean);
        gstat_rc.push(rc);
        gstat_n.push(seg_bins.len());
        gstat_event.push(io::build_event(
            chrom, bin_size, seg_bins, i, baf_mean, baf_p, q0, p_n, p_ns, p_p, hets, homs,
        ));
    }

    io::write_segments_2d(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        true,
        &seg.segments,
    )?;
    io::write_call_2d(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        true,
        &seg.level,
        &seg.error,
    )?;
    io::write_snp_segments_2d(file, chrom, bin_size, opts.selection, true, &seg.segments)?;
    let flat: Vec<f32> = seg
        .rcounts
        .iter()
        .flat_map(|&(a, b)| [a as f32, b as f32])
        .collect();
    io::write_snp_call_2d(
        file,
        chrom,
        bin_size,
        opts.selection,
        true,
        &flat,
        seg.rcounts.len(),
        2,
    )?;
    let mut flipped = seg.flipped_bins.clone();
    flipped.sort_unstable();
    io::write_flipped_bins_2d(file, chrom, bin_size, opts.selection, &flipped)?;
    Ok(())
}

fn mask_mean(p_per_bin: Option<&[f64]>, seg: &[usize]) -> f64 {
    p_per_bin
        .map(|p| {
            let mut size = 0.;
            let mut acc = 0.;
            for &bin in seg {
                if bin < p.len() {
                    size += 1.;
                    acc += p[bin];
                }
            }
            if size > 0. { acc / size } else { -1. }
        })
        .unwrap_or(-1.)
}

#[cfg(test)]
mod tests {
    use super::mask_mean;

    #[test]
    fn mask_mean_averages_selected_bins() {
        let p = [0.2, 0.4, 0.6];
        assert!((mask_mean(Some(&p), &[0, 2]) - 0.4).abs() < 1e-12);
    }
}
