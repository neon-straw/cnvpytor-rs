//! BAF and joint RD/BAF callers.

pub mod combined;
pub mod subclones;

pub(super) mod io;
mod likelihood;
mod math;
mod models;
mod norm;
mod probability;
mod segment;
pub(super) mod suffix;

use std::collections::HashMap;

use hdf5::File;

use crate::Result;
use crate::genome::{self, ChromosomeKind};

use super::reference::Resources;
use super::snp::{Context, Selection};

pub struct Options {
    pub selection: Selection,
    pub event: Event,
    pub use_gc: bool,
    pub rd_mask: bool,
    pub min_count: Option<usize>,
    pub max_cn: usize,
    pub negative_max_cn: bool,
    pub min_cell: f64,
    pub threshold: f64,
    pub overlap: Option<f64>,
    pub use_hom: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Event {
    Both,
    Mosaic,
    Germline,
}

// P0 converts to int before calling linspace and promotes zero to one.
fn sample_count(min_cell: f64, scale: f64) -> Result<usize> {
    let count = (scale * (1. - min_cell)).trunc();
    let message = if count.is_nan() {
        "ValueError: cannot convert float NaN to integer".to_owned()
    } else if !count.is_finite() {
        "OverflowError: cannot convert float infinity to integer".to_owned()
    } else if count < 0. {
        format!("ValueError: Number of samples, {count:.0}, must be non-negative.")
    } else if count > (isize::MAX as usize / size_of::<f64>()) as f64 {
        "ValueError: Maximum allowed size exceeded".to_owned()
    } else {
        return Ok((count as usize).max(1));
    };
    Err(crate::Error::SnpInput(message))
}

fn validate_models(opts: &Options, event_count: usize) -> Result<()> {
    sample_count(opts.min_cell, 1000.)?;
    if opts.negative_max_cn && event_count != 0 {
        return Err(crate::Error::SnpInput(
            "IndexError: list index out of range".into(),
        ));
    }
    Ok(())
}

impl Event {
    fn kind(self) -> models::EventKind {
        match self {
            Event::Both => models::EventKind::Both,
            Event::Mosaic => models::EventKind::Mosaic,
            Event::Germline => models::EventKind::Germline,
        }
    }
}

/// Pinned `Root.call_baf` / `call_baf_phased`. Appends printable rows without newlines.
pub fn call(ctx: &Context, bins: &[i64], opts: &Options, rows: &mut Vec<String>) -> Result<()> {
    let resources = Resources::open(ctx.root, ctx.data)?;
    let file = File::open_rw(ctx.root).map_err(super::map_h5)?;
    let rd_names = io::rd_chromosomes(&file)?;
    let gc_labels: HashMap<String, String> =
        super::analysis::list_suffix_members(&resources.gc, "_gc")?
            .into_iter()
            .filter_map(|label| {
                genome::rd_chromosome_name(&rd_names, &label).map(|rd| (rd.to_string(), label))
            })
            .collect();
    let mask_ok: HashMap<String, bool> =
        super::analysis::list_suffix_members(&resources.mask, "_mask")?
            .into_iter()
            .filter_map(|label| {
                genome::rd_chromosome_name(&rd_names, &label).map(|rd| (rd.to_string(), true))
            })
            .collect();

    let mut resolution = 200;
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
        let mut calls_by_chrom: HashMap<String, Vec<models::ScoredCall>> = HashMap::new();

        for chrom in &rd_names {
            if !ctx.chroms.is_empty() && !ctx.chroms.iter().any(|c| c == chrom) {
                continue;
            }
            let has_gc = gc_labels.contains_key(chrom);
            if opts.use_gc && !has_gc {
                continue;
            }
            let has_mask = mask_ok.contains_key(chrom);
            if opts.rd_mask && !has_mask {
                continue;
            }
            if !io::snp_baf_exists(&file, chrom, bin_size, opts.selection) {
                continue;
            }
            let Some(stat) =
                io::read_rd_stat(&file, bin_size, genome::classify(None, chrom), opts.use_gc)?
            else {
                continue;
            };
            let (rd, _) = io::read_rd_histogram(&file, chrom, bin_size, opts.use_gc, opts.rd_mask)?;
            if rd.is_empty() {
                continue;
            }
            let (qrd_p, _) =
                super::analysis::histogram(&file, &format!("his_rd_p_{chrom}_{bin_size}"))?;
            let (qrd_u, _) =
                super::analysis::histogram(&file, &format!("his_rd_u_{chrom}_{bin_size}"))?;

            let msg = if opts.selection.phase {
                format!(
                    "Calculating phased baf calls using bin size {bin_size} for chromosome '{chrom}'."
                )
            } else {
                format!("Calculating BAF calls using bin size {bin_size} for chromosome '{chrom}'.")
            };
            (ctx.log)("root", "INFO", &msg);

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
                    &mut resolution,
                    chrom,
                    bin_size,
                    opts,
                    min_count,
                    overlap_min,
                    &rd,
                    &qrd_p,
                    &qrd_u,
                    rd_std,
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
                    ctx,
                )?;
            }
        }

        let (fitm, fits) = norm::fit_rd_normal(&gstat_rd0, &gstat_rd_all, ctx.log);
        if gstat_rd0.is_empty() && gstat_rd_all.is_empty() {
            return Err(crate::Error::SnpInput(
                "ValueError: zero-size array to reduction operation minimum which has no identity"
                    .into(),
            ));
        }
        if fitm > 0. || fits > 0. {
            io::write_rd_level(&file, bin_size, opts.use_gc, opts.rd_mask, fitm, fits)?;
        }
        (ctx.log)(
            "root",
            "INFO",
            &format!("Detecting event type for {} events!", gstat_rd.len()),
        );

        validate_models(opts, gstat_rd.len())?;
        let scored = if opts.selection.phase {
            models::score_phased(
                &gstat_rd,
                &gstat_error,
                &gstat_rc,
                &gstat_baf,
                &gstat_n,
                &gstat_event,
                fitm,
                opts.max_cn,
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
                opts.max_cn,
                opts.min_cell,
                opts.threshold,
                opts.event.kind(),
                bin_size,
            )
        };

        for call in scored {
            rows.push(format_call(&call, bin_size)?);
            calls_by_chrom
                .entry(call.event.chrom.clone())
                .or_default()
                .push(call);
        }

        for (chrom, chrom_calls) in calls_by_chrom {
            io::save_calls_baf(
                &file,
                &chrom,
                bin_size,
                opts.selection,
                opts.use_gc,
                opts.rd_mask,
                &chrom_calls,
            )?;
        }
        file.flush().map_err(super::map_h5)?;
    }
    Ok(())
}

fn format_call(call: &models::ScoredCall, bin_size: i64) -> Result<String> {
    let models = call
        .models
        .first_chunk::<2>()
        .ok_or_else(|| crate::Error::SnpInput("IndexError: list index out of range".into()))?;
    Ok(models::format_call_row(
        call.etype,
        &call.event,
        call.cnv,
        call.pval,
        call.lh_del,
        call.lh_loh,
        call.lh_dup,
        bin_size,
        call.bins,
        models,
    ))
}

#[allow(clippy::too_many_arguments)]
fn run_unphased_chrom(
    file: &File,
    resolution: &mut usize,
    chrom: &str,
    bin_size: i64,
    opts: &Options,
    min_count: usize,
    overlap_min: f64,
    rd: &[f64],
    qrd_p: &[f64],
    qrd_u: &[f64],
    rd_std: f64,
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
    ctx: &Context,
) -> Result<()> {
    let snp_lh = likelihood::load_rows(
        file,
        chrom,
        bin_size,
        opts.selection,
        opts.use_hom,
        *resolution,
        ctx.log,
    )?;
    // P0 carries the previous row width to the next chromosome and bin size.
    if let Some(row) = snp_lh.first() {
        *resolution = row.len();
    }
    let (c01, c10, c11) = io::read_snp_counts(file, chrom, bin_size, opts.selection)?;
    let bins = rd.len().min(snp_lh.len()).min(c01.len());
    let mut segments = Vec::new();
    let mut level = Vec::new();
    let mut likelihood = Vec::new();
    for i in 0..bins {
        let hets = c01[i] + c10[i];
        let mut count = hets;
        if opts.use_hom {
            count += c11[i];
        }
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
    let error = segment::bin_errors(&level, rd_std);
    let seg = segment::segment_unphased(level, error, likelihood, segments, overlap_min);
    (ctx.log)(
        "root",
        "INFO",
        &format!("Second stage. Number of segments: {}.", seg.adjacent_count),
    );

    collect_autosome_segments(
        chrom,
        bin_size,
        opts,
        rd,
        qrd_p,
        qrd_u,
        p_per_bin,
        gaps,
        &c01,
        &c10,
        &c11,
        opts.use_hom,
        false,
        &seg.segments,
        &seg.level,
        &seg.error,
        Some(&seg.likelihood),
        None,
        None,
        gstat_rd0,
        gstat_rd_all,
        gstat_rd,
        gstat_baf,
        gstat_error,
        gstat_lh,
        gstat_n,
        gstat_event,
    )?;

    io::write_segments_baf(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        false,
        &seg.segments,
    )?;
    io::write_call_baf(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        false,
        &seg.level,
        &seg.error,
    )?;
    io::write_snp_segments_baf(file, chrom, bin_size, opts.selection, false, &seg.segments)?;
    let flat: Vec<f32> = seg.likelihood.iter().flatten().map(|&v| v as f32).collect();
    let cols = seg.likelihood.first().map(|r| r.len()).unwrap_or(0);
    io::write_snp_call_baf(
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
    let (c01, c10, c11) = io::read_snp_counts(file, chrom, bin_size, opts.selection)?;
    let (r01, r10) = io::read_snp_reads_phased(file, chrom, bin_size, opts.selection)?;
    let bins = rd.len().min(c01.len()).min(r01.len());
    let mut segments = Vec::new();
    let mut level = Vec::new();
    let mut rcounts = Vec::new();
    for i in 0..bins {
        let hets = c01[i] + c10[i];
        let mut count = hets;
        if opts.use_hom {
            count += c11[i];
        }
        if count >= min_count as f64 && rd[i].is_finite() && (r10[i] + r01[i]) > 0. {
            segments.push(vec![i]);
            level.push(rd[i]);
            rcounts.push((r10[i] as u64, r01[i] as u64));
        }
    }
    if segments.len() < 5 {
        return Ok(());
    }
    let error = segment::bin_errors(&level, rd_std);
    let seg = segment::segment_phased(level, error, rcounts, segments, overlap_min, true);
    (ctx.log)(
        "root",
        "INFO",
        &format!("Second stage. Number of segments: {}.", seg.adjacent_count),
    );

    let mut unused_lh = Vec::new();
    collect_autosome_segments(
        chrom,
        bin_size,
        opts,
        rd,
        qrd_p,
        qrd_u,
        p_per_bin,
        gaps,
        &c01,
        &c10,
        &c11,
        opts.use_hom,
        true,
        &seg.segments,
        &seg.level,
        &seg.error,
        None,
        Some(&seg.rcounts),
        Some(gstat_rc),
        gstat_rd0,
        gstat_rd_all,
        gstat_rd,
        gstat_baf,
        gstat_error,
        &mut unused_lh,
        gstat_n,
        gstat_event,
    )?;

    io::write_segments_baf(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        true,
        &seg.segments,
    )?;
    io::write_call_baf(
        file,
        chrom,
        bin_size,
        opts.use_gc,
        opts.rd_mask,
        true,
        &seg.level,
        &seg.error,
    )?;
    io::write_snp_segments_baf(file, chrom, bin_size, opts.selection, true, &seg.segments)?;
    let flat: Vec<f32> = seg
        .rcounts
        .iter()
        .flat_map(|&(a, b)| [a as f32, b as f32])
        .collect();
    io::write_snp_call_baf(
        file,
        chrom,
        bin_size,
        opts.selection,
        true,
        &flat,
        seg.rcounts.len(),
        2,
    )?;
    {
        let mut flipped = seg.flipped_bins.clone();
        flipped.sort_unstable();
        io::write_flipped_bins(file, chrom, bin_size, opts.selection, &flipped)?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn collect_autosome_segments(
    chrom: &str,
    bin_size: i64,
    opts: &Options,
    rd: &[f64],
    qrd_p: &[f64],
    qrd_u: &[f64],
    p_per_bin: Option<&[f64]>,
    gaps: Option<&crate::calling::Gaps>,
    c01: &[f64],
    c10: &[f64],
    c11: &[f64],
    use_hom: bool,
    phased: bool,
    segments: &[Vec<usize>],
    level: &[f64],
    error: &[f64],
    likelihood: Option<&[Vec<f64>]>,
    rcounts: Option<&[(u64, u64)]>,
    mut gstat_rc: Option<&mut Vec<(u64, u64)>>,
    gstat_rd0: &mut Vec<f64>,
    gstat_rd_all: &mut Vec<f64>,
    gstat_rd: &mut Vec<f64>,
    gstat_baf: &mut Vec<f64>,
    gstat_error: &mut Vec<f64>,
    gstat_lh: &mut Vec<Vec<f64>>,
    gstat_n: &mut Vec<usize>,
    gstat_event: &mut Vec<models::SegmentEvent>,
) -> Result<()> {
    if genome::classify(None, chrom) != ChromosomeKind::Autosome {
        return Ok(());
    }
    for (i, seg) in segments.iter().enumerate() {
        if seg.len() <= 1 {
            continue;
        }
        let (baf_mean, baf_p) = if phased {
            let rc = rcounts.and_then(|r| r.get(i)).copied().unwrap_or((0, 0));
            if let Some(out) = gstat_rc.as_deref_mut() {
                out.push(rc);
            }
            models::SegmentEvent::baf_stats_phased(rc)
        } else {
            let lh = likelihood
                .and_then(|l| l.get(i))
                .map(|v| v.as_slice())
                .unwrap_or(&[]);
            if lh.is_empty() {
                continue;
            }
            models::SegmentEvent::baf_stats_unphased(lh)
        };
        let mut hets = 0u64;
        let mut homs = 0u64;
        for &bin in seg {
            gstat_rd_all.push(rd[bin]);
            if (if phased { baf_mean.abs() } else { baf_mean }) <= opts.threshold {
                gstat_rd0.push(rd[bin]);
            }
            hets += (c01[bin] + c10[bin]) as u64;
            homs += c11[bin] as u64;
            if use_hom {
                let _ = c11[bin];
            }
        }
        let (q0, _, _) = io::segment_q0(qrd_p, qrd_u, seg, hets, homs);
        let (p_n, p_ns) = gaps
            .map(|g| io::gc_fractions(g, bin_size, seg))
            .unwrap_or((-1., -1.));
        let p_p = p_per_bin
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
            .unwrap_or(-1.);
        gstat_rd.push(level[i]);
        gstat_error.push(error[i]);
        gstat_baf.push(baf_mean);
        if let Some(lh) = likelihood.and_then(|l| l.get(i)) {
            gstat_lh.push(lh.clone());
        }
        gstat_n.push(seg.len());
        gstat_event.push(io::build_event(
            chrom, bin_size, seg, i, baf_mean, baf_p, q0, p_n, p_ns, p_p, hets, homs,
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::math::segments_code;

    #[test]
    fn segments_code_max_separator() {
        let s = segments_code(&[vec![0, 1]]);
        assert_eq!(s.len(), 3);
        assert_eq!(s[2], u32::MAX);
    }
}
