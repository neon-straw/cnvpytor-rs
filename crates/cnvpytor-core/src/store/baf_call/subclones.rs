//! P0 `Root.call_subclones` grouping over combined `calls_2d`.

mod cluster;
mod model;

use std::collections::HashSet;

use hdf5::File;

use crate::genome;
use crate::{Error, Result};

use super::super::reference::Resources;
use super::super::snp::Context;
use super::Options;
use super::io;

use cluster::{fcluster_distance, linkage_complete, prepare_distances, squareform_condensed};
use model::{
    ModelId, argmax_first, best_model_index, cell_fraction_grid, combine_cluster_marginals,
    fast_distance2, marginalize, model_likelihood_matrix, model_list,
};

const PLOIDY: f64 = 2.0;
const MAX_CALLS: usize = 1000;

/// Pinned `Root.call_subclones` — appends five-field TSV rows (no header).
pub fn call(ctx: &Context<'_>, bins: &[i64], opts: &Options, rows: &mut Vec<String>) -> Result<()> {
    let resources = Resources::open(ctx.root, ctx.data)?;
    let file = File::open_rw(ctx.root).map_err(super::super::map_h5)?;
    let rd_names = io::rd_chromosomes(&file)?;
    let gc_ok = chrom_mask_set(&resources, &rd_names, "_gc", opts.use_gc)?;
    let mask_ok = chrom_mask_set(&resources, &rd_names, "_mask", opts.rd_mask)?;

    let mut warned = false;
    for &bin_size in bins {
        if !process_bin_size(
            &file,
            &rd_names,
            &gc_ok,
            &mask_ok,
            bin_size,
            ctx.chroms,
            opts,
            ctx.log,
            rows,
            &mut warned,
        )? {
            break;
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn process_bin_size(
    file: &File,
    rd_names: &[String],
    gc_ok: &HashSet<String>,
    mask_ok: &HashSet<String>,
    bin_size: i64,
    chroms: &[String],
    opts: &Options,
    log: fn(&str, &str, &str),
    rows: &mut Vec<String>,
    warned: &mut bool,
) -> Result<bool> {
    let mut unphased = opts.selection;
    unphased.phase = false;
    let (mean, _stdev) = super::super::analysis::rd_normal_level(file, bin_size, opts.use_gc)?;
    let mean = mean / (PLOIDY / 2.0);

    let mut all_calls: Vec<CallRow> = Vec::new();
    let mut baf0_lh = Vec::new();

    for chrom in rd_names {
        if !chroms.is_empty() && !chroms.iter().any(|c| c == chrom) {
            continue;
        }
        if opts.use_gc && !gc_ok.contains(chrom) {
            continue;
        }
        if opts.rd_mask && !mask_ok.contains(chrom) {
            continue;
        }
        if !io::snp_likelihood_2d_exists(file, chrom, bin_size, unphased) {
            continue;
        }

        let stored = io::read_calls_2d(file, chrom, bin_size, unphased, opts.use_gc, opts.rd_mask)?;
        if stored.is_empty() {
            continue;
        }

        let rd = super::suffix::rd_suffix(opts.use_gc, opts.rd_mask);
        let seg_key = format!("his_rd_p_{chrom}_{bin_size}_partition{rd}_mosaic_segments_2d");
        let seg_raw = file
            .dataset(&seg_key)
            .and_then(|d| d.read_raw::<u32>())
            .map_err(super::super::map_h5)?;
        let segments = io::segments_decode(&seg_raw);

        let call_key = format!("his_rd_p_{chrom}_{bin_size}_partition{rd}_mosaic_call_2d");
        let Some((rd_rows, rd_cols, rd_flat)) = io::read_f32_matrix_rows(file, &call_key)? else {
            continue;
        };
        if rd_rows != 2 {
            return Err(Error::SnpInput(if rd_rows < 2 {
                format!("ValueError: not enough values to unpack (expected 2, got {rd_rows})")
            } else {
                "ValueError: too many values to unpack (expected 2)".into()
            }));
        }
        let (level, error) = rd_flat.split_at(rd_cols);

        let lh_key = format!(
            "snp_likelihood_{chrom}_{bin_size}{}_call_2d",
            super::suffix::snp_suffix(unphased)
        );
        let Some((lh_rows, lh_cols, lh_flat)) = io::read_f32_matrix_rows(file, &lh_key)? else {
            continue;
        };

        for call in stored {
            let seg = call.segment;
            if seg >= segments.len() {
                return Err(Error::SnpInput(
                    "IndexError: list index out of range".into(),
                ));
            }
            for len in [level.len(), error.len(), lh_rows] {
                if seg >= len {
                    return Err(Error::SnpInput(format!(
                        "IndexError: index {seg} is out of bounds for axis 0 with size {len}"
                    )));
                }
            }
            let lh = &lh_flat[seg * lh_cols..(seg + 1) * lh_cols];

            if call.bins > 4 && (call.baf >= opts.threshold || call.baf <= -opts.threshold) {
                all_calls.push(CallRow {
                    chrom: chrom.clone(),
                    start: call.start,
                    end: call.end,
                    level: f64::from(level[seg]),
                    error: f64::from(error[seg]),
                    lh: lh.iter().map(|&v| f64::from(v)).collect(),
                    model_lh: Vec::new(),
                    out_h1: 0,
                    out_h2: 0,
                    out_cf: 0.,
                });
            }

            if call.baf.abs() < opts.threshold && update_baf0(&mut baf0_lh, lh)? && !*warned {
                eprintln!(
                    "cnvpytor/root.py:4591: RuntimeWarning: invalid value encountered in divide\n  baf0_lh /= np.sum(baf0_lh)"
                );
                *warned = true;
            }
        }
    }

    log(
        "root",
        "INFO",
        &format!("Calling subclones for {} calls", all_calls.len()),
    );
    if all_calls.len() > MAX_CALLS {
        log("root", "INFO", "Too many calls!");
        return Ok(false);
    }
    let x = cell_fraction_grid(opts.min_cell)?;
    if all_calls.is_empty() {
        return Err(Error::SnpInput(
            "ValueError: zero-size array to reduction operation fmax which has no identity".into(),
        ));
    }
    if all_calls.len() == 1 {
        return Err(Error::SnpInput(
            "ValueError: The number of observations cannot be determined on an empty distance matrix.".into(),
        ));
    }

    if opts.negative_max_cn {
        return Err(Error::SnpInput(
            "IndexError: list index out of range".into(),
        ));
    }
    let models = model_list(opts.max_cn);
    for call in &mut all_calls {
        call.model_lh =
            model_likelihood_matrix(&call.lh, call.level, call.error, mean, &x, &models);
    }

    let n = all_calls.len();
    let profiles: Vec<_> = all_calls.iter().map(|c| marginalize(&c.model_lh)).collect();
    let mut dist = vec![0.0; n * n];
    for i in 0..n {
        for j in i + 1..n {
            let distance = fast_distance2(&profiles[i], &profiles[j]);
            dist[i * n + j] = distance;
            dist[j * n + i] = distance;
        }
    }
    let dist = prepare_distances(dist, n);
    let z = linkage_complete(&squareform_condensed(&dist, n), n);
    let t = z.last().map(|r| r[2] * 0.66).unwrap_or(0.0);
    let cids = fcluster_distance(&z, n, t);
    let nc = *cids.iter().max().unwrap_or(&1);

    let mut cl_calls: Vec<Vec<usize>> = vec![Vec::new(); nc];
    for (idx, &cid) in cids.iter().enumerate() {
        cl_calls[cid - 1].push(idx);
    }

    for members in &cl_calls {
        let marginals: Vec<Vec<f64>> = members.iter().map(|&i| profiles[i].clone()).collect();
        let tlh = combine_cluster_marginals(&marginals);
        let cf = x[argmax_first(&tlh)];
        for &idx in members {
            let (h1, h2) = pick_subclone_model(&all_calls[idx].model_lh, &tlh, &models);
            all_calls[idx].out_h1 = h1;
            all_calls[idx].out_h2 = h2;
            all_calls[idx].out_cf = cf;
        }
    }

    for (cid, members) in cl_calls.iter().enumerate() {
        for &idx in members {
            rows.push(format_row(cid, &all_calls[idx]));
        }
    }
    Ok(true)
}

struct CallRow {
    chrom: String,
    start: i64,
    end: i64,
    level: f64,
    error: f64,
    lh: Vec<f64>,
    model_lh: Vec<Vec<f64>>,
    out_h1: usize,
    out_h2: usize,
    out_cf: f64,
}

// P0 retains a float32 product for low-BAF calls. Its only visible effect
// is the NumPy warning when the likelihoods have no common support.
fn update_baf0(product: &mut Vec<f32>, lh: &[f32]) -> Result<bool> {
    if product.is_empty() {
        product.resize(lh.len(), 1.);
    }
    if product.len() != lh.len() {
        return Err(Error::Format("inconsistent likelihood resolutions".into()));
    }
    for (acc, &x) in product.iter_mut().zip(lh) {
        *acc *= x;
    }
    let sum: f32 = product.iter().sum();
    for v in product {
        *v /= sum;
    }
    Ok(sum == 0.)
}

fn pick_subclone_model(model_lh: &[Vec<f64>], tlh: &[f64], models: &[ModelId]) -> (usize, usize) {
    if let Some(i) = best_model_index(model_lh, tlh) {
        models[i]
    } else {
        (0, 0)
    }
}

fn format_row(cid: usize, c: &CallRow) -> String {
    let mut reg = format!("{}:{}-{}", c.chrom, c.start, c.end);
    if reg.len() < 25 {
        reg.push_str(&" ".repeat(25 - reg.len()));
    }
    format!(
        "{cid}\t{reg}\t{h1:2}\t{h2:2}\t{cf:.3}",
        h1 = c.out_h1,
        h2 = c.out_h2,
        cf = c.out_cf,
    )
}

fn chrom_mask_set(
    resources: &Resources,
    rd_names: &[String],
    suffix: &str,
    active: bool,
) -> Result<HashSet<String>> {
    if !active {
        return Ok(rd_names.iter().cloned().collect());
    }
    let resource = if suffix == "_gc" {
        &resources.gc
    } else {
        &resources.mask
    };
    Ok(
        super::super::analysis::list_suffix_members(resource, suffix)?
            .into_iter()
            .filter_map(|label| genome::rd_chromosome_name(rd_names, &label).map(str::to_string))
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::CallRow;
    use super::cluster::{
        fcluster_distance, linkage_complete, prepare_distances, squareform_condensed,
    };
    use super::format_row;
    use super::model::{cell_fraction_grid, fast_distance2, marginalize, model_list};

    #[test]
    fn format_row_padding_and_fields() {
        let c = CallRow {
            chrom: "chr2".into(),
            start: 10,
            end: 20,
            level: 1.,
            error: 0.1,
            lh: vec![],
            model_lh: vec![],
            out_h1: 0,
            out_h2: 3,
            out_cf: 0.25,
        };
        let line = format_row(1, &c);
        let parts: Vec<_> = line.split('\t').collect();
        assert_eq!(parts[0], "1");
        assert_eq!(parts.len(), 5);
        assert!(parts[1].starts_with("chr2:10-20"));
        assert!(parts[1].len() >= 25);
    }

    #[test]
    fn linkage_and_fcluster_two_groups() {
        let full = vec![0., 0.1, 5., 0.1, 0., 5., 5., 5., 0.];
        let n = 3;
        let condensed = squareform_condensed(&prepare_distances(full, n), n);
        let z: Vec<super::cluster::LinkRow> = linkage_complete(&condensed, n);
        let t = z.last().unwrap()[2] * 0.66;
        let labels = fcluster_distance(&z, n, t);
        assert_eq!(labels[0], labels[1]);
        assert_ne!(labels[0], labels[2]);
    }

    #[test]
    fn model_list_cn_descending() {
        let m = model_list(2);
        assert_eq!(m.first().copied(), Some((0, 2)));
    }

    #[test]
    fn fast_distance2_finite_for_overlap() {
        let a = vec![vec![0.6, 0.4], vec![0.2, 0.8]];
        let b = vec![vec![0.5, 0.5], vec![0.5, 0.5]];
        assert!(fast_distance2(&marginalize(&a), &marginalize(&b)).is_finite());
    }

    #[test]
    fn cell_fraction_grid_matches_subclones_formula() {
        assert_eq!(cell_fraction_grid(0.0).unwrap().len(), 101);
        assert_eq!(cell_fraction_grid(1.0).unwrap().len(), 1);
    }
}
