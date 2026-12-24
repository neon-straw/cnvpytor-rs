//! Model grid and likelihood vectors for subclone grouping (`root.py` `call_subclones`).

use super::super::super::baf::sum;
use super::super::math::{likelihood_of_baf, likelihood_overlap, normal_pdf};

const PLOIDY: f64 = 2.0;
const NORMAL_AREA: f64 = 1e10;
const FAST_DIST_EPS: f64 = 1e-300;

pub type ModelId = (usize, usize);

/// Unphased CN models excluding `(1, 1)`, CN descending (`max_cn`..=0).
pub fn model_list(max_cn: usize) -> Vec<ModelId> {
    let mut models = Vec::new();
    for cn in (0..=max_cn).rev() {
        for h1 in 0..=(cn / 2) {
            let h2 = cn - h1;
            if h1 != 1 || h2 != 1 {
                models.push((h1, h2));
            }
        }
    }
    models
}

/// `int(101 * (1 - mincf))` grid points, minimum 1.
pub fn cell_fraction_grid(min_cell_fraction: f64) -> crate::Result<Vec<f64>> {
    let points = super::super::sample_count(min_cell_fraction, 101.)?;
    if points == 1 {
        return Ok(vec![min_cell_fraction]);
    }
    let step = (1. - min_cell_fraction) / (points - 1) as f64;
    let mut grid: Vec<_> = (0..points)
        .map(|i| min_cell_fraction + step * i as f64)
        .collect();
    grid[points - 1] = 1.;
    Ok(grid)
}

/// Per-model likelihood vectors (rows) for one call; normalized if sum > 0.
pub fn model_likelihood_matrix(
    lh: &[f64],
    level: f64,
    error: f64,
    mean: f64,
    x: &[f64],
    models: &[ModelId],
) -> Vec<Vec<f64>> {
    let mut rows = Vec::with_capacity(models.len());
    for &(h1, h2) in models {
        let cn = h1 + h2;
        let weight = 2_f64.powf(-(PLOIDY - cn as f64).abs());
        let mrd: Vec<f64> = x
            .iter()
            .map(|&xv| (1. - xv) * PLOIDY / 2. + xv * cn as f64 / 2.)
            .collect();
        let mbaf: Vec<f64> = if cn > 0 {
            x.iter()
                .map(|&xv| {
                    0.5 - ((1. - xv) * PLOIDY / 2. + xv * h1 as f64)
                        / (PLOIDY - PLOIDY * xv + (h1 + h2) as f64 * xv)
                })
                .collect()
        } else {
            vec![0.0; x.len()]
        };
        let mut row = Vec::with_capacity(x.len());
        for (xi, &mrdv) in mrd.iter().enumerate() {
            let baf_like = likelihood_of_baf(lh, 0.5 + mbaf[xi]);
            let rd_like = normal_pdf(mrdv * mean, NORMAL_AREA, level, error);
            row.push(weight * rd_like * baf_like);
        }
        rows.push(row);
    }
    let total = sum(&rows.iter().flatten().copied().collect::<Vec<_>>());
    if total > 0. {
        for row in &mut rows {
            for v in row {
                *v /= total;
            }
        }
    }
    rows
}

/// P0 `fast_distance2` marginal overlap between two calls.
pub fn fast_distance2(m1: &[f64], m2: &[f64]) -> f64 {
    let maxl = likelihood_overlap(m1, m2);
    if maxl > FAST_DIST_EPS {
        (1. + 1. / maxl).ln()
    } else {
        f64::NAN
    }
}

/// Sum each model row along cell-fraction axis (cluster marginal).
pub fn marginalize(m: &[Vec<f64>]) -> Vec<f64> {
    if m.is_empty() {
        return Vec::new();
    }
    let len = m[0].len();
    let mut out = vec![0.0; len];
    for row in m {
        for (acc, &v) in out.iter_mut().zip(row) {
            *acc += v;
        }
    }
    out
}

/// Multiply marginals in call order, renormalizing after each factor when sum > 0.
pub fn combine_cluster_marginals(marginals: &[Vec<f64>]) -> Vec<f64> {
    if marginals.is_empty() {
        return Vec::new();
    }
    let len = marginals[0].len();
    let mut tlh = vec![1.0; len];
    for m in marginals {
        for (t, &v) in tlh.iter_mut().zip(m) {
            *t *= v;
        }
        let s = sum(&tlh);
        if s > 0. {
            for t in &mut tlh {
                *t /= s;
            }
        }
    }
    tlh
}

/// First `argmax` cell fraction (numpy tie order).
pub fn argmax_first(v: &[f64]) -> usize {
    let mut best = 0usize;
    let mut maxv = f64::NEG_INFINITY;
    for (i, &x) in v.iter().enumerate() {
        if x > maxv {
            maxv = x;
            best = i;
        }
    }
    best
}

/// Pick best model index for a call against cluster marginal; ties keep lowest index.
pub fn best_model_index(call: &[Vec<f64>], cluster: &[f64]) -> Option<usize> {
    let mut maxl = -1.0;
    let mut maxi = None;
    for (i, row) in call.iter().enumerate() {
        let ml = likelihood_overlap(row, cluster);
        if ml > maxl {
            maxl = ml;
            maxi = Some(i);
        }
    }
    maxi
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn model_list_skips_diploid_heterozygous() {
        let m = model_list(2);
        assert!(!m.contains(&(1, 1)));
        assert!(m.contains(&(0, 2)));
    }

    #[test]
    fn cell_fraction_points_subclones_formula() {
        let x = cell_fraction_grid(0.0).unwrap();
        assert_eq!(cell_fraction_grid(0.99).unwrap(), [0.99]);
        assert!(cell_fraction_grid(1.25).is_err());
        assert_eq!(x.len(), 101);
        assert!((x[0]).abs() < 1e-15);
        assert!((x[100] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn fast_distance2_monotonic_with_overlap() {
        let a = vec![vec![0.6, 0.4], vec![0.2, 0.8]];
        let b = vec![vec![0.5, 0.5], vec![0.5, 0.5]];
        let d = fast_distance2(&marginalize(&a), &marginalize(&b));
        assert!(d.is_finite());
        assert!(d > 0.);
    }

    #[test]
    fn combine_marginals_renormalizes_each_step() {
        let m1 = vec![0.5, 0.5];
        let m2 = vec![0.25, 0.75];
        let out = combine_cluster_marginals(&[m1, m2]);
        let s: f64 = out.iter().sum();
        assert!((s - 1.0).abs() < 1e-12);
    }

    #[test]
    fn best_model_index_prefers_first_tie() {
        let call = vec![vec![0.5, 0.5], vec![0.5, 0.5]];
        let cluster = [0.5, 0.5];
        assert_eq!(best_model_index(&call, &cluster), Some(0));
    }
}
