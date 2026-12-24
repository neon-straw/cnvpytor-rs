//! Grouped RD histograms and Gaussian stats (`root.py` `rd_stat` and `calculate_histograms`,
//! uncorrected paths only: lines 114–227 and 828–991 without GC correction).

pub mod fit;

use crate::genome::ChromosomeKind;

use fit::fit_normal;

/// `-stat` vs `-his BIN` aggregation mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    Stat,
    His(i64),
}

/// Per-chromosome binned RD used as histogram input.
#[derive(Debug, Clone, Copy)]
pub struct Depth<'a> {
    pub kind: ChromosomeKind,
    pub parity: &'a [f64],
    pub unique: &'a [f64],
}

/// Group-level parity / unique distributions and six-element `RD stat` vector.
#[derive(Debug, Clone, PartialEq)]
pub struct Group {
    pub kind: ChromosomeKind,
    pub stat: [f64; 6],
    pub parity: Vec<f64>,
    pub unique: Vec<f64>,
}

/// Mean of finite values; empty input yields `0.0` (unused on pinned fixtures).
fn mean(values: &[f64]) -> f64 {
    let mut sum = 0.0;
    let mut n = 0usize;
    for &v in values {
        if v.is_finite() {
            sum += v;
            n += 1;
        }
    }
    if n == 0 { 0.0 } else { sum / n as f64 }
}

/// `int(max(int(10 * mean(rd_u) + 1), int(10 * mean(rd_p) + 1)))` from pinned `root.py`.
pub fn per_chromosome_max_bin(parity: &[f64], unique: &[f64]) -> i64 {
    let from_p = (10.0 * mean(parity) + 1.0) as i64;
    let from_u = (10.0 * mean(unique) + 1.0) as i64;
    from_p.max(from_u)
}

/// `int(max(map(lambda x: 5 * x[1] + 5 * x[2], ...)))` on per-chromosome parity fits.
pub fn group_max_bin_from_fits(fits: &[(f64, f64)]) -> i64 {
    fits.iter()
        .map(|&(m, s)| (5.0 * m + 5.0 * s) as i64)
        .max()
        .unwrap_or(0)
}

/// NumPy `histogram` with monotonic integer edges: half-open bins, last bin includes the right edge.
pub fn numpy_histogram(values: &[f64], edges: &[i64]) -> Vec<f64> {
    let n_bins = edges.len().saturating_sub(1);
    let mut hist = vec![0.0; n_bins];
    if n_bins == 0 {
        return hist;
    }
    let left = edges[0] as f64;
    let right = edges[n_bins] as f64;
    for &v in values {
        if !v.is_finite() || v < left || v > right {
            continue;
        }
        if v == right {
            hist[n_bins - 1] += 1.0;
            continue;
        }
        let i = edges.partition_point(|&edge| edge as f64 <= v) - 1;
        hist[i] += 1.0;
    }
    hist
}

fn accumulate(into: &mut [f64], from: &[f64]) {
    debug_assert_eq!(into.len(), from.len());
    for (slot, &value) in into.iter_mut().zip(from) {
        *slot += value;
    }
}

/// P0 uses unit-width bins for native RD except for the mitochondrial group.
fn layout(maximum: i64, target: Option<i64>) -> (i64, i64, Vec<i64>) {
    let maximum = maximum.max(target.unwrap_or(0));
    let width = target.map_or(1, |n| maximum / n);
    (
        maximum,
        width,
        (0..=maximum / width).map(|index| index * width).collect(),
    )
}

pub fn chromosome_fits(depth: Depth<'_>, mode: Mode) -> [fit::Fit; 2] {
    let max = per_chromosome_max_bin(depth.parity, depth.unique);
    let (_, _, edges) = layout(max, matches!(mode, Mode::His(_)).then_some(10_000));
    [depth.parity, depth.unique].map(|values| fit_bins(&edges, &numpy_histogram(values, &edges)))
}

fn fit_bins(edges: &[i64], counts: &[f64]) -> fit::Fit {
    let pairs: Vec<_> = edges
        .iter()
        .zip(counts)
        .skip(1)
        .map(|(&x, &y)| (x as f64, y))
        .collect();
    fit_normal(&pairs, 0)
}

/// Reuse the uncorrected RD bin layout for the second fit.
pub fn refit(stat: &[f64; 6], values: &[f64]) -> (Vec<f64>, [f64; 6]) {
    let edges: Vec<_> = (0..=stat[2] as i64).map(|i| i * stat[1] as i64).collect();
    let counts = numpy_histogram(values, &edges);
    let mut corrected = *stat;
    corrected[3..].copy_from_slice(&fit_bins(&edges, &counts).result);
    (counts, corrected)
}

pub fn histograms(mode: Mode, depths: &[Depth<'_>]) -> Vec<Group> {
    let fits: Vec<_> = depths
        .iter()
        .map(|&depth| chromosome_fits(depth, mode))
        .collect();
    groups_from_fits(mode, depths, &fits)
}

pub fn groups_from_fits(mode: Mode, depths: &[Depth<'_>], fits: &[[fit::Fit; 2]]) -> Vec<Group> {
    use ChromosomeKind::{Autosome, Mitochondrial, Sex};
    assert_eq!(depths.len(), fits.len());
    let mut groups = Vec::new();
    for kind in [Autosome, Sex, Mitochondrial] {
        if kind == Mitochondrial && matches!(mode,Mode::His(size) if size>1000) {
            continue;
        }
        let moments: Vec<_> = depths
            .iter()
            .zip(fits)
            .filter(|(d, _)| d.kind == kind)
            .map(|(_, fit)| (fit[0].result[1], fit[0].result[2]))
            .collect();
        if moments.is_empty() {
            continue;
        }
        let target = match mode {
            Mode::His(_) => Some(1000),
            Mode::Stat if kind == Mitochondrial => Some(100),
            Mode::Stat => None,
        };
        let (max, width, edges) = layout(group_max_bin_from_fits(&moments), target);
        let n = edges.len() - 1;
        let mut parity = vec![0.; n];
        let mut unique = vec![0.; n];
        for d in depths.iter().filter(|d| d.kind == kind) {
            accumulate(&mut parity, &numpy_histogram(d.parity, &edges));
            accumulate(&mut unique, &numpy_histogram(d.unique, &edges));
        }
        let [area, mean, sigma] = fit_bins(&edges, &parity).result;
        groups.push(Group {
            kind,
            stat: [max as f64, width as f64, n as f64, area, mean, sigma],
            parity,
            unique,
        });
    }
    groups
}
