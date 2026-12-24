//! GC and AT window percentages and RD normalization (P0 utils.py, lines 66 and 672).
use crate::{Error, Result};

pub const CATEGORIES: usize = 101;

#[test]
fn zero_depth_group_has_no_rows_and_neutral_factors() {
    accumulate(&mut [], 1, &[0.], &[50.]).unwrap();
    assert_eq!(
        correction(&[], 0., 0., 1, false).unwrap(),
        vec![1.; CATEGORIES]
    );
}

/// Decode packed GC and missing-base counts, preserving the extra padded window.
pub fn percentages(packed: &[u8], ratio: usize) -> Result<Vec<f64>> {
    if !packed.len().is_multiple_of(2) || ratio == 0 {
        return Err(Error::Format("invalid GC/AT data or window ratio".into()));
    }
    let (gc, missing) = packed.split_at(packed.len() / 2);
    let mut out = Vec::with_capacity(gc.len() / ratio + 1);
    for (gs, ns) in gc.chunks(ratio).zip(missing.chunks(ratio)) {
        let (mut g, mut a) = (0., 0.);
        for (&x, &y) in gs.iter().zip(ns) {
            g += f64::from(x);
            a += f64::from(100u8.wrapping_sub(x).wrapping_sub(y));
        }
        out.push(100. * g / (a + g + 1e-10));
    }
    if ratio > 1 && gc.len().is_multiple_of(ratio) {
        out.push(0.);
    }
    Ok(out)
}

/// Add a chromosome to a row-major numpy.histogram2d table.
pub fn accumulate(table: &mut [f64], width: usize, depth: &[f64], gc: &[f64]) -> Result<()> {
    if width == 0 || !table.len().is_multiple_of(CATEGORIES) || depth.len() != gc.len() {
        return Err(Error::Format(
            "inconsistent RD/GC histogram dimensions".into(),
        ));
    }
    let bins = table.len() / CATEGORIES;
    if bins == 0 {
        return Ok(());
    }
    let limit = bins as f64 * width as f64;
    for (&x, &y) in depth.iter().zip(gc) {
        if (0.0..=limit).contains(&x) && (0.0..=101.).contains(&y) {
            // np.histogram2d includes the final right edge in the last bin.
            let row = (x as usize / width).min(bins - 1);
            table[row * CATEGORIES + (y as usize).min(100)] += 1.;
        }
    }
    Ok(())
}

// NumPy pairwise sum for the contiguous 101-element normalization vector.
// Strided column sums below use left-to-right accumulation.
fn sum101(v: &[f64; CATEGORIES]) -> f64 {
    let mut lanes = [0.; 8];
    for chunk in v.as_chunks::<8>().0 {
        for (a, &x) in lanes.iter_mut().zip(chunk) {
            *a += x;
        }
    }
    let [a, b, c, d, e, f, g, h] = lanes;
    let sum = ((a + b) + (c + d)) + ((e + f) + (g + h));
    v[96..].iter().fold(sum, |s, x| s + x)
}

pub fn correction(
    table: &[f64],
    mean: f64,
    sigma: f64,
    width: usize,
    trim: bool,
) -> Result<Vec<f64>> {
    if width == 0 || !table.len().is_multiple_of(CATEGORIES) {
        return Err(Error::Format("invalid RD/GC histogram dimensions".into()));
    }
    let w = width as f64;
    let (start, stop) = if trim {
        ((0.75 * mean / w) as usize, (1.25 * mean / w) as usize)
    } else {
        (1, ((2. * mean).max(mean + 5. * sigma) / w) as usize)
    };
    let mut totals = [0.; CATEGORIES];
    let mut weighted = [0.; CATEGORIES];
    for (i, row) in table
        .as_chunks::<CATEGORIES>()
        .0
        .iter()
        .enumerate()
        .take(stop)
        .skip(start)
    {
        for (j, &v) in row.iter().enumerate() {
            totals[j] += v;
            weighted[j] += i as f64 * w * v;
        }
    }
    let means: [f64; CATEGORIES] = std::array::from_fn(|i| {
        if totals[i] == 0. {
            1.
        } else {
            weighted[i] / totals[i]
        }
    });
    let products = std::array::from_fn(|i| means[i] * totals[i]);
    let norm = sum101(&products) / sum101(&totals);
    Ok((0..CATEGORIES)
        .map(|i| if totals[i] == 0. { 1. } else { means[i] / norm })
        .collect())
}

pub fn correct(depth: &[f64], gc: &[f64], factors: &[f64]) -> Result<Vec<f64>> {
    if factors.len() != CATEGORIES || gc.len() != depth.len() {
        return Err(Error::Format("inconsistent correction dimensions".into()));
    }
    depth
        .iter()
        .zip(gc)
        .map(|(&x, &y)| {
            if !(0.0..101.0).contains(&y) {
                return Err(Error::Format("invalid GC percentage".into()));
            }
            Ok(x / factors[y as usize])
        })
        .collect()
}
