//! Mean-shift RD partition, matching CNVpytor 1.3.2 Root.partition.
use statrs::distribution::{ContinuousCDF, StudentsT};

const BANDS: [usize; 23] = [
    2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48, 56, 64, 80, 96, 112, 128,
];

// Contiguous NumPy reduction. Both the split points and lane order
// matter when adjacent levels fall on opposite sides of a boundary.
fn sum<T>(xs: &[T]) -> T
where
    T: Copy + From<f32> + std::ops::Add<Output = T> + std::ops::AddAssign,
{
    if xs.len() < 8 {
        return xs.iter().fold(T::from(-0.), |s, &x| s + x);
    }
    if xs.len() > 128 {
        let mid = xs.len() / 16 * 8;
        return sum(&xs[..mid]) + sum(&xs[mid..]);
    }
    let (blocks, rest) = xs.as_chunks::<8>();
    let mut lanes = blocks[0];
    for block in &blocks[1..] {
        for (acc, v) in lanes.iter_mut().zip(block) {
            *acc += *v;
        }
    }
    let [a, b, c, d, e, f, g, h] = lanes;
    let total = ((a + b) + (c + d)) + ((e + f) + (g + h));
    rest.iter().fold(total, |s, &x| s + x)
}

pub(crate) fn mean(xs: &[f64]) -> f64 {
    // NumPy 2.5.5 reduces the entire contiguous slice with a pairwise tree.
    sum(xs) / xs.len() as f64
}

pub(crate) fn mean32(xs: &[f32]) -> f32 {
    sum(xs) / xs.len() as f32
}

struct Segment {
    avg: f64,
    sd: f64,
    n: f64,
}

impl Segment {
    fn new(xs: &[f64]) -> Self {
        let avg = mean(xs);
        let squared: Vec<_> = xs.iter().map(|x| (x - avg).powi(2)).collect();
        let sd = mean(&squared).sqrt();
        // Both P0 t tests substitute 1 for a zero standard deviation.
        Self {
            avg,
            sd: if sd == 0. { 1. } else { sd },
            n: xs.len() as f64,
        }
    }

    fn p_one(&self, center: f64) -> f64 {
        tail((center - self.avg) / self.sd * self.n.sqrt(), self.n - 1.)
    }

    fn p_two(&self, other: &Self) -> f64 {
        let v = self.sd.powi(2) / self.n + other.sd.powi(2) / other.n;
        let df = v.powi(2) * (self.n - 1.) * (other.n - 1.)
            / (self.sd.powi(4) * (other.n - 1.) / self.n.powi(2)
                + other.sd.powi(4) * (self.n - 1.) / other.n.powi(2));
        tail((self.avg - other.avg) / v.sqrt(), (df + 0.5).floor())
    }
}

pub(crate) fn tail(t: f64, df: f64) -> f64 {
    if t.is_nan() || !df.is_finite() || df <= 0. {
        return f64::NAN;
    }
    // Preserve P0's 1 - CDF rounding, including tails rounding to zero.
    if df == 1. {
        // I_z(1/2, 1/2)/2 = asin(sqrt(z))/pi. Use the same beta
        // argument and complement as stdtr to retain its final rounding.
        let x = t * t;
        let z = if x < 0.5 {
            1. - x / (1. + x)
        } else {
            1. / (1. + x)
        };
        return 1. - (1. - z.sqrt().asin() / std::f64::consts::PI);
    }
    if df == 2. {
        // The regularized beta I_z(1,1/2) is 1-sqrt(1-z).
        // Evaluate the complement via log/expm1, preserving SciPy's
        // choice of the small beta argument and the final subtraction.
        let x = t * t;
        let log_complement = if x < 1. {
            (x / (2. + x)).ln()
        } else {
            (-2. / (2. + x)).ln_1p()
        };
        let p = -0.5 * (0.5 * log_complement).exp_m1();
        return 1. - (1. - p);
    }
    let distribution = StudentsT::new(0., 1., df).expect("finite positive degrees of freedom");
    1. - distribution.cdf(t.abs())
}

struct Model {
    center: f64,
    sigma: f64,
    bin: f64,
}

// After each shift, whole segments share a depth. Within one direction
// only a change of neighbor depth requires a new exponential.
fn neighbor_affinity(center: f64, inv: f64) -> impl FnMut(f64) -> f64 {
    let mut last = f64::NAN;
    let mut value = 0.;
    move |depth| {
        if depth != last {
            last = depth;
            value = crate::numpy_exp::exp(-0.5 * (center - depth).powi(2) * inv);
        }
        value
    }
}

impl Model {
    fn shift(&self, active: &mut [f64], band: usize, fixed: &[usize]) {
        if active.is_empty() {
            return;
        }
        let variance = self.sigma.powi(2);
        let weights: Vec<_> = (1..=3 * band)
            .take_while(|&k| k < active.len())
            .map(|k| k as f64 * crate::numpy_exp::exp(-0.5 * (k * k) as f64 / (band * band) as f64))
            .collect();
        let mut grad = vec![0.; active.len()];
        let mut ends = Vec::new();
        for _ in 0..3 {
            for (i, &x) in active.iter().enumerate() {
                let inv = if x >= self.center / 4. {
                    self.center / variance / x
                } else {
                    4. / variance
                };
                let mut right_affinity = neighbor_affinity(x, inv);
                let mut left_affinity = neighbor_affinity(x, inv);
                let mut g = 0.;
                for (j, &w) in weights.iter().enumerate() {
                    let k = j + 1;
                    let right = if i + k < active.len() {
                        right_affinity(active[i + k])
                    } else {
                        0.
                    };
                    let left = if i >= k {
                        left_affinity(active[i - k])
                    } else {
                        0.
                    };
                    g += w * (right - left);
                }
                grad[i] = g;
            }
            ends.clear();
            ends.extend_from_slice(fixed);
            ends.extend(
                grad.windows(2)
                    .enumerate()
                    .filter_map(|(i, w)| (w[0] < 0. && w[1] >= 0.).then_some(i + 1)),
            );
            ends.push(active.len());
            ends.sort_unstable();
            ends.dedup();
            let mut start = 0;
            for &end in &ends {
                let block = &mut active[start..end];
                block.fill(mean(block));
                start = end;
            }
        }
    }

    fn significant(&self, left: &[f64], mid: &[f64], right: &[f64]) -> bool {
        if mid.len() <= 1 {
            return false;
        }
        let segment = Segment::new(mid);
        let short = mid.len().min(left.len()).min(right.len()) <= 15;
        for neighbor in [left, right] {
            if short {
                let limit = 1.8 * (neighbor[0] / self.center).sqrt() * self.sigma;
                if (neighbor[0] - mid[0]).abs() < limit {
                    return false;
                }
            } else {
                let limit = 0.01 / 2.9e9 * self.bin * (mid.len() + neighbor.len()) as f64;
                if segment.p_two(&Segment::new(neighbor)) > limit {
                    return false;
                }
            }
        }
        segment.p_one(self.center) <= 0.05
    }

    fn partition(&self, rd: &[f64]) -> Vec<f64> {
        let mut levels = rd.to_vec();
        let mut masked = vec![false; rd.len()];
        let mut active = Vec::with_capacity(rd.len());
        let mut fixed = Vec::new();
        for band in BANDS {
            active.clear();
            fixed.clear();
            let mut count = 0;
            let mut last = 0;
            for (&x, &skip) in rd.iter().zip(&masked) {
                if !skip {
                    active.push(x);
                    count += 1;
                } else if count > 0 {
                    // P0 accumulates run length minus one, even after the
                    // first masked region. Translate inclusive to exclusive.
                    last += count - 1;
                    fixed.push(last + 1);
                    count = 0;
                }
            }
            self.shift(&mut active, band, &fixed);
            let mut next = active.iter();
            for (x, &skip) in levels.iter_mut().zip(&masked) {
                if !skip {
                    *x = *next.next().expect("one value per active bin");
                }
            }
            masked.fill(false);
            let mut borders = vec![0];
            borders.extend(
                levels
                    .windows(2)
                    .enumerate()
                    .filter_map(|(i, w)| ((w[1] - w[0]).abs() > 0.01).then_some(i + 1)),
            );
            borders.push(rd.len());
            for window in borders.windows(4) {
                let [a, b, c, d] = [window[0], window[1], window[2], window[3]];
                if self.significant(&levels[a..b], &levels[b..c], &levels[c..d]) {
                    masked[b..c].fill(true);
                    levels[b..c].fill(mean(&rd[b..c]));
                }
            }
        }
        levels
    }
}

pub(crate) fn nan_to_num(x: f64) -> f64 {
    if x.is_nan() {
        0.
    } else {
        x.clamp(f64::MIN, f64::MAX)
    }
}

pub(crate) fn levels(raw: &[f64], center: f64, sigma: f64, bin: i64, filter_nan: bool) -> Vec<f64> {
    let model = Model {
        center,
        sigma,
        bin: bin as f64,
    };
    if filter_nan {
        let rd: Vec<_> = raw.iter().copied().filter(|x| !x.is_nan()).collect();
        let mut result = model.partition(&rd).into_iter();
        raw.iter()
            .map(|x| {
                if x.is_nan() {
                    f64::NAN
                } else {
                    result.next().expect("one value per retained bin")
                }
            })
            .collect()
    } else {
        let rd: Vec<_> = raw.iter().copied().map(nan_to_num).collect();
        model.partition(&rd)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_contiguous_levels_follow_numpy_pairwise_reduction() {
        // P0 on the two long flanks of the 100 kb chr20 interval.
        let left = mean(&vec![31.0 / 10000.0; 10000]);
        assert_eq!(left.to_bits(), 0x3f69652bd3c36112);
        assert_eq!(mean(&vec![left; 10000]).to_bits(), 0x3f69652bd3c36110);
        let right = mean(&vec![19.0 / 52926.0; 52926]);
        assert_eq!(right.to_bits(), 0x3f3786e20a3c26f7);
        assert_eq!(mean32(&vec![19.0 / 52926.0; 52926]).to_bits(), 0x39bc370f);
    }

    #[test]
    fn scipy_thresholds() {
        // CNVpytor 1.3.2 with SciPy, df=1 and df=2 around the 0.05 cutoff.
        for (df, below, above) in [
            (1., 6.313745200923529, 6.313757828426558),
            (2., 2.919982660368145, 2.9199885003393056),
        ] {
            assert!(tail(below, df) > 0.05);
            assert!(tail(above, df) <= 0.05);
        }
    }

    #[test]
    fn repeated_neighbors_match_direct_exponentials() {
        for (center, inv) in [(0., 1.), (2.5, 0.35), (17., 100.)] {
            let mut affinity = neighbor_affinity(center, inv);
            for depth in [1., 1., 2., 2., 1., f64::NAN, 1., -0., 0., 0., 5.] {
                let expected = crate::numpy_exp::exp(-0.5 * (center - depth).powi(2) * inv);
                let actual = affinity(depth);
                if expected.is_nan() {
                    assert!(actual.is_nan());
                } else {
                    assert_eq!(actual.to_bits(), expected.to_bits());
                }
            }
        }
    }

    #[test]
    fn missing_bins() {
        assert!(levels(&[], 1., 1., 100, false).is_empty());
        assert!(
            levels(&[f64::NAN; 3], 1., 1., 100, true)
                .iter()
                .all(|x| x.is_nan())
        );
        assert_eq!(levels(&[f64::NAN; 3], 1., 1., 100, false), [0.; 3]);
    }
}
