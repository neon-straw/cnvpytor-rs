//! Pinned statistical helpers from CNVpytor `utils.py` used by `call_baf`.

pub(super) use super::probability::betapdf;

use super::probability::student_tail;

/// `utils.segments_code`: encode segment bin lists with `u32::MAX` separators.
pub fn segments_code(segments: &[Vec<usize>]) -> Vec<u32> {
    let mut out = Vec::new();
    for seg in segments {
        for &b in seg {
            out.push(b as u32);
        }
        out.push(u32::MAX);
    }
    out
}

/// SciPy `norm.cdf(x, loc, scale)`.
fn normal_cdf(x: f64, mean: f64, sigma: f64) -> f64 {
    if sigma == 0. {
        return if x >= mean { 1. } else { 0. };
    }
    let z = (x - mean) / (sigma * std::f64::consts::SQRT_2);
    0.5 * (1. + crate::special::erf(z))
}

/// Real roots of `a*x^2 + b*x + c`, sorted ascending (pinned `numpy.roots` on `[a,b,c]`).
fn quadratic_roots_sorted(a: f64, b: f64, c: f64) -> Vec<f64> {
    // numpy.roots drops only exact leading zeros.
    if a == 0. {
        if b == 0. {
            return Vec::new();
        }
        return vec![-c / b];
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0. {
        return Vec::new();
    }
    let sq = disc.sqrt();
    let mut roots = vec![(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)];
    roots.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    roots
}

/// `utils.normal_overlap` (CDF intersection area, not mosaic `normal_overlap_approx`).
pub fn normal_overlap(m1: f64, s1: f64, m2: f64, s2: f64) -> f64 {
    let (mut m1, mut s1, mut m2, mut s2) = (m1, s1, m2, s2);
    if m1 > m2 {
        std::mem::swap(&mut m1, &mut m2);
        std::mem::swap(&mut s1, &mut s2);
    }
    let a = 1. / (2. * s1 * s1) - 1. / (2. * s2 * s2);
    let b = m2 / (s2 * s2) - m1 / (s1 * s1);
    let c = m1 * m1 / (2. * s1 * s1) - m2 * m2 / (2. * s2 * s2) - (s2 / s1).ln();
    let roots = quadratic_roots_sorted(a, b, c);
    if roots.is_empty() {
        return 1.;
    }
    if roots.len() == 1 {
        let r = roots[0];
        return normal_cdf(r, m2, s2) + (1. - normal_cdf(r, m1, s1));
    }
    if s1 < s2 {
        return normal_cdf(roots[1], m2, s2) - normal_cdf(roots[0], m2, s2) + 1.
            - normal_cdf(roots[1], m1, s1)
            + normal_cdf(roots[0], m1, s1);
    }
    normal_cdf(roots[1], m1, s1) - normal_cdf(roots[0], m1, s1) + 1. - normal_cdf(roots[1], m2, s2)
        + normal_cdf(roots[0], m2, s2)
}

/// `utils.normal_merge`.
pub fn normal_merge(m1: f64, s1: f64, m2: f64, s2: f64) -> (f64, f64) {
    if s1 == 0. && s2 == 0. {
        return (0.5 * (m1 + m2), 0.);
    }
    let var1 = s1 * s1;
    let var2 = s2 * s2;
    let mean = (m1 * s2 * s2 + m2 * s1 * s1) / (var1 + var2);
    let sigma = (var1 * s2 * s2 / (var1 + var2)).sqrt();
    (mean, sigma)
}

/// `utils.likelihood_overlap`.
pub fn likelihood_overlap(lk1: &[f64], lk2: &[f64]) -> f64 {
    super::super::baf::sum(
        &lk1.iter()
            .zip(lk2)
            .map(|(&a, &b)| a.min(b))
            .collect::<Vec<_>>(),
    )
}

/// `utils.normal(x, a, x0, sigma)` evaluated at a single ordinate.
pub fn normal_pdf(x: f64, area: f64, mean: f64, sigma: f64) -> f64 {
    if sigma == 0. {
        return if x == mean { f64::INFINITY } else { 0. };
    }
    // P0 evaluates both scalar powers using libm.
    let two = std::hint::black_box(2.0);
    area * crate::numpy_exp::exp(-(x - mean).powf(two) / (2.0 * sigma.powf(two)))
        / std::f64::consts::TAU.sqrt()
        / sigma
}

/// `utils.likelihood_of_baf`.
pub fn likelihood_of_baf(likelihood: &[f64], baf: f64) -> f64 {
    let res = likelihood.len();
    if res == 0 {
        return 0.;
    }
    let scaled = baf * (res as f64 - 1.);
    let bin = scaled.floor() as usize;
    let fr = scaled - bin as f64;
    if bin < res - 1 {
        likelihood[bin] * (1. - fr) + likelihood[bin + 1] * fr
    } else {
        likelihood[bin.min(res - 1)]
    }
}

pub(super) use super::super::baf::baf_pval as likelihood_baf_pval;

/// `utils.beta_overlap`.
pub fn beta_overlap(rc1: (u64, u64), rc2: (u64, u64), dx: f64) -> f64 {
    let mut steps = 0usize;
    let mut x = 0.;
    let mut sum_min = 0.;
    let mut sum_f1 = 0.;
    let mut sum_f2 = 0.;
    while x <= 1. + dx * 0.5 {
        let f1 = betapdf(x, rc1.0 as f64, rc1.1 as f64);
        let f2 = betapdf(x, rc2.0 as f64, rc2.1 as f64);
        sum_min += f1 * f2;
        sum_f1 += f1;
        sum_f2 += f2;
        steps += 1;
        x = steps as f64 * dx;
    }
    if steps == 0 || sum_f1 == 0. || sum_f2 == 0. {
        return 0.;
    }
    let r = sum_min / (sum_f1 * sum_f2);
    if r < 1. { r.sqrt() } else { 1. }
}

/// `utils.rcounts_baf_pval`.
pub fn rcounts_baf_pval(rc: (u64, u64)) -> (f64, f64) {
    let total = rc.0 + rc.1;
    if total == 0 {
        return (0., 1.);
    }
    let b = rc.1 as f64 / total as f64 - 0.5;
    let p = betapdf(0.5, rc.0 as f64, rc.1 as f64);
    (b, p)
}

/// `utils.t_test_1_sample` with P0 CDF rounding.
pub fn t_test_1_sample(mean: f64, m: f64, mut s: f64, n: usize) -> f64 {
    if s == 0. {
        s = 1.;
    }
    if n <= 1 {
        return f64::NAN;
    }
    let t = (mean - m) / s * (n as f64).sqrt();
    student_tail(t.abs(), n as f64 - 1.)
}

/// NumPy default percentile (`linear`) for a single quantile.
pub fn percentile(data: &[f64], q: f64) -> f64 {
    let mut v: Vec<f64> = data.iter().copied().filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 1 {
        return v[0];
    }
    let rank = (q / 100.) * (n as f64 - 1.);
    let lo = rank.floor() as usize;
    let hi = rank.ceil() as usize;
    let w = rank - lo as f64;
    v[lo] * (1. - w) + v[hi] * w
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn segments_code_roundtrip_marker() {
        let code = segments_code(&[vec![1, 2], vec![3]]);
        assert_eq!(code, vec![1, 2, u32::MAX, 3, u32::MAX]);
    }

    #[test]
    fn likelihood_overlap_matches_min_sum() {
        let a = [0.2, 0.5, 0.3];
        let b = [0.1, 0.6, 0.2];
        assert!((likelihood_overlap(&a, &b) - 0.8).abs() < 1e-12);
    }

    #[test]
    fn likelihood_baf_pval_symmetric_uniform() {
        let lh = vec![0.25; 4];
        let (b, p) = likelihood_baf_pval(&lh);
        assert!((b - 2.0 / 3.0).abs() < 1e-12);
        assert!((p - 0.25).abs() < 1e-12);
    }

    #[test]
    fn normal_merge_equal_sigma() {
        let (m, s) = normal_merge(1., 2., 3., 2.);
        assert!((m - 2.).abs() < 1e-12);
        assert!((s - std::f64::consts::SQRT_2).abs() < 1e-12);
    }

    #[test]
    fn normal_overlap_equal_sigma_matches_p0() {
        let o = normal_overlap(1., 0.1, 1.05, 0.1);
        assert_eq!(o, 0.8025873486341524);
    }

    #[test]
    fn normal_overlap_disjoint_returns_small_area() {
        let o = normal_overlap(1., 0.1, 5., 0.1);
        assert!(o < 1e-6, "o={o}");
    }

    #[test]
    fn normal_overlap_unequal_sigma_branch() {
        let o = normal_overlap(1., 0.1, 1.2, 0.5);
        assert!(o > 0. && o < 1., "o={o}");
    }
}
