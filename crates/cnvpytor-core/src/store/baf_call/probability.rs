//! Beta densities and one-sided Student probabilities used by BAF callers.
//! Adapted from Boost.Math at c114cf4a. Sources include beta.hpp, lanczos.hpp,
//! gamma.hpp, erf.hpp, and students_t.hpp.
//! Copyright John Maddock 2006-7, 2013-20.
//! Copyright Paul A. Bristow 2006-7, 2012-14, 2017.
//! Copyright Nikhar Agrawal 2013-14.
//! Copyright Christopher Kormanyos 2013-14, 2020, 2024.
//! Copyright Thomas Mang 2012.
//! Copyright Matt Borland 2023-24.
//! Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).

// SciPy's Apple Silicon wheel contracts arithmetic in ibeta_power_terms.
fn madd(a: f64, b: f64, c: f64) -> f64 {
    if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
        a.mul_add(b, c)
    } else {
        a * b + c
    }
}

// Lanczos13m53. The even and odd chains round separately.
const G: f64 = 6.02468004077673;
fn scaled(z: f64) -> f64 {
    lanczos(z, true)
}
fn lanczos(z: f64, scaled: bool) -> f64 {
    const RAW: [f64; 13] = [
        23531376880.41076,
        42919803642.6491,
        35711959237.35567,
        17921034426.03721,
        6039542586.352028,
        1439720407.3117216,
        248874557.86205417,
        31426415.585400194,
        2876370.6289353725,
        186056.26539522348,
        8071.672002365816,
        210.82427775157936,
        2.5066282746310002,
    ];
    const P: [f64; 13] = [
        56906521.913471565,
        103794043.11634454,
        86363131.2881386,
        43338889.32467614,
        14605578.087685067,
        3481712.154980646,
        601859.6171681099,
        75999.29304014542,
        6955.999602515376,
        449.9445569063168,
        19.519927882476175,
        0.5098416655656676,
        0.006061842346248907,
    ];
    const Q: [f64; 13] = [
        0., 39916800., 120543840., 150917976., 105258076., 45995730., 13339535., 2637558., 357423.,
        32670., 1925., 66., 1.,
    ];
    // The Linux x86_64 SciPy wheel uses Boost's SSE2 evaluation order.
    // Its overflow cutoffs differ for the scaled and unscaled coefficients.
    let linux_x86 = cfg!(all(target_os = "linux", target_arch = "x86_64"));
    let direct = if linux_x86 {
        z <= if scaled { 4.76886e25 } else { 4.31965e25 }
    } else {
        z <= 1.
    };
    let u = if direct { z } else { 1. / z };
    let t = if direct { z * z } else { 1. / (z * z) };
    let eval = |mut v: [f64; 13]| {
        if direct {
            v.reverse();
        } else if linux_x86 {
            return v[1..].iter().fold(v[0], |acc, c| acc * u + c);
        }
        let mut e = v[0];
        let mut o = v[1];
        for i in (2..12).step_by(2) {
            e = e * t + v[i];
            o = o * t + v[i + 1];
        }
        e = e * t + v[12];
        o * u + e
    };
    eval(if scaled { P } else { RAW }) / eval(Q)
}

/// The shape parameters are read counts plus one, hence both are at least one.
pub(super) fn betapdf(x: f64, first: f64, second: f64) -> f64 {
    let (a, b) = (first + 1., second + 1.);
    if x <= 0. {
        return if x == 0. && first == 0. { b } else { 0. };
    }
    if x >= 1. {
        return if x == 1. && second == 0. { a } else { 0. };
    }
    let y = 1. - x;
    power(a, b, x, y, 1. / (x * y))
}
fn power(a: f64, b: f64, x: f64, y: f64, prefix: f64) -> f64 {
    let c = a + b;
    let shift = G - 0.5;
    let (ax, by, cz) = (a + shift, b + shift, c + shift);
    let mut scale = scaled(c) / (scaled(a) * scaled(b));
    scale *= prefix;
    scale *= (by / std::f64::consts::E).sqrt();
    scale *= (ax / cz).sqrt();
    let d1 = madd(-y, shift, madd(x, b, -y * a)) / ax;
    let d2 = madd(-x, shift, madd(y, a, -x * b)) / by;
    let v1 = x * cz / ax;
    let v2 = y * cz / by;
    // Avoid cancellation near the mode by taking log1p of the relative shifts.
    if d1.abs().min(d2.abs()) < 0.2 {
        if d1 * d2 > 0. || a.min(b) < 1. {
            let power = |d: f64, v: f64, k: f64| {
                if d.abs() < 0.1 {
                    (k * d.ln_1p()).exp()
                } else {
                    v.powf(std::hint::black_box(k))
                }
            };
            return scale * power(d1, v1, a) * power(d2, v2, b);
        }
        if d1.abs().max(d2.abs()) < 0.5 {
            let ratio = b / a;
            let (d, z, n) = if (a < b && ratio * d2 < 0.1) || (a >= b && d1 / ratio > 0.1) {
                (d1, (ratio * d2.ln_1p()).exp_m1(), a)
            } else {
                (d2, (d1.ln_1p() / ratio).exp_m1(), b)
            };
            return scale * (n * (madd(z, d, d + z)).ln_1p()).exp();
        }
        let log = if d1.abs() < d2.abs() {
            madd(a, d1.ln_1p(), b * v2.ln())
        } else {
            madd(b, d2.ln_1p(), a * v1.ln())
        };
        return if (-708.0..709.0).contains(&log) {
            scale * log.exp()
        } else {
            (log + scale.ln()).exp()
        };
    }
    let (l1, l2) = (a * v1.ln(), b * v2.ln());
    if (-708.0..709.0).contains(&l1) && (-708.0..709.0).contains(&l2) {
        return scale * (v1.powf(a) * v2.powf(b));
    }
    // Combine powers before exponentiation if either term alone would underflow.
    let (p, v, k) = if a < b {
        (v2.powf(b / a), v1, a)
    } else {
        (v1.powf(a / b), v2, b)
    };
    if (-708.0..709.0).contains(&(k * (p.ln() + v.ln()))) {
        scale * (p * v).powf(k)
    } else {
        (l2 + (l1 + scale.ln())).exp()
    }
}

// Regularized incomplete beta in the small-argument regime.
fn series(a: f64, b: f64, x: f64, complement: bool) -> f64 {
    let ax = a + G - 0.5;
    let by = b + G - 0.5;
    let cz = a + b + G - 0.5;
    let mut term = scaled(a + b) / (scaled(a) * scaled(b));
    term *= if a * b < by * 10. {
        ((b - 0.5) * (a / by).ln_1p()).exp()
    } else {
        (cz / by).powf(b - 0.5)
    };
    term *= (x * cz / ax).powf(a);
    term *= (ax / std::f64::consts::E).sqrt();
    let mut value: f64 = if complement { -1. } else { 0. };
    for i in 0..2048 {
        let n = i as f64;
        let add = term / (a + n);
        value += add;
        if add.abs() <= value.abs() * f64::EPSILON {
            break;
        }
        term *= (1. - b + n) * x / (n + 1.);
    }
    value.abs()
}

// For b=1/2, shift small first parameters by 20 with the beta recurrence
// before applying the DiDonato-Morris BGRAT expansion.
fn large(mut a: f64, x: f64, y: f64) -> f64 {
    let mut sum = 0.;
    if a < 15. {
        let mut term = 1.;
        let mut tot = 1.;
        for j in 0..19 {
            let i = j as f64;
            term *= (a + 0.5 + i) * x / (a + i + 1.);
            tot += term;
        }
        sum = power(a, 0.5, x, y, 1.) / a * tot;
        a += 20.;
    }
    let t = a - 0.25;
    let lx = (-y).ln_1p();
    let u = -t * lx;
    // Boost passes b at runtime to all three powers in BGRAT.
    // Folding any one of them to sqrt can change the final bit.
    let b = std::hint::black_box(0.5);
    let h = u.powf(b) * (-u).exp() / std::f64::consts::PI.sqrt();
    if h < f64::MIN_POSITIVE {
        return sum;
    }
    let z = a + G - 0.5;
    let ratio = ((0.5 - a) * (0.5 / z).ln_1p()).exp()
        * (lanczos(a, false) / lanczos(a + 0.5, false))
        * (std::f64::consts::E / (z + 0.5)).powf(b);
    let prefix = h / ratio / t.powf(b);
    let mut j = upper_half(u.sqrt()) / h;
    sum = madd(prefix, j, sum);
    let mut p = [0.; 30];
    let mut factorial = 1.;
    let mut lxp = 1.;
    for n in 1..p.len() {
        let mut d = 6.;
        let bn = n as f64;
        for m in 1..n {
            p[n] += (m as f64 * 0.5 - bn) * p[n - m] / d;
            d *= (2 * m + 2) as f64 * (2 * m + 3) as f64;
        }
        factorial *= 2. * bn * (2. * bn + 1.);
        p[n] = p[n] / bn - 0.5 / factorial;
        let b = 0.5 + 2. * (bn - 1.);
        j = (b * (b + 1.) * j + (u + b + 1.) * lxp) / (4. * t * t);
        lxp *= (lx / 2.).powi(2);
        let delta = prefix * p[n] * j;
        sum += delta;
        if delta.abs() < sum.abs() * f64::EPSILON {
            break;
        }
    }
    sum
}
/// P0 computes 1 - cdf(t) and therefore rounds small tails to zero.
pub(super) fn student_tail(t: f64, df: f64) -> f64 {
    if df <= 2.0 || !t.is_finite() || !df.is_finite() {
        return crate::partition::tail(t, df);
    }
    if t == 0.0 {
        return 0.5;
    }
    let t2 = t * t;
    let (x, y) = if df > 2. * t2 {
        let y = t2 / (df + t2);
        (1. - y, y)
    } else {
        let x = df / (df + t2);
        (x, 1. - x)
    };
    let a = df / 2.;
    let p = if x <= 0.5 {
        series(a, 0.5, x, false)
    } else if y < 0.1 && (a * y).sqrt() <= 0.7 {
        series(0.5, a, y, true)
    } else if y >= 0.3 {
        series(a, 0.5, x, false)
    } else {
        large(a, x, y)
    };
    if !(0.0..=1.0).contains(&p) {
        return crate::partition::tail(t, df);
    }
    1. - (1. - p / 2.)
}

// Boost separates the even and odd powers in both erf intervals. The
// Apple wheel contracts only the first multiply-add in each chain.
fn erf_polynomial(values: &[f64], x: f64) -> f64 {
    let square = x * x;
    let terms = |offset| {
        let mut coefficients = values.iter().skip(offset).step_by(2).rev().copied();
        let initial = madd(
            coefficients.next().unwrap(),
            square,
            coefficients.next().unwrap(),
        );
        coefficients.fold(initial, |acc, c| acc * square + c)
    };
    terms(0) + x * terms(1)
}

// Boost.Math erf.hpp, 53-bit branch near the origin of the upper gamma tail.
fn upper_half(z: f64) -> f64 {
    if (1.5..2.5).contains(&z) {
        let poly = |values: &[f64]| erf_polynomial(values, z - 1.5);
        let p = poly(&[
            -0.024350047620769845,
            0.03865403750357072,
            0.04394818964209516,
            0.017567943631180208,
            0.0032396240629084215,
            0.00023583911559688073,
        ]);
        let q = poly(&[
            1.,
            1.5399149494855244,
            0.9824037091579202,
            0.3257329247824444,
            0.05639218374204782,
            0.004103697239789046,
        ]);
        // Recover the rounding error of z² before taking the exponential.
        let sq = z * z;
        let err = z.mul_add(z, -sq);
        return (0.5067281723022461 + p / q) * ((-sq).exp() * (-err).exp() / z);
    }
    if !(0.5..1.5).contains(&z) {
        return crate::special::erfc(z);
    }
    let poly = |values: &[f64]| erf_polynomial(values, z - 0.5);
    let p = poly(&[
        -0.09809059221628125,
        0.17811466584112035,
        0.19100369579677542,
        0.08889003689678844,
        0.01950490012512188,
        0.0018042453829701423,
    ]);
    let q = poly(&[
        1.,
        1.8475907098300222,
        1.4262800484551132,
        0.5780528048899024,
        0.12385097467900864,
        0.011338523357700142,
        0.0000033751147248309467,
    ]);
    (0.40593576431274414 + p / q) * ((-z * z).exp() / z)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(any(
        all(target_os = "linux", target_arch = "x86_64"),
        all(target_os = "macos", target_arch = "aarch64")
    ))]
    #[test]
    fn scipy_bgrat_rounding() {
        assert_eq!(student_tail(1.352, 30.), 0.09324043817240468);
        assert_eq!(student_tail(1.4314391439143914, 27.), 0.08188941448150533);
        // SciPy 1.18.1 on native Ubuntu x86_64 and macOS ARM64 rounds
        // differently here. During differential runs use the host wheel itself.
        let native = if cfg!(target_os = "linux") {
            0.09723629665516842
        } else {
            0.09723629665516853
        };
        let expected = std::env::var("CNVPYTOR_P0_BGRAT")
            .map(|s| s.parse::<f64>().expect("invalid P0 Student tail"))
            .unwrap_or(native);
        assert_eq!(student_tail(1.299254544677459, 486.), expected);
    }

    #[test]
    fn boundary_densities() {
        assert_eq!(betapdf(0., 0., 10.), 11.);
        assert_eq!(betapdf(1., 5., 0.), 6.);
        assert_eq!(betapdf(1., 10., 2.), 0.);
    }
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    #[test]
    fn scipy_arm64_read_counts() {
        assert_eq!(betapdf(0.5, 1597., 1596.), 45.08930325447984);
        assert_eq!(betapdf(0.5, 17., 20.), 4.397617965732938);
        #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
        {
            assert_eq!(student_tail(1.6517857142857144, 2299.), 0.04935740302473823);
            assert_eq!(student_tail(1.1777630864886894, 36.), 0.1233092694910286);
            assert_eq!(student_tail(1.766, 40.), 0.042513887066941036);
            assert_eq!(student_tail(1.984, 80.), 0.025342717172540885);
            assert_eq!(student_tail(1.762, 92.), 0.040695474244095475);
        }
        assert_eq!(student_tail(0.9005511298572777, 7.), 0.1988748660264621);
        assert_eq!(student_tail(1.3720390300465406, 33.), 0.08965348755706992);
        assert_eq!(student_tail(0.42184699438019296, 39.), 0.33772652114028);
    }

    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    #[test]
    fn scipy_linux_amd64_betapdf() {
        assert_eq!(betapdf(0.5, 1597., 1596.), 45.08930325447985);
        assert_eq!(betapdf(0.5, 17., 20.), 4.397617965732938);
        assert_eq!(betapdf(0.5, 50., 50.), 8.038512976105054);
        assert_eq!(betapdf(0.5, 3., 5.), 1.9687499999999993);
    }

    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    #[test]
    fn scipy_linux_amd64_student_tail() {
        assert_eq!(student_tail(1.6517857142857144, 2299.), 0.04935740302473812);
        assert_eq!(student_tail(0.24315235657211193, 5.), 0.4087739054160995);
        assert_eq!(student_tail(1.2335886096781234, 6.), 0.1317426186938746);
        assert_eq!(student_tail(0.5560441168907058, 41.), 0.29060138603713126);
    }
}
