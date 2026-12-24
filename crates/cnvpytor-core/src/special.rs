//! Rational coefficients from scipy/xsf, include/xsf/cephes/ndtr.h.
//! Cephes Math Library, copyright 1984, 1987, 1988, 1992 Stephen L. Moshier.
//! See ../LICENSE-XSF for the SciPy license.

const P: [f64; 9] = [
    2.461969814735305e-10,
    0.5641895648310689,
    7.463210564422699,
    48.63719709856814,
    196.5208329560771,
    526.4451949954773,
    934.5285271719576,
    1027.5518868951572,
    557.5353353693994,
];
const Q: [f64; 9] = [
    1.0,
    13.228195115474499,
    86.70721408859897,
    354.9377788878199,
    975.7085017432055,
    1823.9091668790973,
    2246.3376081871097,
    1656.6630919416134,
    557.5353408177277,
];
const T: [f64; 5] = [
    9.604973739870516,
    90.02601972038427,
    2232.005345946843,
    7003.325141128051,
    55592.30130103949,
];
const U: [f64; 6] = [
    1.0,
    33.56171416475031,
    521.3579497801527,
    4594.323829709801,
    22629.000061389095,
    49267.39426086359,
];
fn polynomial(x: f64, coefficients: &[f64]) -> f64 {
    coefficients[1..].iter().fold(coefficients[0], |acc, &c| {
        // The pinned macOS arm64 wheel contracts the Horner steps.
        // Linux x86_64 uses separate scalar multiply and add.
        if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
            acc.mul_add(x, c)
        } else {
            acc * x + c
        }
    })
}

// Match the evaluation order of scipy.special.erf. For |x| >= 8,
// the complementary tail is already too small to change 1.0 in f64.
pub(crate) fn erf(x: f64) -> f64 {
    let a = x.abs();
    let value = if a <= 1. {
        a * polynomial(a * a, &T) / polynomial(a * a, &U)
    } else if a >= 8. {
        1.
    } else {
        1. - (-a * a).exp() * polynomial(a, &P) / polynomial(a, &Q)
    };
    value.copysign(x)
}

/// Complement at nonnegative inputs without losing the upper tail to subtraction.
pub(crate) fn erfc(x: f64) -> f64 {
    if x <= 1.0 {
        1.0 - erf(x)
    } else if x >= 8.0 {
        0.0
    } else {
        (-x * x).exp() * polynomial(x, &P) / polynomial(x, &Q)
    }
}
