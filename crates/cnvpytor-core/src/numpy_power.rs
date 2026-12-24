//! NumPy 2.5.5 float64 power for beta_fun grids and gaussianEValue scalars.
//! Scalar evaluation of one SVML lane for the pinned Linux X86_V4 wheel.
//! Polynomial constants from svml_z0_pow_d_ha.s, Copyright 1996-2023 Intel
//! Corporation. See ../LICENSE.numpy-svml.

pub(crate) fn power(x: f64, y: f64) -> f64 {
    match y {
        0.0 => 1.0,
        0.5 => x.sqrt(),
        1.0 => x,
        2.0 => x * x,
        #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
        _ if crate::numpy_exp::uses_v4() => v4(x, y),
        _ => x.powf(y),
    }
}

#[cfg(any(test, all(target_os = "linux", target_arch = "x86_64")))]
fn v4(x: f64, y: f64) -> f64 {
    if !x.is_normal() || !(0.0..1.0).contains(&x) || !y.is_finite() || y < 0.0 {
        return x.powf(y);
    }
    let (high, low) = log2_split(x);
    // The vector kernel truncates the high product and sum toward zero.
    // For probabilities below one the product is negative.
    let mut product = high * y;
    if high.mul_add(y, -product) > 0.0 {
        product = product.next_up();
    }
    let extra = low.mul_add(y, high.mul_add(y, -product));
    let mut value = product + extra;
    if (product - value) + extra > 0.0 {
        value = value.next_up();
    }
    let rem = (product - value) + extra;
    if value.abs() > 1021.5 {
        return x.powf(y);
    }
    let k = (value * 16.0).floor();
    // Reduce to a sixteenth, rounding the remainder down before adding the low part.
    let mut z = value - k / 16.0;
    if (z + k / 16.0) > value {
        z = z.next_down();
    }
    let z = z + rem;
    let (h, l) = crate::numpy_exp::POWERS[(k as i32 & 15) as usize];
    let p56 = 0.00015741120548571732_f64.mul_add(z, 0.0013330645434141127);
    let p34 = 0.009618141545265708_f64.mul_add(z, 0.0555041083923959);
    let p12 = 0.24022650696194106_f64.mul_add(z, 0.6931471805599342);
    let poly = p56.mul_add(z * z, p34).mul_add(z * z, p12);
    let fraction = poly.mul_add(z, l).mul_add(h, h);
    fraction * f64::from_bits(((1023 + (k as i32 >> 4)) as u64) << 52)
}

// Normalize to [0.5, 1) and select the reciprocal on a 1/32 grid.
// Retain the low part for the subsequent multiplication by the allele count.
#[cfg(any(test, all(target_os = "linux", target_arch = "x86_64")))]
fn log2_split(x: f64) -> (f64, f64) {
    let bits = x.to_bits();
    let exponent = (bits >> 52) as i32 - 1023;
    let m = f64::from_bits((bits & ((1 << 52) - 1)) | (1022 << 52));
    let index = (32.0 / m).round_ties_even() as usize;
    let (h, l) = LOGS[index & 31];
    let base = (exponent + i32::from(index < 48)) as f64 + h;
    let r = (m * 0.5).mul_add(index as f64 / 32.0, -0.5);
    let rr = r * r;
    let p9 = (-147.81949020589988_f64).mul_add(r, 82.1130963426615);
    let p7 = (-46.16623558520178_f64).mul_add(r, 26.380707257740216);
    let p5 = (-15.388747102981883_f64).mul_add(r, 9.233248261732964);
    let p3 = (-5.770780163555852_f64).mul_add(r, 3.847186775703902);
    let p1 = (-4.0717556105226066e-17_f64).mul_add(r, 4.071092972869235e-17);
    let p = p9.mul_add(rr, p7).mul_add(rr * rr, p5.mul_add(rr, p3));
    let poly = p.mul_add(rr, p1).mul_add(r, l);
    let c = 2.0 * std::f64::consts::LOG2_E;
    let first = c.mul_add(r, base);
    let rh = first - base;
    let head = (-r).mul_add(rh, first);
    let rl = c.mul_add(r, -rh);
    let correction = (-r).mul_add(rl, rl) - r.mul_add(rh, -(first - head));
    let tail = poly + correction;
    let high = head + tail;
    (high, tail - (high - head))
}

#[cfg(any(test, all(target_os = "linux", target_arch = "x86_64")))]
const LOGS: [(f64, f64); 32] = [
    (0.0, 0.0),
    (-0.04439411935800308, -4.5035636491329477e-13),
    (-0.0874628412502716, -6.781363655020842e-14),
    (-0.12928301694500988, 4.3421195976986995e-14),
    (-0.16992500144260703, 2.9466363971563933e-13),
    (-0.20945336562908778, 1.3800246976244608e-13),
    (-0.24792751344375574, 1.7024883460791358e-13),
    (-0.2854022188621457, -1.02668366941445e-13),
    (-0.32192809488697094, -3.914087556296025e-13),
    (-0.3575520046179008, -1.82872716976671e-13),
    (-0.39231742277843296, -3.273329303085191e-13),
    (-0.4262647547020606, -3.733907276649932e-14),
    (-0.45943161863760906, 3.1180651700181383e-13),
    (-0.49185309632957797, -9.67451159139632e-14),
    (-0.5235619560571649, 1.520621696507556e-13),
    (-0.5545888516780906, 4.532053086411405e-13),
    (0.4150374992786965, 1.4733181985781966e-13),
    (0.3852901558848316, -3.983479855974919e-14),
    (0.3561438102251486, 1.266771905137232e-13),
    (0.3275746580284249, 7.951818330761124e-14),
    (0.29956028185915784, -2.500001867992647e-13),
    (0.2720795454370091, -2.0825307466611057e-13),
    (0.24511249783608946, 4.4199545957345896e-13),
    (0.21864028647542, -7.960223862778872e-14),
    (0.19264507794196106, 4.348299516065895e-13),
    (0.16710998583494074, 3.1758065446573327e-13),
    (0.1420190048720542, 3.736684162192024e-13),
    (0.1173569506381682, -9.459192232399996e-15),
    (0.09310940439172555, -2.4407693577178287e-13),
    (0.06926266243681312, 3.0060745418937855e-13),
    (0.04580368961342174, -2.9694741952048217e-13),
    (0.02272007650026353, -1.800011104506994e-13),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numpy_scalar_exponent_shortcuts() {
        assert_eq!(power(0.0, 0.0), 1.0);
        assert_eq!(power(0.25, 0.5), 0.5);
        assert_eq!(power(0.2929292929292928, 2.), 0.08580757065605545);
    }

    #[test]
    fn pinned_linux_v4_gaussian_score() {
        // KN99 medium, CP022321.1:168001-180000, 100 inner bins (E4).
        let score = v4(0.8745482773730048, 100.) * (2.9e9 * (1. - 0.01));
        assert_eq!(score, 4329.243965876598);
    }

    #[test]
    fn pinned_linux_v4_power() {
        // NumPy 2.5.5 on the 199 and 399 point grids, including near-one remainders.
        for (x, y, expected) in [
            (0.05050505050505051, 0.8, 0.09176305162135989),
            (0.15656565656565657, 0.8, 0.22685962134459883),
            (
                0.9949494949494949,
                0.8,
                f64::from_bits(0x3fef_dee2_5ed5_e0c9),
            ),
            (
                0.9974874371859297,
                5.0,
                f64::from_bits(0x3fef_9999_ee03_2dbe),
            ),
        ] {
            assert_eq!(v4(x, y), expected);
        }
    }
}
