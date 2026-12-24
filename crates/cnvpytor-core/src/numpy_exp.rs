//! Reproduce np.exp on float64 inputs in CNVpytor's Gaussian and likelihood code.
//! The pinned NumPy 2.5.5 CPython 3.12 manylinux wheel uses SVML at X86_V4.
//! Other supported profiles use scalar libm. Reference comparisons used the
//! wheel's native module, selected dispatch target and output fingerprint.
//!
//! Range reduction and polynomial constants: NumPy 2.5.5, svml_z0_exp_d_ha.s,
//! Copyright 1996-2023 Intel Corporation. See ../LICENSE.numpy-svml.
//! Evaluate one lane in safe Rust, including on non-AVX-512 hosts in tests.

#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
pub(crate) fn uses_v4() -> bool {
    static V4: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        std::is_x86_feature_detected!("avx512f")
            && std::is_x86_feature_detected!("avx512bw")
            && std::is_x86_feature_detected!("avx512cd")
            && std::is_x86_feature_detected!("avx512dq")
            && std::is_x86_feature_detected!("avx512vl")
            && std::is_x86_feature_detected!("avx2")
            && std::is_x86_feature_detected!("fma")
    });
    *V4
}

#[cfg(any(test, all(target_os = "linux", target_arch = "x86_64")))]
// Each pair represents 2^(j/16) as high * (1 + correction).
pub(crate) const POWERS: [(f64, f64); 16] = [
    (1.0, 0.0),
    (1.0442737824274138, 8.189317638195515e-17),
    (1.0905077326652577, -2.7939114859515733e-17),
    (1.1387886347566916, 7.826573258636076e-17),
    (1.189207115002721, 3.3484623336251524e-17),
    (1.241857812073484, 3.750854201303127e-17),
    (1.2968395546510096, 1.9572585293112036e-17),
    (1.3542555469368927, 5.68648095791174e-17),
    (std::f64::consts::SQRT_2, -6.835808657661922e-17),
    (1.4768261459394993, -2.3591094770850053e-17),
    (1.5422108254079407, 5.1548301170786783e-17),
    (1.6104903319492543, 1.5341410053603723e-17),
    (1.681792830507429, 4.875160526227062e-17),
    (1.7562521603732995, 1.685487290628973e-17),
    (1.8340080864093424, 1.790126907604513e-17),
    (1.9152065613971474, -5.545065618639427e-17),
];

#[inline]
pub(crate) fn exp(x: f64) -> f64 {
    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    {
        if uses_v4() {
            return v4(x);
        }
    }
    x.exp()
}

#[cfg(any(test, all(target_os = "linux", target_arch = "x86_64")))]
fn v4(x: f64) -> f64 {
    if x.abs() >= 707.7032713517042 {
        return tail(x);
    }
    // SVML truncates after adding a positive bias. Recover the same floor,
    // even if the product rounded up to an integer before taking the floor.
    let scaled = 16.0 * std::f64::consts::LOG2_E;
    let mut k = (x * scaled).floor();
    if x.mul_add(scaled, -k) < 0.0 {
        k -= 1.0;
    }
    let n = k / 16.0;
    let r = (-n).mul_add(std::f64::consts::LN_2, x);
    let r = (-n).mul_add(2.3190468138462996e-17, r);
    let (high, correction) = POWERS[(k as i32 & 15) as usize];
    let p56 = 0.0014193283516881214_f64.mul_add(r, 0.008331512908898442);
    let p34 = 0.0416667205488057_f64.mul_add(r, 0.1666666658485894);
    let p12 = 0.5000000000059126_f64.mul_add(r, 0.999999999999984);
    let p = p56.mul_add(r * r, p34).mul_add(r * r, p12);
    let factor = p.mul_add(r, correction).mul_add(high, high);
    factor * f64::from_bits(((1023 + (k as i32 >> 4)) as u64) << 52)
}

// Near underflow SVML switches to a finer grid and a non-fused evaluation.
// Scale in two stages to keep the correction when the result is subnormal.
#[cfg(any(test, all(target_os = "linux", target_arch = "x86_64")))]
fn tail(x: f64) -> f64 {
    const POWERS: [(f64, f64); 64] = [
        (1.0, 0.0),
        (1.0108892860517005, -1.507066976926039e-17),
        (1.0218971486541166, 4.9997448722726326e-17),
        (1.0330248790212284, 7.357846871247418e-18),
        (1.0442737824274138, 8.189317638195515e-17),
        (1.0556451783605572, 1.6665881442326747e-18),
        (1.0671404006768237, -7.402825309426177e-17),
        (1.0787607977571199, -6.170654745608695e-17),
        (1.0905077326652577, -2.7939114859515733e-17),
        (1.102382583307841, 4.776959425256223e-17),
        (1.1143867425958924, 9.341710609905046e-17),
        (1.1265216186082418, 4.585670326662351e-17),
        (1.1387886347566916, 7.826573258636076e-17),
        (1.1511892299529827, 2.823784425951061e-17),
        (1.1637248587775775, 3.2904726646008416e-17),
        (1.1763969916502812, 4.721368121170128e-17),
        (1.189207115002721, 3.3484623336251524e-17),
        (1.202156731452703, 5.527550048505249e-17),
        (1.215247359980469, -6.346552106729483e-17),
        (1.22848053610687, -1.5456342819397733e-17),
        (1.241857812073484, 3.750854201303127e-17),
        (1.255380757024691, -5.346099009198751e-18),
        (1.2690509571917332, 2.1023049675215714e-18),
        (1.2828700160787783, 1.3357510088834541e-17),
        (1.2968395546510096, 1.9572585293112036e-17),
        (1.3109612115247644, -5.478069123926778e-17),
        (1.3252366431597413, -2.1571477251208752e-17),
        (1.339667524053303, 6.663804589232195e-17),
        (1.3542555469368927, 5.68648095791174e-17),
        (1.3690024229745905, 7.007875046906994e-17),
        (1.383909881963832, -4.8923067513522756e-17),
        (1.3989796725383112, -6.872303720902018e-17),
        (std::f64::consts::SQRT_2, -6.835808657661922e-17),
        (1.42961333839197, -8.416011634717156e-18),
        (1.4451808069770467, -2.092304381843353e-17),
        (1.460917794180647, -3.833464968654295e-17),
        (1.4768261459394993, -2.3591094770850053e-17),
        (1.4929077282912648, 9.50689710108796e-18),
        (1.5091644275934228, -6.735219232374683e-17),
        (1.5255981507445384, -7.226635472101257e-17),
        (1.5422108254079407, 5.1548301170786783e-17),
        (1.559004400237837, 2.4253985766689806e-17),
        (1.5759808451078865, -6.432131775424189e-18),
        (1.593142151342267, -6.336161863401293e-17),
        (1.6104903319492543, 1.5341410053603723e-17),
        (1.6280274218573478, -4.123367330661149e-17),
        (1.645755478153965, -6.152602891550265e-17),
        (1.6636765803267364, 3.540948262646183e-17),
        (1.681792830507429, 4.875160526227062e-17),
        (1.7001063537185235, -4.719539664590972e-18),
        (1.718619298122478, -1.0772487078934056e-17),
        (1.7373338352737062, 1.821405440362259e-17),
        (1.7562521603732995, 1.685487290628973e-17),
        (1.7753764925265212, 3.621615935336894e-17),
        (1.7947090750031072, 1.01562190116415e-17),
        (1.8142521755003989, -5.495118966122005e-17),
        (1.8340080864093424, 1.790126907604513e-17),
        (1.8539791250833855, 5.265370768556274e-17),
        (1.8741676341103, -3.266924100901318e-17),
        (1.8945759815869656, 1.7963932659833022e-17),
        (1.9152065613971474, -5.545065618639427e-17),
        (1.9360617934922943, 5.336805878514151e-17),
        (1.9571441241754002, 4.5784915277060095e-17),
        (1.978456026387951, 2.0414278897578303e-17),
    ];
    if !(-745.1332191019411..=709.782712893384).contains(&x) {
        return x.exp();
    }
    let n = (x * 92.33248261689366).round_ties_even();
    let (high, correction) = POWERS[(n as i32 & 63) as usize];
    let r = (x - n * 0.010830424696223417) - n * 2.572804622327669e-14;
    let p = ((0.0013888870459233254 * r + 0.008333341995140497) * r + 0.04166666666677052) * r
        + 0.1666666666665788;
    let low = (((p * r + 0.5) * r * r + r) + correction) * high;
    let exponent = n as i32 >> 6;
    let pow2 = |e: i32| f64::from_bits(((e + 1023) as u64) << 52);
    if x >= -708.3964185322641 {
        return if exponent > 1023 {
            (high + low) * pow2(1023) * 2.0
        } else {
            (high + low) * pow2(exponent)
        };
    }
    let scale = pow2(exponent + 60);
    let (h, l) = (high * scale, low * scale);
    let sum = h + l;
    if exponent + 1083 <= 50 {
        return sum * pow2(-60);
    }
    let error = (h - sum) + l;
    // Split relative to the scaled sum before rounding back into the subnormal range.
    let shift = sum * 6_442_450_944.0;
    let rounded = (sum + shift) - shift;
    rounded * pow2(-60) + ((sum - rounded) + error) * pow2(-60)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_pinned_v4_exponential() {
        // Selected one-ULP differences from the 500-point X86_V4 fingerprint.
        for (i, expected) in [
            (3, 0.9294421312368021),
            (199, 0.0077997894707108),
            (254, 0.002039354482761325),
            (377, 0.0001015334810595479),
            (484, 7.468039457314425e-06),
        ] {
            assert_eq!(v4(-(i as f64) / 41.0), expected);
        }
        assert_eq!(v4(-0.0), 1.0);
        assert_eq!(v4(-708.4140625), 2.186159042557323e-308);
        assert_eq!(v4(-745.), f64::from_bits(1));
        assert_eq!(v4(-746.), 0.0);
        assert_eq!(v4(f64::NEG_INFINITY), 0.);
        assert!(v4(f64::NAN).is_nan());
    }
}
