//! Levenberg–Marquardt least-squares (`LMDIF`) for fixed-size parameter vectors.
//!
//! Operational translation of SciPy 1.18.1 `scipy/optimize/src/minpack.c`
//! (MINPACK, Argonne National Laboratory, March 1980; Burton S. Garbow,
//! Kenneth E. Hillstrom, Jorge J. More).
//! SciPy BSD attribution is included in LICENSE.scipy.
//! Keep the summation order of the pinned binary. The macOS ARM64 build
//! contracts selected products, while the Linux x86-64 baseline does not.
//! LMDIF rounds the product separately in its actual reduction.
#![allow(clippy::too_many_arguments, clippy::needless_range_loop)]
#[inline]
fn madd(a: f64, b: f64, c: f64) -> f64 {
    if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
        a.mul_add(b, c)
    } else {
        a * b + c
    }
}

const DPM_PAR: [f64; 3] = [
    2.220_446_049_250_313e-16,
    2.225_073_858_507_201_4e-308,
    1.797_693_134_862_315_7e308,
];

const FTOL: f64 = 1.490_12e-8;
const XTOL: f64 = 1.490_12e-8;
const GTOL: f64 = 0.0;
const FACTOR: f64 = 100.0;
const MODE: i32 = 1;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct CovarianceWarnings {
    pub indeterminate: bool,
    pub overflow: bool,
    pub invalid: bool,
}

// The pinned Linux wheel uses a fused BLAS kernel on the native AVX2/FMA
// hosts. The scalar x86-64 replay and MINPACK itself round each product.
pub(crate) fn fused_covariance() -> bool {
    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma")
    }
    #[cfg(not(all(target_os = "linux", target_arch = "x86_64")))]
    {
        cfg!(all(target_os = "macos", target_arch = "aarch64"))
    }
}

/// SciPy inverts the upper triangle after convergence. Apply the triangular
/// inverse to each new column before scaling by the negative reciprocal,
/// as in LAPACK TRTI2. Row permutation has no effect on the warnings.
fn covariance_warnings<const N: usize>(r: &[f64], stride: usize) -> CovarianceWarnings {
    let mut warnings = CovarianceWarnings::default();
    if (0..N).any(|i| r[stride * i + i] == 0.0) {
        warnings.indeterminate = true;
        return warnings;
    }
    let mut inverse = [[0.0; N]; N];
    for j in 0..N {
        inverse[j][j] = r[stride * j + j].recip();
        for i in 0..j {
            let mut sum = 0.0;
            for k in i..j {
                sum = madd(inverse[i][k], r[stride * j + k], sum);
            }
            inverse[i][j] = -inverse[j][j] * sum;
        }
    }

    product_warnings(&inverse, fused_covariance())
}

// Reproduce inv(R) @ inv(R).T independently of the triangular inverse.
// If sum is infinite and both factors are finite, a fused multiply-add
// preserves sum. Rounding the product first can instead create inf - inf.
fn product_warnings<const N: usize>(inverse: &[[f64; N]; N], fused: bool) -> CovarianceWarnings {
    let mut warnings = CovarianceWarnings::default();
    for i in 0..N {
        for j in 0..=i {
            let mut sum = 0.0_f64;
            for k in 0..N {
                let (a, b) = (inverse[i][k], inverse[j][k]);
                let next = if fused {
                    a.mul_add(b, sum)
                } else {
                    a * b + sum
                };
                warnings.overflow |=
                    next.is_infinite() && sum.is_finite() && a.is_finite() && b.is_finite();
                warnings.invalid |= next.is_nan() && !sum.is_nan() && !a.is_nan() && !b.is_nan();
                sum = next;
            }
            warnings.indeterminate |= sum.is_nan();
        }
    }
    warnings
}

/// Minimize \(\sum_i r_i(x)^2\) for `x ∈ ℝᴺ` using forward-difference `LMDIF`.
///
/// `residual` is evaluated at perturbed `x`; the vector length `m` must be ≥ N and stable
/// across calls. Returns final `x`, MINPACK `info`, evaluation count, and any covariance warning after convergence.
pub fn lmdif<const N: usize>(
    mut x: [f64; N],
    maxfev: usize,
    mut residual: impl FnMut(&[f64; N]) -> Vec<f64>,
) -> ([f64; N], i32, usize, CovarianceWarnings) {
    lmdif_driver(
        &mut x,
        FTOL,
        XTOL,
        GTOL,
        maxfev,
        f64::EPSILON,
        MODE,
        FACTOR,
        &mut residual,
    )
}

fn lmdif_driver<const N: usize>(
    x: &mut [f64; N],
    ftol: f64,
    xtol: f64,
    gtol: f64,
    maxfev: usize,
    epsfcn: f64,
    mode: i32,
    factor: f64,
    residual: &mut impl FnMut(&[f64; N]) -> Vec<f64>,
) -> ([f64; N], i32, usize, CovarianceWarnings) {
    let n = N;
    let mut info = 0i32;
    let mut nfev = 0usize;

    let mut ipvt = [0i32; N];
    let mut qtf = [0.0f64; N];
    let mut wa1 = [0.0f64; N];
    let mut wa2 = [0.0f64; N];
    let mut wa3 = [0.0f64; N];
    let mut diag = [0.0f64; N];

    let epsmch = DPM_PAR[0];

    let mut delta = 0.0;
    let mut xnorm = 0.0;

    if maxfev == 0 || ftol < 0.0 || xtol < 0.0 || gtol < 0.0 || factor <= 0.0 {
        return (*x, info, nfev, CovarianceWarnings::default());
    }
    if mode == 2 {
        for j in 0..n {
            if diag[j] <= 0.0 {
                return (*x, info, nfev, CovarianceWarnings::default());
            }
        }
    }

    let mut fvec = residual(x);
    let m = fvec.len();
    let ldfjac = m;

    if n == 0 || m < n || ldfjac < m {
        return (*x, info, nfev, CovarianceWarnings::default());
    }

    let mut fjac = vec![0.0; m * n];
    let mut wa4 = vec![0.0; m];

    nfev = 1;

    let mut fnorm = enorm(m, &fvec);

    let mut par = 0.0;
    let mut iter = 1;

    loop {
        fdjac2(
            m, n, x, &fvec, &mut fjac, ldfjac, epsfcn, &mut wa4, residual,
        );
        nfev += n;

        qrfac(
            m, n, &mut fjac, ldfjac, 1, &mut ipvt, &mut wa1, &mut wa2, &mut wa3,
        );

        if iter == 1 {
            if mode != 2 {
                for j in 0..n {
                    diag[j] = wa2[j];
                    if wa2[j] == 0.0 {
                        diag[j] = 1.0;
                    }
                }
            }

            for j in 0..n {
                wa3[j] = diag[j] * x[j];
            }

            xnorm = enorm(n, &wa3);
            delta = factor * xnorm;
            if delta == 0.0 {
                delta = factor;
            }
        }

        wa4.copy_from_slice(&fvec);

        for j in 0..n {
            if fjac[ldfjac * j + j] != 0.0 {
                let mut ssum = 0.0;
                for i in j..m {
                    ssum = madd(fjac[ldfjac * j + i], wa4[i], ssum);
                }
                let temp = -ssum / fjac[ldfjac * j + j];
                for i in j..m {
                    wa4[i] = madd(fjac[ldfjac * j + i], temp, wa4[i]);
                }
            }

            fjac[ldfjac * j + j] = wa1[j];
            qtf[j] = wa4[j];
        }

        let mut gnorm = 0.0;
        if fnorm != 0.0 {
            for j in 0..n {
                let l = ipvt[j] as usize;
                if wa2[l] != 0.0 {
                    let mut ssum = 0.0;
                    for i in 0..=j {
                        ssum = madd(fjac[ldfjac * j + i], qtf[i] / fnorm, ssum);
                    }
                    let cand = (ssum / wa2[l]).abs();
                    if cand > gnorm {
                        gnorm = cand;
                    }
                }
            }
        }

        if gnorm <= gtol {
            info = 4;
        }
        if info != 0 {
            return (*x, info, nfev, covariance_warnings::<N>(&fjac, ldfjac));
        }

        if mode != 2 {
            for j in 0..n {
                diag[j] = fmax(diag[j], wa2[j]);
            }
        }

        loop {
            lmpar(
                n, &mut fjac, ldfjac, &ipvt, &diag, &qtf, delta, &mut par, &mut wa1, &mut wa2,
                &mut wa3, &mut wa4,
            );

            for j in 0..n {
                wa1[j] = -wa1[j];
                wa2[j] = x[j] + wa1[j];
                wa3[j] = diag[j] * wa1[j];
            }
            let pnorm = enorm(n, &wa3);

            if iter == 1 {
                delta = fmin(delta, pnorm);
            }

            let trial = residual(&wa2);
            for (i, v) in trial.iter().enumerate() {
                wa4[i] = *v;
            }
            nfev += 1;

            let fnorm1 = enorm(m, &wa4);

            let actred = if 0.1 * fnorm1 < fnorm {
                1.0 - (fnorm1 / fnorm).powi(2)
            } else {
                -1.0
            };

            for j in 0..n {
                wa3[j] = 0.0;
                let l = ipvt[j] as usize;
                let temp = wa1[l];
                for i in 0..=j {
                    wa3[i] = madd(fjac[ldfjac * j + i], temp, wa3[i]);
                }
            }

            let temp1 = enorm(n, &wa3) / fnorm;
            let temp2 = (par.sqrt() * pnorm) / fnorm;
            let prered = madd(temp1, temp1, temp2 * temp2 / 0.5);
            let dirder = -(madd(temp1, temp1, temp2 * temp2));

            let ratio = if prered != 0.0 { actred / prered } else { 0.0 };

            let mut temp;
            if ratio <= 0.25 {
                temp = if actred < 0.0 {
                    (0.5 * dirder) / (dirder + 0.5 * actred)
                } else {
                    0.5
                };
                if 0.1 * fnorm1 >= fnorm || temp < 0.1 {
                    temp = 0.1;
                }
                delta = temp * fmin(delta, pnorm / 0.1);
                par /= temp;
            } else if par == 0.0 || ratio >= 0.75 {
                delta = pnorm / 0.5;
                par *= 0.5;
            }

            if ratio >= 0.000_1 {
                for j in 0..n {
                    x[j] = wa2[j];
                    wa2[j] = diag[j] * x[j];
                }
                fvec.copy_from_slice(&wa4);
                xnorm = enorm(n, &wa2);
                fnorm = fnorm1;
                iter += 1;
            }

            if actred.abs() <= ftol && prered <= ftol && 0.5 * ratio <= 1.0 {
                info = 1;
            }
            if delta <= xtol * xnorm {
                info = 2;
            }
            if actred.abs() <= ftol && prered <= ftol && 0.5 * ratio <= 1.0 && info == 2 {
                info = 3;
            }
            if info != 0 {
                return (*x, info, nfev, covariance_warnings::<N>(&fjac, ldfjac));
            }

            if nfev >= maxfev {
                info = 5;
            }
            if actred.abs() <= epsmch && prered <= epsmch && 0.5 * ratio <= 1.0 {
                info = 6;
            }
            if delta <= epsmch * xnorm {
                info = 7;
            }
            if gnorm <= epsmch {
                info = 8;
            }
            if info != 0 {
                return (*x, info, nfev, CovarianceWarnings::default());
            }

            if ratio < 0.000_1 {
                continue;
            }
            break;
        }
    }
}

#[inline]
fn fmax(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

#[inline]
fn fmin(a: f64, b: f64) -> f64 {
    if a < b { a } else { b }
}

fn enorm(n: usize, x: &[f64]) -> f64 {
    let rgiant = 2.0_f64.powf(63.5);
    let rdwarf = 0.5 / rgiant;

    let mut s1 = 0.0;
    let mut s2 = 0.0;
    let mut s3 = 0.0;
    let mut x1max = 0.0;
    let mut x3max = 0.0;
    let agiant = rgiant / (n as f64);

    for i in 0..n {
        let xabs = x[i].abs();
        if xabs <= rdwarf || xabs >= agiant {
            if xabs > rdwarf {
                if xabs > x1max {
                    s1 = 1.0 + s1 * (x1max / xabs).powi(2);
                    x1max = xabs;
                } else {
                    s1 += (xabs / x1max).powi(2);
                }
            } else if xabs > x3max {
                s3 = 1.0 + s3 * (x3max / xabs).powi(2);
                x3max = xabs;
            } else if xabs != 0.0 {
                s3 += (xabs / x3max).powi(2);
            }
        } else {
            s2 = madd(xabs, xabs, s2);
        }
    }

    if s1 != 0.0 {
        return x1max * (s1 + (s2 / x1max) / x1max).sqrt();
    }
    if s2 != 0.0 {
        if s2 >= x3max {
            return (s2 * (1.0 + (x3max / s2) * (x3max * s3))).sqrt();
        }
        return (x3max * ((s2 / x3max) + (x3max * s3))).sqrt();
    }
    x3max * s3.sqrt()
}

fn fdjac2<const N: usize>(
    m: usize,
    n: usize,
    x: &mut [f64; N],
    fvec: &[f64],
    fjac: &mut [f64],
    ldfjac: usize,

    epsfcn: f64,
    wa: &mut [f64],
    residual: &mut impl FnMut(&[f64; N]) -> Vec<f64>,
) {
    let epsmch = DPM_PAR[0];
    let eps = (fmax(epsfcn, epsmch)).sqrt();

    for j in 0..n {
        let temp = x[j];
        let mut h = eps * temp.abs();
        if h == 0.0 {
            h = eps;
        }
        x[j] = temp + h;
        let new_f = residual(x);

        for (i, &fi) in new_f.iter().enumerate() {
            wa[i] = fi;
        }
        x[j] = temp;
        for i in 0..m {
            fjac[ldfjac * j + i] = (wa[i] - fvec[i]) / h;
        }
    }
}

fn qrfac<const N: usize>(
    m: usize,
    n: usize,
    a: &mut [f64],
    lda: usize,
    pivot: i32,
    ipvt: &mut [i32; N],
    rdiag: &mut [f64; N],
    acnorm: &mut [f64; N],
    wa: &mut [f64; N],
) {
    let epsmch = DPM_PAR[0];

    for j in 0..n {
        acnorm[j] = enorm(m, &a[lda * j..lda * j + m]);
        rdiag[j] = acnorm[j];
        wa[j] = rdiag[j];
        if pivot != 0 {
            ipvt[j] = j as i32;
        }
    }

    let minmn = if m > n { n } else { m };
    for j in 0..minmn {
        if pivot != 0 {
            let mut kmax = j;
            for k in j..n {
                if rdiag[k] > rdiag[kmax] {
                    kmax = k;
                }
            }
            if kmax != j {
                for i in 0..m {
                    a.swap(lda * j + i, lda * kmax + i);
                }
                rdiag[kmax] = rdiag[j];
                wa[kmax] = wa[j];
                ipvt.swap(j, kmax);
            }
        }

        let mut ajnorm = enorm(m - j, &a[lda * j + j..lda * j + m]);
        if ajnorm == 0.0 {
            rdiag[j] = -ajnorm;
            continue;
        }

        if a[lda * j + j] < 0.0 {
            ajnorm = -ajnorm;
        }
        for i in j..m {
            a[lda * j + i] /= ajnorm;
        }
        a[lda * j + j] += 1.0;

        if j == n - 1 {
            rdiag[j] = -ajnorm;
            continue;
        }

        for k in (j + 1)..n {
            let mut ssum = 0.0;
            // The pinned ARM64 wheel rounds products in blocks of eight, then
            // uses fused multiply-add on the scalar tail of the column.
            let split = m - (m - j) % 8;
            for i in j..split {
                ssum += a[lda * j + i] * a[lda * k + i];
            }
            for i in split..m {
                ssum = madd(a[lda * j + i], a[lda * k + i], ssum);
            }
            let temp = ssum / a[lda * j + j];
            for i in j..m {
                a[lda * k + i] = madd(-temp, a[lda * j + i], a[lda * k + i]);
            }
            if pivot != 0 && rdiag[k] != 0.0 {
                let temp = a[lda * k + j] / rdiag[k];
                rdiag[k] *= fmax(0.0, madd(-temp, temp, 1.0)).sqrt();
                if 0.05 * (rdiag[k] / wa[k]).powi(2) <= epsmch {
                    rdiag[k] = enorm(m - j - 1, &a[lda * k + j + 1..lda * k + m]);
                    wa[k] = rdiag[k];
                }
            }
        }
        rdiag[j] = -ajnorm;
    }
}

fn lmpar<const N: usize>(
    n: usize,
    r: &mut [f64],
    ldr: usize,
    ipvt: &[i32; N],
    diag: &[f64; N],
    qtb: &[f64; N],
    delta: f64,
    par: &mut f64,
    x: &mut [f64; N],
    sdiag: &mut [f64; N],
    wa1: &mut [f64; N],
    wa2: &mut [f64],
) {
    let dwarf = DPM_PAR[1];

    let mut nsing = n;
    for j in 0..n {
        wa1[j] = qtb[j];
        if r[ldr * j + j] == 0.0 && nsing == n {
            nsing = j;
        }
        if nsing < n {
            wa1[j] = 0.0;
        }
    }

    if nsing > 0 {
        for k in 1..=nsing {
            let j = nsing - k;
            wa1[j] /= r[ldr * j + j];
            let temp = wa1[j];
            if j >= 1 {
                for i in 0..j {
                    wa1[i] = madd(-r[ldr * j + i], temp, wa1[i]);
                }
            }
        }
    }

    for j in 0..n {
        let l = ipvt[j] as usize;
        x[l] = wa1[j];
    }

    let mut iter = 0;
    for j in 0..n {
        wa2[j] = diag[j] * x[j];
    }

    let mut dxnorm = enorm(n, &wa2[..n]);
    let mut fp = dxnorm - delta;
    if fp <= 0.1 * delta {
        if iter == 0 {
            *par = 0.0;
        }
        return;
    }

    let mut parl = 0.0;
    if nsing == n {
        for j in 0..n {
            let l = ipvt[j] as usize;
            wa1[j] = diag[l] * (wa2[l] / dxnorm);
        }
        for j in 0..n {
            let mut ssum = 0.0;
            if j > 0 {
                for i in 0..j {
                    ssum = madd(r[ldr * j + i], wa1[i], ssum);
                }
            }
            wa1[j] = (wa1[j] - ssum) / r[ldr * j + j];
        }
        let temp = enorm(n, wa1);
        parl = ((fp / delta) / temp) / temp;
    }

    for j in 0..n {
        let mut ssum = 0.0;
        for i in 0..=j {
            ssum = madd(r[ldr * j + i], qtb[i], ssum);
        }
        let l = ipvt[j] as usize;
        wa1[j] = ssum / diag[l];
    }

    let gnorm = enorm(n, wa1);
    let mut paru = gnorm / delta;
    if paru == 0.0 {
        paru = dwarf / fmin(delta, 0.1);
    }

    *par = fmin(fmax(*par, parl), paru);
    if *par == 0.0 {
        *par = gnorm / dxnorm;
    }

    loop {
        iter += 1;

        if *par == 0.0 {
            *par = fmax(dwarf, paru * 0.001);
        }
        let temp = par.sqrt();

        for j in 0..n {
            wa1[j] = temp * diag[j];
        }

        qrsolv(n, r, ldr, ipvt, wa1, qtb, x, sdiag, &mut wa2[..n]);

        for j in 0..n {
            wa2[j] = diag[j] * x[j];
        }

        dxnorm = enorm(n, &wa2[..n]);
        let temp_fp = fp;
        fp = dxnorm - delta;

        if fp.abs() <= 0.1 * delta || (parl == 0.0 && fp <= temp_fp && temp_fp < 0.0) || iter == 10
        {
            if iter == 0 {
                *par = 0.0;
            }
            return;
        }

        for j in 0..n {
            let l = ipvt[j] as usize;
            wa1[j] = diag[l] * (wa2[l] / dxnorm);
        }

        for j in 0..n {
            wa1[j] /= sdiag[j];
            let temp = wa1[j];
            if j != n - 1 {
                for i in (j + 1)..n {
                    wa1[i] = madd(-r[ldr * j + i], temp, wa1[i]);
                }
            }
        }

        let temp = enorm(n, wa1);
        let parc = ((fp / delta) / temp) / temp;

        if fp > 0.0 {
            parl = fmax(parl, *par);
        }
        if fp < 0.0 {
            paru = fmin(paru, *par);
        }

        *par = fmax(parl, *par + parc);
    }
}

fn qrsolv<const N: usize>(
    n: usize,
    r: &mut [f64],
    ldr: usize,
    ipvt: &[i32; N],
    diag: &[f64; N],
    qtb: &[f64; N],
    x: &mut [f64; N],
    sdiag: &mut [f64; N],
    wa: &mut [f64],
) {
    let mut saved_diag = [0.0f64; N];

    for j in 0..n {
        for i in j..n {
            r[ldr * j + i] = r[ldr * i + j];
        }
        saved_diag[j] = r[ldr * j + j];
        wa[j] = qtb[j];
    }

    for j in 0..n {
        let l = ipvt[j] as usize;
        if diag[l] != 0.0 {
            sdiag[j..].fill(0.0);
            sdiag[j] = diag[l];

            let mut qtbpj = 0.0;
            for k in j..n {
                if sdiag[k] != 0.0 {
                    let (ccos, ssin);
                    if r[ldr * k + k].abs() < sdiag[k].abs() {
                        let ccotan = r[ldr * k + k] / sdiag[k];
                        ssin = 0.5 / (0.25 + 0.25 * ccotan.powi(2)).sqrt();
                        ccos = ssin * ccotan;
                    } else {
                        let ttan = sdiag[k] / r[ldr * k + k];
                        ccos = 0.5 / (0.25 + 0.25 * ttan.powi(2)).sqrt();
                        ssin = ccos * ttan;
                    }

                    r[ldr * k + k] *= ccos;
                    r[ldr * k + k] = madd(ssin, sdiag[k], r[ldr * k + k]);
                    let temp = madd(ccos, wa[k], ssin * qtbpj);
                    qtbpj = madd(-ssin, wa[k], ccos * qtbpj);
                    wa[k] = temp;

                    if k != n - 1 {
                        for i in (k + 1)..n {
                            let temp = madd(ccos, r[ldr * k + i], ssin * sdiag[i]);
                            sdiag[i] = madd(-ssin, r[ldr * k + i], ccos * sdiag[i]);
                            r[ldr * k + i] = temp;
                        }
                    }
                }
            }
        }

        sdiag[j] = r[ldr * j + j];
        r[ldr * j + j] = saved_diag[j];
    }

    let mut nsing = n;
    for j in 0..n {
        if sdiag[j] == 0.0 && nsing == n {
            nsing = j;
        }
        if nsing < n {
            wa[j] = 0.0;
        }
    }

    if nsing > 0 {
        for k in 1..=nsing {
            let j = nsing - k;
            let mut ssum = 0.0;
            if nsing > j {
                for i in (j + 1)..nsing {
                    ssum = madd(r[ldr * j + i], wa[i], ssum);
                }
            }
            wa[j] = (wa[j] - ssum) / sdiag[j];
        }
    }

    for j in 0..n {
        let l = ipvt[j] as usize;
        x[l] = wa[j];
    }
}

#[cfg(test)]
mod tests {
    use super::{CovarianceWarnings, covariance_warnings, product_warnings};

    #[test]
    fn covariance_rounding_distinguishes_overflow_from_invalid() {
        let inverse = [[1e160, -1e160, 1e160], [0., 1e160, 1e160], [0., 0., 1.]];
        for fused in [false, true] {
            let warnings = product_warnings(&inverse, fused);
            assert!(warnings.overflow);
            assert_eq!(warnings.invalid, !fused);
            assert_eq!(warnings.indeterminate, !fused);
        }
    }

    #[test]
    fn covariance_uses_upper_triangle_and_checks_singularity_first() {
        let mut r = [2.0, f64::NAN, 0.0, 1.0, 3.0, 0.0];
        assert_eq!(
            covariance_warnings::<2>(&r, 3),
            CovarianceWarnings::default()
        );
        r[0] = 1e-160;
        let warning = covariance_warnings::<2>(&r, 3);
        assert!(warning.overflow);
        assert!(!warning.indeterminate);
        r[4] = 0.0;
        let warning = covariance_warnings::<2>(&r, 3);
        assert!(warning.indeterminate);
        assert!(!warning.overflow);
    }

    #[test]
    fn covariance_can_overflow_in_sum_of_finite_squares() {
        let r = [1e-154, 0.0, 1.0, 1.0];
        assert!(covariance_warnings::<2>(&r, 2).overflow);
    }
}
