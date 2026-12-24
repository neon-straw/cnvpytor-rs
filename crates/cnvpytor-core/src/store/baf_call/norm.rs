//! RD normal-level estimation after segmentation (`root.py` `call_baf`).

use crate::stats::fit::fit_normal;

use super::super::baf::sum;
use super::math::percentile;

/// RD normal fit with optional genome-normalisation percentile (`call_2d` `-gnp`).
#[allow(clippy::too_many_arguments)]
pub fn fit_rd_normal_gnp(
    gstat_rd0: &[f64],
    gstat_rd_all: &[f64],
    gstat_baf: &[f64],
    gstat_baf_rd_n: &[(f64, f64, usize)],
    gstat_segments: &[Vec<usize>],
    gstat_chroms: &[&str],
    genome_norm_pct: Option<f64>,
    total_bins: usize,
    rd_by_chrom: &std::collections::HashMap<String, Vec<f64>>,
    log: fn(&str, &str, &str),
) -> (f64, f64) {
    let Some(gnp) = genome_norm_pct else {
        let data = if gstat_rd0.is_empty() {
            log(
                "root",
                "WARNING",
                "No bins with BAF=0.5! Using all bins for RD normalisation.",
            );
            gstat_rd_all
        } else {
            gstat_rd0
        };
        return fit_rd_normal_from_slice(data, true, log);
    };
    let data = {
        log(
            "root",
            "INFO",
            &format!(
                "Estimating normal RD level based on minimal normalisation percentage = {gnp:.3}"
            ),
        );
        let mut sorted = gstat_baf_rd_n.to_vec();
        sorted.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let mut cum_n = 0usize;
        let mut baf_th = 0.;
        for &(b, _, n) in &sorted {
            cum_n += n;
            baf_th = b;
            if cum_n > (total_bins as f64 * gnp) as usize {
                break;
            }
        }
        log(
            "root",
            "INFO",
            &format!("Calculated threshold for BAF = {baf_th:.3}"),
        );
        let mut collected = Vec::new();
        for (ei, &baf) in gstat_baf.iter().enumerate() {
            if baf <= baf_th {
                let chrom = gstat_chroms[ei];
                let rd = rd_by_chrom.get(chrom).map(|v| v.as_slice()).unwrap_or(&[]);
                for &bin in &gstat_segments[ei] {
                    if bin < rd.len() {
                        collected.push(rd[bin]);
                    }
                }
            }
        }
        collected
    };

    fit_rd_normal_from_slice(&data, true, log)
}

/// Returns the fitted mean and standard deviation for CN normalization.
pub fn fit_rd_normal(
    gstat_rd0: &[f64],
    gstat_rd_all: &[f64],
    log: fn(&str, &str, &str),
) -> (f64, f64) {
    let data = if gstat_rd0.is_empty() {
        log(
            "root",
            "WARNING",
            "No bins with BAF=0.5! Using all bins for RD normalisation.",
        );
        gstat_rd_all.to_vec()
    } else {
        gstat_rd0.to_vec()
    };
    fit_rd_normal_from_slice(&data, false, log)
}

fn fit_rd_normal_from_slice(
    data: &[f64],
    report_count: bool,
    log: fn(&str, &str, &str),
) -> (f64, f64) {
    let mut fitm = 0.;
    let mut fits = 0.;
    if data.is_empty() {
        return (fitm, fits);
    }
    let p1 = percentile(data, 1.);
    let p99 = percentile(data, 99.);
    let trimmed: Vec<f64> = data
        .iter()
        .copied()
        .filter(|&v| v > p1 && v < p99)
        .collect();
    if trimmed.is_empty() {
        eprintln!(
            "numpy/_core/fromnumeric.py:3862: RuntimeWarning: Mean of empty slice
  return _methods._mean(a, axis=axis, dtype=dtype,
numpy/_core/_methods.py:142: RuntimeWarning: invalid value encountered in divide
  ret = ret.dtype.type(ret / rcount)
numpy/_core/_methods.py:219: RuntimeWarning: Degrees of freedom <= 0 for slice
  ret = _var(a, axis=axis, dtype=dtype, out=out, ddof=ddof,
numpy/_core/_methods.py:178: RuntimeWarning: invalid value encountered in divide
  arrmean = um.true_divide(arrmean, div, out=arrmean,
numpy/_core/_methods.py:211: RuntimeWarning: invalid value encountered in divide
  ret = ret.dtype.type(ret / rcount)"
        );
    }
    let mean = sum(&trimmed) / trimmed.len().max(1) as f64;
    let var = if trimmed.len() < 2 {
        0.
    } else {
        sum(&trimmed
            .iter()
            .map(|v| (v - mean).powi(2))
            .collect::<Vec<_>>())
            / trimmed.len() as f64
    };
    let std = var.sqrt();
    let min = mean - 5. * std;
    let max = mean + 5. * std;
    let step = (max - min) / 100.;
    let mut edges: [f64; 101] = std::array::from_fn(|i| min + i as f64 * step);
    edges[100] = max;
    let mut counts = [0usize; 100];
    for &value in &trimmed {
        if (min..=max).contains(&value) {
            let idx = edges.partition_point(|&edge| edge <= value) - 1;
            counts[idx.min(99)] += 1;
        }
    }
    let hist: Vec<_> = edges[..100]
        .iter()
        .zip(counts)
        .map(|(&x, y)| (x, y as f64))
        .collect();
    let fit = fit_normal(&hist, 0);
    fitm = fit.result[1];
    fits = fit.result[2];
    log("root", "INFO", "Estimating normal RD level:");
    for (name, value) in [
        ("fit_mean", fitm),
        ("fit_std", fits),
        ("rd_min", data.iter().copied().fold(f64::INFINITY, f64::min)),
        (
            "rd_max",
            data.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        ),
        ("rd_01p", p1),
        ("rd_99p", p99),
        ("rd_mean", mean),
        ("rd_std", std),
    ] {
        if trimmed.is_empty() && matches!(name, "rd_mean" | "rd_std") {
            log("root", "INFO", &format!("    * {name:<8} = nan"));
        } else {
            log("root", "INFO", &format!("    * {name:<8} = {value:.4}"));
        }
    }
    if report_count {
        log("root", "INFO", &format!("    * rd_n   = {}", trimmed.len()));
    }
    log("root", "INFO", "Checking bimodal hypothesis...");
    if let Some(warning) = bimodal_warning(&hist, fit.p0, |message| eprintln!("{message}")) {
        log("utils", "WARNING", warning);
    }
    // P0 always rejects the bimodal hypothesis, even when the solver converges.
    log(
        "root",
        "INFO",
        "Fit was not successful. Rejecting hypothesis.",
    );
    log(
        "root",
        "INFO",
        &format!("Updating RD normal levels: mean = {fitm:.4}, stdev = {fits:.4} !"),
    );
    (fitm, fits)
}

/// P0 checks for two modes after fitting normal read depth. Only warnings
/// from the diagnostic fit are observable. Its parameters never replace the fit.
fn bimodal_warning(
    xy: &[(f64, f64)],
    [area, mean, sigma]: [f64; 3],
    mut runtime: impl FnMut(&'static str),
) -> Option<&'static str> {
    if sigma == 0.0 {
        return None;
    }
    let initial = [
        area / 2.0,
        mean * 0.66,
        sigma / 2.0,
        area / 2.0,
        mean * 1.33,
        sigma / 2.0,
    ];
    use crate::stats::fit::minpack::lmdif;
    let (_, status, _, warning) = lmdif(initial, 1400, |p| {
        let normal = |x: f64, a: f64, m: f64, s: f64| {
            a * crate::numpy_exp::exp(-(x - m).powi(2) / (2.0 * s.powf(std::hint::black_box(2.0))))
                / std::f64::consts::TAU.sqrt()
                / s
        };
        xy.iter()
            .map(|&(x, y)| normal(x, p[0], p[1], p[2]) + normal(x, p[3], p[4], p[5]) - y)
            .collect()
    });
    if !(1..=4).contains(&status) {
        return Some("Problem with fit: Runtime Error. Return None!");
    }
    // Only the pinned Linux BLAS exposes floating-point exceptions to NumPy.
    if cfg!(all(target_os = "linux", target_arch = "x86_64")) {
        if warning.overflow {
            runtime(
                "scipy/optimize/_minpack_py.py:498: RuntimeWarning: overflow encountered in matmul\n  cov_x = invR @ invR.T",
            );
        }
        if warning.invalid {
            runtime(
                "scipy/optimize/_minpack_py.py:498: RuntimeWarning: invalid value encountered in matmul\n  cov_x = invR @ invR.T",
            );
        }
    }
    warning
        .indeterminate
        .then_some("Problem with fit: OptimizeWarning. Return None!")
}

#[cfg(test)]
mod tests {
    use super::{bimodal_warning, fit_normal};

    fn bimodal_messages() -> [Vec<&'static str>; 3] {
        // Sparse bins from the phased and unphased synthetic CLI fixtures.
        let phased = [
            31, 35, 38, 39, 42, 47, 49, 49, 51, 52, 52, 54, 56, 59, 62, 63, 67,
        ];
        let unphased = [
            32, 36, 37, 39, 40, 41, 43, 48, 50, 50, 51, 52, 53, 53, 55, 57, 60, 63, 64, 68,
        ];
        let replay = |min: f64, step: f64, bins: &[usize], shift: f64| {
            let mut hist: Vec<_> = (0..100)
                .map(|i| (min + i as f64 * step + shift, 0.0))
                .collect();
            for &i in bins {
                hist[i].1 += 1.0;
            }
            let mut messages = Vec::new();
            let warning = bimodal_warning(&hist, fit_normal(&hist, 0).p0, |message| {
                messages.push(message)
            });
            messages.extend(warning);
            messages
        };
        let single = replay(475.2218126493554, 0.9908578646599512, &phased, 0.);
        let mixed = replay(484.5235290592325, 0.9815294188153507, &unphased, 0.);
        let shifted = replay(475.2218126493554, 0.9908578646599512, &phased, 154.);
        [single, mixed, shifted]
    }

    #[test]
    fn bimodal_covariance_diagnostics_match_pinned_scipy() {
        const OVERFLOW: &str = "scipy/optimize/_minpack_py.py:498: RuntimeWarning: overflow encountered in matmul\n  cov_x = invR @ invR.T";
        const INVALID: &str = "scipy/optimize/_minpack_py.py:498: RuntimeWarning: invalid value encountered in matmul\n  cov_x = invR @ invR.T";
        const OPTIMIZE: &str = "Problem with fit: OptimizeWarning. Return None!";
        let linux = cfg!(all(target_os = "linux", target_arch = "x86_64"));
        let [single, mixed, shifted] = bimodal_messages();
        if linux {
            assert_eq!(single, [OVERFLOW]);
            if crate::stats::fit::minpack::fused_covariance() {
                // Native Linux P0, combined-selection-unphased at 500 bp.
                assert_eq!(mixed, [OVERFLOW]);
            } else {
                assert_eq!(mixed, [OVERFLOW, INVALID, OPTIMIZE]);
            }
            assert_eq!(shifted, [OVERFLOW, INVALID, OPTIMIZE]);
        } else {
            assert!(single.is_empty());
            assert!(mixed.is_empty());
            assert_eq!(shifted, [OPTIMIZE]);
        }
    }
}
