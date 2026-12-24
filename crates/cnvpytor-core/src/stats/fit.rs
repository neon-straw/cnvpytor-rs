//! Gaussian parameters and fallback behavior of CNVpytor utils.fit_normal.
//! The pipeline consumes only the first tuple element, never the covariance.
#[path = "minpack.rs"]
pub(crate) mod minpack;

#[derive(Debug)]
pub struct Fit {
    pub p0: [f64; 3],
    pub result: [f64; 3],
    pub raw: Option<[f64; 3]>,
    pub branch: &'static str,
    pub status: Option<i32>,
    pub calls: usize,
}

/// Use maxfev = 0 for the SciPy default with three parameters.
pub fn fit_normal(xy: &[(f64, f64)], maxfev: usize) -> Fit {
    let mass = xy.iter().map(|&(_, y)| y).sum::<f64>();
    let mean = xy.iter().map(|&(x, y)| x * y).sum::<f64>() / mass;
    let sigma = (xy.iter().map(|&(x, y)| y * (x - mean).powi(2)).sum::<f64>() / mass).sqrt();
    let area = xy
        .windows(2)
        .map(|pair| pair[0].1 * (pair[1].0 - pair[0].0))
        .fold(0.0, |sum, term| sum + term);
    let p0 = if mass == 0.0 {
        [0.0; 3]
    } else {
        [area, mean, sigma]
    };
    let mut result = p0;
    let mut status = None;
    let mut calls = 0;
    let mut raw = None;
    let branch = if mass == 0.0 {
        "zero_mass"
    } else if sigma == 0.0 {
        "zero_sigma"
    } else if xy.len() < 3 {
        "insufficient_points"
    } else if xy.iter().any(|(x, y)| !x.is_finite() || !y.is_finite()) {
        "value_error"
    } else {
        let limit = match maxfev {
            0 => 200 * (p0.len() + 1),
            n => n,
        };
        let (params, info, nfev, _) = minpack::lmdif(p0, limit, |&[area, mean, sigma]| {
            // NumPy scalar power calls libm pow. LLVM otherwise replaces
            // pow(x, 2) with x*x, one ULP away on Linux for fit-004.
            let denominator = 2.0 * sigma.powf(std::hint::black_box(2.0));
            xy.iter()
                .map(|&(x, y)| {
                    area * crate::numpy_exp::exp(-(x - mean).powi(2) / denominator)
                        / std::f64::consts::TAU.sqrt()
                        / sigma
                        - y
                })
                .collect()
        });
        status = Some(info);
        raw = Some(params);
        calls = nfev;
        if !(1..=4).contains(&info) {
            "runtime_error"
        } else if params[1] <= 0.0 {
            "nonpositive_mean"
        } else {
            result = params;
            result[2] = result[2].abs();
            "fit"
        }
    };

    Fit {
        p0,
        result,
        raw,
        branch,
        status,
        calls,
    }
}
