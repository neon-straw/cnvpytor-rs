//! RD-only mosaic segmentation (Root.call_mosaic).
pub(crate) struct Mosaic {
    pub segments: Vec<Vec<usize>>,
    pub levels: Vec<f64>,
    pub errors: Vec<f64>,
}

impl Mosaic {
    fn overlap(&self, i: usize, j: usize) -> f64 {
        // The caller uses normal_overlap_approx, not the CDF intersection.
        crate::numpy_exp::exp(
            -(self.levels[i] - self.levels[j]).powi(2)
                / (self.errors[i].powi(2) + self.errors[j].powi(2)),
        )
    }

    fn close(&self, i: usize, j: usize) -> bool {
        let (a, b) = (&self.segments[i], &self.segments[j]);
        b[0] as f64 - (a[a.len() - 1] as f64) < 0.3 * (a.len() + b.len()) as f64
    }

    fn merge(&mut self, i: usize, j: usize) {
        let m = self.levels[i];
        let n = self.levels.remove(j);
        let a = self.errors[i];
        let b = self.errors.remove(j);
        let denom = a * a + b * b;
        if a == 0. && b == 0. {
            self.levels[i] = 0.5 * (m + n);
        } else {
            self.levels[i] = (m * b * b + n * a * a) / denom;
            self.errors[i] = (a * a * b * b / denom).sqrt();
        }
        let rest = self.segments.remove(j);
        self.segments[i].extend(rest);
        self.segments[i].sort_unstable();
    }
}

pub(crate) fn compute(
    rd: &[f64],
    sigma: f64,
    bin: i64,
    single: bool,
    mut info: impl FnMut(&str),
) -> Option<Mosaic> {
    let mut levels = Vec::new();
    let mut segments = Vec::new();
    for (i, &x) in rd.iter().enumerate() {
        if x.is_finite() {
            levels.push(x);
            segments.push(vec![i]);
        }
    }
    if levels.len() <= 3 {
        return None;
    }
    let errors = levels
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            let local = if i == 0 || i + 1 == levels.len() {
                0.
            } else {
                (x - levels[i - 1]).abs().min((x - levels[i + 1]).abs())
            };
            // NumPy evaluates sqrt(level)**2 and diff(level) in the
            // histogram dtype before adding the float64 variance.
            let (base, local) = if single {
                (
                    f64::from((x as f32).sqrt().powi(2)),
                    f64::from(local as f32),
                )
            } else {
                (x.sqrt().powi(2), local)
            };
            (base + sigma.powi(2) + (local / 2.).powi(2)).sqrt()
        })
        .collect();
    let mut m = Mosaic {
        segments,
        levels,
        errors,
    };
    let threshold = 0.05 * bin as f64 / 3e9;
    let mut overlaps: Vec<_> = (0..m.levels.len() - 1)
        .map(|i| m.overlap(i, i + 1))
        .collect();
    while !overlaps.is_empty() {
        let mut i = 0;
        for j in 1..overlaps.len() {
            if overlaps[j] > overlaps[i] {
                i = j;
            }
        }
        if overlaps[i] < threshold {
            break;
        }
        m.merge(i, i + 1);
        overlaps.remove(i);
        if i < overlaps.len() {
            overlaps[i] = m.overlap(i, i + 1);
        }
        if i > 0 {
            overlaps[i - 1] = m.overlap(i - 1, i);
        }
    }
    info(&format!(
        "Second stage. Number of segments: {}.",
        m.levels.len()
    ));
    // In the second phase also consider disjoint segments. P0 merges every
    // remaining pair tied at the maximum in scan order, before recomputing it.
    let mut previous = None;
    for iteration in 1.. {
        let mut best = None;
        for i in 0..m.levels.len() {
            for j in i + 1..m.levels.len() {
                if m.close(i, j) {
                    let v = m.overlap(i, j);
                    if best.is_none_or(|b| v > b) {
                        best = Some(v);
                    }
                }
            }
        }
        let Some(best) = best else {
            break;
        };
        if best < threshold {
            break;
        }
        let mut i = 0;
        while i + 1 < m.levels.len() {
            let mut j = i + 1;
            while j < m.levels.len() {
                if m.close(i, j) && m.overlap(i, j) == best {
                    m.merge(i, j);
                } else {
                    j += 1;
                }
            }
            i += 1;
        }
        let count = m.levels.len();
        info(&format!(
            "Iteration: {iteration}. Number of segments: {count}."
        ));
        if previous == Some(count) {
            break;
        }
        previous = Some(count);
    }
    Some(m)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn finite_indices_survive_merging() {
        assert!(compute(&[3., f64::NAN, 4., 5.], 1., 100, false, |_| {}).is_none());
        let m = compute(&[4., 4., f64::NAN, 4., 4.], 1., 100, false, |_| {}).unwrap();
        assert_eq!(m.segments, [vec![0, 1, 3, 4]]);
        assert_eq!(m.levels, [4.]);
    }
}
