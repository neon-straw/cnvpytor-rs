//! CNVpytor Root.call: thresholds, candidate refinement and per-run summaries.
use crate::partition::{mean, mean32, tail};
use crate::{Error, Result};

const NORMAL_GENOME: f64 = 2.9e9 * (1. - 0.01);

pub(crate) struct Gaps {
    pub counts: Vec<i64>,
    pub distance: Vec<i64>,
}

impl Gaps {
    pub(crate) fn new(packed: &[u8]) -> Result<Self> {
        if !packed.len().is_multiple_of(2) {
            return Err(Error::Format("odd GC/AT length".into()));
        }
        let counts: Vec<_> = packed[packed.len() / 2..]
            .iter()
            .map(|&v| 100 - i64::from(v))
            .collect();
        let mut distance = vec![i64::MAX; counts.len()];
        for reverse in [false, true] {
            let mut d = 0;
            for j in 0..counts.len() {
                let i = if reverse { counts.len() - 1 - j } else { j };
                d = if counts[i] == 0 { 0 } else { d + 100 };
                distance[i] = distance[i].min(d);
            }
        }
        Ok(Self { counts, distance })
    }
}

pub(crate) fn scientific(x: f64) -> String {
    let value = format!("{x:.6e}");
    match value.split_once('e') {
        Some((m, e)) => format!("{m}e{:+03}", e.parse::<i32>().expect("formatted exponent")),
        None => value.to_ascii_lowercase(),
    }
}

fn average(xs: &[f64], single: bool) -> f64 {
    if single {
        f64::from(mean32(&xs.iter().map(|&v| v as f32).collect::<Vec<_>>()))
    } else {
        mean(xs)
    }
}

fn e_value(center: f64, sigma: f64, values: &[f64], n: usize, single: bool) -> f64 {
    let avg = average(values, single);
    let mut sd = if single {
        let squared: Vec<_> = values
            .iter()
            .map(|&x| (x as f32 - avg as f32).powi(2))
            .collect();
        f64::from(mean32(&squared).sqrt())
    } else {
        let squared: Vec<_> = values.iter().map(|x| (x - avg).powi(2)).collect();
        mean(&squared).sqrt()
    };
    if sd == 0. {
        sd = if sigma > 0. { sigma * avg / center } else { 1. };
    }
    if sd == 0. {
        sd = 1.;
    }
    let n = n as f64;
    tail((center - avg) / sd * n.sqrt(), n - 1.) / n
}

fn gaussian(center: f64, sigma: f64, xs: &[f64], n: usize, single: bool) -> f64 {
    let low = average(xs, single) < center;
    let value = if low {
        xs.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    } else {
        xs.iter().copied().fold(f64::INFINITY, f64::min)
    };
    let x = (value - center) / (sigma * std::f64::consts::SQRT_2);
    let base = 0.5 * (1. + crate::special::erf(if low { x } else { -x }));
    crate::numpy_power::power(base, n as f64)
}

pub(crate) fn e_values(
    center: f64,
    sigma: f64,
    rd: &[f64],
    start: usize,
    end: usize,
    single: bool,
) -> (f64, f64) {
    let xs = &rd[start.min(rd.len())..end.min(rd.len())];
    let clean;
    let xs = if xs.iter().any(|x| x.is_nan()) {
        clean = xs
            .iter()
            .copied()
            .filter(|v| !v.is_nan())
            .collect::<Vec<_>>();
        clean.as_slice()
    } else {
        xs
    };
    if xs.is_empty() {
        return (f64::NAN, f64::NAN);
    }
    (
        e_value(center, sigma, xs, end - start, single),
        gaussian(center, sigma, xs, end - start, single),
    )
}

fn merge_levels(levels: &mut [f64], delta: f64) {
    loop {
        let mut border = vec![0];
        border.extend(
            levels
                .windows(2)
                .enumerate()
                .filter_map(|(i, x)| ((x[1] - x[0]).abs() > 0.01).then_some(i + 1)),
        );
        border.push(levels.len());
        let mut changed = false;
        let mut i = 0;
        while i + 2 < border.len() {
            let diff = |k: usize| (levels[border[k]] - levels[border[k + 1]]).abs();
            let v = diff(i);
            if v < delta
                && (i == 0 || v < diff(i - 1))
                && (i + 3 == border.len() || v < diff(i + 1))
            {
                let pair = &mut levels[border[i]..border[i + 2]];
                pair.fill(mean(pair));
                border.remove(i + 1);
                changed = true;
            }
            i += 1;
        }
        if !changed {
            return;
        }
    }
}

pub(crate) struct Model {
    pub center: f64,
    pub sigma: f64,
    pub bin: usize,
    pub haploid: bool,
    pub single: bool,
}

impl Model {
    fn adjust(&self, rd: &[f64], mut a: usize, mut b: usize) -> Option<(usize, usize)> {
        let limit = 0.05 * self.bin as f64 / NORMAL_GENOME;
        let score = |start, end| {
            e_value(
                self.center,
                self.sigma,
                &rd[start..end],
                end - start,
                self.single,
            )
        };
        let mut best = score(a, b);
        for _ in 0..1000 {
            if best <= limit || best.is_nan() {
                break;
            }
            let mut next = (a, b);
            // Strict improvement, in P0 priority order on equal scores.
            let mut consider = |i, j| {
                let value = score(i, j);
                if value < best {
                    best = value;
                    next = (i, j);
                }
            };
            if a > 0 {
                consider(a - 1, b);
            }
            if b - a > 2 {
                consider(a + 1, b);
                consider(a, b - 1);
            }
            if b < rd.len() {
                consider(a, b + 1);
            }
            if next == (a, b) {
                break;
            }
            (a, b) = next;
        }
        (best <= limit).then_some((a, b))
    }

    fn classify(&self, rd: &[f64], levels: &mut [f64]) -> Vec<u8> {
        let delta = if self.haploid { 0.5 } else { 0.25 } * self.center;
        merge_levels(levels, delta);
        let mut flags = vec![0; levels.len()];
        let mut b = 0;
        while b < levels.len() {
            let previous = b;
            for flag in *b"DA" {
                let a = b;
                while b < levels.len()
                    && if flag == b'D' {
                        levels[b] < self.center - delta
                    } else {
                        levels[b] > self.center + delta
                    }
                {
                    b += 1;
                }
                if b > a + 1
                    && let Some((start, end)) = self.adjust(rd, a, b)
                {
                    flags[start..end].fill(flag);
                }
            }
            if previous == b {
                b += 1;
            }
        }
        b = 0;
        while b < levels.len() {
            while b < levels.len() && flags[b] != 0 {
                b += 1;
            }
            let a = b;
            while b < levels.len() && levels[b] < self.center - delta {
                b += 1;
            }
            if b > a + 1 {
                if gaussian(self.center, self.sigma, &rd[a..b], b - a, self.single)
                    < 0.05 / NORMAL_GENOME
                {
                    flags[a..b].fill(b'd');
                }
            } else {
                b += 1;
            }
        }
        flags
    }

    fn scores(&self, rd: &[f64], a: usize, b: usize) -> [f64; 2] {
        let (e, g) = e_values(self.center, self.sigma, rd, a, b, self.single);
        [e * NORMAL_GENOME / self.bin as f64, g * NORMAL_GENOME]
    }
}

pub(crate) fn q0(total: f64, unique: f64, single: bool) -> f64 {
    if single {
        f64::from((total as f32 - unique as f32) / total as f32)
    } else {
        (total - unique) / total
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum RawType {
    F32,
    U16,
    F64,
}

impl RawType {
    fn single_ratio(self, other: Self) -> bool {
        matches!(
            (self, other),
            (Self::F32, Self::F32 | Self::U16) | (Self::U16, Self::F32)
        )
    }
}

pub(crate) struct Signals<'a> {
    pub rd: &'a [f64],
    pub levels: &'a [f64],
    pub raw: (&'a [f64], RawType),
    pub unique: (&'a [f64], RawType),
    pub gaps: Option<&'a Gaps>,
}

// Root.call uses Python's sum on NumPy scalars. Keep each addition and
// subtraction in the inferred dtype, including fixed-width wraparound.
fn region_sum((v, dtype): (&[f64], RawType), indices: &[usize]) -> (f64, bool) {
    let values = indices.iter().filter_map(|&i| v.get(i));
    match dtype {
        RawType::F32 => (f64::from(values.map(|&x| x as f32).sum::<f32>()), false),
        RawType::F64 => (values.sum::<f64>(), false),
        RawType::U16 => {
            let mut sum = 0u16;
            let mut overflow = false;
            for &x in values {
                let (next, wrapped) = sum.overflowing_add(x as u16);
                overflow |= wrapped;
                sum = next;
            }
            (f64::from(sum), overflow)
        }
    }
}

fn region_q0(input: &Signals<'_>, indices: &[usize], warnings: &mut Vec<&'static str>) -> f64 {
    let (total, wrapped) = region_sum(input.raw, indices);
    if wrapped {
        warnings.push("cnvpytor/root.py:1791: RuntimeWarning: overflow encountered in scalar add\n  if sum(rd_p[bs:b]) > 0:");
    }
    if total <= 0. || total.is_nan() {
        return -1.;
    }
    let (unique, unique_wrapped) = region_sum(input.unique, indices);
    if wrapped || unique_wrapped {
        warnings.push("cnvpytor/root.py:1792: RuntimeWarning: overflow encountered in scalar add\n  q0 = (sum(rd_p[bs:b]) - sum(rd_u[bs:b])) / sum(rd_p[bs:b])");
    }
    if input.raw.1 == RawType::U16 && input.unique.1 == RawType::U16 {
        let (diff, underflow) = (total as u16).overflowing_sub(unique as u16);
        if underflow {
            warnings.push("cnvpytor/root.py:1792: RuntimeWarning: overflow encountered in scalar subtract\n  q0 = (sum(rd_p[bs:b]) - sum(rd_u[bs:b])) / sum(rd_p[bs:b])");
        }
        f64::from(diff) / total
    } else {
        q0(total, unique, input.raw.1.single_ratio(input.unique.1))
    }
}

// TSV uses Python integers even when the HDF5 table rounds them to f64.
pub(crate) struct Call {
    pub start: u128,
    pub end: u128,
    pub fields: [f64; 13],
}

pub(crate) struct Output {
    pub merged: Vec<f64>,
    pub rows: Vec<Call>,
    pub warnings: Vec<&'static str>,
}

impl Model {
    pub(crate) fn call(&self, input: Signals<'_>, filter: bool) -> Result<Output> {
        let mut indices: Vec<_> = input
            .rd
            .iter()
            .enumerate()
            .filter_map(|(i, x)| (!filter || !x.is_nan()).then_some(i))
            .collect();
        let rd: Vec<_> = indices
            .iter()
            .map(|&i| crate::partition::nan_to_num(input.rd[i]))
            .collect();
        let mut levels: Vec<_> = input
            .levels
            .iter()
            .copied()
            .filter(|x| !filter || !x.is_nan())
            .map(crate::partition::nan_to_num)
            .collect();
        if rd.len() != levels.len() {
            return Err(Error::Format("inconsistent partition length".into()));
        }
        let flags = self.classify(&rd, &mut levels);
        indices.push(input.rd.len());
        let mut merged = vec![f64::NAN; input.rd.len()];
        let mut rows = Vec::new();
        let mut warnings = Vec::new();
        let mut b = 0;
        while b < flags.len() {
            let a = b;
            let flag = flags[a];
            while b < flags.len() && flags[b] == flag {
                b += 1;
            }
            let avg = average(&rd[a..b], self.single);
            for &i in &indices[a..b] {
                merged[i] = avg;
            }
            if flag == 0 {
                continue;
            }
            let start = self.bin as u128 * indices[a] as u128 + 1;
            let end = self.bin as u128 * indices[b] as u128;
            let size = end - start + 1;
            let [e1, e2] = self.scores(&rd, a, b);
            let trim = (1000. / self.bin as f64 + 0.5) as usize;
            let [e3, e4] = if a + 2 * trim < b {
                self.scores(&rd, a + trim, b - trim)
            } else {
                [1., 1.]
            };
            let q0 = region_q0(&input, &indices[a..b], &mut warnings);
            let (mut pn, mut dg) = (-1., -1.);
            if let Some(g) = input.gaps {
                let offset = |pos: u128| (pos / 100).min(g.counts.len() as u128) as usize;
                let range = offset(start)..offset(end);
                pn = (size as f64 - g.counts[range.clone()].iter().sum::<i64>() as f64)
                    / size as f64;
                dg = *g.distance[range]
                    .iter()
                    .min()
                    .ok_or_else(|| Error::Format("empty GC interval".into()))?
                    as f64;
            }
            if filter {
                let span = indices[b] - indices[a];
                pn = (span - (b - a)) as f64 / span as f64;
            }
            rows.push(Call {
                start,
                end,
                fields: [
                    12.,
                    if flag == b'A' { 1. } else { -1. },
                    start as f64,
                    end as f64,
                    size as f64,
                    avg / self.center,
                    e1,
                    e2,
                    e3,
                    e4,
                    q0,
                    pn,
                    dg,
                ],
            });
        }
        Ok(Output {
            merged,
            rows,
            warnings,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    fn inner_gaussian_score_matches_native_numpy() {
        // Same minimum and direction as the 100 inner bins of the KN99 E4 case.
        let mut rd = [31.; 100];
        rd[0] = 13.963985590075035;
        let score = gaussian(23.18372876045737, 8.030031700318771, &rd, 100, false);
        if crate::numpy_exp::uses_v4() {
            assert_eq!(score * NORMAL_GENOME, 4329.243965876598);
        } else {
            assert_eq!(
                score,
                0.8745482773730048_f64.powf(std::hint::black_box(100.))
            );
        }
    }

    #[test]
    fn two_bin_inner_tail_matches_stdtr() {
        let t = 3.4740203160962473;
        assert_eq!(tail(t, 1.) / 2. * NORMAL_GENOME / 100., 1280666.4623953854);
        assert_eq!(tail(-t, 1.), tail(t, 1.));
        assert_eq!(tail(0., 1.), 0.5);
    }

    #[test]
    fn equal_neighbors_do_not_break_ties() {
        let mut x = [10., 11., 12.];
        merge_levels(&mut x, 3.);
        assert_eq!(x, [10., 11., 12.]);
    }
    #[test]
    fn python_exponents_and_gaps() {
        assert_eq!(scientific(0.), "0.000000e+00");
        assert_eq!(scientific(0.005), "5.000000e-03");
        assert_eq!(
            Gaps::new(&[0, 0, 0, 0, 0, 0, 100, 0, 0, 0])
                .unwrap()
                .distance,
            [100, 0, 100, 200, 100]
        );
    }
}
