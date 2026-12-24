/* The MIT License

   Copyright (C) 2003-2006, 2008-2010 by Heng Li <lh3lh3@live.co.uk>
   Copyright (C) 2016-2017, 2020, 2023 Genome Research Ltd.

   realn.c: Copyright (C) 2009-2011, 2014-2016, 2018, 2021, 2023 Genome Research Ltd.
   Portions copyright (C) 2009-2011 Broad Institute.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.
*/
//! Standard BAQ adapted from HTSlib 1.24 realn.c and probaln.c.
//! Each cell stores probabilities of a match, insertion and deletion.
//! Column k is reference offset j minus read offset i plus bw + 1.
use crate::{Error, Result};
use noodles_sam::alignment::record::cigar::{Op, op::Kind};

fn normalize(row: &mut [[f64; 3]]) {
    let sum: f64 = row.iter().flatten().sum();
    if sum > 0.0 {
        for value in row.iter_mut().flatten() {
            *value /= sum;
        }
    }
}
fn emit(a: u8, b: u8, p: f64) -> f64 {
    let canonical = |base| matches!(base, b'A' | b'C' | b'G' | b'T');
    if !canonical(a) || !canonical(b) {
        1.0
    } else if a == b {
        1.0 - p
    } else {
        p * 0.33333333333
    }
}

pub(super) fn adjust(
    reference: &[u8],
    start: usize,
    ops: &[Op],
    bases: &[u8],
    qual: &mut [u8],
) -> Result<()> {
    let n = bases.len();
    let mut expected = vec![None; n];
    let (mut x, mut y) = (start, 0);
    for op in ops {
        let kind = op.kind();
        if kind == Kind::Skip {
            return Ok(());
        }
        if kind.consumes_read() {
            if y + op.len() > n {
                return Err(Error::Format("CIGAR exceeds sequence".into()));
            }
            if kind.consumes_reference() {
                for (offset, v) in expected[y..y + op.len()].iter_mut().enumerate() {
                    *v = Some(x + offset);
                }
            }
            y += op.len();
        }
        if kind.consumes_reference() {
            x += op.len();
        }
    }
    let mut aligned = expected
        .iter()
        .enumerate()
        .filter_map(|(i, &v)| v.map(|j| (i, j)));
    let Some((yb, xb)) = aligned.next() else {
        return Ok(());
    };
    let (ye, xe) = aligned.next_back().unwrap_or((yb, xb));
    let diff = (xe - xb).abs_diff(ye - yb);
    let mut bw = if diff > 7 { diff + 3 } else { 7 };
    let mut left = xb.saturating_sub(yb + bw / 2);
    let mut right = xe + n - ye + bw / 2;
    left += (right - left).saturating_sub(n + bw) / 2;
    right -= (right - left).saturating_sub(n + bw) / 2;
    let Some(seq) = reference.get(left..right.min(reference.len())) else {
        return Ok(());
    };
    let m = seq.len();
    if m == 0 {
        return Ok(());
    }
    bw = bw.min(m.max(n)).max(m.abs_diff(n));
    let width = 2 * bw + 3;
    let size = n.checked_mul(width).ok_or(Error::Overflow)?;
    let mut forward = Vec::new();
    forward
        .try_reserve_exact(size)
        .map_err(|_| Error::Overflow)?;
    forward.resize(size, [0.0; 3]);
    let d = if n > 1000 { 1e-7 } else { 0.001 };
    let e = 0.1;
    let t = 1.0 - 1.0 / (2 * n + 2) as f64;
    let (mm, mi, md, im, ii, dm, dd) = (
        (1.0 - 2.0 * d) * t,
        d * t,
        d * t,
        (1.0 - e) * t,
        e * t,
        1.0 - e,
        e,
    );
    let range = |i: usize| i.saturating_sub(bw)..m.min(i + bw + 1);
    let errors: Vec<_> = qual
        .iter()
        .map(|&q| 10f64.powf(-f64::from(q) / 10.0))
        .collect();
    for i in 0..n {
        let (previous, rest) = forward.split_at_mut(i * width);
        let row = &mut rest[..width];
        for j in range(i) {
            let k = j + bw + 1 - i;
            let p = emit(bases[i], seq[j], errors[i]);
            if i == 0 {
                row[k] = [p * (1.0 - d), 0.25 * d, 0.0];
                continue;
            }
            let prev = &previous[(i - 1) * width..];
            let [a, b, c] = prev[k];
            row[k] = [
                p * (a * mm + b * im + c * dm),
                0.25 * (prev[k + 1][0] * mi + prev[k + 1][1] * ii),
                row[k - 1][0] * md + row[k - 1][2] * dd,
            ];
        }
        normalize(row);
    }
    let mut next = vec![[0.0; 3]; width];
    let mut back = next.clone();
    for i in (0..n).rev() {
        back.fill([0.0; 3]);
        let mut best = (0.0, None);
        let mut sum = 0.0;
        for j in range(i).rev() {
            let k = j + bw + 1 - i;
            back[k] = if i + 1 == n {
                [1.0, 1.0, 0.0]
            } else {
                let a = if j + 1 < m {
                    emit(bases[i + 1], seq[j + 1], errors[i + 1]) * next[k][0]
                } else {
                    0.0
                };
                let b = 0.25 * next[k - 1][1];
                let c = back[k + 1][2];
                [a * mm + b * mi + c * md, a * im + b * ii, a * dm + c * dd]
            };
            let f = forward[i * width + k];
            let matched = f[0] * back[k][0];
            let inserted = f[1] * back[k][1];
            sum += matched + inserted;
            if inserted > best.0 {
                best = (inserted, None);
            }
            if matched >= best.0 {
                best = (matched, Some(left + j));
            }
        }
        if expected[i].is_some() {
            let cap = if best.1 == expected[i] && sum > 0.0 {
                (-4.343 * (1.0_f64 - (best.0 / sum).min(1.0)).ln()).round() as u8
            } else {
                0
            };
            qual[i] = qual[i].min(cap);
        }
        normalize(&mut back);
        std::mem::swap(&mut back, &mut next);
    }
    Ok(())
}
