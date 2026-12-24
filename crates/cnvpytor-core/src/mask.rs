//! Strict-mask selection in native 100 bp bins (Root.calculate_histograms).
use crate::{Error, Result};

/// Scale each mean to a full window, including a partially covered last window.
pub fn masked_windows(
    parity: &[f64],
    unique: &[f64],
    compressed: &[u32],
    ratio: usize,
) -> Result<(Vec<f64>, Vec<f64>)> {
    if parity.len() != unique.len() || ratio == 0 {
        return Err(Error::Format("invalid mask input dimensions".into()));
    }
    let len = parity.len() / ratio + usize::from(ratio != 1);
    let mut p = vec![0.; len];
    let mut u = vec![0.; len];
    let mut counts = vec![0.; len];
    let mut end = 0u32;
    // mask_decompress cumulatively adds uint32 deltas and pairs adjacent endpoints.
    for &[gap, span] in compressed.as_chunks::<2>().0 {
        let begin = end.wrapping_add(gap);
        end = begin.wrapping_add(span);
        let first = (begin.wrapping_sub(1) / 100 + 2) as usize;
        let stop = (end.wrapping_sub(1) / 100) as usize;
        if first < stop && stop > parity.len() {
            return Err(Error::Format("strict mask exceeds RD signal length".into()));
        }
        for index in first..stop {
            let window = index / ratio;
            p[window] += parity[index];
            u[window] += unique[index];
            counts[window] += 1.;
        }
    }
    // Division at run time preserves the platform's sign for NumPy's 0/0.
    for (idx, count) in counts.into_iter().enumerate() {
        p[idx] = p[idx] / count * ratio as f64;
        u[idx] = u[idx] / count * ratio as f64;
    }
    Ok((p, u))
}
