//! Coarse-grain RD vectors from native 100 bp bins (`root.py` 831–850).

use crate::rd::Counts;
use crate::{Error, Result};

const BIN_SIZE_ERR: &str = "Bin size should be positive integer divisible by 100!";

/// Native 100 bp bins per aggregated window (`bin_size // 100`).
pub(crate) fn ratio(bin_size: i64) -> Result<usize> {
    if bin_size <= 0 || bin_size % 100 != 0 {
        return Err(Error::InvalidInput(BIN_SIZE_ERR.into()));
    }
    usize::try_from(bin_size / 100).map_err(|_| Error::Overflow)
}

/// Sum native bins into wider windows; parity and unique use the same layout.
///
/// # Errors
/// Returns `InvalidInput` for unequal channel lengths or a nonpositive size
/// or a size not divisible by 100. The ratio must fit in `usize`.
pub fn aggregate(counts: &Counts, bin_size: i64) -> Result<(Vec<f64>, Vec<f64>)> {
    if counts.parity.len() != counts.unique.len() {
        return Err(Error::InvalidInput(
            "parity and unique vectors differ in length".into(),
        ));
    }
    let r = ratio(bin_size)?;
    Ok((
        aggregate_channel(&counts.parity, r),
        aggregate_channel(&counts.unique, r),
    ))
}

fn aggregate_channel(rd: &[u32], r: usize) -> Vec<f64> {
    if r == 1 {
        return rd.iter().map(|&v| f64::from(v)).collect();
    }

    // NumPy pads to the next *strictly* larger multiple of r.
    let mut out = Vec::with_capacity(rd.len() / r + 1);
    out.extend(
        rd.chunks(r)
            .map(|chunk| chunk.iter().copied().map(f64::from).sum::<f64>()),
    );
    if rd.len().is_multiple_of(r) {
        out.push(0.0);
    }
    out
}
