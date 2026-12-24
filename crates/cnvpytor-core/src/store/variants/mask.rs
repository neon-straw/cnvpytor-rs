//! Strict-mask intervals for SNP flagging (`utils.mask_decompress`, `root.mask_snps`).

use super::super::snp::Site;

/// Pinned `mask_decompress`: cumulative deltas paired into `(start, end)` intervals.
pub fn decompress_intervals(compressed: &[u32]) -> Vec<(u32, u32)> {
    let mut pos = Vec::new();
    let mut sum = 0u32;
    for &delta in compressed {
        sum = sum.wrapping_add(delta);
        pos.push(sum);
    }
    pos.chunks(2)
        .filter_map(|chunk| {
            if chunk.len() == 2 {
                Some((chunk[0], chunk[1]))
            } else {
                None
            }
        })
        .collect()
}

/// Apply P-region mask bits (bit 1) per `Root.mask_snps`.
pub fn apply_p_mask(sites: &mut [Site], intervals: &[(u32, u32)]) {
    let mut mask_ix = 0usize;
    for site in sites.iter_mut() {
        while mask_ix < intervals.len() && intervals[mask_ix].1 < site.pos {
            mask_ix += 1;
        }
        if mask_ix < intervals.len()
            && intervals[mask_ix].0 < site.pos
            && site.pos < intervals[mask_ix].1.wrapping_add(1)
        {
            site.flag |= 2;
        } else {
            site.flag &= 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decompress_pairs_deltas() {
        let raw = vec![10u32, 5, 3, 2];
        assert_eq!(decompress_intervals(&raw), vec![(10, 15), (18, 20)]);
    }
}
