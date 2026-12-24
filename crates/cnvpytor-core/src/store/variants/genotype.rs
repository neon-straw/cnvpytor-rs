//! Pinned `gt_from_str` / `gt_from_list` (`utils.py`).

/// Pinned `int1`.
fn int1(x: i32) -> u8 {
    u8::from(x == 1)
}

/// Pinned `gt_from_str`.
pub fn from_str(gt: &str) -> u8 {
    let bytes = gt.as_bytes();
    if bytes.len() < 3 {
        return 0;
    }
    let phased = bytes[1] == b'|';
    let sep = if phased { '|' } else { '/' };
    let haps: Vec<u8> = gt
        .split(sep)
        .filter_map(|part| part.parse::<i32>().ok())
        .map(int1)
        .collect();
    // The string path preserves the phase bit even for a reference homozygote.
    from_haps(&haps, phased) | (u8::from(phased) * 4)
}

/// Pinned `gt_from_list`.
pub fn from_haps(haps: &[u8], phased: bool) -> u8 {
    let ones: u32 = haps.iter().map(|&h| u32::from(h)).sum();
    let n = haps.len() as u32;
    let x = u32::from(phased) * 4;
    if ones == 0 {
        return 0;
    }
    if ones == n {
        return (3 + x) as u8;
    }
    let first = u32::from(haps.first().copied().unwrap_or(0));
    (1 + u32::from(phased) * first + x) as u8
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gt_from_str_matches_p0() {
        assert_eq!(from_str("0/0"), 0);
        assert_eq!(from_str("0/1"), 1);
        assert_eq!(from_str("1/1"), 3);
        assert_eq!(from_str("0|0"), 4);
        assert_eq!(from_str("0|1"), 5);
        assert_eq!(from_str("1|0"), 6);
        assert_eq!(from_str("1|1"), 7);
    }

    #[test]
    fn gt_from_haps_matches_p0() {
        assert_eq!(from_haps(&[0, 0], true), 0);
        assert_eq!(from_haps(&[0, 0], false), 0);
        assert_eq!(from_haps(&[0, 1], true), 5);
    }
}
