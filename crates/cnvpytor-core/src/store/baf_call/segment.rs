//! BAF segmentation (`root.py` `call_baf` / `call_2d` merger loops).

use super::math::{beta_overlap, likelihood_overlap, normal_merge, normal_overlap};

const SEGMENT_GAP_UNPHASED: f64 = 0.1;
const SEGMENT_GAP_PHASED: f64 = 0.3;
const BETA_OVERLAP_DX: f64 = 0.001;

pub struct UnphasedSegmentation {
    pub adjacent_count: usize,
    pub segments: Vec<Vec<usize>>,
    pub level: Vec<f64>,
    pub error: Vec<f64>,
    pub likelihood: Vec<Vec<f64>>,
    pub invalid_adjacent: bool,
}

pub struct PhasedSegmentation {
    pub adjacent_count: usize,
    pub segments: Vec<Vec<usize>>,
    pub level: Vec<f64>,
    pub error: Vec<f64>,
    pub rcounts: Vec<(u64, u64)>,
    pub flipped_bins: Vec<usize>,
}

/// Build per-bin RD error vector (pinned `call_baf`).
pub fn bin_errors(levels: &[f64], rd_std: f64) -> Vec<f64> {
    typed_bin_errors(levels, rd_std, false)
}

pub fn typed_bin_errors(levels: &[f64], rd_std: f64, single: bool) -> Vec<f64> {
    levels
        .iter()
        .enumerate()
        .map(|(i, &level)| {
            let local = if i > 0 && i + 1 < levels.len() {
                (level - levels[i - 1])
                    .abs()
                    .min((levels[i + 1] - level).abs())
            } else {
                0.
            };
            // NumPy computes sqrt and square before promotion by the RD statistic.
            let variance = if single {
                f64::from((level as f32).sqrt().powi(2))
            } else {
                level.sqrt().powi(2)
            };
            let local = if single {
                f64::from(local as f32)
            } else {
                local
            };
            (variance + rd_std.powi(2) + (local / 2.).powi(2)).sqrt()
        })
        .collect()
}

type UnphasedPairOverlap = fn(&[f64], &[f64], &[Vec<f64>], usize, usize) -> f64;

fn pair_overlap_baf_only(
    _level: &[f64],
    _error: &[f64],
    likelihood: &[Vec<f64>],
    i: usize,
    j: usize,
) -> f64 {
    likelihood_overlap(&likelihood[i], &likelihood[j])
}

fn pair_overlap_combined_unphased(
    level: &[f64],
    error: &[f64],
    likelihood: &[Vec<f64>],
    i: usize,
    j: usize,
) -> f64 {
    normal_overlap(level[i], error[i], level[j], error[j])
        * likelihood_overlap(&likelihood[i], &likelihood[j])
}

fn segment_unphased_impl(
    mut level: Vec<f64>,
    mut error: Vec<f64>,
    mut likelihood: Vec<Vec<f64>>,
    mut segments: Vec<Vec<usize>>,
    overlap_min: f64,
    max_distance: f64,
    pair_overlap: UnphasedPairOverlap,
) -> UnphasedSegmentation {
    let mut overlaps: Vec<f64> = (0..segments.len().saturating_sub(1))
        .map(|i| pair_overlap(&level, &error, &likelihood, i, i + 1))
        .collect();

    while !overlaps.is_empty() {
        let maxo = overlaps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if maxo < overlap_min {
            break;
        }
        let i = overlaps
            .iter()
            .position(|&v| v == maxo)
            .expect("max overlap index");
        merge_unphased_pair(
            &mut level,
            &mut error,
            &mut likelihood,
            &mut segments,
            i,
            i + 1,
        );
        overlaps.remove(i);
        if i < overlaps.len() {
            overlaps[i] = pair_overlap(&level, &error, &likelihood, i, i + 1);
        }
        if i > 0 {
            overlaps[i - 1] = pair_overlap(&level, &error, &likelihood, i - 1, i);
        }
    }

    let adjacent_count = segments.len();
    let invalid_adjacent = likelihood.iter().flatten().any(|v| v.is_nan());
    merge_distant_unphased(
        &mut level,
        &mut error,
        &mut likelihood,
        &mut segments,
        overlap_min,
        max_distance,
        pair_overlap,
    );

    UnphasedSegmentation {
        invalid_adjacent,
        adjacent_count,
        segments,
        level,
        error,
        likelihood,
    }
}

fn merge_unphased_pair(
    level: &mut Vec<f64>,
    error: &mut Vec<f64>,
    likelihood: &mut Vec<Vec<f64>>,
    segments: &mut Vec<Vec<usize>>,
    i: usize,
    j: usize,
) {
    let (nl, ne) = normal_merge(level[i], error[i], level[j], error[j]);
    let nlh: Vec<f64> = likelihood[i]
        .iter()
        .zip(&likelihood[j])
        .map(|(a, b)| a * b)
        .collect();
    let sum: f64 = super::super::baf::sum(&nlh);
    level[i] = nl;
    error[i] = ne;
    likelihood[i] = nlh.iter().map(|v| v / sum).collect();
    let tail = std::mem::take(&mut segments[j]);
    segments[i].extend(tail);
    level.remove(j);
    error.remove(j);
    likelihood.remove(j);
    segments.remove(j);
}

pub fn segment_unphased(
    level: Vec<f64>,
    error: Vec<f64>,
    likelihood: Vec<Vec<f64>>,
    segments: Vec<Vec<usize>>,
    overlap_min: f64,
) -> UnphasedSegmentation {
    segment_unphased_impl(
        level,
        error,
        likelihood,
        segments,
        overlap_min,
        SEGMENT_GAP_UNPHASED,
        pair_overlap_baf_only,
    )
}

pub fn combined_unphased(
    level: Vec<f64>,
    error: Vec<f64>,
    likelihood: Vec<Vec<f64>>,
    segments: Vec<Vec<usize>>,
    overlap_min: f64,
) -> UnphasedSegmentation {
    segment_unphased_impl(
        level,
        error,
        likelihood,
        segments,
        overlap_min,
        SEGMENT_GAP_UNPHASED,
        pair_overlap_combined_unphased,
    )
}

fn merge_distant_unphased(
    level: &mut Vec<f64>,
    error: &mut Vec<f64>,
    likelihood: &mut Vec<Vec<f64>>,
    segments: &mut Vec<Vec<usize>>,
    overlap_min: f64,
    max_distance: f64,
    pair_overlap: UnphasedPairOverlap,
) {
    let mut ons = usize::MAX;
    loop {
        let mut overlaps = Vec::new();
        for i in 0..segments.len() {
            for j in i + 1..segments.len() {
                let gap = segments[j][0] as isize - segments[i].last().copied().unwrap() as isize;
                if (gap as f64) < max_distance * (segments[i].len() + segments[j].len()) as f64 {
                    overlaps.push(pair_overlap(level, error, likelihood, i, j));
                }
            }
        }
        if overlaps.is_empty() {
            break;
        }
        let maxo = overlaps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if maxo < overlap_min {
            break;
        }
        let mut i = 0;
        let mut j = 1;
        while i < segments.len().saturating_sub(1) {
            let gap = segments[j][0] as isize - segments[i].last().copied().unwrap() as isize;
            if (gap as f64) < max_distance * (segments[i].len() + segments[j].len()) as f64
                && pair_overlap(level, error, likelihood, i, j) == maxo
            {
                merge_unphased_pair(level, error, likelihood, segments, i, j);
                segments[i].sort_unstable();
                if j >= segments.len() {
                    i += 1;
                    j = i + 1;
                }
            } else {
                j += 1;
                if j >= segments.len() {
                    i += 1;
                    j = i + 1;
                }
            }
        }
        if ons == segments.len() {
            break;
        }
        ons = segments.len();
    }
}

#[derive(Clone, Copy)]
enum PhasedMode {
    BafOnly,
    Combined,
}

fn pair_overlap_phased_adjacent(
    level: &[f64],
    error: &[f64],
    rcounts: &[(u64, u64)],
    i: usize,
    mode: PhasedMode,
) -> f64 {
    let baf = beta_overlap(rcounts[i], rcounts[i + 1], BETA_OVERLAP_DX);
    match mode {
        PhasedMode::BafOnly => baf,
        PhasedMode::Combined => {
            normal_overlap(level[i], error[i], level[i + 1], error[i + 1]) * baf
        }
    }
}

fn pair_overlap_phased_distant(
    level: &[f64],
    error: &[f64],
    rcounts: &[(u64, u64)],
    i: usize,
    j: usize,
    mode: PhasedMode,
    correct_hap_flips: bool,
) -> f64 {
    let direct = beta_overlap(rcounts[i], rcounts[j], BETA_OVERLAP_DX);
    let flip = beta_overlap(rcounts[i], (rcounts[j].1, rcounts[j].0), BETA_OVERLAP_DX);
    match mode {
        PhasedMode::BafOnly => {
            if correct_hap_flips {
                direct.max(flip)
            } else {
                direct
            }
        }
        PhasedMode::Combined => {
            let rd = normal_overlap(level[i], error[i], level[j], error[j]);
            if correct_hap_flips {
                rd * direct.max(flip)
            } else {
                rd * direct
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn pair_overlap_phased_merge_match(
    level: &[f64],
    error: &[f64],
    rcounts: &[(u64, u64)],
    i: usize,
    j: usize,
    maxo: f64,
    mode: PhasedMode,
    correct_hap_flips: bool,
) -> bool {
    let direct = beta_overlap(rcounts[i], rcounts[j], BETA_OVERLAP_DX);
    let flip = beta_overlap(rcounts[i], (rcounts[j].1, rcounts[j].0), BETA_OVERLAP_DX);
    match mode {
        PhasedMode::BafOnly => direct == maxo || (correct_hap_flips && flip == maxo),
        PhasedMode::Combined => {
            let rd = normal_overlap(level[i], error[i], level[j], error[j]);
            rd * direct == maxo || (correct_hap_flips && rd * flip == maxo)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn segment_phased_impl(
    mut level: Vec<f64>,
    mut error: Vec<f64>,
    mut rcounts: Vec<(u64, u64)>,
    mut segments: Vec<Vec<usize>>,
    overlap_min: f64,
    max_distance: f64,
    correct_hap_flips: bool,
    mode: PhasedMode,
) -> PhasedSegmentation {
    let mut flipped = std::collections::HashSet::new();
    let mut overlaps: Vec<f64> = (0..rcounts.len().saturating_sub(1))
        .map(|i| pair_overlap_phased_adjacent(&level, &error, &rcounts, i, mode))
        .collect();

    while !overlaps.is_empty() {
        let maxo = overlaps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if maxo < overlap_min {
            break;
        }
        let i = overlaps
            .iter()
            .position(|&v| v == maxo)
            .expect("max overlap");
        merge_phased_pair(
            &mut level,
            &mut error,
            &mut rcounts,
            &mut segments,
            i,
            i + 1,
        );
        overlaps.remove(i);
        if i < overlaps.len() {
            overlaps[i] = pair_overlap_phased_adjacent(&level, &error, &rcounts, i, mode);
            if i > 0 {
                overlaps[i - 1] =
                    pair_overlap_phased_adjacent(&level, &error, &rcounts, i - 1, mode);
            }
        }
    }

    let adjacent_count = segments.len();
    merge_distant_phased(
        &mut level,
        &mut error,
        &mut rcounts,
        &mut segments,
        overlap_min,
        max_distance,
        correct_hap_flips,
        mode,
        &mut flipped,
    );

    PhasedSegmentation {
        adjacent_count,
        segments,
        level,
        error,
        rcounts,
        flipped_bins: flipped.into_iter().collect(),
    }
}

fn merge_phased_pair(
    level: &mut Vec<f64>,
    error: &mut Vec<f64>,
    rcounts: &mut Vec<(u64, u64)>,
    segments: &mut Vec<Vec<usize>>,
    i: usize,
    j: usize,
) {
    let (nl, ne) = normal_merge(level[i], error[i], level[j], error[j]);
    let nrc = (rcounts[i].0 + rcounts[j].0, rcounts[i].1 + rcounts[j].1);
    level[i] = nl;
    error[i] = ne;
    rcounts[i] = nrc;
    let tail = std::mem::take(&mut segments[j]);
    segments[i].extend(tail);
    level.remove(j);
    error.remove(j);
    rcounts.remove(j);
    segments.remove(j);
}

pub fn segment_phased(
    level: Vec<f64>,
    error: Vec<f64>,
    rcounts: Vec<(u64, u64)>,
    segments: Vec<Vec<usize>>,
    overlap_min: f64,
    correct_hap_flips: bool,
) -> PhasedSegmentation {
    segment_phased_impl(
        level,
        error,
        rcounts,
        segments,
        overlap_min,
        SEGMENT_GAP_PHASED,
        correct_hap_flips,
        PhasedMode::BafOnly,
    )
}

pub fn combined_phased(
    level: Vec<f64>,
    error: Vec<f64>,
    rcounts: Vec<(u64, u64)>,
    segments: Vec<Vec<usize>>,
    overlap_min: f64,
    correct_hap_flips: bool,
) -> PhasedSegmentation {
    segment_phased_impl(
        level,
        error,
        rcounts,
        segments,
        overlap_min,
        SEGMENT_GAP_PHASED,
        correct_hap_flips,
        PhasedMode::Combined,
    )
}

#[allow(clippy::too_many_arguments)]
fn merge_distant_phased(
    level: &mut Vec<f64>,
    error: &mut Vec<f64>,
    rcounts: &mut Vec<(u64, u64)>,
    segments: &mut Vec<Vec<usize>>,
    overlap_min: f64,
    max_distance: f64,
    correct_hap_flips: bool,
    mode: PhasedMode,
    flipped: &mut std::collections::HashSet<usize>,
) {
    let mut ons = usize::MAX;
    loop {
        let mut overlaps = Vec::new();
        for i in 0..segments.len() {
            for j in i + 1..segments.len() {
                let gap =
                    segments[j][0] as isize - segments[i].last().copied().unwrap() as isize - 1;
                if (gap as f64) < max_distance * (segments[i].len() + segments[j].len()) as f64 {
                    overlaps.push(pair_overlap_phased_distant(
                        level,
                        error,
                        rcounts,
                        i,
                        j,
                        mode,
                        correct_hap_flips,
                    ));
                }
            }
        }
        if overlaps.is_empty() {
            break;
        }
        let maxo = overlaps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if maxo < overlap_min {
            break;
        }
        let mut i = 0;
        let mut j = 1;
        while i < segments.len().saturating_sub(1) {
            let gap = segments[j][0] as isize - segments[i].last().copied().unwrap() as isize - 1;
            let matches = (gap as f64)
                < max_distance * (segments[i].len() + segments[j].len()) as f64
                && pair_overlap_phased_merge_match(
                    level,
                    error,
                    rcounts,
                    i,
                    j,
                    maxo,
                    mode,
                    correct_hap_flips,
                );
            if matches {
                let flip_score =
                    beta_overlap(rcounts[i], (rcounts[j].1, rcounts[j].0), BETA_OVERLAP_DX);
                let use_flip = correct_hap_flips
                    && match mode {
                        PhasedMode::BafOnly => flip_score == maxo,
                        PhasedMode::Combined => {
                            let rd = normal_overlap(level[i], error[i], level[j], error[j]);
                            rd * flip_score == maxo
                        }
                    };
                let (nl, ne) = normal_merge(level[i], error[i], level[j], error[j]);
                let mut nrc = (rcounts[i].0 + rcounts[j].0, rcounts[i].1 + rcounts[j].1);
                if use_flip {
                    nrc = (rcounts[i].0 + rcounts[j].1, rcounts[i].1 + rcounts[j].0);
                    for fb in &segments[j] {
                        if flipped.contains(fb) {
                            flipped.remove(fb);
                        } else {
                            flipped.insert(*fb);
                        }
                    }
                }
                level[i] = nl;
                error[i] = ne;
                rcounts[i] = nrc;
                let tail = std::mem::take(&mut segments[j]);
                segments[i].extend(tail);
                segments[i].sort_unstable();
                level.remove(j);
                error.remove(j);
                rcounts.remove(j);
                segments.remove(j);
                if j >= segments.len() {
                    i += 1;
                    j = i + 1;
                }
            } else {
                j += 1;
                if j >= segments.len() {
                    i += 1;
                    j = i + 1;
                }
            }
        }
        if ons == segments.len() {
            break;
        }
        ons = segments.len();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stage_one_merges_adjacent_high_overlap() {
        let lh = vec![vec![0.9, 0.1], vec![0.85, 0.15]];
        let seg = segment_unphased(
            vec![1., 1.1],
            vec![0.1, 0.1],
            lh,
            vec![vec![0], vec![1]],
            0.01,
        );
        assert_eq!(seg.segments.len(), 1);
    }

    #[test]
    fn combined_unphased_merges_when_rd_and_baf_align() {
        let lh = vec![vec![0.9, 0.1], vec![0.88, 0.12]];
        let seg = combined_unphased(
            vec![1., 1.02],
            vec![0.2, 0.2],
            lh,
            vec![vec![0], vec![2]],
            0.01,
        );
        assert_eq!(seg.segments.len(), 1);
        assert_eq!(seg.segments[0], vec![0, 2]);
    }

    #[test]
    fn combined_unphased_skips_merge_when_rd_separated() {
        let lh = vec![vec![0.9, 0.1], vec![0.88, 0.12]];
        let seg = combined_unphased(
            vec![1., 3.],
            vec![0.05, 0.05],
            lh.clone(),
            vec![vec![0], vec![1]],
            0.01,
        );
        assert_eq!(seg.segments.len(), 2);
        let baf_only = segment_unphased(
            vec![1., 3.],
            vec![0.05, 0.05],
            lh,
            vec![vec![0], vec![1]],
            0.01,
        );
        assert_eq!(
            baf_only.segments.len(),
            1,
            "baf-only should still merge on likelihood"
        );
    }

    #[test]
    fn combined_phased_respects_hap_flip_on_distant_merge() {
        let mut segments = vec![vec![0, 1], vec![3, 4]];
        let mut counts = vec![(40, 5), (5, 40)];
        // Bin 3 was already reversed, so a second flip restores it.
        let mut flipped = std::collections::HashSet::from([3]);
        merge_distant_phased(
            &mut vec![1., 1.],
            &mut vec![0.15, 0.15],
            &mut counts,
            &mut segments,
            0.001,
            SEGMENT_GAP_PHASED,
            true,
            PhasedMode::Combined,
            &mut flipped,
        );
        assert_eq!(segments, [vec![0, 1, 3, 4]]);
        assert_eq!(counts, [(80, 10)]);
        assert_eq!(flipped, std::collections::HashSet::from([4]));
    }

    #[test]
    fn combined_phased_excludes_gap_at_limit() {
        let segments = vec![vec![0, 1, 2, 3, 4], vec![8, 9, 10, 11, 12]];
        let seg = combined_phased(
            vec![1., 1.],
            vec![0.15, 0.15],
            vec![(40, 5), (5, 40)],
            segments.clone(),
            0.001,
            true,
        );
        assert_eq!(seg.segments, segments);
        assert!(seg.flipped_bins.is_empty());
    }

    #[test]
    fn combined_phased_adjacent_merges_matching_rd() {
        let seg = combined_phased(
            vec![1., 1.01],
            vec![0.1, 0.1],
            vec![(20, 10), (18, 12)],
            vec![vec![0], vec![1]],
            0.001,
            false,
        );
        assert_eq!(seg.segments.len(), 1);
    }
}
