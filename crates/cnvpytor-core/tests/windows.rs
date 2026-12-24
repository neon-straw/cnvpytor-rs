//! Values from CNVpytor 1.3.2 Root.calculate_histograms, root.py:831–850.

use cnvpytor_core::Error;
use cnvpytor_core::rd::Counts;
use cnvpytor_core::windows::aggregate;

#[test]
fn exact_division_adds_a_zero_except_at_native_resolution() {
    let counts = Counts {
        parity: vec![1, 2, 3, 4],
        unique: vec![0, 1, 1, 2],
    };
    assert_eq!(
        aggregate(&counts, 100).unwrap(),
        (vec![1., 2., 3., 4.], vec![0., 1., 1., 2.])
    );
    assert_eq!(
        aggregate(&counts, 200).unwrap(),
        (vec![3., 7., 0.], vec![1., 3., 0.])
    );
}

#[test]
fn empty_channels_follow_numpy_padding() {
    let counts = Counts {
        parity: vec![],
        unique: vec![],
    };
    assert_eq!(aggregate(&counts, 100).unwrap(), (vec![], vec![]));
    assert_eq!(aggregate(&counts, 200).unwrap(), (vec![0.], vec![0.]));
}

#[test]
fn independent_channels_keep_the_partial_last_window() {
    let counts = Counts {
        parity: (1..=11).collect(),
        unique: (1..=11).map(|n| n / 2).collect(),
    };
    for (size, p, u) in [
        (500, vec![15., 40., 11.], vec![6., 19., 5.]),
        (1000, vec![55., 11.], vec![25., 5.]),
        (10000, vec![66.], vec![30.]),
        (100000, vec![66.], vec![30.]),
        (500, vec![15., 40., 11.], vec![6., 19., 5.]),
    ] {
        assert_eq!(aggregate(&counts, size).unwrap(), (p, u), "{size}");
    }
}

#[test]
fn a_large_ratio_does_not_require_iterating_over_padding() {
    let counts = Counts {
        parity: vec![7],
        unique: vec![5],
    };
    let size = i64::MAX / 100 * 100;
    assert_eq!(aggregate(&counts, size).unwrap(), (vec![7.], vec![5.]));
}

#[test]
fn both_sums_can_exceed_u32() {
    let counts = Counts {
        parity: vec![u32::MAX, u32::MAX],
        unique: vec![1, u32::MAX],
    };
    assert_eq!(
        aggregate(&counts, 200).unwrap(),
        (vec![8589934590., 0.], vec![4294967296., 0.])
    );
}

#[test]
fn rejects_invalid_sizes_and_mismatched_channels() {
    let mut counts = Counts {
        parity: vec![1],
        unique: vec![1],
    };
    for size in [0, -100, 50, 99, 150] {
        assert!(matches!(
            aggregate(&counts, size),
            Err(Error::InvalidInput(_))
        ));
    }
    counts.unique.clear();
    assert!(matches!(
        aggregate(&counts, 100),
        Err(Error::InvalidInput(_))
    ));
}
