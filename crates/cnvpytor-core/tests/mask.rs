//! Pinned P0 strict-mask windows (Root.calculate_histograms, root.py:1047–1081).

use cnvpytor_core::gc::{correct, percentages};
use cnvpytor_core::mask::masked_windows;
use hdf5::{File, H5Type};
use std::path::PathBuf;

#[test]
fn interval_endpoints_select_the_p0_native_positions() {
    let parity = [1., 2., 3., 4., 5., 6.];
    let unique = [0., 1., 0., 2., 0., 3.];

    // Delta-encoded [100, 500] covers indices 2 and 3. Moving both
    // endpoints one base right covers indices 3 and 4 instead.
    let (p, u) = masked_windows(&parity, &unique, &[100, 400], 1).unwrap();
    assert_windows(&p, &[None, None, Some(3.), Some(4.), None, None]);
    assert_windows(&u, &[None, None, Some(0.), Some(2.), None, None]);

    let (p, u) = masked_windows(&parity, &unique, &[101, 400], 1).unwrap();
    assert_windows(&p, &[None, None, None, Some(4.), Some(5.), None]);
    assert_windows(&u, &[None, None, None, Some(2.), Some(0.), None]);
}

#[test]
fn empty_windows_follow_p0_padding() {
    let (p, u) = masked_windows(&[], &[], &[], 1).unwrap();
    assert_windows(&p, &[]);
    assert_windows(&u, &[]);

    let (p, u) = masked_windows(&[], &[], &[], 2).unwrap();
    assert_windows(&p, &[None]);
    assert_windows(&u, &[None]);

    let (p, u) = masked_windows(&[1., 2., 3.], &[0., 1., 2.], &[], 2).unwrap();
    assert_windows(&p, &[None, None]);
    assert_windows(&u, &[None, None]);
}

#[test]
fn partial_windows_scale_the_covered_mean_by_the_full_ratio() {
    let parity = [1., 2., 3., 4., 5., 6., 7.];
    let unique = [0., 1., 0., 0., 2., 1., 2.];
    // [1, 701] selects indices 2..7, so the first and last windows
    // each have only one covered position.
    let (p, u) = masked_windows(&parity, &unique, &[1, 700], 3).unwrap();
    assert_windows(&p, &[Some(9.), Some(15.), Some(21.)]);
    assert_windows(&u, &[Some(0.), Some(3.), Some(6.)]);

    // At exact division the extra window is present, with no coverage.
    let (p, u) = masked_windows(&parity[..6], &unique[..6], &[1, 600], 3).unwrap();
    assert_windows(&p, &[Some(9.), Some(15.), None]);
    assert_windows(&u, &[Some(0.), Some(3.), None]);
}

#[test]
fn masked_rd_matches_python_bitwise() {
    let oracle = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures");
    // NumPy's empty-window NaN has a platform-specific sign bit.
    let fixture = if cfg!(all(target_os = "linux", target_arch = "x86_64")) {
        "his-linux-x86_64.pytor"
    } else {
        "his.pytor"
    };
    let his = File::open(oracle.join(fixture)).expect("open Python histogram fixture");
    let parity = read_signal::<f64>(&his, "his_rd_p_chr1_100");
    let unique = read_signal::<f64>(&his, "his_rd_u_chr1_100");
    let mask = read_signal::<u32>(&his, "chr1_mask");
    let packed_gc = read_signal::<u8>(&his, "chr1_gc");

    for size in [100, 200, 500, 1000, 10000, 100000] {
        let ratio = size / 100;
        let (p, u) = masked_windows(&parity, &unique, &mask, ratio)
            .unwrap_or_else(|error| panic!("masked_windows at {size} bp: {error}"));
        assert_signal(&his, &format!("his_rd_p_chr1_{size}_mask"), &p);
        assert_signal(&his, &format!("his_rd_u_chr1_{size}_mask"), &u);

        let gc = percentages(&packed_gc, ratio)
            .unwrap_or_else(|error| panic!("percentages at {size} bp: {error}"));
        let factors = read_signal::<f64>(&his, &format!("gc_corr_{size}_auto"));
        let corrected = correct(&p, &gc, &factors)
            .unwrap_or_else(|error| panic!("correct at {size} bp: {error}"));
        assert_signal(&his, &format!("his_rd_p_chr1_{size}_GC_mask"), &corrected);
    }
}

fn assert_windows(actual: &[f64], expected: &[Option<f64>]) {
    assert_eq!(actual.len(), expected.len(), "window count");
    for (index, (&actual, expected)) in actual.iter().zip(expected).enumerate() {
        if let Some(expected) = expected {
            assert_eq!(actual.to_bits(), expected.to_bits(), "window {index}");
        } else {
            assert!(
                actual.is_nan(),
                "window {index}: expected NaN, got {actual}"
            );
        }
    }
}

fn read_signal<T: H5Type>(file: &File, name: &str) -> Vec<T> {
    let dataset = file
        .dataset(name)
        .unwrap_or_else(|error| panic!("open {name}: {error}"));
    assert_eq!(dataset.ndim(), 1, "{name}: expected a vector");
    dataset
        .read_raw()
        .unwrap_or_else(|error| panic!("read {name}: {error}"))
}

fn assert_signal(file: &File, name: &str, actual: &[f64]) {
    let expected = read_signal::<f64>(file, name);
    assert_eq!(actual.len(), expected.len(), "{name}: window count");
    for (index, (&actual, expected)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "{name}[{index}]: Rust {actual:?} ({:016x}), P0 {expected:?} ({:016x})",
            actual.to_bits(),
            expected.to_bits(),
        );
    }
}
