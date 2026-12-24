//! Single-contig read-depth counters and fragment-length histogram (pinned Python semantics).

use crate::{Error, Result};

/// Row count for `read_frg_len` (reference length axis); valid indices are `0..HIST_REF_LEN_MAX`.
pub const HIST_REF_LEN_MAX: usize = 300;
/// Column count for `read_frg_len` (absolute template length axis); valid indices are `0..HIST_TLEN_MAX`.
pub const HIST_TLEN_MAX: usize = 5000;

/// Flat fragment-length histogram (`HIST_REF_LEN_MAX * HIST_TLEN_MAX` cells).
pub type Histogram = Vec<f64>;

/// SAM/BAM-style alignment fields needed for RD on one reference sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Alignment {
    /// 0-based inclusive reference start.
    pub start: u64,
    /// 0-based exclusive reference end (from CIGAR).
    pub end: u64,
    pub mapq: u8,
    pub flags: u16,
    pub tlen: i32,
}

/// Per-contig parity and unique RD vectors (`floor(L/100) + 1` elements each).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Counts {
    pub parity: Vec<u32>,
    pub unique: Vec<u32>,
}

impl Counts {
    /// Allocate zero counters for a reference sequence of `length` bases.
    pub fn new(length: u64) -> Result<Self> {
        let bins = (length / 100) + 1;
        let len = usize::try_from(bins).map_err(|_| Error::Overflow)?;
        let mut parity = Vec::new();
        parity.try_reserve_exact(len).map_err(|_| Error::Overflow)?;
        parity.resize(len, 0);
        let mut unique = Vec::new();
        unique.try_reserve_exact(len).map_err(|_| Error::Overflow)?;
        unique.resize(len, 0);
        Ok(Self { parity, unique })
    }

    /// Apply one alignment to `counts` and `hist`.
    ///
    /// Mirrors pinned `cnvpytor.bam.Bam.read_chromosome` (`bam.py` lines 102–116).
    ///
    /// Returns `Ok(false)` when the midpoint lies past the allocated RD vector
    /// (caller should emit an `Out of bound` warning like the Python reference).
    pub fn add(&mut self, a: Alignment, hist: &mut Histogram) -> Result<bool> {
        const FULL_HIST_LEN: usize = HIST_REF_LEN_MAX * HIST_TLEN_MAX;

        if a.end < a.start {
            return Err(Error::InvalidInput("reference end precedes start".into()));
        }
        if self.parity.len() != self.unique.len() {
            return Err(Error::InvalidInput(
                "parity and unique vectors differ in length".into(),
            ));
        }
        if hist.len() != FULL_HIST_LEN {
            return Err(Error::InvalidInput(format!(
                "histogram length must be {FULL_HIST_LEN}, got {}",
                hist.len()
            )));
        }

        let ref_len = a.end - a.start;
        if a.tlen != 0 && ref_len != 0 {
            let fl = i64::from(a.tlen).unsigned_abs();
            if ref_len < HIST_REF_LEN_MAX as u64 && fl < HIST_TLEN_MAX as u64 {
                let row = usize::try_from(ref_len).map_err(|_| Error::Overflow)?;
                let col = usize::try_from(fl).map_err(|_| Error::Overflow)?;
                let idx = row
                    .checked_mul(HIST_TLEN_MAX)
                    .and_then(|base| base.checked_add(col))
                    .ok_or(Error::Overflow)?;
                hist[idx] += 1.0;
            }
            if is_unmapped(a.flags) || is_secondary(a.flags) || is_duplicate(a.flags) {
                return Ok(true);
            }
        }

        // Pinned Python treats `reference_start == 0` as absent for RD.
        if a.start == 0 || a.end == 0 {
            return Ok(true);
        }

        let sum = a.start.checked_add(a.end).ok_or(Error::Overflow)?;
        let mid = sum / 200;
        let mid = usize::try_from(mid).map_err(|_| Error::Overflow)?;
        if mid >= self.parity.len() {
            return Ok(false);
        }

        let new_parity = self.parity[mid].checked_add(1).ok_or(Error::Overflow)?;
        let new_unique = if a.mapq > 0 {
            Some(self.unique[mid].checked_add(1).ok_or(Error::Overflow)?)
        } else {
            None
        };
        self.parity[mid] = new_parity;
        if let Some(u) = new_unique {
            self.unique[mid] = u;
        }
        Ok(true)
    }
}

fn is_unmapped(flags: u16) -> bool {
    flags & BAM_FUNMAP != 0
}

fn is_secondary(flags: u16) -> bool {
    flags & BAM_FSECONDARY != 0
}

fn is_duplicate(flags: u16) -> bool {
    flags & BAM_FDUP != 0
}

/// SAM flag bits used for read-depth import.
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FDUP: u16 = 1024;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;

#[cfg(test)]
mod tests {
    use super::*;

    fn fresh_histogram() -> Histogram {
        vec![0.0; HIST_REF_LEN_MAX * HIST_TLEN_MAX]
    }

    fn hist_cell(hist: &Histogram, ref_len: usize, abs_tlen: usize) -> f64 {
        assert!(ref_len < HIST_REF_LEN_MAX);
        assert!(abs_tlen < HIST_TLEN_MAX);
        hist[ref_len * HIST_TLEN_MAX + abs_tlen]
    }

    fn assert_histogram_unchanged(hist: &Histogram, before: &[f64]) {
        assert_eq!(hist.as_slice(), before);
    }

    fn feed_all(counts: &mut Counts, hist: &mut Histogram, rows: &[Alignment]) {
        for &a in rows {
            let _ = counts.add(a, hist).expect("add alignment");
        }
    }

    fn tiny_fixture_alignment() -> Alignment {
        Alignment {
            start: 10,
            end: 30,
            mapq: 60,
            flags: 0,
            tlen: 100,
        }
    }

    /// Synthetic edge contig of length 1701.
    fn p0_edge_alignments() -> Vec<Alignment> {
        vec![
            Alignment {
                start: 0,
                end: 20,
                mapq: 60,
                flags: 0,
                tlen: 100,
            },
            Alignment {
                start: 89,
                end: 109,
                mapq: 0,
                flags: 0,
                tlen: 0,
            },
            Alignment {
                start: 90,
                end: 110,
                mapq: 255,
                flags: 0,
                tlen: 0,
            },
            Alignment {
                start: 188,
                end: 212,
                mapq: 60,
                flags: 0,
                tlen: 101,
            },
            Alignment {
                start: 288,
                end: 312,
                mapq: 60,
                flags: 0,
                tlen: -102,
            },
            Alignment {
                start: 390,
                end: 406,
                mapq: 0,
                flags: 0,
                tlen: 103,
            },
            Alignment {
                start: 490,
                end: 506,
                mapq: 60,
                flags: 0,
                tlen: 104,
            },
            Alignment {
                start: 500,
                end: 520,
                mapq: 60,
                flags: BAM_FDUP,
                tlen: 105,
            },
            Alignment {
                start: 600,
                end: 620,
                mapq: 60,
                flags: BAM_FSECONDARY,
                tlen: 106,
            },
            Alignment {
                start: 700,
                end: 720,
                mapq: 60,
                flags: BAM_FSUPPLEMENTARY,
                tlen: 107,
            },
            Alignment {
                start: 800,
                end: 820,
                mapq: 0,
                flags: BAM_FDUP,
                tlen: 0,
            },
            Alignment {
                start: 900,
                end: 920,
                mapq: 60,
                flags: BAM_FSECONDARY,
                tlen: 0,
            },
            Alignment {
                start: 1000,
                end: 1020,
                mapq: 60,
                flags: 0,
                tlen: 4999,
            },
            Alignment {
                start: 1100,
                end: 1120,
                mapq: 60,
                flags: 0,
                tlen: 5000,
            },
            Alignment {
                start: 1200,
                end: 1499,
                mapq: 60,
                flags: 0,
                tlen: 108,
            },
            Alignment {
                start: 1400,
                end: 1700,
                mapq: 60,
                flags: 0,
                tlen: 109,
            },
            Alignment {
                start: 1681,
                end: 1701,
                mapq: 60,
                flags: 0,
                tlen: 0,
            },
        ]
    }

    const P0_PARITY: [u32; 18] = [1, 1, 1, 2, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1, 0];
    const P0_UNIQUE: [u32; 18] = [0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0];

    #[test]
    fn edges_parity_and_unique_match_p0_fixture() {
        let mut counts = Counts::new(1701).expect("edge contig length");
        let mut hist = fresh_histogram();
        feed_all(&mut counts, &mut hist, &p0_edge_alignments());
        assert_eq!(counts.parity, P0_PARITY);
        assert_eq!(counts.unique, P0_UNIQUE);

        let expected_hist = [
            (20, 100),
            (24, 101),
            (24, 102),
            (16, 103),
            (16, 104),
            (20, 105),
            (20, 106),
            (20, 107),
            (20, 4999),
            (299, 108),
        ];
        for &(ref_len, abs_tlen) in &expected_hist {
            assert_eq!(
                hist_cell(&hist, ref_len, abs_tlen),
                1.0,
                "cell ({ref_len}, {abs_tlen})"
            );
        }
        let nonzero: f64 = hist.iter().sum();
        assert_eq!(nonzero, expected_hist.len() as f64);
    }

    #[test]
    fn empty_contig_allocates_three_bins() {
        let counts = Counts::new(200).expect("empty contig length");
        assert_eq!(counts.parity, [0, 0, 0]);
        assert_eq!(counts.unique, [0, 0, 0]);
    }

    #[test]
    fn conditional_filter_histogram_then_duplicate_suppression() {
        let mut counts = Counts::new(1000).expect("contig");
        let mut hist = fresh_histogram();

        let series1 = [
            Alignment {
                start: 10,
                end: 30,
                mapq: 60,
                flags: 0,
                tlen: -200,
            },
            Alignment {
                start: 10,
                end: 30,
                mapq: 60,
                flags: 0,
                tlen: 200,
            },
        ];
        feed_all(&mut counts, &mut hist, &series1);
        assert_eq!(hist_cell(&hist, 20, 200), 2.0);
        assert_eq!(counts.parity[0], 2);

        counts.parity.fill(0);
        counts.unique.fill(0);
        hist.fill(0.0);
        let series2 = [
            Alignment {
                start: 10,
                end: 30,
                mapq: 60,
                flags: BAM_FDUP,
                tlen: -5000,
            },
            Alignment {
                start: 10,
                end: 30,
                mapq: 60,
                flags: BAM_FDUP,
                tlen: 5000,
            },
        ];
        feed_all(&mut counts, &mut hist, &series2);
        assert_eq!(counts.parity[0], 0);
        assert!(hist.iter().all(|&x| x == 0.0));

        let dup_zero_tlen = Alignment {
            start: 10,
            end: 30,
            mapq: 60,
            flags: BAM_FDUP,
            tlen: 0,
        };
        counts
            .add(dup_zero_tlen, &mut hist)
            .expect("duplicate TLEN 0");
        assert_eq!(counts.parity[0], 1);
        assert!(hist.iter().all(|&x| x == 0.0));
    }

    #[test]
    fn secondary_suppressed_in_rd_supplementary_not_suppressed() {
        let mut counts = Counts::new(500).expect("contig");
        let mut hist = fresh_histogram();

        let secondary = Alignment {
            start: 50,
            end: 70,
            mapq: 60,
            flags: 256,
            tlen: 150,
        };
        feed_all(&mut counts, &mut hist, &[secondary]);
        assert_eq!(counts.parity[0], 0);
        assert_eq!(hist_cell(&hist, 20, 150), 1.0);

        counts.parity.fill(0);
        counts.unique.fill(0);
        hist.fill(0.0);
        let supplementary = Alignment {
            start: 50,
            end: 70,
            mapq: 60,
            flags: BAM_FSUPPLEMENTARY,
            tlen: 150,
        };
        feed_all(&mut counts, &mut hist, &[supplementary]);
        assert_eq!(counts.parity[0], 1);
        assert_eq!(hist_cell(&hist, 20, 150), 1.0);
    }

    #[test]
    fn reverse_counts_but_reverse_secondary_filtered_with_tlen() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let reverse = Alignment {
            start: 100,
            end: 120,
            mapq: 60,
            flags: 0x10,
            tlen: 100,
        };
        feed_all(&mut counts, &mut hist, &[reverse]);
        assert_eq!(counts.parity[1], 1);
        assert_eq!(counts.unique[1], 1);

        counts.parity.fill(0);
        counts.unique.fill(0);
        hist.fill(0.0);
        let reverse_secondary = Alignment {
            start: 100,
            end: 120,
            mapq: 60,
            flags: 0x10 | 256,
            tlen: 100,
        };
        feed_all(&mut counts, &mut hist, &[reverse_secondary]);
        assert_eq!(counts.parity[1], 0);
    }

    /// Pinned `bam.py`: zero reference length skips histogram but RD still uses coordinates.
    #[test]
    fn zero_reference_length_still_increments_rd_bins() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let zero_ref = Alignment {
            start: 40,
            end: 40,
            mapq: 60,
            flags: 0,
            tlen: 0,
        };
        feed_all(&mut counts, &mut hist, &[zero_ref]);
        assert_eq!(counts.parity[0], 1);
        assert_eq!(counts.unique[0], 1);
        assert!(hist.iter().all(|&x| x == 0.0));
    }

    #[test]
    fn zero_reference_nonzero_tlen_duplicate_still_counts_rd_no_histogram() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let dup = Alignment {
            start: 40,
            end: 40,
            mapq: 60,
            flags: BAM_FDUP,
            tlen: 250,
        };
        feed_all(&mut counts, &mut hist, &[dup]);
        assert_eq!(counts.parity[0], 1);
        assert_eq!(counts.unique[0], 1);
        assert!(hist.iter().all(|&x| x == 0.0));
    }

    #[test]
    fn start_zero_contributes_histogram_only() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let start0 = Alignment {
            start: 0,
            end: 20,
            mapq: 60,
            flags: 0,
            tlen: 80,
        };
        feed_all(&mut counts, &mut hist, &[start0]);
        assert_eq!(counts.parity.iter().sum::<u32>(), 0);
        assert_eq!(hist_cell(&hist, 20, 80), 1.0);
    }

    #[test]
    fn histogram_axes_include_299_and_4999_exclude_300_and_5000() {
        let mut counts = Counts::new(2000).expect("contig");
        let mut hist = fresh_histogram();

        let at_299 = Alignment {
            start: 100,
            end: 399,
            mapq: 60,
            flags: 0,
            tlen: 10,
        };
        feed_all(&mut counts, &mut hist, &[at_299]);
        assert_eq!(hist_cell(&hist, 299, 10), 1.0);
        assert_eq!(counts.parity[2], 1);

        let before = hist.clone();
        let at_300 = Alignment {
            start: 100,
            end: 400,
            mapq: 60,
            flags: 0,
            tlen: 11,
        };
        feed_all(&mut counts, &mut hist, &[at_300]);
        assert_histogram_unchanged(&hist, &before);
        assert_eq!(counts.parity[2], 2);

        let at_4999 = Alignment {
            start: 10,
            end: 30,
            mapq: 60,
            flags: 0,
            tlen: 4999,
        };
        feed_all(&mut counts, &mut hist, &[at_4999]);
        assert_eq!(hist_cell(&hist, 20, 4999), 1.0);

        let before = hist.clone();
        let at_5000 = Alignment {
            start: 10,
            end: 30,
            mapq: 60,
            flags: 0,
            tlen: 5000,
        };
        feed_all(&mut counts, &mut hist, &[at_5000]);
        assert_histogram_unchanged(&hist, &before);
        assert_eq!(counts.parity[0], 2);
    }

    #[test]
    fn mapq_zero_increments_parity_but_not_unique() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let mapq0 = Alignment {
            start: 100,
            end: 120,
            mapq: 0,
            flags: 0,
            tlen: 0,
        };
        feed_all(&mut counts, &mut hist, &[mapq0]);
        assert_eq!(counts.parity[1], 1);
        assert_eq!(counts.unique[1], 0);
    }

    #[test]
    fn mapq_255_increments_unique() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let mapq255 = Alignment {
            start: 100,
            end: 120,
            mapq: 255,
            flags: 0,
            tlen: 0,
        };
        feed_all(&mut counts, &mut hist, &[mapq255]);
        assert_eq!(counts.parity[1], 1);
        assert_eq!(counts.unique[1], 1);
    }

    #[test]
    fn midpoint_past_allocated_bins_returns_false_without_counting() {
        let mut counts = Counts::new(199).expect("short contig");
        let mut hist = fresh_histogram();
        let oob = Alignment {
            start: 190,
            end: 210,
            mapq: 60,
            flags: 0,
            tlen: 0,
        };
        let ok = counts.add(oob, &mut hist).expect("add");
        assert!(!ok);
        assert_eq!(counts.parity, [0, 0]);
        assert_eq!(counts.unique, [0, 0]);
    }

    #[test]
    fn i32_min_tlen_out_of_histogram_still_counts_rd() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let min_tlen = Alignment {
            start: 50,
            end: 70,
            mapq: 60,
            flags: 0,
            tlen: i32::MIN,
        };
        let before = hist.clone();
        counts.add(min_tlen, &mut hist).expect("add i32::MIN TLEN");
        assert_histogram_unchanged(&hist, &before);
        assert_eq!(counts.parity[0], 1);
        assert_eq!(counts.unique[0], 1);
    }

    #[test]
    fn midpoint_addition_overflow_returns_error() {
        let mut counts = Counts::new(1_000_000).expect("contig");
        let mut hist = fresh_histogram();
        let wide = Alignment {
            start: u64::MAX - 5,
            end: u64::MAX,
            mapq: 60,
            flags: 0,
            tlen: 0,
        };
        let err = counts.add(wide, &mut hist).expect_err("checked start+end");
        assert!(matches!(err, Error::Overflow));
        assert!(hist.iter().all(|&x| x == 0.0));
    }

    #[test]
    fn u32_counter_overflow_returns_error() {
        let mut counts = Counts {
            parity: vec![u32::MAX, 0],
            unique: vec![0, 0],
        };
        let mut hist = fresh_histogram();
        let hit_max = Alignment {
            start: 10,
            end: 30,
            mapq: 60,
            flags: 0,
            tlen: 0,
        };
        let err = counts
            .add(hit_max, &mut hist)
            .expect_err("parity increment");
        assert!(matches!(err, Error::Overflow));
    }

    #[test]
    fn unmapped_flag_skips_rd_and_histogram() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let unmapped = Alignment {
            start: 0,
            end: 0,
            mapq: 0,
            flags: BAM_FUNMAP,
            tlen: 0,
        };
        feed_all(&mut counts, &mut hist, &[unmapped]);
        assert_eq!(counts.parity.iter().sum::<u32>(), 0);
        assert!(hist.iter().all(|&x| x == 0.0));
    }

    #[test]
    fn overflow_rejected_when_length_implies_too_many_bins() {
        let err = Counts::new(u64::MAX).expect_err("length near u64::MAX");
        assert!(matches!(err, Error::Overflow));
    }

    #[test]
    fn reversed_coordinates_reject_without_mutation() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = fresh_histogram();
        let before_counts = counts.clone();
        let before_hist = hist.clone();
        let bad = Alignment {
            start: 30,
            end: 10,
            mapq: 60,
            flags: 0,
            tlen: 100,
        };
        let err = counts.add(bad, &mut hist).expect_err("end < start");
        assert!(matches!(err, Error::InvalidInput(_)));
        assert_eq!(counts, before_counts);
        assert_eq!(hist, before_hist);
    }

    #[test]
    fn truncated_histogram_rejects_without_mutation() {
        let mut counts = Counts::new(400).expect("contig");
        let mut hist = vec![0.0; 16];
        let before_counts = counts.clone();
        let before_hist = hist.clone();
        let err = counts
            .add(tiny_fixture_alignment(), &mut hist)
            .expect_err("histogram shorter than contract");
        assert!(matches!(err, Error::InvalidInput(_)));
        assert_eq!(counts, before_counts);
        assert_eq!(hist, before_hist);
    }

    #[test]
    fn mismatched_parity_unique_lengths_reject_without_mutation() {
        let mut counts = Counts {
            parity: vec![0, 0],
            unique: vec![0],
        };
        let mut hist = fresh_histogram();
        let before_counts = counts.clone();
        let before_hist = hist.clone();
        let err = counts
            .add(tiny_fixture_alignment(), &mut hist)
            .expect_err("parity and unique length differ");
        assert!(matches!(err, Error::InvalidInput(_)));
        assert_eq!(counts, before_counts);
        assert_eq!(hist, before_hist);
    }
}
