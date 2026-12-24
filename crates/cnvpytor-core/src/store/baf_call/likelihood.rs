//! Segmentation reads the same likelihood matrix as genotyping.
use super::super::{baf, snp::Selection};
use crate::Result;
use hdf5::File;

pub fn load_rows(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    use_hom: bool,
    resolution: usize,
    log: fn(&str, &str, &str),
) -> Result<Vec<Vec<f64>>> {
    let arr = match baf::likelihood(file, chrom, bin, sel)? {
        Some(arr) => arr,
        None => {
            log(
                "utils",
                "INFO",
                &format!("Calculating likelihood for chromosome '{chrom}'."),
            );
            baf::recompute(file, chrom, bin, sel, use_hom, resolution)?
        }
    };
    Ok(arr.rows().into_iter().map(|row| row.to_vec()).collect())
}

/// Combined caller: fixed `res=200` on recompute; stored width does not carry over.
pub fn load_rows_combined(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    use_hom: bool,
    log: fn(&str, &str, &str),
) -> Result<Vec<Vec<f64>>> {
    const RES: usize = 200;
    let arr = match baf::likelihood(file, chrom, bin, sel)? {
        Some(arr) => arr,
        None => {
            log(
                "utils",
                "INFO",
                &format!("Calculating likelihood for chromosome '{chrom}'."),
            );
            baf::recompute(file, chrom, bin, sel, use_hom, RES)?
        }
    };
    Ok(arr.rows().into_iter().map(|row| row.to_vec()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::store::{baf::recompute_from_sites, snp::Site};

    #[test]
    fn recompute_empty_sites_zero_rows() {
        let sites: Vec<Site> = vec![];
        let arr = recompute_from_sites(
            &sites,
            10_000,
            Selection {
                mask: false,
                id: false,
                phase: false,
            },
            false,
            200,
        )
        .unwrap();
        assert_eq!(arr.nrows(), 0);
    }
}
