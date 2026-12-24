//! Read-only RD quality report matching Viewer.qc(snp_qc=False).
use crate::{Error, Result, store::map_h5};
use hdf5::File;
use std::path::Path;

pub const HEADER: &str = "filename\tmeanRL\tdRL\tmeanFL\tdFL\tmeanRD\tdRD\tNdRD\t\n";

fn level(file: &File, size: i64) -> Result<(f64, f64)> {
    for (key, offset) in [
        (format!("rd_level_{size}_GC"), 0),
        (format!("rd_stat_{size}_auto_GC"), 4),
        (format!("rd_stat_{size}_sex_GC"), 4),
    ] {
        if file.link_exists(&key) {
            let ds = file.dataset(&key).map_err(map_h5)?;
            if offset == 0 && ds.ndim() == 1 && ds.size() != 2 {
                return Err(Error::LevelLength(ds.size()));
            }
            if ds.shape() != [offset + 2] {
                return Err(Error::Format(format!("invalid {key} shape")));
            }
            let v = ds.read_raw::<f64>().map_err(map_h5)?;
            return Ok((v[offset], v[offset + 1]));
        }
    }
    Ok((0., 0.))
}

fn moments(freq: &[f64]) -> (f64, f64) {
    let mut total = 0.;
    let mut first = 0.;
    let mut second = 0.;
    for (i, &n) in freq.iter().enumerate() {
        let x = i as f64;
        total += n;
        first += n * x;
        second += n * x * x;
    }
    let mean = first / total;
    (mean, (second / total - mean * mean).sqrt())
}

fn lengths(file: &File) -> Result<([f64; 4], bool)> {
    if !file.link_exists("read_frg_len") {
        return Ok(([0.; 4], false));
    }
    let ds = file.dataset("read_frg_len").map_err(map_h5)?;
    if ds.shape().first() == Some(&0) {
        return Ok(([0.; 4], false));
    }
    if ds.ndim() != 2 {
        return Err(Error::Format("read_frg_len must be a matrix".into()));
    }
    let hist = ds.read_2d::<f64>().map_err(map_h5)?;
    let mut reads = vec![0.; hist.nrows()];
    let mut fragments = vec![0.; hist.ncols()];
    for ((r, f), &n) in hist.indexed_iter() {
        reads[r] += n;
        fragments[f] += n;
    }
    let (rl, dr) = moments(&reads);
    let (fl, df) = moments(&fragments);
    Ok(([rl, dr, fl, df], reads.iter().all(|&count| count == 0.)))
}

pub fn row(path: &Path, name: &str, size: i64) -> Result<String> {
    Ok(report(path, name, size)?.row)
}

pub struct Report {
    pub row: String,
    pub zero_length_mass: bool,
}

pub fn report(path: &Path, name: &str, size: i64) -> Result<Report> {
    let file = File::open(path).map_err(map_h5)?;
    report_from(&file, name, size)
}

pub fn report_from(file: &File, name: &str, size: i64) -> Result<Report> {
    let (mean, stddev) = level(file, size)?;
    let scaled = if mean > 0. { stddev / mean.sqrt() } else { 0. };
    let ([rl, dr, fl, df], zero_length_mass) = lengths(file)?;
    let mut out = name.replace(".pytor", "");
    for value in [rl, dr, fl, df, mean, stddev, scaled] {
        out.push('\t');
        if value.is_nan() {
            out.push_str("nan");
        } else {
            out.push_str(&format!("{value:.6}"));
        }
    }
    out.push('\n');
    Ok(Report {
        row: out,
        zero_length_mass,
    })
}
