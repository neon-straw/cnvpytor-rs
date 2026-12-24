//! `Show.info`, `Show.gc_info`, `Show.meta`, and `Genome.print_reference_genomes`
//! (pinned `viewer.py`, `io.py`, `genome.py`).

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use hdf5::File;
use hdf5::types::VarLenUnicode;
use ndarray::Array2;

use crate::genome::{ChromosomeKind, ReferenceGenome};
use crate::store::baf_call::suffix::stat_suffix;
use crate::store::map_h5;
use crate::{Error, Result};

const AXIS_ERR: &str =
    "numpy.exceptions.AxisError: axis 1 is out of bounds for array of dimension 1";

/// Built-in reference genome listing (`Genome.print_reference_genomes`).
pub fn rg_info() -> String {
    let mut out = String::from("Available reference genomes:\n");
    for entry in RG_ENTRIES {
        let _ = writeln!(out, "* {}", entry.id);
        let _ = writeln!(out, "\tName: {}", entry.name);
        let _ = writeln!(out, "\tSpecies: {}", entry.species);
        let _ = writeln!(out, "\tChromosomes: {}", entry.chromosomes);
        let _ = writeln!(out, "\tGC file specified: {}", yes_no(entry.gc_file));
        let _ = writeln!(out, "\tMask file specified: {}", yes_no(entry.mask_file));
        let _ = writeln!(
            out,
            "\tEnsembl API link specified: {}",
            yes_no(entry.ensembl)
        );
    }
    out
}

/// GC/AT table for each root (`Show.gc_info`).
pub fn gc_info(roots: &[PathBuf]) -> Result<String> {
    precheck_roots(roots)?;
    let mut out = String::new();
    for root in roots {
        gc_info_file(&mut out, root)?;
    }
    Ok(out)
}

/// HDF5 root attributes (`Show.meta` / `print_meta_attribute`).
pub fn meta(roots: &[PathBuf]) -> Result<String> {
    precheck_roots(roots)?;
    let mut out = String::new();
    for root in roots {
        meta_file(&mut out, root)?;
    }
    Ok(out)
}

/// RD summary table (`Show.info`). On failure after the header line, `info_into` leaves
/// the header in `out` (P0 prints it before raising).
pub fn info(roots: &[PathBuf], bins: &[i64]) -> Result<String> {
    let mut out = String::new();
    info_into(&mut out, roots, bins)?;
    Ok(out)
}

pub fn info_into(out: &mut String, roots: &[PathBuf], bins: &[i64]) -> Result<()> {
    precheck_roots(roots)?;
    let sizes = normalized_bins(bins);
    write_info_header(out, &sizes);
    for root in roots {
        write_info_row(out, root, &sizes)?;
        out.push('\n');
    }
    Ok(())
}

fn precheck_roots(roots: &[PathBuf]) -> Result<()> {
    for root in roots {
        fs::metadata(root).map_err(Error::Io)?;
    }
    Ok(())
}

fn normalized_bins(bins: &[i64]) -> Vec<i64> {
    if bins.contains(&100) {
        bins.to_vec()
    } else {
        let mut v = Vec::with_capacity(bins.len() + 1);
        v.push(100);
        v.extend_from_slice(bins);
        v
    }
}

fn binsize_format(x: i64) -> String {
    if x >= 1_000_000 {
        format!("{}M", x / 1_000_000)
    } else if x >= 1_000 {
        format!("{}K", x / 1_000)
    } else {
        x.to_string()
    }
}

fn write_info_header(out: &mut String, sizes: &[i64]) {
    out.push_str("FILE\tRL\tdRL[%]\tFL\tdFL[%]");
    for &bs in sizes {
        let tag = binsize_format(bs);
        out.push_str("\tRD_AUTO_");
        out.push_str(&tag);
        out.push_str("\tdRD_AUTO_");
        out.push_str(&tag);
        out.push_str("[%]\tRD_GC_AUTO_");
        out.push_str(&tag);
        out.push_str("\tdRD_GC_AUTO_");
        out.push_str(&tag);
        out.push_str("[%]\tRD_XY_");
        out.push_str(&tag);
        out.push_str("\tdRD_XY_");
        out.push_str(&tag);
        out.push_str("[%]\tRD_GC_XY_");
        out.push_str(&tag);
        out.push_str("\tdRD_GC_XY_");
        out.push_str(&tag);
        out.push_str("[%]");
        if bs <= 500 {
            out.push_str("\tRD_MT_");
            out.push_str(&tag);
            out.push_str("\tdRD_MT_");
            out.push_str(&tag);
            out.push_str("[%]\tRD_GC_MT_");
            out.push_str(&tag);
            out.push_str("\tdRD_CG_MT_");
            out.push_str(&tag);
            out.push_str("[%]");
        }
    }
    out.push('\t');
    out.push('\n');
}

fn write_info_row(out: &mut String, path: &Path, sizes: &[i64]) -> Result<()> {
    let file = File::open(path).map_err(map_h5)?;
    let (mrl, sdr, mfl, sdf) = read_length_stats(&file)?;
    let display = path.display().to_string();
    let _ = write!(
        out,
        "{display}\t{}\t{}\t{}\t{}\t",
        fmt2(mrl),
        fmt2(sdr),
        fmt2(mfl),
        fmt2(sdf),
    );
    for &bs in sizes {
        for kind in [
            ChromosomeKind::Autosome,
            ChromosomeKind::Sex,
            ChromosomeKind::Mitochondrial,
        ] {
            if bs > 500 && kind == ChromosomeKind::Mitochondrial {
                continue;
            }
            write_rd_stat_pair(out, &file, bs, kind)?;
        }
    }
    Ok(())
}

fn write_rd_stat_pair(out: &mut String, file: &File, bin: i64, kind: ChromosomeKind) -> Result<()> {
    if let Some(stat) = read_rd_stat(file, bin, kind, false)? {
        let level = stat[4];
        let mut spread = stat[5];
        if level > 0. {
            spread /= level / 100.;
        }
        let _ = write!(out, "{}\t{}\t", fmt2(level), fmt2(spread));
    } else {
        out.push_str("-\t-\t");
    }
    if let Some(stat) = read_rd_stat(file, bin, kind, true)? {
        let level = stat[4];
        let mut spread = stat[5];
        if level > 0. {
            spread /= level / 100.;
        }
        let _ = write!(out, "{}\t{}\t", fmt2(level), fmt2(spread));
    } else {
        out.push_str("-\t-\t");
    }
    Ok(())
}

fn read_rd_stat(file: &File, bin: i64, kind: ChromosomeKind, gc: bool) -> Result<Option<[f64; 6]>> {
    let key = format!("rd_stat_{bin}{}", stat_suffix(kind, gc));
    if !file.link_exists(&key) {
        return Ok(None);
    }
    let ds = file.dataset(&key).map_err(map_h5)?;
    let v: Vec<f64> = ds.read_raw().map_err(map_h5)?;
    if v.len() != 6 {
        return Err(Error::Format(format!("invalid {key} length")));
    }
    let mut stat = [0.; 6];
    stat.copy_from_slice(&v);
    Ok(Some(stat))
}

fn read_length_stats(file: &File) -> Result<(f64, f64, f64, f64)> {
    if !file.link_exists("read_frg_len") {
        return Err(Error::SnpInput(AXIS_ERR.into()));
    }
    let ds = file.dataset("read_frg_len").map_err(map_h5)?;
    if ds.ndim() != 2 {
        return Err(Error::SnpInput(AXIS_ERR.into()));
    }
    let hist = read_hist_f64(&ds)?;
    let nrows = hist.nrows();
    let ncols = hist.ncols();
    if nrows == 0 || ncols == 0 {
        return Err(Error::SnpInput(AXIS_ERR.into()));
    }
    let mut reads = vec![0.; nrows];
    let mut frags = vec![0.; ncols];
    for ((r, c), &n) in hist.indexed_iter() {
        reads[r] += n;
        frags[c] += n;
    }
    let (mrl, sdr) = mean_stdev_percent(&reads);
    let (mfl, sdf) = mean_stdev_percent(&frags);
    Ok((mrl, sdr, mfl, sdf))
}

fn read_hist_f64(ds: &hdf5::Dataset) -> Result<Array2<f64>> {
    let dt = ds.dtype().map_err(map_h5)?;
    if dt.is::<f64>() {
        return ds.read().map_err(map_h5);
    }
    if dt.is::<u32>() {
        let raw: Array2<u32> = ds.read().map_err(map_h5)?;
        return Ok(raw.mapv(f64::from));
    }
    if dt.is::<u16>() {
        let raw: Array2<u16> = ds.read().map_err(map_h5)?;
        return Ok(raw.mapv(f64::from));
    }
    Err(Error::Format(
        "read_frg_len must be float64 or unsigned integer".into(),
    ))
}

/// Pinned `Show.info` read/template stdev in percent (`100 * sigma / mean`).
fn mean_stdev_percent(freq: &[f64]) -> (f64, f64) {
    let mut total = 0.;
    let mut first = 0.;
    let mut second = 0.;
    for (i, &n) in freq.iter().enumerate() {
        let x = i as f64;
        total += n;
        first += n * x;
        second += n * x * x;
    }
    if total == 0. {
        return (0., 0.);
    }
    let mean = first / total;
    let variance = second / total - mean * mean;
    let sigma = variance.max(0.).sqrt();
    let pct = if mean == 0. { 0. } else { 100. * sigma / mean };
    (mean, pct)
}

fn fmt2(x: f64) -> String {
    if x.is_nan() {
        "nan".to_string()
    } else if x.is_infinite() {
        if x.is_sign_positive() {
            "inf".to_string()
        } else {
            "-inf".to_string()
        }
    } else {
        format!("{x:.2}")
    }
}

fn gc_info_file(out: &mut String, path: &Path) -> Result<()> {
    let file = File::open(path).map_err(map_h5)?;
    let mut chroms = gc_chromosomes(&file)?;
    if chroms.is_empty() {
        return Ok(());
    }
    chroms.sort_by(|a, b| (a.len(), a.as_str()).cmp(&(b.len(), b.as_str())));
    out.push_str("Contig\tLength\tGC\tGC[%]\tAT\tAT[%]\tN\tN[%]\n");
    for chrom in chroms {
        let key = format!("{chrom}_gc");
        let ds = file.dataset(&key).map_err(map_h5)?;
        let packed: Vec<u8> = ds.read_raw().map_err(map_h5)?;
        let row = gc_row(&packed)?;
        let _ = writeln!(
            out,
            "{chrom}\t{}\t{}\t{:.2}\t{}\t{:.2}\t{}\t{:.2}",
            row.length, row.gc_sum, row.gc_pct, row.at_sum, row.at_pct, row.n_sum, row.n_pct,
        );
    }
    Ok(())
}

struct GcRow {
    length: i64,
    gc_sum: i64,
    gc_pct: f64,
    at_sum: i64,
    at_pct: f64,
    n_sum: i64,
    n_pct: f64,
}

fn gc_row(packed: &[u8]) -> Result<GcRow> {
    if !packed.len().is_multiple_of(2) || packed.is_empty() {
        return Err(Error::Format("invalid GC/AT payload".into()));
    }
    let half = packed.len() / 2;
    let (gc, tail) = packed.split_at(half);
    let mut tgc = 0_i64;
    let mut tac = 0_i64;
    for (&g, &t) in gc.iter().zip(tail.iter()) {
        tgc += i64::from(g);
        tac += 100 - i64::from(g) - i64::from(t);
    }
    let l = i64::try_from(half)
        .map_err(|_| Error::Overflow)?
        .saturating_mul(100);
    let n = l - tac - tgc;
    Ok(GcRow {
        length: l,
        gc_sum: tgc,
        gc_pct: 100. * tgc as f64 / l as f64,
        at_sum: tac,
        at_pct: 100. * tac as f64 / l as f64,
        n_sum: n,
        n_pct: 100. * n as f64 / l as f64,
    })
}

fn gc_chromosomes(file: &File) -> Result<Vec<String>> {
    let mut out = Vec::new();
    for name in file.member_names().map_err(map_h5)? {
        if let Some(chrom) = name.strip_suffix("_gc")
            && file.dataset(&name).is_ok()
        {
            out.push(chrom.to_string());
        }
    }
    Ok(out)
}

fn meta_file(out: &mut String, path: &Path) -> Result<()> {
    let file = File::open(path).map_err(map_h5)?;
    let display = path.display().to_string();
    out.push('\n');
    let _ = writeln!(out, "Filename '{display}'");
    let _ = writeln!(out, "{}", "-".repeat(11 + display.chars().count()));
    for name in file.attr_names().map_err(map_h5)? {
        let value = read_attr_display(&file, &name)?;
        let _ = writeln!(out, "{name}: {value}");
    }
    Ok(())
}

fn read_attr_display(file: &File, name: &str) -> Result<String> {
    let attr = file.attr(name).map_err(map_h5)?;
    if let Ok(value) = attr.read_scalar::<VarLenUnicode>() {
        return Ok(value.as_str().to_string());
    }
    if let Ok(value) = attr.read_scalar::<i64>() {
        return Ok(value.to_string());
    }
    if let Ok(value) = attr.read_scalar::<u64>() {
        return Ok(value.to_string());
    }
    if let Ok(value) = attr.read_scalar::<f64>() {
        return Ok(value.to_string());
    }
    Err(Error::Format(format!(
        "unsupported attribute type for {name}"
    )))
}

fn yes_no(flag: bool) -> &'static str {
    if flag { "Yes" } else { "Not" }
}

struct RgEntry {
    id: &'static str,
    name: &'static str,
    species: &'static str,
    chromosomes: usize,
    gc_file: bool,
    mask_file: bool,
    ensembl: bool,
}

/// Insertion order of `Genome.reference_genomes` in pinned `genome.py`.
const RG_ENTRIES: &[RgEntry] = &[
    RgEntry {
        id: ReferenceGenome::Hg19.id(),
        name: "GRCh37",
        species: "human",
        chromosomes: 25,
        gc_file: true,
        mask_file: true,
        ensembl: true,
    },
    RgEntry {
        id: ReferenceGenome::Hg38.id(),
        name: "GRCh38",
        species: "human",
        chromosomes: 25,
        gc_file: true,
        mask_file: true,
        ensembl: true,
    },
    RgEntry {
        id: ReferenceGenome::Chm13.id(),
        name: "CHM13 v2.0",
        species: "human",
        chromosomes: 25,
        gc_file: true,
        mask_file: false,
        ensembl: false,
    },
    RgEntry {
        id: ReferenceGenome::Chm13V11.id(),
        name: "CHM13 v1.1 + hg38 chrY",
        species: "human",
        chromosomes: 25,
        gc_file: true,
        mask_file: false,
        ensembl: false,
    },
    RgEntry {
        id: ReferenceGenome::Kn99.id(),
        name: "Cryptococcus neoformans var. grubii KN99 GCA_002216725.1",
        species: "cryptococcus neoformans",
        chromosomes: 15,
        gc_file: true,
        mask_file: false,
        ensembl: false,
    },
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binsize_format_matches_utils() {
        assert_eq!(binsize_format(100), "100");
        assert_eq!(binsize_format(500), "500");
        assert_eq!(binsize_format(1_000), "1K");
        assert_eq!(binsize_format(2_500), "2K");
        assert_eq!(binsize_format(1_000_000), "1M");
    }

    #[test]
    fn normalized_bins_inserts_100_preserving_order() {
        assert_eq!(normalized_bins(&[500]), vec![100, 500]);
        assert_eq!(normalized_bins(&[500, 100]), vec![500, 100]);
        assert_eq!(normalized_bins(&[100, 500]), vec![100, 500]);
        assert_eq!(normalized_bins(&[]), vec![100]);
    }

    #[test]
    fn mean_stdev_percent_peak() {
        let mut freq = vec![0.; 10];
        freq[5] = 1.;
        let (mean, pct) = mean_stdev_percent(&freq);
        assert!((mean - 5.).abs() < 1e-9);
        assert!(pct.abs() < 1e-9);
    }

    #[test]
    fn fmt2_special_floats() {
        assert_eq!(fmt2(f64::NAN), "nan");
        assert_eq!(fmt2(f64::INFINITY), "inf");
        assert_eq!(fmt2(104.0), "104.00");
        assert_eq!(fmt2(6.73), "6.73");
    }

    #[test]
    fn rg_info_lists_pinned_genomes_in_order() {
        let text = rg_info();
        let hg19 = text.find("* hg19").expect("hg19");
        let hg38 = text.find("* hg38").expect("hg38");
        let kn99 = text.find("* kn99").expect("kn99");
        assert!(hg19 < hg38 && hg38 < kn99);
        assert!(text.contains("\tName: GRCh37"));
        assert_eq!(text.matches("\tGC file specified: Yes\n").count(), 5);
    }

    #[test]
    fn gc_row_matches_io_gc_info() {
        let mut packed = vec![0_u8; 4];
        packed[0] = 10;
        packed[1] = 20;
        packed[2] = 5;
        packed[3] = 5;
        // second half "missing" bytes
        let row = gc_row(&packed).unwrap();
        assert_eq!(row.length, 200);
        assert_eq!(row.gc_sum, 30);
        assert!((row.gc_pct - 15.).abs() < 1e-9);
    }

    #[test]
    fn info_header_includes_mt_columns_up_to_500() {
        let mut out = String::new();
        write_info_header(&mut out, &[100, 500, 1_000]);
        assert!(out.contains("RD_MT_100"));
        assert!(out.contains("RD_MT_500"));
        assert!(!out.contains("RD_MT_1K"));
        assert!(out.contains("dRD_CG_MT_100"));
    }

    #[test]
    fn read_length_stats_errors_without_histogram() {
        let dir = std::env::temp_dir().join("cnvpytor-info-missing");
        let _ = fs::create_dir_all(&dir);
        let path = dir.join("empty.h5");
        {
            let file = File::create_excl(&path).unwrap();
            file.close().unwrap();
        }
        let file = File::open(&path).unwrap();
        let err = read_length_stats(&file).unwrap_err();
        assert!(matches!(err, Error::SnpInput(ref m) if m == AXIS_ERR));
        let _ = fs::remove_file(path);
    }
}
