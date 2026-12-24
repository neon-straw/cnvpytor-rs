//! Text-only Viewer session. No expression evaluation, plotting or shell input.
mod annotation;
mod output;
mod vcf;
mod xlsx;
use super::{Analysis, log_line};
use cnvpytor_core::{
    Error, Result,
    store::{info, reports::*, snp},
};
use std::{
    io::{self, BufRead},
    path::{Path, PathBuf},
};

struct Viewer {
    config: ViewReportConfig,
    filename: String,
}

fn range<'a>(key: &str, filters: &'a mut CallFilterRanges) -> Option<&'a mut IntervalFilter> {
    Some(match key {
        "Q0_range" => &mut filters.q0_range,
        "pN_range" => &mut filters.p_n_range,
        "dG_range" => &mut filters.d_g_range,
        "size_range" => &mut filters.size_range,
        "bins_range" => &mut filters.bins_range,
        "p_range" => &mut filters.p_range,
        "baf_range" => &mut filters.baf_range,
        _ => return None,
    })
}

impl Viewer {
    fn setting(&mut self, key: &str, values: &[&str], set: bool, n: usize) -> Option<()> {
        let cfg = &mut self.config;
        let values = if set { values } else { &[] };
        let value = values.first().copied().unwrap_or("");
        match key {
            "print_filename" if !set => self.filename.clear(),
            "print_filename" if !values.is_empty() => {
                if !matches!(value.rsplit('.').next(), Some("tsv" | "vcf" | "xlsx")) {
                    return None;
                }
                self.filename = value.to_owned();
            }
            "chrom" => cfg.chrom_filter = values.iter().map(|s| s.to_string()).collect(),
            "file_titles" => cfg.file_titles = values.iter().map(|s| s.to_string()).collect(),
            "callers" if !set => cfg.callers = vec![CallerKind::RdMeanShift],
            "callers" => {
                cfg.callers = values
                    .iter()
                    .filter_map(|k| match *k {
                        "rd_mean_shift" => Some(CallerKind::RdMeanShift),
                        "combined_mosaic" => Some(CallerKind::CombinedMosaic),
                        _ => None,
                    })
                    .collect()
            }
            "plot_files" => {
                let parsed = values
                    .iter()
                    .map(|v| {
                        let raw = v.parse::<isize>().ok()?;
                        let index = if raw < 0 {
                            n.checked_add_signed(raw)?
                        } else {
                            raw as usize
                        };
                        (index < n).then_some(index)
                    })
                    .collect::<Option<Vec<_>>>()?;
                cfg.plot_file_indices = parsed;
            }
            "rd_use_mask" => cfg.rd_use_mask = set,
            "rd_use_gc_corr" => cfg.rd_use_gc_corr = set,
            "snp_use_mask" => cfg.combined.snp_use_mask = set,
            "snp_use_id" => cfg.combined.snp_use_id = set,
            "snp_use_phase" => cfg.combined.snp_use_phase = set,
            "annotate" => cfg.annotate = set,
            "bin_size" if !value.is_empty() => {
                cfg.bin_size = super::size(value, "bin_size").ok()?
            }
            _ => {
                if let Some(dest) = range(key, &mut cfg.filters) {
                    if !set {
                        *dest = *range(key, &mut CallFilterRanges::default())?;
                    } else if values.len() >= 2 {
                        let parse = |v: &str| {
                            if matches!(key, "size_range" | "bins_range" | "dG_range") && v != "inf"
                            {
                                v.parse::<i64>().ok().map(|i| i as f64)
                            } else {
                                v.parse().ok()
                            }
                        };
                        *dest = IntervalFilter {
                            min: parse(values[0])?,
                            max: parse(values[1])?,
                        };
                    }
                }
            }
        }
        cfg.combined.rd_use_gc_corr = cfg.rd_use_gc_corr;
        cfg.combined.rd_use_mask = cfg.rd_use_mask;
        Some(())
    }
    fn print(&self, sources: &ReportSources<'_>, merged: bool) -> Result<()> {
        let cfg = &self.config;
        let annotation = if cfg.annotate {
            Some(annotation::callback(&sources.files[0])?)
        } else {
            None
        };
        let callback = annotation.as_deref();
        let path = Path::new(&self.filename);
        let ext = path.extension().and_then(|s| s.to_str());
        if merged {
            let report = build_merged_report(sources, cfg, callback)?;
            match ext {
                Some("xlsx") => xlsx::merged(
                    path,
                    sources.paths,
                    &merged_tsv_header(cfg, sources),
                    &report,
                    cfg.annotate,
                )?,
                Some("tsv") => output::write_lines(
                    path,
                    sources.paths,
                    report.rows.iter().map(|r| merged_row_tsv(r, cfg.annotate)),
                )?,
                None => {
                    for row in report.stdout {
                        println!("{}", row.text)
                    }
                }
                _ => {}
            }
        } else {
            let report = build_calls_report(sources, cfg, callback)?;
            if ext.is_some() {
                // P0 get_calls prints these prefixes even when writing a file.
                let n = if cfg.plot_file_indices.is_empty() {
                    sources.paths.len()
                } else {
                    cfg.plot_file_indices.len()
                };
                for row in &report.table.rows {
                    if row.cells[1].tsv_field() == "combined_mosaic" {
                        if n > 1 {
                            print!("{}\t", row.cells[0].tsv_field());
                        }
                        if cfg.callers.len() > 1 {
                            print!("combined_mosaic\t");
                        }
                    }
                }
            }
            match ext {
                Some("xlsx") => xlsx::calls(path, sources.paths, &report.table)?,
                Some("tsv") => output::write_lines(
                    path,
                    sources.paths,
                    report.table.rows.iter().map(call_row_tsv),
                )?,
                Some("vcf") => {
                    let mut paths = Vec::new();
                    let mut titles = Vec::new();
                    for (i, p) in sources.paths.iter().enumerate() {
                        if cfg.plot_file_indices.is_empty() || cfg.plot_file_indices.contains(&i) {
                            paths.push(p.clone());
                            titles.push(cfg.file_titles.get(i).cloned().unwrap_or_else(|| {
                                p.file_name()
                                    .unwrap_or_default()
                                    .to_string_lossy()
                                    .replace(".pytor", "")
                            }));
                        }
                    }
                    vcf::calls(path, sources.paths, &report.table, &paths, &titles)?;
                }
                _ => {
                    for row in report.stdout {
                        println!("{}", row.text)
                    }
                }
            }
        }
        Ok(())
    }
}

pub(super) fn run(cmd: &Analysis, roots: &[PathBuf], bin_size: i64) -> Result<()> {
    let files = roots
        .iter()
        .map(|p| hdf5::File::open(p).map_err(|_| Error::SnpMissingFile))
        .collect::<Result<Vec<_>>>()?;
    let sources = ReportSources {
        paths: roots,
        files: &files,
    };
    let snps = cmd.snp.selection();
    let mut viewer = Viewer {
        filename: String::new(),
        config: ViewReportConfig {
            bin_size,
            chrom_filter: cmd.chroms.clone(),
            rd_use_gc_corr: !cmd.no_gc,
            rd_use_mask: cmd.mask,
            combined: CombinedFlags {
                rd_use_mask: cmd.mask,
                rd_use_gc_corr: !cmd.no_gc,
                snp_use_mask: snps.mask,
                snp_use_id: snps.id,
                snp_use_phase: false,
            },
            ..ViewReportConfig::default()
        },
    };
    for line in io::stdin().lock().lines() {
        let line = line.map_err(Error::Io)?;
        let words: Vec<_> = line.split_whitespace().collect();
        match words.as_slice() {
            ["quit" | "exit", ..] => return Ok(()),
            [op @ ("set" | "unset"), key, values @ ..] => {
                if viewer
                    .setting(key, values, *op == "set", roots.len())
                    .is_none()
                {
                    log_line(
                        "viewparams",
                        "WARNING",
                        &format!("Value error while setting {key}!"),
                    );
                }
            }
            ["print", "calls", ..] => viewer.print(&sources, false)?,
            ["print", "merged_calls" | "joint_calls", ..] => viewer.print(&sources, true)?,
            ["print"] => {
                return Err(Error::SnpInput(
                    "IndexError: list index out of range".into(),
                ));
            }
            ["meta", ..] => print!("{}", info::meta(roots)?),
            ["ls", ..] => {
                for root in roots {
                    print!("{}", snp::listing(root)?)
                }
            }
            ["info", values @ ..] if !values.is_empty() => {
                let bins = values
                    .iter()
                    .map(|v| super::size(v, "bin_size").map_err(Error::SnpInput))
                    .collect::<Result<Vec<_>>>()?;
                print!("{}", info::info(roots, &bins)?);
            }
            _ => {}
        }
    }
    println!();
    Ok(())
}
