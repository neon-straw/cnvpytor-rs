//! `print_simple_merged_calls` — overlap merge across samples and per-sample genotyping.

use hdf5::File;

use super::super::analysis::{histogram, rd_normal_level};
use super::super::baf_call::io::rd_chromosomes;
use super::super::baf_call::suffix::rd_suffix;
use super::{
    AnnotateCallback, CallFilterRanges, ReportCell, ReportSources, ViewReportConfig, cell_float,
    cell_int, cell_text, chrom_selected, decode_rd_row, file_title, passes_rd_filters,
    rd_calls_key, read_f64_matrix,
};
use crate::{Error, Result};

/// One merged row (`print_simple_merged_calls` TSV / XLSX body).
#[derive(Clone, Debug, PartialEq)]
pub struct MergedCallRow {
    pub event_type: String,
    pub chrom: String,
    pub start: i64,
    pub end: i64,
    pub size: i64,
    /// Per plotted sample (`file_title` order).
    pub copy_numbers: Vec<f64>,
    /// Sample indices that contributed to the overlap (`str(files)` in P0).
    pub contributing_samples: Vec<usize>,
    pub annotation: Option<String>,
}

/// Terminal line (no trailing newline).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MergedStdoutLine {
    pub text: String,
}

/// XLSX row metadata for coordinators.
#[derive(Clone, Debug, PartialEq)]
pub struct MergedXlsxRow {
    pub row: MergedCallRow,
    /// Column indices (into `copy_numbers`) rendered bold in P0.
    pub bold_sample_columns: Vec<usize>,
}

/// Merged outputs.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MergedReport {
    pub rows: Vec<MergedCallRow>,
    pub stdout: Vec<MergedStdoutLine>,
    pub xlsx_rows: Vec<MergedXlsxRow>,
}

/// P0 merged header columns.
#[must_use]
pub fn merged_tsv_header(config: &ViewReportConfig, sources: &ReportSources<'_>) -> Vec<String> {
    let plot = normalized_plot_indices(config, sources.files.len());
    let mut header = vec!["TYPE".into(), "REGION".into(), "SIZE".into()];
    for plot_pos in &plot {
        header.push(file_title(config, sources, *plot_pos));
    }
    if config.annotate {
        header.push("GENES".into());
    }
    header
}

fn normalized_plot_indices(config: &ViewReportConfig, n_sources: usize) -> Vec<usize> {
    if config.plot_file_indices.is_empty() {
        (0..n_sources).collect()
    } else {
        config.plot_file_indices.clone()
    }
}

struct RdCallLite {
    start: f64,
    end: f64,
    size: f64,
    kind: i32,
}

fn load_rd_calls(
    file: &File,
    chrom: &str,
    bin: i64,
    use_gc: bool,
    rd_mask: bool,
    filters: &CallFilterRanges,
) -> Result<Vec<RdCallLite>> {
    let key = rd_calls_key(chrom, bin, use_gc, rd_mask);
    let mut out = Vec::new();
    for row in read_f64_matrix(file, &key)? {
        let call = decode_rd_row(&row)?;
        if !passes_rd_filters(&call, filters) {
            continue;
        }
        out.push(RdCallLite {
            start: call.start,
            end: call.end,
            size: call.size,
            kind: call.kind,
        });
    }
    Ok(out)
}

fn bin_value(values: &[f64], index: i64) -> Option<f64> {
    if index == -1 {
        values.last().copied()
    } else {
        values.get(index as usize).copied()
    }
}

fn rc_simple(his_p: &[f64], bs: i64, pos1: i64, pos2: i64, single: bool) -> f64 {
    let bin1 = (pos1 - 1).div_euclid(bs);
    let bin2 = (pos2 - 1).div_euclid(bs);
    let part = |n: i64, v: f64| {
        if single {
            f64::from(n as f32 * v as f32 / bs as f32)
        } else {
            n as f64 * v / bs as f64
        }
    };
    let add = |a: f64, b: f64| {
        if single {
            f64::from(a as f32 + b as f32)
        } else {
            a + b
        }
    };
    let mut rc = 0.0;
    if bin1 == bin2 {
        if let Some(v) = bin_value(his_p, bin1) {
            rc = part(pos2 - pos1 + 1, v);
        }
    } else {
        if let Some(v) = bin_value(his_p, bin1) {
            rc = part(bin1 * bs - pos1 + 1 + bs, v);
        }
        if let Some(v) = bin_value(his_p, bin2) {
            rc = add(rc, part(pos2 - bin2 * bs, v));
        }
        for ix in (bin1 + 1)..bin2.min(his_p.len() as i64) {
            if let Some(v) = his_p.get(ix as usize) {
                rc = add(rc, *v);
            }
        }
    }
    rc
}

fn copy_number_from_rd(
    file: &File,
    chrom: &str,
    bs: i64,
    start: i64,
    end: i64,
    use_gc: bool,
    rd_mask: bool,
) -> Result<f64> {
    let hist_name = format!("his_rd_p_{chrom}_{bs}{}", rd_suffix(use_gc, rd_mask));
    let (his_p, single) = histogram(file, &hist_name)?;
    let (mean, _) = rd_normal_level(file, bs, use_gc)?;
    let rc = rc_simple(&his_p, bs, start, end, single);
    if mean == 0. {
        return Ok(f64::NAN);
    }
    Ok(2.0 * rc / (mean * (end - start + 1) as f64 / bs as f64))
}

fn mode_type(types: &[String]) -> String {
    let mut counts = std::collections::HashMap::new();
    for t in types {
        *counts.entry(t.clone()).or_insert(0) += 1;
    }
    counts
        .into_iter()
        .max_by_key(|(_, n)| *n)
        .map(|(t, _)| t)
        .unwrap_or_else(|| "deletion".into())
}

fn overlap_ok(call: &RdCallLite, anchor: &RdCallLite) -> bool {
    let overlap_end = call.end.min(anchor.end);
    overlap_end - call.start > 0.5 * anchor.size
        && overlap_end - call.start > 0.5 * (call.end - call.start)
}

fn format_merged_line(row: &MergedCallRow, annotate: bool) -> String {
    let region = format!("{}:{}-{}", row.chrom, row.start, row.end);
    let mut line = format!("{}\t{region}\t{}\t", row.event_type, row.size,);
    for cn in &row.copy_numbers {
        line.push_str(&format!("{cn:.2}"));
        line.push('\t');
    }
    line.push_str(&format!("{:?}", row.contributing_samples));
    if annotate {
        line.push('\t');
        line.push_str(row.annotation.as_deref().unwrap_or(""));
    }
    line
}

/// Build merged call rows and stdout (`print_simple_merged_calls`).
pub fn build_merged_report(
    sources: &ReportSources<'_>,
    config: &ViewReportConfig,
    annotate_cb: Option<&AnnotateCallback>,
) -> Result<MergedReport> {
    let plot = normalized_plot_indices(config, sources.files.len());
    if plot.is_empty() {
        return Ok(MergedReport::default());
    }
    let files: Vec<&File> = plot
        .iter()
        .map(|&ix| {
            sources
                .files
                .get(ix)
                .ok_or_else(|| Error::Format("plot_files index out of range".into()))
        })
        .collect::<Result<_>>()?;

    let chroms = rd_chromosomes(files[0])?;
    let mut rows = Vec::new();
    let mut stdout = Vec::new();
    let mut xlsx_rows = Vec::new();

    for chrom in chroms {
        if !chrom_selected(&config.chrom_filter, &chrom) {
            continue;
        }
        let per_sample: Vec<Vec<RdCallLite>> = files
            .iter()
            .map(|file| {
                load_rd_calls(
                    file,
                    &chrom,
                    config.bin_size,
                    config.rd_use_gc_corr,
                    config.rd_use_mask,
                    &config.filters,
                )
            })
            .collect::<Result<_>>()?;
        let n = per_sample.len();
        let mut pointers = vec![0usize; n];
        while pointers
            .iter()
            .enumerate()
            .any(|(i, p)| *p < per_sample[i].len())
        {
            let starts: Vec<f64> = (0..n)
                .map(|i| {
                    if pointers[i] < per_sample[i].len() {
                        per_sample[i][pointers[i]].start
                    } else {
                        f64::INFINITY
                    }
                })
                .collect();
            let mini = starts
                .iter()
                .enumerate()
                .min_by(|(_, a), (_, b)| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal))
                .map(|(i, _)| i)
                .unwrap_or(0);
            let anchor = &per_sample[mini][pointers[mini]];
            let mut minend = anchor.end;
            let mut maxstart = 0.0_f64;
            let mut contributors = Vec::new();
            let mut types = Vec::new();
            let mut to_update = Vec::new();
            for i in 0..n {
                if pointers[i] >= per_sample[i].len() {
                    continue;
                }
                let call = &per_sample[i][pointers[i]];
                if overlap_ok(call, anchor) {
                    to_update.push(i);
                    minend = minend.min(call.end);
                    maxstart = maxstart.max(call.start);
                    let etype = if call.kind == 1 {
                        "duplication"
                    } else {
                        "deletion"
                    };
                    types.push(etype.into());
                    contributors.push(i);
                }
            }
            if contributors.is_empty() {
                pointers[mini] += 1;
                continue;
            }
            let event_type = mode_type(&types);
            let maxstart_i = maxstart as i64;
            let minend_i = minend as i64;
            let size = minend_i - maxstart_i + 1;
            let mut copy_numbers = Vec::with_capacity(n);
            for file in files.iter() {
                let cn = copy_number_from_rd(
                    file,
                    &chrom,
                    config.bin_size,
                    maxstart_i,
                    minend_i,
                    config.rd_use_gc_corr,
                    config.rd_use_mask,
                )?;
                copy_numbers.push(cn);
            }
            let annotation = if config.annotate {
                Some(annotate_cb.ok_or_else(|| {
                    Error::InvalidInput("annotate without callback".into())
                })?(&chrom, maxstart_i, minend_i)?)
            } else {
                None
            };
            let row = MergedCallRow {
                event_type,
                chrom: chrom.clone(),
                start: maxstart_i,
                end: minend_i,
                size,
                copy_numbers: copy_numbers.clone(),
                contributing_samples: contributors.clone(),
                annotation: annotation.clone(),
            };
            stdout.push(MergedStdoutLine {
                text: format_merged_line(&row, config.annotate),
            });
            xlsx_rows.push(MergedXlsxRow {
                bold_sample_columns: contributors.clone(),
                row: row.clone(),
            });
            rows.push(row);
            for i in to_update {
                pointers[i] += 1;
            }
        }
    }
    Ok(MergedReport {
        rows,
        stdout,
        xlsx_rows,
    })
}

/// Tab-separated data line (no header).
#[must_use]
pub fn merged_row_tsv(row: &MergedCallRow, annotate: bool) -> String {
    format_merged_line(row, annotate)
}

/// Cells for generic TSV writers (`TYPE`, `REGION`, `SIZE`, samples, `[files]`, optional genes).
#[must_use]
pub fn merged_row_cells(row: &MergedCallRow, annotate: bool) -> Vec<ReportCell> {
    let mut cells = vec![
        cell_text(&row.event_type),
        cell_text(format!("{}:{}-{}", row.chrom, row.start, row.end)),
        cell_int(row.size),
    ];
    for &cn in &row.copy_numbers {
        cells.push(cell_float(cn));
    }
    cells.push(cell_text(format!("{:?}", row.contributing_samples)));
    if annotate {
        cells.push(cell_text(row.annotation.clone().unwrap_or_default()));
    }
    cells
}
