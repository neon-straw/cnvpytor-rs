//! Viewer call tables and stdout lines (`viewer.py` `get_calls`, `print_calls`, `print_simple_merged_calls`).
//!
//! Coordinators own CLI parsing, HDF5 opens, annotation wiring, and TSV/VCF/XLSX writers.

mod merged;

pub use merged::{
    MergedCallRow, MergedReport, MergedStdoutLine, MergedXlsxRow, build_merged_report,
    merged_row_cells, merged_row_tsv, merged_tsv_header,
};

use std::path::PathBuf;

use hdf5::File;

use super::baf_call::io::{self, calls_2d_suffix};
use super::baf_call::suffix::rd_suffix;
use crate::calling;
use crate::store::snp::Selection;
use crate::{Error, Result};

/// P0 region annotation (`Annotator.get_info`); no network I/O.
pub type AnnotateCallback = dyn Fn(&str, i64, i64) -> Result<String>;

/// Closed interval filter (`viewer.py` `in_interval`).
#[derive(Clone, Copy, Debug)]
pub struct IntervalFilter {
    pub min: f64,
    pub max: f64,
}

impl IntervalFilter {
    #[must_use]
    pub fn contains(self, value: f64) -> bool {
        value >= self.min && value <= self.max
    }
}

/// P0 default selection ranges (`viewparams.ViewParams.default`).
#[derive(Clone, Copy, Debug)]
pub struct CallFilterRanges {
    pub q0_range: IntervalFilter,
    pub p_n_range: IntervalFilter,
    pub d_g_range: IntervalFilter,
    pub size_range: IntervalFilter,
    pub bins_range: IntervalFilter,
    pub p_range: IntervalFilter,
    pub baf_range: IntervalFilter,
}

impl Default for CallFilterRanges {
    fn default() -> Self {
        Self {
            q0_range: IntervalFilter { min: -1., max: 1. },
            p_n_range: IntervalFilter { min: -1., max: 1. },
            d_g_range: IntervalFilter {
                min: -1.,
                max: f64::INFINITY,
            },
            size_range: IntervalFilter {
                min: 0.,
                max: f64::INFINITY,
            },
            bins_range: IntervalFilter {
                min: 0.,
                max: f64::INFINITY,
            },
            p_range: IntervalFilter {
                min: 0.,
                max: f64::INFINITY,
            },
            baf_range: IntervalFilter { min: 0., max: 1. },
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CallerKind {
    RdMeanShift,
    CombinedMosaic,
}

impl CallerKind {
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::RdMeanShift => "rd_mean_shift",
            Self::CombinedMosaic => "combined_mosaic",
        }
    }
}

/// RD + SNP flags for combined calls (`viewer.py` `get_calls` / `calls combined`).
#[derive(Clone, Copy, Debug)]
pub struct CombinedFlags {
    pub rd_use_mask: bool,
    pub rd_use_gc_corr: bool,
    pub snp_use_mask: bool,
    pub snp_use_id: bool,
    pub snp_use_phase: bool,
}

impl Default for CombinedFlags {
    fn default() -> Self {
        Self {
            rd_use_mask: false,
            rd_use_gc_corr: true,
            snp_use_mask: true,
            snp_use_id: false,
            snp_use_phase: false,
        }
    }
}

/// Viewer selection state needed to build call rows (no CLI / filenames).
#[derive(Clone, Debug)]
pub struct ViewReportConfig {
    pub bin_size: i64,
    pub callers: Vec<CallerKind>,
    /// Empty means all RD chromosomes (`chrom` default).
    pub chrom_filter: Vec<String>,
    /// Indices into the parallel `sources` slice (P0 `plot_files`).
    pub plot_file_indices: Vec<usize>,
    /// Per-source titles (`file_title(ix)`); defaults to `source_{i}` when missing.
    pub file_titles: Vec<String>,
    pub rd_use_mask: bool,
    pub rd_use_gc_corr: bool,
    pub combined: CombinedFlags,
    pub filters: CallFilterRanges,
    pub annotate: bool,
}

impl Default for ViewReportConfig {
    fn default() -> Self {
        Self {
            bin_size: 100,
            callers: vec![CallerKind::RdMeanShift],
            chrom_filter: Vec::new(),
            plot_file_indices: Vec::new(),
            file_titles: Vec::new(),
            rd_use_mask: false,
            rd_use_gc_corr: true,
            combined: CombinedFlags::default(),
            filters: CallFilterRanges::default(),
            annotate: false,
        }
    }
}

/// One scalar in a tab-separated call row (preserves P0 `100` vs `100.0` typing).
#[derive(Clone, Debug, PartialEq)]
pub enum ReportCell {
    Text(String),
    Integer(i64),
    Float(f64),
}

impl ReportCell {
    #[must_use]
    pub fn tsv_field(&self) -> String {
        match self {
            Self::Text(s) => s.clone(),
            Self::Integer(n) => n.to_string(),
            Self::Float(x) => format_tsv_float(*x),
        }
    }
}

/// Tabular `get_calls` / `print_calls_file` row.
#[derive(Clone, Debug, PartialEq)]
pub struct CallRow {
    pub cells: Vec<ReportCell>,
}

/// Full call table for file writers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CallTable {
    pub rows: Vec<CallRow>,
}

/// One `print_calls` stdout line (no trailing newline).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CallStdoutLine {
    pub text: String,
}

/// Partition key for XLSX worksheets (`viewer.py` `print_calls_file` `xlsx` branch).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct XlsxCallSheetKey {
    pub file_title: String,
    pub caller: CallerKind,
}

/// Row body for XLSX writers: columns from event type onward (`call[2:]`).
#[derive(Clone, Debug, PartialEq)]
pub struct XlsxCallBody {
    pub sheet: XlsxCallSheetKey,
    pub cells: Vec<ReportCell>,
}

/// Combined outputs for coordinators.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CallsReport {
    pub table: CallTable,
    pub stdout: Vec<CallStdoutLine>,
}

/// Opened `.pytor` per plotted sample.
pub struct ReportSources<'a> {
    pub paths: &'a [PathBuf],
    pub files: &'a [File],
}

pub(super) fn file_title(
    config: &ViewReportConfig,
    sources: &ReportSources<'_>,
    plot_pos: usize,
) -> String {
    let index = *config.plot_file_indices.get(plot_pos).unwrap_or(&plot_pos);
    title_for_source(config, sources, index)
}

fn title_for_source(
    config: &ViewReportConfig,
    sources: &ReportSources<'_>,
    index: usize,
) -> String {
    if let Some(title) = config.file_titles.get(index) {
        return title.clone();
    }
    sources
        .paths
        .get(index)
        .and_then(|p| p.file_name())
        .map(|s| s.to_string_lossy().replace(".pytor", ""))
        .unwrap_or_else(|| format!("source_{index}"))
}

/// P0 `print(*row, sep="\\t")` float text (numpy / `f64` debug-style `str`).
#[must_use]
pub fn format_tsv_float(x: f64) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    let raw = format!("{x:?}");
    if let Some((v, e)) = raw.split_once('e')
        && let Ok(e) = e.parse::<i32>()
    {
        return format!("{v}e{e:+03}");
    }
    raw
}

pub(super) fn cell_float(x: f64) -> ReportCell {
    ReportCell::Float(x)
}

pub(super) fn cell_int(x: i64) -> ReportCell {
    ReportCell::Integer(x)
}

pub(super) fn cell_text(s: impl Into<String>) -> ReportCell {
    ReportCell::Text(s.into())
}

pub(super) fn rd_calls_key(chrom: &str, bin: i64, use_gc: bool, rd_mask: bool) -> String {
    format!("calls_{chrom}_{bin}{}", rd_suffix(use_gc, rd_mask))
}

pub(super) fn combined_calls_key(chrom: &str, bin: i64, cfg: &CombinedFlags) -> String {
    let sel = Selection {
        mask: cfg.snp_use_mask,
        id: cfg.snp_use_id,
        phase: cfg.snp_use_phase,
    };
    format!(
        "calls_2d_{chrom}_{bin}{}",
        calls_2d_suffix(sel, cfg.rd_use_gc_corr, cfg.rd_use_mask)
    )
}

pub(super) fn read_f64_matrix(file: &File, key: &str) -> Result<Vec<Vec<f64>>> {
    if !file.link_exists(key) {
        return Ok(Vec::new());
    }
    let ds = file.dataset(key).map_err(super::map_h5)?;
    let shape = ds.shape();
    let dims = shape.as_slice();
    if dims.first() == Some(&0) {
        return Ok(Vec::new());
    }
    if dims.len() != 2 {
        return Err(Error::Format(format!("invalid calls table {key}")));
    }
    let rows = dims[0];
    let cols = dims[1];
    let raw = ds.read_raw::<f64>().map_err(super::map_h5)?;
    let mut out = Vec::with_capacity(rows);
    for r in 0..rows {
        let base = r * cols;
        out.push(raw[base..base + cols].to_vec());
    }
    Ok(out)
}

pub(super) struct RdCall {
    start: f64,
    end: f64,
    size: f64,
    cnv: f64,
    p_val: f64,
    p_val_2: f64,
    p_val_3: f64,
    p_val_4: f64,
    q0: f64,
    p_n: f64,
    d_g: f64,
    kind: i32,
}

pub(super) fn decode_rd_row(row: &[f64]) -> Result<RdCall> {
    if row.len() < 13 {
        return Err(Error::Format("short rd calls row".into()));
    }
    let nkeys = row[0] as i32;
    if nkeys < 12 {
        return Err(Error::Format("unexpected rd nkeys".into()));
    }
    Ok(RdCall {
        kind: row[1] as i32,
        start: row[2],
        end: row[3],
        size: row[4],
        cnv: row[5],
        p_val: row[6],
        p_val_2: row[7],
        p_val_3: row[8],
        p_val_4: row[9],
        q0: row[10],
        p_n: row[11],
        d_g: row[12],
    })
}

struct CombinedCall {
    kind: i32,
    start: f64,
    end: f64,
    size: f64,
    cnv: f64,
    p_val: f64,
    lh_del: f64,
    lh_loh: f64,
    lh_dup: f64,
    q0: f64,
    bins: f64,
    baf: f64,
    rd_p_val: f64,
    baf_p_val: f64,
    hets: f64,
    homs: f64,
    p_n: f64,
    p_ns: f64,
    p_p: f64,
    models: Vec<[f64; 5]>,
}

fn decode_combined_row(row: &[f64]) -> Result<CombinedCall> {
    if row.len() < 21 {
        return Err(Error::Format("short combined calls row".into()));
    }
    let mut models = Vec::new();
    for chunk in row[21..].as_chunks::<5>().0 {
        models.push([chunk[0], chunk[1], chunk[2], chunk[3], chunk[4]]);
    }
    Ok(CombinedCall {
        kind: row[1] as i32,
        start: row[2],
        end: row[3],
        size: row[4],
        cnv: row[5],
        p_val: row[6],
        lh_del: row[7],
        lh_loh: row[8],
        lh_dup: row[9],
        q0: row[10],
        bins: row[11],
        baf: row[12],
        rd_p_val: row[13],
        baf_p_val: row[14],
        hets: row[16],
        homs: row[17],
        p_n: row[18],
        p_ns: row[19],
        p_p: row[20],
        models,
    })
}

fn rd_event_type(kind: i32) -> &'static str {
    if kind == 1 { "duplication" } else { "deletion" }
}

fn combined_event_type(kind: i32) -> &'static str {
    match kind {
        1 => "duplication",
        0 => "cnnloh",
        _ => "deletion",
    }
}

pub(super) fn chrom_selected(filter: &[String], chrom: &str) -> bool {
    filter.is_empty() || filter.iter().any(|c| c == chrom)
}

pub(super) fn passes_rd_filters(call: &RdCall, filters: &CallFilterRanges) -> bool {
    filters.size_range.contains(call.size)
        && filters.p_range.contains(call.p_val)
        && filters.p_n_range.contains(call.p_n)
        && filters.q0_range.contains(call.q0)
        && filters.d_g_range.contains(call.d_g)
}

fn passes_combined_filters(call: &CombinedCall, filters: &CallFilterRanges) -> bool {
    filters.size_range.contains(call.size)
        && filters.p_range.contains(call.p_val)
        && filters.p_n_range.contains(call.p_n)
        && filters.q0_range.contains(call.q0)
        && filters.bins_range.contains(call.bins)
        && filters.baf_range.contains(call.baf.abs())
}

fn append_annotation(
    row: &mut Vec<ReportCell>,
    annotate: bool,
    chrom: &str,
    start: i64,
    end: i64,
    callback: Option<&AnnotateCallback>,
) -> Result<()> {
    if !annotate {
        return Ok(());
    }
    let text = callback.ok_or_else(|| Error::InvalidInput("annotate without callback".into()))?(
        chrom, start, end,
    )?;
    row.push(cell_text(text));
    Ok(())
}

fn build_rd_file_row(
    title: &str,
    caller: CallerKind,
    chrom: &str,
    call: &RdCall,
    annotate: bool,
    callback: Option<&AnnotateCallback>,
) -> Result<CallRow> {
    let mut cells = vec![
        cell_text(title),
        cell_text(caller.as_str()),
        cell_text(rd_event_type(call.kind)),
        cell_text(chrom),
        cell_float(call.start),
        cell_float(call.end),
        cell_float(call.size),
        cell_float(call.cnv),
        cell_float(call.p_val),
        cell_float(call.p_val_2),
        cell_float(call.p_val_3),
        cell_float(call.p_val_4),
        cell_float(call.q0),
        cell_float(call.p_n),
        cell_float(call.d_g),
    ];
    append_annotation(
        &mut cells,
        annotate,
        chrom,
        call.start as i64,
        call.end as i64,
        callback,
    )?;
    Ok(CallRow { cells })
}

fn build_combined_file_row(
    title: &str,
    caller: CallerKind,
    chrom: &str,
    bin_size: i64,
    call: &CombinedCall,
    annotate: bool,
    callback: Option<&AnnotateCallback>,
) -> Result<CallRow> {
    let mut cells = vec![
        cell_text(title),
        cell_text(caller.as_str()),
        cell_text(combined_event_type(call.kind)),
        cell_text(chrom),
        cell_float(call.start),
        cell_float(call.end),
        cell_float(call.size),
        cell_float(call.cnv),
        cell_float(call.p_val),
        cell_float(call.lh_del),
        cell_float(call.lh_loh),
        cell_float(call.lh_dup),
        cell_float(call.q0),
        cell_float(call.p_n),
        cell_float(call.p_ns),
        cell_float(call.p_p),
        cell_int(bin_size),
        cell_float(call.bins),
        cell_float(call.baf),
        cell_float(call.rd_p_val),
        cell_float(call.baf_p_val),
        cell_float(call.hets),
        cell_float(call.homs),
    ];
    for model in call.models.iter().take(2) {
        for &v in model {
            cells.push(cell_float(v));
        }
    }
    append_annotation(
        &mut cells,
        annotate,
        chrom,
        call.start as i64,
        call.end as i64,
        callback,
    )?;
    Ok(CallRow { cells })
}

fn format_rd_stdout(
    title: Option<&str>,
    caller: Option<&str>,
    chrom: &str,
    call: &RdCall,
    annotate: bool,
    annotation: Option<&str>,
) -> String {
    let mut line = String::new();
    if let Some(title) = title {
        line.push_str(title);
        line.push('\t');
    }
    if let Some(caller) = caller {
        line.push_str(caller);
        line.push('\t');
    }
    line.push_str(&format!(
        "{}\t{chrom}:{s}-{e}\t{size}\t{cnv:.4}\t{e1}\t{e2}\t{e3}\t{e4}\t{q0:.4}\t{p_n:.4}\t{dg}",
        rd_event_type(call.kind),
        s = call.start as i64,
        e = call.end as i64,
        size = call.size as i64,
        cnv = call.cnv,
        e1 = calling::scientific(call.p_val),
        e2 = calling::scientific(call.p_val_2),
        e3 = calling::scientific(call.p_val_3),
        e4 = calling::scientific(call.p_val_4),
        q0 = call.q0,
        p_n = call.p_n,
        dg = call.d_g as i64,
    ));
    line.push('\t');
    if annotate {
        line.push('\t');
        line.push_str(annotation.unwrap_or(""));
    }
    line
}

fn format_combined_stdout(
    title: Option<&str>,
    caller: Option<&str>,
    chrom: &str,
    bin_size: i64,
    call: &CombinedCall,
    annotate: bool,
    annotation: Option<&str>,
) -> String {
    let models: Vec<[f64; 5]> = call.models.iter().copied().take(2).collect();
    let m0 = models.first().copied().unwrap_or([0.; 5]);
    let m1 = models.get(1).copied().unwrap_or([0.; 5]);
    let mut line = String::new();
    if let Some(title) = title {
        line.push_str(title);
        line.push('\t');
    }
    if let Some(caller) = caller {
        line.push_str(caller);
        line.push('\t');
    }
    line.push_str(&format!(
        "{etype}\t{chrom}:{start}-{end}\t{size}\t{cnv:.4}\t{pval}\t{lh_del}\t{lh_loh}\t{lh_dup}\t\
{q0:.4}\t{p_n:.4}\t{p_ns:.4}\t{p_p:.4}\t{bin_size}\t{bins}\t{baf:.4}\t{rd_pval}\t{baf_pval}\t\
{hets}\t{homs}\t{cn00}\tCN{cn01}/CN{cn02}\t{lh0}\t{cf0:.4}\t{cn10}\tCN{cn11}/CN{cn12}\t{lh1}\t{cf1:.4}",
        etype = combined_event_type(call.kind),
        start = call.start as i64,
        end = call.end as i64,
        size = call.size as i64,
        cnv = call.cnv,
        pval = calling::scientific(call.p_val),
        lh_del = calling::scientific(call.lh_del),
        lh_loh = calling::scientific(call.lh_loh),
        lh_dup = calling::scientific(call.lh_dup),
        q0 = call.q0,
        p_n = call.p_n,
        p_ns = call.p_ns,
        p_p = call.p_p,
        bins = call.bins as i64,
        baf = call.baf,
        rd_pval = calling::scientific(call.rd_p_val),
        baf_pval = calling::scientific(call.baf_p_val),
        hets = call.hets as i64,
        homs = call.homs as i64,
        cn00 = m0[0] as i64,
        cn01 = m0[1] as i64,
        cn02 = m0[2] as i64,
        lh0 = calling::scientific(m0[3]),
        cf0 = m0[4],
        cn10 = m1[0] as i64,
        cn11 = m1[1] as i64,
        cn12 = m1[2] as i64,
        lh1 = calling::scientific(m1[3]),
        cf1 = m1[4],
    ));
    if annotate {
        line.push('\t');
        line.push_str(annotation.unwrap_or(""));
    }
    line
}

/// Build file rows and stdout lines together (`get_calls` + `print_calls`).
pub fn build_calls_report(
    sources: &ReportSources<'_>,
    config: &ViewReportConfig,
    annotate_cb: Option<&AnnotateCallback>,
) -> Result<CallsReport> {
    let plot_indices = if config.plot_file_indices.is_empty() {
        (0..sources.files.len()).collect::<Vec<_>>()
    } else {
        config.plot_file_indices.clone()
    };
    let n_files = plot_indices.len();
    let n_callers = config.callers.len();
    let mut table = CallTable::default();
    let mut stdout = Vec::new();

    for caller in &config.callers {
        match caller {
            CallerKind::RdMeanShift => {
                for (plot_pos, &source_ix) in plot_indices.iter().enumerate() {
                    let file = sources
                        .files
                        .get(source_ix)
                        .ok_or_else(|| Error::Format("plot_files index out of range".into()))?;
                    let chroms = io::rd_chromosomes(file)?;
                    let title = file_title(config, sources, plot_pos);
                    let stdout_title =
                        (n_files > 1).then(|| title_for_source(config, sources, plot_pos));
                    for chrom in chroms {
                        if !chrom_selected(&config.chrom_filter, &chrom) {
                            continue;
                        }
                        let key = rd_calls_key(
                            &chrom,
                            config.bin_size,
                            config.rd_use_gc_corr,
                            config.rd_use_mask,
                        );
                        for row in read_f64_matrix(file, &key)? {
                            let call = decode_rd_row(&row)?;
                            if !passes_rd_filters(&call, &config.filters) {
                                continue;
                            }
                            table.rows.push(build_rd_file_row(
                                &title,
                                CallerKind::RdMeanShift,
                                &chrom,
                                &call,
                                config.annotate,
                                annotate_cb,
                            )?);
                            let ann = if config.annotate {
                                Some(annotate_cb.ok_or_else(|| {
                                    Error::InvalidInput("annotate without callback".into())
                                })?(
                                    &chrom, call.start as i64, call.end as i64
                                )?)
                            } else {
                                None
                            };
                            stdout.push(CallStdoutLine {
                                text: format_rd_stdout(
                                    stdout_title.as_deref(),
                                    (n_callers > 1).then_some(CallerKind::RdMeanShift.as_str()),
                                    &chrom,
                                    &call,
                                    config.annotate,
                                    ann.as_deref(),
                                ),
                            });
                        }
                    }
                }
            }
            CallerKind::CombinedMosaic => {
                for (plot_pos, &source_ix) in plot_indices.iter().enumerate() {
                    let file = sources
                        .files
                        .get(source_ix)
                        .ok_or_else(|| Error::Format("plot_files index out of range".into()))?;
                    let chroms = io::rd_chromosomes(file)?;
                    let title = title_for_source(config, sources, plot_pos);
                    for chrom in chroms {
                        if !chrom_selected(&config.chrom_filter, &chrom) {
                            continue;
                        }
                        let key = combined_calls_key(&chrom, config.bin_size, &config.combined);
                        for row in read_f64_matrix(file, &key)? {
                            let call = decode_combined_row(&row)?;
                            if !passes_combined_filters(&call, &config.filters) {
                                continue;
                            }
                            table.rows.push(build_combined_file_row(
                                &title,
                                CallerKind::CombinedMosaic,
                                &chrom,
                                config.bin_size,
                                &call,
                                config.annotate,
                                annotate_cb,
                            )?);
                            let ann = if config.annotate {
                                Some(annotate_cb.ok_or_else(|| {
                                    Error::InvalidInput("annotate without callback".into())
                                })?(
                                    &chrom, call.start as i64, call.end as i64
                                )?)
                            } else {
                                None
                            };
                            stdout.push(CallStdoutLine {
                                text: format_combined_stdout(
                                    (n_files > 1).then_some(title.as_str()),
                                    (n_callers > 1).then_some(CallerKind::CombinedMosaic.as_str()),
                                    &chrom,
                                    config.bin_size,
                                    &call,
                                    config.annotate,
                                    ann.as_deref(),
                                ),
                            });
                        }
                    }
                }
            }
        }
    }
    Ok(CallsReport { table, stdout })
}

/// `get_calls` — file-oriented rows only.
pub fn get_calls(
    sources: &ReportSources<'_>,
    config: &ViewReportConfig,
    annotate_cb: Option<&AnnotateCallback>,
) -> Result<CallTable> {
    Ok(build_calls_report(sources, config, annotate_cb)?.table)
}

/// `print_calls` — terminal formatting only.
pub fn format_calls_stdout(
    sources: &ReportSources<'_>,
    config: &ViewReportConfig,
    annotate_cb: Option<&AnnotateCallback>,
) -> Result<Vec<CallStdoutLine>> {
    Ok(build_calls_report(sources, config, annotate_cb)?.stdout)
}

/// Tab-separated line for one file row.
#[must_use]
pub fn call_row_tsv(row: &CallRow) -> String {
    row.cells
        .iter()
        .map(ReportCell::tsv_field)
        .collect::<Vec<_>>()
        .join("\t")
}

/// XLSX worksheet title for a file/caller pair.
#[must_use]
pub fn xlsx_sheet_title(file_title: &str, caller: CallerKind) -> String {
    let tag = match caller {
        CallerKind::RdMeanShift => " ms",
        CallerKind::CombinedMosaic => " 2d",
    };
    let head: String = file_title.chars().take(25).collect();
    format!("{head}{tag}")
}

/// Split [`CallTable`] into per-sheet bodies for XLSX export.
#[must_use]
pub fn xlsx_call_bodies(table: &CallTable) -> Vec<XlsxCallBody> {
    table
        .rows
        .iter()
        .filter_map(|row| {
            let cells = &row.cells;
            if cells.len() < 4 {
                return None;
            }
            let file_title = match &cells[0] {
                ReportCell::Text(s) => s.clone(),
                _ => return None,
            };
            let caller = match &cells[1] {
                ReportCell::Text(s) => match s.as_str() {
                    "rd_mean_shift" => CallerKind::RdMeanShift,
                    "combined_mosaic" => CallerKind::CombinedMosaic,
                    _ => return None,
                },
                _ => return None,
            };
            Some(XlsxCallBody {
                sheet: XlsxCallSheetKey { file_title, caller },
                cells: cells[2..].to_vec(),
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::merged::{MergedCallRow, merged_row_tsv};
    use super::*;

    /// P0 combined row shape `(2, 71)` — one deletion on chr2 (synthetic oracle).
    fn synthetic_combined_hdf5_row() -> Vec<f64> {
        let mut row = vec![
            20.,
            -1.,
            4001.,
            7800.,
            3800.,
            0.649_488_028_024_859_5,
            0.,
            0.000_330_322_462_944_223_35,
            3.519_059_707_696_866_7e-93,
            2.204_809_472_917_903_4e-217,
            0.058_112_324_492_979_72,
            38.,
            0.297_979_797_979_797_96,
            0.,
            3.173_024_618_525_834e-64,
            0.,
            152.,
            0.,
            0.026_315_789_473_684_21,
            0.026_315_789_473_684_21,
            0.943_421_052_631_578_9,
        ];
        row.extend_from_slice(&[
            1.,
            0.,
            1.,
            0.000_330_322_462_944_223_35,
            0.746_746_746_746_746_8,
        ]);
        row.extend_from_slice(&[
            2.,
            0.,
            2.,
            3.519_059_707_696_866_7e-93,
            0.596_596_596_596_596_6,
        ]);
        row.resize(71, 0.);
        row
    }

    #[test]
    fn report_cell_tsv_preserves_int_vs_float() {
        assert_eq!(ReportCell::Integer(100).tsv_field(), "100");
        assert_eq!(ReportCell::Float(38.0).tsv_field(), "38.0");
        assert_eq!(ReportCell::Float(4001.0).tsv_field(), "4001.0");
    }

    #[test]
    fn combined_calls_key_matches_synthetic_layout() {
        let cfg = CombinedFlags::default();
        assert_eq!(
            combined_calls_key("chr2", 100, &cfg),
            "calls_2d_chr2_100_mask_GC_mask"
        );
        assert_eq!(
            combined_calls_key("chr1", 500, &cfg),
            "calls_2d_chr1_500_mask_GC_mask"
        );
    }

    #[test]
    fn filter_defaults_match_viewparams() {
        let f = CallFilterRanges::default();
        assert!(f.q0_range.contains(0.));
        assert!(!f.q0_range.contains(2.));
        assert!(f.baf_range.contains(0.5));
        assert!(f.size_range.contains(1.));
        assert!(f.d_g_range.contains(1e9));
    }

    #[test]
    fn decode_combined_row_and_tsv_line() {
        let call = decode_combined_row(&synthetic_combined_hdf5_row()).expect("decode");
        let row = build_combined_file_row(
            "first",
            CallerKind::CombinedMosaic,
            "chr2",
            100,
            &call,
            false,
            None,
        )
        .expect("row");
        let line = call_row_tsv(&row);
        assert!(line.starts_with("first\tcombined_mosaic\tdeletion\tchr2\t"));
        assert!(line.contains("\t100\t38.0\t"));
        assert!(line.contains("3.5190597076968667e-93"));
    }

    #[test]
    fn combined_stdout_single_sample_no_prefix() {
        let call = decode_combined_row(&synthetic_combined_hdf5_row()).expect("decode");
        let line = format_combined_stdout(None, None, "chr2", 100, &call, false, None);
        assert!(
            line.starts_with("deletion\tchr2:4001-7800\t3800\t0.6495\t"),
            "{line}"
        );
        assert!(line.contains("CN0/CN1\t"));
        assert!(line.contains("CN0/CN2\t"));
    }

    #[test]
    fn rd_stdout_formats_dg_as_integer() {
        let row = [
            12., -1., 4001., 7800., 3800., 0.5, 1e-3, 1e-4, 1e-5, 1e-6, 0.1, 0.2, 42.7,
        ];
        let call = decode_rd_row(&row).expect("rd");
        let line = format_rd_stdout(None, None, "chr2", &call, false, None);
        assert!(line.ends_with("\t42\t"));
        let annotated = format_rd_stdout(None, None, "chr2", &call, true, Some("Gene"));
        assert_eq!(annotated, format!("{line}\tGene"));
        assert!(line.contains("\t0.1000\t0.2000\t42"));
    }

    #[test]
    fn merged_row_tsv_formats_copy_numbers_and_files() {
        let row = MergedCallRow {
            event_type: "deletion".into(),
            chrom: "chr2".into(),
            start: 4001,
            end: 7800,
            size: 3800,
            copy_numbers: vec![1.25, 2.],
            contributing_samples: vec![0],
            annotation: None,
        };
        let line = merged_row_tsv(&row, false);
        assert_eq!(line, "deletion\tchr2:4001-7800\t3800\t1.25\t2.00\t[0]");
    }

    #[test]
    fn xlsx_sheet_titles_match_viewer() {
        assert_eq!(
            xlsx_sheet_title(
                "first_sample_name_which_is_very_long",
                CallerKind::CombinedMosaic
            ),
            "first_sample_name_which_i 2d"
        );
        assert_eq!(
            xlsx_sheet_title("sampleA", CallerKind::RdMeanShift),
            "sampleA ms"
        );
    }
}
