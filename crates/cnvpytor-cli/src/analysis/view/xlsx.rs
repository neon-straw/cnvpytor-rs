//! XLSX writers for `viewer.py` `print_calls_file` and `print_simple_merged_calls`.

use std::path::{Path, PathBuf};

use super::output::StagedOutput;

use cnvpytor_core::store::reports::{
    CallTable, MergedReport, ReportCell, XlsxCallSheetKey, xlsx_call_bodies, xlsx_sheet_title,
};
use cnvpytor_core::{Error, Result};
use rust_xlsxwriter::{
    Color, ConditionalFormat3ColorScale, Format, FormatPattern, Workbook, XlsxError,
};

const MERGED_SHEET_NAME: &str = "merged_calls";
const HEADER_GRAY: Color = Color::RGB(0x555555);

// XlsxWriter serializes numeric cells with Python's .16G format.
fn excel_number(v: f64) -> f64 {
    format!("{v:.15e}").parse().unwrap_or(v)
}

fn snp_input(err: impl std::fmt::Display) -> Error {
    Error::SnpInput(err.to_string())
}

fn map_xlsx(err: XlsxError) -> Error {
    snp_input(err)
}

/// `viewer.py` `print_calls_file` when the output extension is `xlsx`.
pub(super) fn calls(path: &Path, input_roots: &[PathBuf], table: &CallTable) -> Result<()> {
    let staged = StagedOutput::begin(path, input_roots)?;
    let staged_path = staged.staged_path();
    let bodies = xlsx_call_bodies(table);
    let mut workbook = Workbook::new();

    let mut ordered_keys: Vec<XlsxCallSheetKey> = Vec::new();
    for body in &bodies {
        if !ordered_keys.iter().any(|key| key == &body.sheet) {
            ordered_keys.push(body.sheet.clone());
        }
    }

    for key in &ordered_keys {
        let title = xlsx_sheet_title(&key.file_title, key.caller);
        let worksheet = workbook.add_worksheet();
        worksheet.set_name(&title).map_err(map_xlsx)?;
        for (row, body) in bodies.iter().filter(|body| body.sheet == *key).enumerate() {
            for (col, cell) in body.cells.iter().enumerate() {
                write_report_cell(worksheet, row as u32, col as u16, cell, None)?;
            }
        }
    }

    workbook.save(staged_path).map_err(map_xlsx)?;
    staged.commit()
}

/// `viewer.py` `print_simple_merged_calls` XLSX branch.
pub(super) fn merged(
    path: &Path,
    input_roots: &[PathBuf],
    header: &[String],
    report: &MergedReport,
    annotate: bool,
) -> Result<()> {
    let staged = StagedOutput::begin(path, input_roots)?;
    let staged_path = staged.staged_path();

    let style_header = Format::new()
        .set_bold()
        .set_font_color(Color::White)
        .set_background_color(HEADER_GRAY)
        .set_pattern(FormatPattern::Solid);
    let style_header_rotated = Format::new()
        .set_bold()
        .set_font_color(Color::White)
        .set_background_color(HEADER_GRAY)
        .set_pattern(FormatPattern::Solid)
        .set_rotation(75);
    let style_type_deletion = Format::new()
        .set_background_color(Color::Red)
        .set_pattern(FormatPattern::Solid);
    let style_type_other = Format::new()
        .set_background_color(Color::Green)
        .set_pattern(FormatPattern::Solid);
    let style_size = Format::new().set_num_format("#,##0");
    let style_cn = Format::new().set_num_format("0");
    let style_cn_bold = Format::new().set_num_format("0").set_bold();

    let mut workbook = Workbook::new();
    let worksheet = workbook.add_worksheet();
    worksheet.set_name(MERGED_SHEET_NAME).map_err(map_xlsx)?;

    worksheet.set_column_width(0, 10.0).map_err(map_xlsx)?;
    worksheet.set_column_width(1, 22.0).map_err(map_xlsx)?;
    worksheet.set_column_width(2, 10.0).map_err(map_xlsx)?;
    if annotate {
        let genes_col = (header.len() - 1) as u16;
        worksheet
            .set_column_width(genes_col, 100.0)
            .map_err(map_xlsx)?;
    }

    let sample_header_end = header.len().saturating_sub(usize::from(annotate));
    for (col, value) in header.iter().enumerate() {
        let col = col as u16;
        let format = if col > 2 && (col as usize) < sample_header_end {
            &style_header_rotated
        } else {
            &style_header
        };
        worksheet
            .write_string_with_format(0, col, value, format)
            .map_err(map_xlsx)?;
    }

    let mut last_row = 0u32;
    for xlsx_row in &report.xlsx_rows {
        last_row += 1;
        let row = &xlsx_row.row;
        let type_format = if row.event_type == "deletion" {
            &style_type_deletion
        } else {
            &style_type_other
        };
        worksheet
            .write_string_with_format(last_row, 0, &row.event_type, type_format)
            .map_err(map_xlsx)?;
        let region = format!("{}:{}-{}", row.chrom, row.start, row.end);
        worksheet
            .write_string(last_row, 1, &region)
            .map_err(map_xlsx)?;
        worksheet
            .write_number_with_format(last_row, 2, row.size as f64, &style_size)
            .map_err(map_xlsx)?;
        for (sample_col, value) in row.copy_numbers.iter().enumerate() {
            let format = if xlsx_row.bold_sample_columns.contains(&sample_col) {
                &style_cn_bold
            } else {
                &style_cn
            };
            worksheet
                .write_number_with_format(
                    last_row,
                    3 + sample_col as u16,
                    excel_number(*value),
                    format,
                )
                .map_err(map_xlsx)?;
        }
        if annotate {
            let genes_col = 3 + row.copy_numbers.len() as u16;
            let genes = row.annotation.as_deref().unwrap_or("");
            worksheet
                .write_string(last_row, genes_col, genes)
                .map_err(map_xlsx)?;
        }
    }

    let last_col = (header.len() - usize::from(annotate)) as u16;
    let color_scale = ConditionalFormat3ColorScale::new()
        .set_minimum_color(Color::RGB(0xFF0000))
        .set_midpoint_color(Color::RGB(0xFFFFFF))
        .set_maximum_color(Color::RGB(0x00FF00))
        .set_minimum(rust_xlsxwriter::ConditionalFormatType::Number, 0)
        .set_midpoint(rust_xlsxwriter::ConditionalFormatType::Number, 2)
        .set_maximum(rust_xlsxwriter::ConditionalFormatType::Number, 4);
    worksheet
        .add_conditional_format(1, 3, last_row, last_col, &color_scale)
        .map_err(map_xlsx)?;

    workbook.save(staged_path).map_err(map_xlsx)?;
    staged.commit()
}

fn write_report_cell(
    worksheet: &mut rust_xlsxwriter::Worksheet,
    row: u32,
    col: u16,
    cell: &ReportCell,
    format: Option<&Format>,
) -> Result<()> {
    match cell {
        ReportCell::Text(value) => {
            if let Some(format) = format {
                worksheet
                    .write_string_with_format(row, col, value, format)
                    .map_err(map_xlsx)?;
            } else {
                worksheet.write_string(row, col, value).map_err(map_xlsx)?;
            }
        }
        ReportCell::Integer(value) => {
            if let Some(format) = format {
                worksheet
                    .write_number_with_format(row, col, *value as f64, format)
                    .map_err(map_xlsx)?;
            } else {
                worksheet
                    .write_number(row, col, *value as f64)
                    .map_err(map_xlsx)?;
            }
        }
        ReportCell::Float(value) => {
            if !value.is_finite() {
                let (expression, result) = if value.is_nan() {
                    ("=#NUM!", "#NUM!")
                } else if value.is_sign_negative() {
                    ("=-1/0", "#DIV/0!")
                } else {
                    ("=1/0", "#DIV/0!")
                };
                let formula = rust_xlsxwriter::Formula::new(expression).set_result(result);
                if let Some(format) = format {
                    worksheet
                        .write_formula_with_format(row, col, formula, format)
                        .map_err(map_xlsx)?;
                } else {
                    worksheet
                        .write_formula(row, col, formula)
                        .map_err(map_xlsx)?;
                }
                return Ok(());
            }
            if let Some(format) = format {
                worksheet
                    .write_number_with_format(row, col, excel_number(*value), format)
                    .map_err(map_xlsx)?;
            } else {
                worksheet
                    .write_number(row, col, excel_number(*value))
                    .map_err(map_xlsx)?;
            }
        }
    }
    Ok(())
}
