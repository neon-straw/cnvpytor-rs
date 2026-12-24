//! `viewer.py` `print_calls_file` VCF branch and `vcf.py` `CreateVCF` (rd_mean_shift rows only).

use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use super::output::StagedOutput;

use chrono::Local;
use cnvpytor_core::genome::ReferenceGenome;
use cnvpytor_core::store::read_fixed_ascii_column;
use cnvpytor_core::store::reports::{CallRow, CallTable, ReportCell};
use cnvpytor_core::{Error, Result};
use hdf5::File;

const RD_CALLER: &str = "rd_mean_shift";
const MIN_RD_FIELDS: usize = 15;
/// FORMAT field when GT and CN are both missing (pysam `(None, None)` / `CN=None`).
const MISSING_GT_CN: &str = "./.:.";

/// Write RD `get_calls` rows to a VCF (`CreateVCF.insert_records`).
pub(super) fn calls(
    path: &Path,
    input_roots: &[PathBuf],
    table: &CallTable,
    roots: &[PathBuf],
    titles: &[String],
) -> Result<()> {
    super::output::ensure_safe_output(path, input_roots)?;
    for row in &table.rows {
        if row.cells.is_empty() {
            continue;
        }
        validate_rd_row(&row.cells)?;
        if !titles.is_empty() {
            let name = cell_text(&row.cells, 0)?;
            if !titles.contains(&name) {
                return Err(Error::SnpInput(format!(
                    "KeyError: 'Invalid sample name: {name}'"
                )));
            }
        }
    }

    let chromosome_lengths = merge_chromosome_lengths(roots)?;
    let reference = reference_label(roots)?;
    let file_date = Local::now().date_naive().format("%Y-%m-%d").to_string();

    let mut samples = Vec::new();
    let mut contigs = Vec::new();
    for row in &table.rows {
        if row.cells.is_empty() {
            continue;
        }
        let sample = cell_text(&row.cells, 0)?;
        if !samples.iter().any(|s| s == &sample) {
            samples.push(sample);
        }
        let chrom = cell_text(&row.cells, 3)?;
        if !contigs.iter().any(|c| c == &chrom) {
            contigs.push(chrom);
        }
    }

    let staged = StagedOutput::begin(path, input_roots)?;
    let staged_path = staged.staged_path().to_path_buf();
    let out = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&staged_path)
        .map_err(|_| Error::SnpInput(format!("Problem opening file '{}'!", path.display())))?;
    let mut writer = BufWriter::new(out);
    write_header(
        &mut writer,
        &file_date,
        &reference,
        &contigs,
        &chromosome_lengths,
        &samples,
    )?;

    for (idx, row) in table.rows.iter().enumerate() {
        if row.cells.is_empty() {
            continue;
        }
        write_record(&mut writer, idx, row, &samples)?;
    }

    writer.flush().map_err(Error::Io)?;
    staged.commit()
}

fn validate_rd_row(cells: &[ReportCell]) -> Result<()> {
    if cells.len() < MIN_RD_FIELDS {
        return Err(Error::SnpInput(
            "IndexError: list index out of range".into(),
        ));
    }
    let caller = cell_text(cells, 1)?;
    if caller != RD_CALLER {
        return Err(Error::SnpInput(format!("KeyError: '{caller}'")));
    }
    let _ = event_suffix(&cell_text(cells, 2)?)?;
    Ok(())
}

fn write_header(
    writer: &mut BufWriter<std::fs::File>,
    file_date: &str,
    reference: &str,
    contigs: &[String],
    chromosome_lengths: &HashMap<String, u64>,
    samples: &[String],
) -> Result<()> {
    writeln!(writer, "##fileformat=VCFv4.2").map_err(Error::Io)?;
    writeln!(
        writer,
        "##FILTER=<ID=PASS,Description=\"All filters passed\">"
    )
    .map_err(Error::Io)?;
    writeln!(writer, "##fileDate={file_date}").map_err(Error::Io)?;
    writeln!(writer, "##reference={reference}").map_err(Error::Io)?;
    writeln!(writer, "##source=CNVpytor").map_err(Error::Io)?;

    writeln!(
        writer,
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Imprecise structural variation\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Difference in length between REF and ALT alleles\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorRD,Number=1,Type=Float,Description=\"Normalized RD\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorP1,Number=1,Type=Float,Description=\"e-val by t-test\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorP2,Number=1,Type=Float,Description=\"e-val by Gaussian tail\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorP3,Number=1,Type=Float,Description=\"e-val by t-test (middle)\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorP4,Number=1,Type=Float,Description=\"Type of structural variant\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorQ0,Number=1,Type=Float,Description=\"Fraction of reads with 0 mapping quality\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorPN,Number=1,Type=Integer,Description=\"Fraction of N bases\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorDG,Number=1,Type=Integer,Description=\"Distance to nearest gap in reference genome\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=pytorCL,Number=1,Type=String,Description=\"Caller method\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##INFO=<ID=SAMPLES,Number=1,Type=String,Description=\"Sample genotyped to have the variant\">"
    )
    .map_err(Error::Io)?;

    writeln!(writer, "##ALT=<ID=DEL,Description=\"Deletion\">").map_err(Error::Io)?;
    writeln!(writer, "##ALT=<ID=DUP,Description=\"Duplication\">").map_err(Error::Io)?;
    writeln!(
        writer,
        "##ALT=<ID=LOH,Description=\"Copy number neutral loss of heterozygosity\">"
    )
    .map_err(Error::Io)?;

    writeln!(
        writer,
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    )
    .map_err(Error::Io)?;
    writeln!(
        writer,
        "##FORMAT=<ID=CN,Number=1,Type=Float,Description=\"Copy number genotype for imprecise events\">"
    )
    .map_err(Error::Io)?;

    for chrom in contigs {
        if let Some(length) = chromosome_lengths.get(chrom) {
            writeln!(
                writer,
                "##contig=<ID={},length={length}>",
                escape_meta_token(chrom)
            )
            .map_err(Error::Io)?;
        } else {
            writeln!(writer, "##contig=<ID={}>", escape_meta_token(chrom)).map_err(Error::Io)?;
        }
    }

    write!(
        writer,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    )
    .map_err(Error::Io)?;
    for sample in samples {
        write!(writer, "\t{sample}").map_err(Error::Io)?;
    }
    writeln!(writer).map_err(Error::Io)?;
    Ok(())
}

fn write_record(
    writer: &mut BufWriter<std::fs::File>,
    idx: usize,
    row: &CallRow,
    samples: &[String],
) -> Result<()> {
    let cells = &row.cells;
    let event = cell_text(cells, 2)?;
    let suffix = event_suffix(&event)?;
    let alt = match event.as_str() {
        "deletion" => "<DEL>",
        "duplication" => "<DUP>",
        "cnnloh" => "<LOH>",
        _ => unreachable!(),
    };
    let record_id = format!("CNVpytor_{suffix}{idx}");

    let chrom = cell_text(cells, 3)?;
    let mut start = cell_i64(cells, 4)?;
    let stop = cell_i64(cells, 5)?.checked_add(1).ok_or(Error::Overflow)?;
    if start != 1 {
        start -= 1;
    }
    start += 1;

    let svlen = cell_i64(cells, 6)?;
    let rd = cell_f64(cells, 7)?;
    let p1 = cell_f64(cells, 8)?;
    let p2 = cell_f64(cells, 9)?;
    let p3 = cell_f64(cells, 10)?;
    let p4 = cell_f64(cells, 11)?;
    let q0 = cell_f64(cells, 12)?;
    let pn = cell_i64(cells, 13)?;
    let dg = cell_i64(cells, 14)?;
    let caller = cell_text(cells, 1)?;

    let svtype = &alt[1..4];
    let info = format!(
        "END={stop};IMPRECISE;SVLEN={svlen};SVTYPE={svtype};pytorRD={};pytorP1={};pytorP2={};pytorP3={};pytorP4={};pytorQ0={};pytorPN={pn};pytorDG={dg};pytorCL={caller}",
        format_info_float(rd),
        format_info_float(p1),
        format_info_float(p2),
        format_info_float(p3),
        format_info_float(p4),
        format_info_float(q0),
    );

    write!(
        writer,
        "{chrom}\t{start}\t{record_id}\tN\t{alt}\t.\tPASS\t{info}\tGT:CN"
    )
    .map_err(Error::Io)?;

    let call_sample = cell_text(cells, 0)?;
    for sample in samples {
        write!(writer, "\t").map_err(Error::Io)?;
        if sample == &call_sample {
            write!(writer, "{}", format_genotype(&event, rd)).map_err(Error::Io)?;
        } else {
            write!(writer, "{MISSING_GT_CN}").map_err(Error::Io)?;
        }
    }
    writeln!(writer).map_err(Error::Io)?;
    Ok(())
}

fn format_genotype(event: &str, rd: f64) -> String {
    match event {
        "deletion" if rd < 0.25 => "1/1:0".to_string(),
        "deletion" if rd > 0.25 => "0/1:1".to_string(),
        "duplication" if rd <= 1.75 => "0/1:3".to_string(),
        "duplication" if rd <= 2.25 => "./1:4".to_string(),
        "duplication" => format!("./1:{}", python_round(rd * 2.0)),
        _ => MISSING_GT_CN.to_string(),
    }
}

fn python_round(x: f64) -> i64 {
    x.round_ties_even() as i64
}

#[test]
fn vcf_copy_number_rounds_halfway_to_even() {
    assert_eq!(python_round(3.25 * 2.), 6);
    assert_eq!(python_round(3.75 * 2.), 8);
}

// htslib stores Float as binary32 and renders six significant digits.
fn format_info_float(x: f64) -> String {
    let value = x as f32;
    if !value.is_finite() {
        return value.to_string().to_lowercase();
    }
    let scientific = format!("{value:.5e}");
    let (digits, e) = scientific.split_once('e').expect("finite scientific float");
    let exponent = e.parse::<i32>().expect("decimal exponent");
    if !(-4..6).contains(&exponent) {
        return format!(
            "{}e{exponent:+03}",
            digits.trim_end_matches('0').trim_end_matches('.')
        );
    }
    let precision = (5 - exponent) as usize;
    let fixed = format!("{value:.precision$}");
    if precision == 0 {
        fixed
    } else {
        fixed.trim_end_matches('0').trim_end_matches('.').into()
    }
}

fn event_suffix(event: &str) -> Result<&'static str> {
    match event {
        "deletion" => Ok("del"),
        "duplication" => Ok("dup"),
        "cnnloh" => Ok("loh"),
        other => Err(Error::SnpInput(format!("KeyError: '{other}'"))),
    }
}

fn cell_text(cells: &[ReportCell], index: usize) -> Result<String> {
    match cells.get(index) {
        Some(ReportCell::Text(value)) => Ok(value.clone()),
        _ => Err(Error::SnpInput(
            "IndexError: list index out of range".into(),
        )),
    }
}

fn cell_f64(cells: &[ReportCell], index: usize) -> Result<f64> {
    match cells.get(index) {
        Some(ReportCell::Float(value)) => Ok(*value),
        Some(ReportCell::Integer(value)) => Ok(*value as f64),
        _ => Err(Error::SnpInput(
            "IndexError: list index out of range".into(),
        )),
    }
}

fn cell_i64(cells: &[ReportCell], index: usize) -> Result<i64> {
    match cells.get(index) {
        Some(ReportCell::Integer(value)) => Ok(*value),
        Some(ReportCell::Float(value)) => Ok(*value as i64),
        _ => Err(Error::SnpInput(
            "IndexError: list index out of range".into(),
        )),
    }
}

fn merge_chromosome_lengths(roots: &[PathBuf]) -> Result<HashMap<String, u64>> {
    let mut merged = HashMap::new();
    for root in roots {
        let file = File::open(root).map_err(|err| Error::Format(err.to_string()))?;
        for (name, length) in read_chr_len_pairs(&file)? {
            merged.insert(name, length);
        }
    }
    Ok(merged)
}

fn reference_label(roots: &[PathBuf]) -> Result<String> {
    let Some(root) = roots.first() else {
        return Ok("unknown".into());
    };
    let file = File::open(root).map_err(|err| Error::Format(err.to_string()))?;
    let Some(id) = read_reference_genome_id(&file)? else {
        return Ok("unknown".into());
    };
    Ok(reference_genome_name(&id).unwrap_or_else(|| "unknown".into()))
}

fn reference_genome_name(id: &str) -> Option<String> {
    let build = ReferenceGenome::from_id(id)?;
    Some(
        match build {
            ReferenceGenome::Hg19 => "GRCh37",
            ReferenceGenome::Hg38 => "GRCh38",
            ReferenceGenome::Chm13 => "CHM13 v2.0",
            ReferenceGenome::Chm13V11 => "CHM13 v1.1 + hg38 chrY",
            ReferenceGenome::Kn99 => "Cryptococcus neoformans var. grubii KN99 GCA_002216725.1",
        }
        .into(),
    )
}

fn read_reference_genome_id(file: &File) -> Result<Option<String>> {
    if !file.link_exists("reference_genome") {
        return Ok(None);
    }
    let ds = file.dataset("reference_genome").map_err(hdf5_err)?;
    let shape = ds.shape();
    if shape.len() != 1 || shape[0] != 1 {
        return Err(Error::Format(
            "reference_genome must be a length-1 fixed-ascii vector".into(),
        ));
    }
    let strings = read_fixed_ascii_column(file, "reference_genome")?.unwrap_or_default();
    Ok(strings.into_iter().next())
}

fn read_chr_len_pairs(file: &File) -> Result<Vec<(String, u64)>> {
    if !file.link_exists("chr_len") {
        return Ok(Vec::new());
    }
    let flat = read_fixed_ascii_column(file, "chr_len")?.unwrap_or_default();
    if flat.len() % 2 != 0 {
        return Err(Error::Format("chr_len length is not even".into()));
    }
    let mut out = Vec::with_capacity(flat.len() / 2);
    for pair in flat.as_chunks::<2>().0 {
        let length: u64 = pair[1]
            .parse()
            .map_err(|_| Error::Format(format!("chr_len length not numeric for {}", pair[0])))?;
        out.push((pair[0].clone(), length));
    }
    Ok(out)
}

fn escape_meta_token(token: &str) -> String {
    token.replace(',', "%2C")
}

fn hdf5_err(err: hdf5::Error) -> Error {
    Error::Io(err.into())
}
