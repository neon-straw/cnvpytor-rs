//! CNVpytor CLI for RD import, reference selection, histograms and quality reports.
mod analysis;

use std::ffi::OsString;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use chrono::Local;
use cnvpytor_core::Error;
use cnvpytor_core::bam::Header;
use cnvpytor_core::genome::ReferenceGenome;
use cnvpytor_core::store;
use cnvpytor_core::store::reference::{
    Resources, mask_resource_name, resources_present, set_reference_genome,
};
use hdf5::File as H5File;
use noodles_bam as nbam;

const TRUNCATED_STDERR: &str = "OSError: no BGZF EOF marker; file may be truncated\n";
const DEFAULT_WORKERS: usize = 8;
const CNVPYTOR_VERSION: &str = "1.3.2";
const SUPPORTED_USAGE: &str = include_str!("supported-usage.txt");

/// Pinned `cnvpytor -version` / `--version` line (stdout, before resource checks).
pub fn version_text() -> String {
    format!("CNVpytor {CNVPYTOR_VERSION}")
}

fn print_metadata(text: &str) -> ExitCode {
    use std::io::{self, Write};
    match writeln!(io::stdout().lock(), "{text}") {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) if err.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(_) => ExitCode::FAILURE,
    }
}

fn meta_invocation(args: &[OsString]) -> Option<ExitCode> {
    let wants_help = args.iter().any(|arg| arg == "-h" || arg == "--help");
    if wants_help {
        return Some(print_metadata(SUPPORTED_USAGE.trim_end()));
    }
    if args
        .iter()
        .any(|arg| arg == "-version" || arg == "--version")
    {
        return Some(analysis::run(args));
    }
    None
}

/// Parsed `-root` / `-rd` / optional `-j`.
#[derive(Debug, Clone)]
struct RdInvocation {
    root: PathBuf,
    bam: PathBuf,
    reference: Option<PathBuf>,
    workers: usize,
}

/// Parsed standalone `-root` / `-rg`.
#[derive(Debug, Clone)]
struct RgInvocation {
    root: PathBuf,
    build: String,
}

#[derive(Debug, Clone)]
enum Invocation {
    Rd(RdInvocation),
    Rg(RgInvocation),
}

const MISSING_RESOURCES_MESSAGE: &str = "Some reference genome resource files are missing. Run 'cnvpytor -download' as same user who has installed cnvpytor.";

/// CLI-side rejection before any HDF5 write.
#[derive(Debug, Clone)]
enum Refusal {
    UnknownFlag(String),
    DuplicateFlag(&'static str),
    MissingFlag(&'static str),
    MissingValue(&'static str),
    FlagWherePathExpected { flag: &'static str, got: String },
    UnexpectedPositional(String),
    UnsupportedWorkers(usize),
    InvalidUtf8,
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnknownFlag(flag) => write!(f, "unknown flag {flag}"),
            Self::DuplicateFlag(flag) => write!(f, "duplicate flag {flag}"),
            Self::MissingFlag(flag) => write!(f, "missing {flag}"),
            Self::MissingValue(flag) => write!(f, "{flag} requires a value"),
            Self::FlagWherePathExpected { flag, got } => {
                write!(f, "{flag} requires a path, got {got}")
            }
            Self::UnexpectedPositional(arg) => write!(f, "unexpected argument {arg}"),
            Self::UnsupportedWorkers(n) => write!(f, "unsupported worker count {n}"),
            Self::InvalidUtf8 => f.write_str("argument is not valid UTF-8"),
        }
    }
}

fn timestamp() -> String {
    let now = Local::now();
    format!(
        "{},{:03}",
        now.format("%Y-%m-%d %H:%M:%S"),
        now.timestamp_subsec_millis()
    )
}

thread_local! {
    static LOG_THRESHOLD: std::cell::Cell<u8> = const { std::cell::Cell::new(1) };
}

fn set_verbosity(value: &str) {
    LOG_THRESHOLD.set(match value {
        "debug" | "d" => 0,
        "warning" | "w" => 2,
        "error" | "e" => 3,
        "none" => 4,
        _ => 1,
    });
}

fn log_line_named(name: &str, level: &str, message: &str) {
    let rank = match level {
        "DEBUG" => 0,
        "INFO" => 1,
        "WARNING" => 2,
        _ => 3,
    };
    if rank < LOG_THRESHOLD.get() {
        return;
    }
    eprintln!("{} - {name} - {level} - {message}", timestamp());
}

fn log_line(logger: &str, level: &str, message: &str) {
    log_line_named(&format!("cnvpytor.{logger}"), level, message);
}

fn log_info(logger: &str, message: &str) {
    log_line(logger, "INFO", message);
}

fn log_info_root(message: &str) {
    log_line_named("cnvpytor.root", "INFO", message);
}

fn log_warning_root(message: &str) {
    log_line_named("cnvpytor.root", "WARNING", message);
}

fn log_main_error(message: &str) {
    log_line_named("cnvpytor", "ERROR", message);
}

fn log_io_error(message: &str) {
    log_line_named("cnvpytor.io", "ERROR", message);
}

fn log_error_bam(message: &str) {
    log_line("bam", "ERROR", message);
}

fn log_warning_bam(message: &str) {
    log_line("bam", "WARNING", message);
}

/// Pinned Python uses raw SAM lines on macOS default pool mode; elsewhere log at WARNING.
fn emit_bam_read_warning(message: &str, workers: usize) {
    if workers == 1 || cfg!(not(target_os = "macos")) {
        log_warning_bam(message);
    } else {
        stderr_message(message);
    }
}

fn stderr_message(message: &str) {
    eprintln!("{message}");
}

/// Python 3.12 reports online CPUs even when a Linux cgroup limits CPU time.
/// Only the diagnostic uses this count. Keep the scheduler's own limits.
fn proc_stat_online_cpu_count(stat: &str) -> Option<usize> {
    let count = stat
        .lines()
        .filter_map(|line| line.split_ascii_whitespace().next()?.strip_prefix("cpu"))
        .filter(|id| !id.is_empty() && id.bytes().all(|b| b.is_ascii_digit()))
        .count();
    (count > 0).then_some(count)
}

fn pool_workers_reported_from_stat(stat: Option<&str>) -> usize {
    stat.and_then(proc_stat_online_cpu_count)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, usize::from))
        .min(DEFAULT_WORKERS)
}

/// Core count printed in pool diagnostics (matches Python `multiprocessing.cpu_count()` on Linux).
fn pool_workers_reported() -> usize {
    #[cfg(target_os = "linux")]
    let stat = std::fs::read_to_string("/proc/stat").ok();
    #[cfg(not(target_os = "linux"))]
    let stat: Option<String> = None;
    pool_workers_reported_from_stat(stat.as_deref())
}

fn bam_display(path: &Path) -> String {
    path.to_string_lossy().into_owned()
}

/// True when an on-disk root already holds the `rd_chromosomes` dataset (update vs first save).
fn root_has_rd_chromosomes(root: &Path) -> bool {
    if !root.is_file() {
        return false;
    }
    match H5File::open(root) {
        Ok(file) => file.link_exists("rd_chromosomes"),
        Err(_) => false,
    }
}

/// Read `SQ` rows without opening an index (diagnostics for BAM without BAI).
fn bam_header_without_index(bam: &Path) -> Option<Header> {
    let mut reader = File::open(bam).ok().map(nbam::io::Reader::new)?;
    let header = reader.read_header().ok()?;
    let mut out = Header::new();
    for (name, entry) in header.reference_sequences().iter() {
        let name = std::str::from_utf8(name).ok()?;
        let length = u64::try_from(entry.length().get()).ok()?;
        out.push((name.to_string(), length));
    }
    Some(out)
}

fn take_path<'a, I>(iter: &mut I, flag: &'static str) -> Result<PathBuf, Refusal>
where
    I: Iterator<Item = &'a OsString>,
{
    let next = iter.next().ok_or(Refusal::MissingValue(flag))?;
    let text = next.to_string_lossy();
    if text.starts_with('-') {
        return Err(Refusal::FlagWherePathExpected {
            flag,
            got: text.into_owned(),
        });
    }
    Ok(PathBuf::from(next))
}

fn take_string<'a, I>(iter: &mut I, flag: &'static str) -> Result<String, Refusal>
where
    I: Iterator<Item = &'a OsString>,
{
    let next = iter.next().ok_or(Refusal::MissingValue(flag))?;
    let text = next.to_string_lossy();
    if text.starts_with('-') {
        return Err(Refusal::FlagWherePathExpected {
            flag,
            got: text.into_owned(),
        });
    }
    Ok(text.into_owned())
}

fn parse_invocation(args: &[OsString]) -> Result<Invocation, Refusal> {
    let mut iter = args.iter();
    let mut root = None;
    let mut bam = None;
    let mut reference = None;
    let mut rg = None;
    let mut workers = DEFAULT_WORKERS;
    let mut j_seen = false;

    while let Some(arg) = iter.next() {
        let key = arg.to_str().ok_or(Refusal::InvalidUtf8)?;
        match key {
            "-root" | "--root" => {
                if root.is_some() {
                    return Err(Refusal::DuplicateFlag("-root"));
                }
                root = Some(take_path(&mut iter, "-root")?);
            }
            "-rd" | "--rd" => {
                if bam.is_some() {
                    return Err(Refusal::DuplicateFlag("-rd"));
                }
                bam = Some(take_path(&mut iter, "-rd")?);
            }
            "-T" | "--reference_filename" => {
                reference = Some(take_path(&mut iter, "-T")?);
            }
            "-rg" | "--reference_genome" => {
                if rg.is_some() {
                    return Err(Refusal::DuplicateFlag("-rg"));
                }
                rg = Some(take_string(&mut iter, "-rg")?);
            }
            "-j" | "--max_cores" => {
                if j_seen {
                    return Err(Refusal::DuplicateFlag("-j"));
                }
                j_seen = true;
                let val = iter.next().ok_or(Refusal::MissingValue("-j"))?;
                let text = val.to_str().ok_or(Refusal::InvalidUtf8)?;
                let parsed = text
                    .parse::<usize>()
                    .map_err(|_| Refusal::UnsupportedWorkers(0))?;
                if !matches!(parsed, 1 | 8) {
                    return Err(Refusal::UnsupportedWorkers(parsed));
                }
                workers = parsed;
            }
            flag if flag.starts_with('-') => {
                return Err(Refusal::UnknownFlag(flag.to_string()));
            }
            other => return Err(Refusal::UnexpectedPositional(other.to_string())),
        }
    }

    let root = root.ok_or(Refusal::MissingFlag("-root"))?;
    if let Some(build) = rg {
        if bam.is_some() || j_seen || reference.is_some() {
            return Err(Refusal::UnknownFlag("-rg".to_string()));
        }
        return Ok(Invocation::Rg(RgInvocation { root, build }));
    }

    let bam = bam.ok_or(Refusal::MissingFlag("-rd"))?;
    // Keep the standalone BAM parser's historical restriction on explicit -j.
    if j_seen
        && workers == 8
        && matches!(
            cnvpytor_core::alignment::Input::new(&bam, reference.as_deref()),
            cnvpytor_core::alignment::Input::Bam(_)
        )
    {
        return Err(Refusal::UnsupportedWorkers(workers));
    }
    Ok(Invocation::Rd(RdInvocation {
        root,
        bam,
        reference,
        workers,
    }))
}

fn bundled_resource_dir() -> Option<PathBuf> {
    std::env::current_exe()
        .ok()
        .and_then(|exe| exe.parent().map(|dir| dir.join("data")))
}

fn emit_reference_genome_logs(build_id: &str) {
    log_info_root(&format!("Reference genome '{build_id}' found in database."));
    let Some(build) = ReferenceGenome::from_id(build_id) else {
        return;
    };
    if mask_resource_name(build).is_some() {
        log_info_root(&format!(
            "Strict mask for reference genome '{build_id}' found in database."
        ));
    }
    log_info_root(&format!(
        "GC content for reference genome '{build_id}' found in database."
    ));
}

fn run_rg(inv: RgInvocation) -> ExitCode {
    let Some(data) = bundled_resource_dir().filter(|d| resources_present(d)) else {
        log_main_error(MISSING_RESOURCES_MESSAGE);
        return ExitCode::SUCCESS;
    };

    let root = inv.root;
    if !root.is_file() {
        log_io_error(&format!("File {} is missing!", root.display()));
        return ExitCode::SUCCESS;
    }

    if Resources::open(&root, &data).is_err() {
        log_io_error(&format!("Unable to open file {}!", root.display()));
        return ExitCode::SUCCESS;
    }

    match set_reference_genome(&root, &inv.build) {
        Ok(true) => {
            emit_reference_genome_logs(&inv.build);
            ExitCode::SUCCESS
        }
        Ok(false) => {
            log_warning_root(&format!(
                "Reference genome '{}' not found in database.",
                inv.build
            ));
            ExitCode::SUCCESS
        }
        Err(err) => {
            stderr_message(&err.to_string());
            ExitCode::from(1)
        }
    }
}

/// Parse worker count from `-j` when present; default pool size is 8.
pub fn workers(args: &[OsString]) -> Result<usize, String> {
    match parse_invocation(args) {
        Ok(Invocation::Rd(inv)) => Ok(inv.workers),
        Ok(Invocation::Rg(_)) => Err("missing -rd".to_string()),
        Err(err) => Err(err.to_string()),
    }
}

fn log_rd_persist(chrom: &str, updating: bool) {
    if updating {
        log_info("io", &format!("Adding RD data for chromosome '{chrom}'."));
    } else {
        log_info(
            "io",
            &format!("Saving chromosome RD data for chromosome '{chrom}'."),
        );
    }
}

fn emit_open_and_pool_preamble(
    bam: &Path,
    header: &Header,
    workers: usize,
    detected: Option<ReferenceGenome>,
) {
    log_info(
        "bam",
        &format!("File: {} successfully open", bam_display(bam)),
    );
    if let Some(build) = detected {
        log_info("bam", &format!("Detected reference genome: {}", build.id()));
    }
    if workers == 1 {
        return;
    }
    log_info(
        "pool",
        &format!(
            "Parallel processing using {} cores",
            pool_workers_reported()
        ),
    );
    if cfg!(target_os = "linux") {
        for (name, length) in header {
            log_info(
                "root",
                &format!("Reading data for chromosome {name} with length {length}"),
            );
        }
    }
}

fn emit_pool_mode_saves(header: &Header, workers: usize, updating: bool) {
    if workers == 1 {
        return;
    }
    for (name, _) in header {
        log_rd_persist(name, updating);
    }
}

fn emit_missing_index_diagnostics(bam: &Path, workers: usize) {
    log_info(
        "bam",
        &format!("File: {} successfully open", bam_display(bam)),
    );
    if workers != 1 {
        log_info(
            "pool",
            &format!(
                "Parallel processing using {} cores",
                pool_workers_reported()
            ),
        );
    } else if let Some(header) = bam_header_without_index(bam)
        && let Some((name, length)) = header.first()
    {
        log_info(
            "root",
            &format!("Reading data for chromosome {name} with length {length}"),
        );
    }
    log_error_bam(&format!(
        "Error while reading file '{}'. Probably index is missing.",
        bam_display(bam)
    ));
}

fn emit_truncated_stderr() {
    eprint!("{TRUNCATED_STDERR}");
}

fn emit_import_error(err: &Error, bam: &Path, workers: usize) {
    match err {
        Error::TruncatedBam => emit_truncated_stderr(),
        Error::MissingIndex => emit_missing_index_diagnostics(bam, workers),
        Error::Format(msg) | Error::InvalidInput(msg) => stderr_message(msg),
        other => stderr_message(&other.to_string()),
    }
}

fn exit_for_import_error(err: &Error, workers: usize) -> ExitCode {
    match err {
        Error::MissingIndex if workers == 1 => ExitCode::SUCCESS,
        _ => ExitCode::from(1),
    }
}

fn refuse(err: Refusal) -> ExitCode {
    match &err {
        Refusal::UnknownFlag(flag) if flag != "-rg" => {
            analysis::argument_error(&format!("unrecognized arguments: {flag}"))
        }
        Refusal::MissingValue(flag) | Refusal::FlagWherePathExpected { flag, .. }
            if matches!(*flag, "-root" | "-rd") =>
        {
            analysis::argument_error(&format!(
                "argument {flag}/-{flag}: expected at least one argument"
            ))
        }
        _ => {
            stderr_message(&err.to_string());
            ExitCode::from(1)
        }
    }
}

/// Run one CLI invocation. `args` must omit `argv[0]`.
pub fn run(args: Vec<OsString>) -> ExitCode {
    if args.is_empty() {
        return ExitCode::SUCCESS;
    }
    if let Some(code) = meta_invocation(&args) {
        return code;
    }
    if analysis::requested(&args) {
        return analysis::run(&args);
    }
    let inv = match parse_invocation(&args) {
        Ok(Invocation::Rd(rd)) => rd,
        Ok(Invocation::Rg(rg)) => return run_rg(rg),
        Err(err) => return refuse(err),
    };
    let data = bundled_resource_dir().filter(|p| resources_present(p));
    run_rd(inv, data.as_deref(), &[])
        .err()
        .unwrap_or(ExitCode::SUCCESS)
}

fn run_rd(inv: RdInvocation, data: Option<&Path>, chroms: &[String]) -> Result<bool, ExitCode> {
    let input = cnvpytor_core::alignment::Input::new(&inv.bam, inv.reference.as_deref());
    let updating = root_has_rd_chromosomes(&inv.root);
    let mut header_inspect = input.inspect();

    if let Ok(header) = &mut header_inspect {
        let detected = cnvpytor_core::genome::detect_genome(header);
        header.retain(|(name, _)| chroms.is_empty() || chroms.contains(name));
        if detected.is_none() || data.is_some() {
            emit_open_and_pool_preamble(&inv.bam, header, inv.workers, detected);
        }
    }

    let workers = inv.workers;
    let mut corrected = false;
    let mut observe = |event: store::ImportEvent<'_>| match event {
        store::ImportEvent::GcCorrected => corrected = true,
        store::ImportEvent::ContigBegin { name, length } => {
            log_info(
                "root",
                &format!("Reading data for chromosome {name} with length {length}"),
            );
        }
        store::ImportEvent::Warning { message } => emit_bam_read_warning(message, workers),
        store::ImportEvent::ContigDone { name } => {
            let exists = updating
                && H5File::open(&inv.root).is_ok_and(|f| f.link_exists(&format!("{name}_rd_p")));
            log_rd_persist(name, exists);
        }
    };

    match store::import_alignment(
        input,
        &inv.root,
        inv.workers,
        chroms,
        data,
        &mut observe,
        log_line,
    ) {
        Ok(()) => {
            if data.is_none()
                && let Ok(header) = &header_inspect
            {
                emit_pool_mode_saves(header, inv.workers, updating);
            }
            Ok(corrected)
        }
        Err(err) => {
            emit_import_error(&err, &inv.bam, inv.workers);
            Err(exit_for_import_error(&err, inv.workers))
        }
    }
}

fn main() -> ExitCode {
    run(std::env::args_os().skip(1).collect())
}

#[cfg(test)]
#[path = "../../../tests/support.rs"]
mod test_support;

#[cfg(test)]
mod harness {
    use std::ffi::OsString;
    use std::fs;
    use std::path::{Path, PathBuf};

    pub use crate::test_support::{cases_dir, unique_scratch};

    pub fn copy_fixture(name: &str, dest_name: &str, scratch: &Path) -> PathBuf {
        let src = cases_dir().join(name);
        let dest = scratch.join(dest_name);
        fs::copy(&src, &dest).expect("copy fixture into scratch");
        dest
    }

    pub fn read_bytes(path: &Path) -> Vec<u8> {
        fs::read(path).expect("read root bytes")
    }

    pub fn rd_args(root: &Path, bam: &Path, single_j: bool) -> Vec<OsString> {
        let mut args = vec![
            OsString::from("-root"),
            root.as_os_str().to_os_string(),
            OsString::from("-rd"),
            bam.as_os_str().to_os_string(),
        ];
        if single_j {
            args.push(OsString::from("-j"));
            args.push(OsString::from("1"));
        }
        args
    }

    /// Malformed CSI sidecar: copies BAI bytes to `.bam.csi` (not a valid CSI index).
    pub fn stage_no_index_with_csi_sidecar(scratch: &Path) -> PathBuf {
        let bam = scratch.join("no_index.bam");
        fs::copy(cases_dir().join("no_index.bam"), &bam).expect("copy no_index.bam");
        let csi = scratch.join("no_index.bam.csi");
        fs::copy(cases_dir().join("A.bam.bai"), &csi).expect("install malformed CSI sidecar bytes");
        assert!(
            !scratch.join("no_index.bam.bai").exists(),
            "CSI fixture must not also carry a BAI sidecar"
        );
        bam
    }
}

#[cfg(test)]
mod modes {
    use super::harness::{cases_dir, rd_args, unique_scratch};
    use super::*;

    #[test]
    fn standalone_rg_accepts_long_flags_in_reverse_order() {
        let args = ["--reference_genome", "kn99", "--root", "sample"].map(OsString::from);
        let Invocation::Rg(inv) = parse_invocation(&args).unwrap() else {
            panic!()
        };
        assert_eq!(inv.build, "kn99");
        assert_eq!(inv.root, Path::new("sample"));
    }

    #[test]
    fn mixed_rd_rg_is_rejected_before_writes() {
        let args = ["-root", "sample", "-rd", "sample.bam", "-rg", "hg38"].map(OsString::from);
        assert!(parse_invocation(&args).is_err());
    }

    #[test]
    fn default_mode_uses_eight_workers() {
        let scratch = unique_scratch("modes-default");
        let root = scratch.join("out.pytor");
        let bam = cases_dir().join("A.bam");
        let args = rd_args(&root, &bam, false);
        assert_eq!(workers(&args).expect("default -j pool"), 8);
    }

    #[test]
    fn explicit_j1_uses_one_worker() {
        let scratch = unique_scratch("modes-single");
        let root = scratch.join("out.pytor");
        let bam = cases_dir().join("A.bam");
        let args = rd_args(&root, &bam, true);
        assert_eq!(workers(&args).expect("explicit -j 1"), 1);
    }
}

#[cfg(test)]
mod hdf5_updating_label {
    use super::harness::{cases_dir, rd_args, unique_scratch};
    use super::*;

    #[test]
    fn fixture_a_pytor_has_rd_chromosomes() {
        assert!(root_has_rd_chromosomes(&cases_dir().join("A.pytor")));
    }

    #[test]
    fn no_index_single_empty_shell_has_no_rd_chromosomes() {
        let scratch = unique_scratch("empty-shell-probe");
        let root = scratch.join("empty.pytor");
        let bam = cases_dir().join("no_index.bam");
        assert_eq!(run(rd_args(&root, &bam, true)), ExitCode::SUCCESS);
        assert!(root.is_file());
        assert!(
            !root_has_rd_chromosomes(&root),
            "error-path empty HDF5 must not select Adding logs"
        );
    }
}

#[cfg(test)]
mod parse_regressions {
    use super::harness::{cases_dir, unique_scratch};
    use super::*;
    use std::ffi::OsString;
    use std::path::Path;

    fn assert_rejects_without_write(args: Vec<OsString>, root: &Path) {
        assert!(!root.exists());
        assert_ne!(run(args), ExitCode::SUCCESS);
        assert!(!root.exists(), "must not create {}", root.display());
    }

    #[test]
    fn trailing_j_missing_value_rejected() {
        let scratch = unique_scratch("trailing-j");
        let root = scratch.join("out.pytor");
        let bam = cases_dir().join("A.bam");
        assert_rejects_without_write(
            vec![
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
                OsString::from("-j"),
            ],
            &root,
        );
    }

    #[test]
    fn explicit_j8_before_root_rejected() {
        let scratch = unique_scratch("j8-before-root");
        let root = scratch.join("out.pytor");
        let bam = cases_dir().join("A.bam");
        assert_rejects_without_write(
            vec![
                OsString::from("-j"),
                OsString::from("8"),
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
            ],
            &root,
        );
    }

    #[test]
    fn duplicate_rd_rejected() {
        let scratch = unique_scratch("dup-rd");
        let root = scratch.join("out.pytor");
        let bam = cases_dir().join("A.bam");
        assert_rejects_without_write(
            vec![
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
            ],
            &root,
        );
    }

    #[test]
    fn flag_in_place_of_root_path_rejected() {
        let scratch = unique_scratch("flag-not-path");
        let root = scratch.join("out.pytor");
        let bam = cases_dir().join("A.bam");
        assert_rejects_without_write(
            vec![
                OsString::from("-root"),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
            ],
            &root,
        );
    }
}

#[cfg(test)]
mod unsupported {
    use super::harness::{
        cases_dir, copy_fixture, rd_args, read_bytes, stage_no_index_with_csi_sidecar,
        unique_scratch,
    };
    use super::*;
    use std::ffi::OsString;
    use std::fs;
    use std::path::Path;

    fn assert_rejects_new_root(args: Vec<OsString>, root: &Path) {
        assert!(
            !root.exists(),
            "root must not exist before refusal: {}",
            root.display()
        );
        assert_ne!(
            run(args),
            ExitCode::SUCCESS,
            "unsupported CLI input must not succeed"
        );
        assert!(
            !root.exists(),
            "unsupported CLI input must not create {}",
            root.display()
        );
    }

    #[test]
    fn two_bam_paths_rejected() {
        let scratch = unique_scratch("two-bam");
        let root = scratch.join("two-bam.pytor");
        let a = cases_dir().join("A.bam");
        let b = cases_dir().join("B.bam");
        assert_rejects_new_root(
            vec![
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                a.as_os_str().to_os_string(),
                b.as_os_str().to_os_string(),
            ],
            &root,
        );
    }

    #[test]
    fn truncated_cram_input_rejected() {
        let scratch = unique_scratch("cram");
        let root = scratch.join("cram.pytor");
        let cram = scratch.join("fake.cram");
        fs::write(&cram, b"CRAM").expect("write fake cram bytes");
        assert_rejects_new_root(
            vec![
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                cram.as_os_str().to_os_string(),
            ],
            &root,
        );
    }

    #[test]
    fn cram_rd_accepts_external_reference_and_eight_workers() {
        let args: Vec<_> = "-T genome.fa -root out.pytor -rd in.cram -j 8"
            .split_whitespace()
            .map(OsString::from)
            .collect();
        let Ok(super::Invocation::Rd(inv)) = super::parse_invocation(&args) else {
            panic!("standalone CRAM invocation should parse");
        };
        assert_eq!(
            inv.reference.as_deref(),
            Some(std::path::Path::new("genome.fa"))
        );
        assert_eq!(inv.workers, 8);
    }

    #[test]
    fn unsupported_j2_rejected() {
        let scratch = unique_scratch("j2");
        let root = scratch.join("cores.pytor");
        let bam = cases_dir().join("A.bam");
        assert_rejects_new_root(
            vec![
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
                OsString::from("-j"),
                OsString::from("2"),
            ],
            &root,
        );
    }

    #[test]
    fn unknown_parameter_rejected() {
        let scratch = unique_scratch("unknown-flag");
        let root = scratch.join("out.pytor");
        let bam = cases_dir().join("A.bam");
        assert_rejects_new_root(
            vec![
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
                OsString::from("-not-a-flag"),
            ],
            &root,
        );
    }

    #[test]
    fn partial_hg19_single_j_rejected() {
        let scratch = unique_scratch("partial-hg19");
        let root = scratch.join("partial.pytor");
        let bam = cases_dir().join("partial_hg19.bam");
        assert_rejects_new_root(
            vec![
                OsString::from("-root"),
                root.as_os_str().to_os_string(),
                OsString::from("-rd"),
                bam.as_os_str().to_os_string(),
                OsString::from("-j"),
                OsString::from("1"),
            ],
            &root,
        );
    }

    #[test]
    fn partial_hg19_without_bai_rejected_in_both_modes() {
        let scratch = unique_scratch("partial-hg19-no-bai");
        let root = scratch.join("partial.pytor");
        let bam = copy_fixture("partial_hg19.bam", "partial_no_bai.bam", &scratch);
        assert!(
            !scratch.join("partial_no_bai.bam.bai").exists(),
            "partial_hg19 without BAI must not carry a sidecar index"
        );
        assert_rejects_new_root(rd_args(&root, &bam, true), &root);
        assert_rejects_new_root(rd_args(&root, &bam, false), &root);
    }

    #[test]
    fn csi_only_index_rejected_new_root_single_j() {
        let scratch = unique_scratch("csi-new");
        let root = scratch.join("out.pytor");
        let bam = stage_no_index_with_csi_sidecar(&scratch);
        assert_rejects_new_root(rd_args(&root, &bam, true), &root);
    }

    #[test]
    fn csi_only_index_rejected_existing_root_single_j() {
        let scratch = unique_scratch("csi-preserve");
        let root = copy_fixture("A.pytor", "existing.pytor", &scratch);
        let bam = stage_no_index_with_csi_sidecar(&scratch);
        let before = read_bytes(&root);
        let code = run(rd_args(&root, &bam, true));
        assert_ne!(code, ExitCode::SUCCESS, "CSI-only index must not succeed");
        assert_eq!(read_bytes(&root), before);
    }
}

#[cfg(test)]
mod invalid_input {
    use super::harness::{cases_dir, rd_args, unique_scratch};
    use super::*;

    #[test]
    fn no_index_default_exits_one_without_creating_root() {
        let scratch = unique_scratch("no-index-default");
        let root = scratch.join("new.pytor");
        let bam = cases_dir().join("no_index.bam");
        assert!(!root.exists());
        assert_eq!(run(rd_args(&root, &bam, false)), ExitCode::from(1));
        assert!(!root.exists(), "default no-index must not create .pytor");
    }

    #[test]
    fn no_index_single_exits_success_with_empty_shell() {
        let scratch = unique_scratch("no-index-single");
        let root = scratch.join("empty.pytor");
        let bam = cases_dir().join("no_index.bam");
        assert!(!root.exists());
        assert_eq!(run(rd_args(&root, &bam, true)), ExitCode::SUCCESS);
        assert!(root.is_file(), "single no-index must leave empty HDF5");
    }

    #[test]
    fn truncated_default_exits_one_with_empty_shell() {
        let scratch = unique_scratch("trunc-default");
        let root = scratch.join("trunc-new.pytor");
        let bam = cases_dir().join("truncated.bam");
        assert!(!root.exists());
        assert_eq!(run(rd_args(&root, &bam, false)), ExitCode::from(1));
        assert!(
            root.is_file(),
            "truncated default must leave empty HDF5 shell"
        );
    }

    #[test]
    fn truncated_single_exits_one_with_empty_shell() {
        let scratch = unique_scratch("trunc-single");
        let root = scratch.join("trunc-single.pytor");
        let bam = cases_dir().join("truncated.bam");
        assert!(!root.exists());
        assert_eq!(run(rd_args(&root, &bam, true)), ExitCode::from(1));
        assert!(root.is_file(), "truncated -j 1 must leave empty HDF5 shell");
    }
}

#[cfg(test)]
mod preserve {
    use super::harness::{cases_dir, copy_fixture, rd_args, read_bytes, unique_scratch};
    use super::*;
    use std::path::Path;

    fn assert_preserves_existing(bam: &Path, root: &Path, single_j: bool, expected: ExitCode) {
        let before = read_bytes(root);
        assert_eq!(run(rd_args(root, bam, single_j)), expected);
        assert_eq!(
            read_bytes(root),
            before,
            "existing root bytes must be preserved"
        );
    }

    #[test]
    fn no_index_preserves_existing_a_default_and_single() {
        let scratch = unique_scratch("preserve-no-index");
        let root = copy_fixture("A.pytor", "existing.pytor", &scratch);
        let bam = cases_dir().join("no_index.bam");
        assert_preserves_existing(&bam, &root, false, ExitCode::from(1));
        assert_preserves_existing(&bam, &root, true, ExitCode::SUCCESS);
    }

    #[test]
    fn truncated_preserves_existing_a_default_and_single() {
        let scratch = unique_scratch("preserve-truncated");
        let root = copy_fixture("A.pytor", "existing.pytor", &scratch);
        let bam = cases_dir().join("truncated.bam");
        assert_preserves_existing(&bam, &root, false, ExitCode::from(1));
        assert_preserves_existing(&bam, &root, true, ExitCode::from(1));
    }
}

#[cfg(test)]
mod reading_order {
    use super::harness::{cases_dir, rd_args, unique_scratch};
    use super::*;

    /// Require a successful edge import in both worker modes.
    #[test]
    fn edge_bam_import_succeeds_default_and_single_j() {
        let scratch = unique_scratch("edge-import");
        let root_default = scratch.join("edge-default.pytor");
        let root_single = scratch.join("edge-single.pytor");
        let bam = cases_dir().join("edge.bam");
        assert_eq!(
            run(rd_args(&root_default, &bam, false)),
            ExitCode::SUCCESS,
            "edge.bam default mode"
        );
        assert!(root_default.is_file());
        assert_eq!(
            run(rd_args(&root_single, &bam, true)),
            ExitCode::SUCCESS,
            "edge.bam -j 1"
        );
        assert!(root_single.is_file());
    }
}

#[cfg(test)]
mod pool_workers_reported_tests {
    use super::*;

    fn synthetic_proc_stat(cpu_count: usize) -> String {
        let mut stat = String::from("cpu  1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0\nctxt 42\n");
        for idx in 0..cpu_count {
            stat.push_str(&format!("cpu{idx} 0 0 0 0 0 0 0 0 0 0 0\n"));
        }
        stat
    }

    #[test]
    fn proc_stat_counts_cpu_digit_lines_only() {
        let stat = synthetic_proc_stat(4) + "cpuX 1 2\ncpu7x 3 4\n";
        assert_eq!(proc_stat_online_cpu_count(&stat), Some(4));
        assert_eq!(
            proc_stat_online_cpu_count("cpu2 0 0\ncpu15\t1 2\n"),
            Some(2)
        );
    }

    #[test]
    fn proc_stat_aggregate_only_yields_none() {
        let stat = "cpu  1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0\nctxt 42\n";
        assert_eq!(proc_stat_online_cpu_count(stat), None);
    }

    #[test]
    fn proc_stat_empty_yields_none() {
        assert_eq!(proc_stat_online_cpu_count(""), None);
    }

    #[test]
    fn reported_from_stat_caps_at_default_workers() {
        let stat = synthetic_proc_stat(16);
        assert_eq!(proc_stat_online_cpu_count(&stat), Some(16));
        assert_eq!(pool_workers_reported_from_stat(Some(&stat)), 8);
    }

    #[test]
    fn reported_from_stat_uses_count_when_present() {
        let stat = synthetic_proc_stat(4);
        assert_eq!(pool_workers_reported_from_stat(Some(&stat)), 4);
    }

    #[test]
    fn reported_from_stat_falls_back_when_source_missing() {
        let expected = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
            .min(DEFAULT_WORKERS);
        assert_eq!(pool_workers_reported_from_stat(None), expected);
    }

    #[test]
    fn reported_from_stat_falls_back_when_proc_stat_unreadable() {
        let expected = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
            .min(DEFAULT_WORKERS);
        assert_eq!(
            pool_workers_reported_from_stat(Some("cpu  0 0 0\n")),
            expected
        );
    }
}

#[cfg(test)]
mod meta_cli {
    use super::{SUPPORTED_USAGE, run, version_text};
    use std::ffi::OsString;
    use std::process::ExitCode;

    #[test]
    fn version_line_matches_p0() {
        assert_eq!(version_text(), "CNVpytor 1.3.2");
    }

    #[test]
    fn version_aliases_and_help_do_not_require_fixtures() {
        for args in [
            vec![OsString::from("-version")],
            vec![OsString::from("--version")],
            vec![OsString::from("-h")],
            vec![OsString::from("--help")],
        ] {
            assert_eq!(run(args), ExitCode::SUCCESS);
        }
    }

    #[test]
    fn supported_help_omits_unimplemented_entry_points() {
        for token in [
            "-download",
            "-plot ",
            "-panels",
            "-agg",
            "-o PLOT",
            "-genotype_genes",
            "-fasta2rg",
            "-comp ",
            "written in Python",
        ] {
            assert!(
                !SUPPORTED_USAGE.contains(token),
                "supported help must not advertise {token}"
            );
        }
        assert!(SUPPORTED_USAGE.contains("usage: cnvpytor"));
        assert!(SUPPORTED_USAGE.contains("[-root ROOT"));
        assert!(SUPPORTED_USAGE.contains("Examples:"));
    }

    #[test]
    fn help_takes_precedence_over_version_flag() {
        assert_eq!(
            run(vec![OsString::from("-version"), OsString::from("-h"),]),
            ExitCode::SUCCESS
        );
    }
}
