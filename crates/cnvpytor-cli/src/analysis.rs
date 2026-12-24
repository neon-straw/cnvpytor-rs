//! Analysis in the order used by CNVpytor 1.3.2.
mod snp;
mod view;
use super::{
    MISSING_RESOURCES_MESSAGE, RgInvocation, bundled_resource_dir, log_io_error, log_line,
    log_main_error, resources_present, run_rg,
};
use cnvpytor_core::{
    qc,
    stats::Mode,
    store::analysis::{Action, PartitionEvent, PartitionOptions, analyze, process},
};
use std::{ffi::OsString, path::PathBuf, process::ExitCode};

#[derive(Default)]
struct Analysis {
    snp: snp::Options,
    export: Vec<String>,
    info: Option<Vec<i64>>,
    gc_info: bool,
    rg_info: bool,
    metadata: bool,
    version: bool,
    view: Option<i64>,
    force_agg: bool,
    plot_output: String,
    verbosity: Option<String>,
    list: bool,
    root: PathBuf,
    others: Vec<PathBuf>,
    bam: Option<PathBuf>,
    workers: Option<usize>,
    rg: Option<String>,
    chroms: Vec<String>,
    stat: bool,
    his: Vec<i64>,
    partition: Vec<i64>,
    calls: Vec<String>,
    genotype: Option<Vec<String>>,
    all: bool,
    no_gc: bool,
    mask: bool,
    filter_nan: bool,
    qc: Option<i64>,
    snp_qc: Option<i64>,
    auto: bool,
    trim: bool,
    trio_phase: bool,
    phase_parents: bool,
}

/// P0 allows multiple HDF5 inputs only on the analysis path (`-root a b c`).
/// The CLI parses a single root path before `-rd` or `-rg`.
fn multi_hdf5_roots(args: &[OsString]) -> bool {
    let tokens: Vec<&str> = args.iter().filter_map(|arg| arg.to_str()).collect();
    let mut index = 0;
    while index < tokens.len() {
        if matches!(tokens[index], "-root" | "--root") {
            index += 1;
            let mut paths = 0usize;
            while index < tokens.len() && !tokens[index].starts_with('-') {
                paths += 1;
                index += 1;
            }
            if paths >= 2 {
                return true;
            }
        } else {
            index += 1;
        }
    }
    false
}

pub fn requested(args: &[OsString]) -> bool {
    if args
        .iter()
        .filter_map(|arg| arg.to_str())
        .any(|arg| snp::requested(arg.split_once('=').map_or(arg, |x| x.0)))
    {
        return true;
    }
    if args.iter().any(|s| s == "-rd" || s == "--rd")
        && args.iter().any(|s| {
            matches!(
                s.to_str(),
                Some("-rg" | "--reference_genome" | "-chrom" | "--chrom")
            )
        })
    {
        return true;
    }
    if multi_hdf5_roots(args) {
        return true;
    }
    args.iter().any(|s| {
        matches!(
            s.to_str()
                .map(|arg| arg.split_once('=').map_or(arg, |x| x.0)),
            Some(
                "-export"
                    | "-expor"
                    | "--expor"
                    | "--export"
                    | "-info"
                    | "--info"
                    | "-gc_info"
                    | "--gc_info"
                    | "-rg_info"
                    | "--rg_info"
                    | "-meta"
                    | "--metadata"
                    | "-view"
                    | "--view"
                    | "-ls"
                    | "--ls"
                    | "-stat"
                    | "--stat"
                    | "-his"
                    | "--his"
                    | "-qc"
                    | "--qc"
                    | "-rdqc"
                    | "--rd_qc"
                    | "-partition"
                    | "--partition"
                    | "-call"
                    | "--call"
                    | "-genotype"
                    | "--genotype"
            )
        )
    })
}

fn size(s: &str, option: &str) -> Result<i64, String> {
    let s = s.trim();
    // Python int() accepts a single underscore between decimal digits.
    let valid_separators = s.split('_').all(|p| !p.is_empty())
        && s.trim_start_matches(['+', '-']).as_bytes().first() != Some(&b'_');
    let digits = if valid_separators {
        s.replace('_', "")
    } else {
        s.to_owned()
    };
    let parsed = digits
        .parse::<i64>()
        .map_err(|_| format!("argument {option}: invalid binsize_type value: '{s}'"))?;
    if parsed <= 0 || parsed % 100 != 0 {
        return Err(format!(
            "argument {option}: Bin size should be positive integer divisible by 100!"
        ));
    }
    Ok(parsed)
}

fn parse(args: &[OsString]) -> Result<Analysis, String> {
    let mut cmd = Analysis::default();
    let mut iter = args
        .iter()
        .map(|x| x.to_string_lossy().into_owned())
        .peekable();
    while let Some(token) = iter.next() {
        // Argparse keeps an attached value in its option, even when it looks
        // like another flag. For nargs="+" it consumes exactly this one value.
        let (opt, attached) = match token.split_once('=') {
            Some((name, value)) if name.starts_with('-') => (name, Some(value.to_owned())),
            _ => (token.as_str(), None),
        };
        let opt = match opt {
            "-expor" => "-export",
            "--expor" => "--export",
            _ => opt,
        };
        let flag = match opt {
            "-version" | "--version" => Some(("-version/--version", &mut cmd.version)),
            "-ls" | "--ls" => Some(("-ls/--ls", &mut cmd.list)),
            "-gc_info" | "--gc_info" => Some(("-gc_info/--gc_info", &mut cmd.gc_info)),
            "-rg_info" | "--rg_info" => Some(("-rg_info/--rg_info", &mut cmd.rg_info)),
            "-meta" | "--metadata" => Some(("-meta/--metadata", &mut cmd.metadata)),
            "-agg" | "--force_agg" => Some(("-agg/--force_agg", &mut cmd.force_agg)),
            "-a" | "--all" => Some(("-a/--all", &mut cmd.all)),
            "-gc_auto" | "--gc_auto" => Some(("-gc_auto/--gc_auto", &mut cmd.auto)),
            "-nogc" | "--no_gc_corr" => Some(("-nogc/--no_gc_corr", &mut cmd.no_gc)),
            "-rd_use_mask" | "--use_mask_with_rd" => {
                Some(("-rd_use_mask/--use_mask_with_rd", &mut cmd.mask))
            }
            "-filter_nan" | "--filter_nan" => {
                Some(("-filter_nan/--filter_nan", &mut cmd.filter_nan))
            }
            "-gc_corr_rm_ol" | "--gc_corr_rm_ol" => {
                Some(("-gc_corr_rm_ol/--gc_corr_rm_ol", &mut cmd.trim))
            }
            "-trio_phase" | "--trio_phase" => {
                Some(("-trio_phase/--trio_phase", &mut cmd.trio_phase))
            }
            "-parents" | "--phase_parents" => {
                Some(("-parents/--phase_parents", &mut cmd.phase_parents))
            }
            _ => None,
        };
        if let Some((label, enabled)) = flag {
            if let Some(value) = attached {
                return Err(format!(
                    "argument {label}: ignored explicit argument '{value}'"
                ));
            }
            *enabled = true;
            continue;
        }
        match opt {
            "-v" | "--verbose" => {
                let value = attached
                    .or_else(|| iter.next_if(|s| !s.starts_with('-')))
                    .ok_or("argument -v/--verbose: expected one argument")?;
                if !matches!(
                    value.as_str(),
                    "none" | "debug" | "info" | "warning" | "error" | "d" | "e" | "i" | "w"
                ) {
                    return Err(format!(
                        "argument -v/--verbose: invalid choice: '{value}' (choose from 'none', 'debug', 'info', 'warning', 'error', 'd', 'e', 'i', 'w')"
                    ));
                }
                cmd.verbosity = Some(value);
            }
            "-view" | "--view" | "-o" | "--plot_output_file" => {
                let is_view = matches!(opt, "-view" | "--view");
                let label = if is_view {
                    "-view/--view"
                } else {
                    "-o/--plot_output_file"
                };
                let value = attached
                    .or_else(|| iter.next_if(|s| !s.starts_with('-') || s.parse::<i64>().is_ok()))
                    .ok_or_else(|| format!("argument {label}: expected one argument"))?;
                if is_view {
                    cmd.view = Some(size(&value, label)?);
                } else {
                    cmd.plot_output = value;
                }
            }
            "-rd" | "--rd" if cmd.bam.is_none() => {
                cmd.bam = Some(
                    attached
                        .or_else(|| iter.next().filter(|s| !s.starts_with('-')))
                        .ok_or_else(|| {
                            "argument -rd/--rd: expected at least one argument".to_string()
                        })?
                        .into(),
                );
            }
            "-j" | "--max_cores" => {
                cmd.workers = Some(
                    attached
                        .or_else(|| iter.next())
                        .and_then(|arg| arg.parse().ok())
                        .filter(|n| matches!(n, 1 | 8))
                        .ok_or_else(|| "supported worker counts are 1 and 8".to_string())?,
                );
            }
            "-root" | "--root" | "-rg" | "--reference_genome" => {
                let single = attached.is_some();
                let arg = attached
                    .or_else(|| iter.next().filter(|s| !s.starts_with('-')))
                    .ok_or_else(|| {
                        if matches!(opt, "-root" | "--root") {
                            "argument -root/--root: expected at least one argument".to_owned()
                        } else {
                            format!("argument {opt}: expected one argument")
                        }
                    })?;
                if matches!(opt, "-root" | "--root") {
                    cmd.root = arg.into();
                    cmd.others.clear();
                    if single {
                        continue;
                    }
                    while let Some(next) = iter.next_if(|v| !v.starts_with('-')) {
                        cmd.others.push(next.into());
                    }
                } else {
                    cmd.rg = Some(arg);
                }
            }
            "-chrom" | "--chrom" | "-stat" | "--stat" | "-his" | "--his" | "-rdqc" | "--rd_qc"
            | "-qc" | "--qc" | "-partition" | "--partition" | "-call" | "--call" | "-genotype"
            | "--genotype" | "-export" | "--export" | "-info" | "--info" => {
                let mut vals = Vec::new();
                if let Some(value) = attached {
                    vals.push(value);
                } else {
                    while let Some(arg) =
                        iter.next_if(|s| !s.starts_with('-') || s.parse::<i64>().is_ok())
                    {
                        vals.push(arg);
                    }
                }
                if matches!(opt, "-export" | "--export") {
                    cmd.export = vals;
                    continue;
                }
                if matches!(opt, "-info" | "--info") {
                    cmd.info = Some(
                        vals.iter()
                            .map(|v| size(v, "-info/--info"))
                            .collect::<Result<_, _>>()?,
                    );
                    continue;
                }
                if matches!(opt, "-genotype" | "--genotype") {
                    cmd.genotype = Some(vals);
                    continue;
                }
                if matches!(opt, "-call" | "--call") {
                    if vals.is_empty() {
                        return Err("argument -call/--call: expected at least one argument".into());
                    }
                    cmd.calls = vals;
                    continue;
                }
                if vals.is_empty() {
                    if matches!(opt, "-chrom" | "--chrom") {
                        return Err(
                            "argument -chrom/--chrom: expected at least one argument".into()
                        );
                    }
                    if matches!(opt, "-partition" | "--partition") {
                        return Err(
                            "argument -partition/--partition: expected at least one argument"
                                .into(),
                        );
                    }
                    return Err(format!("argument {opt}: expected at least one argument"));
                }
                if matches!(opt, "-chrom" | "--chrom") {
                    cmd.chroms = vals;
                    continue;
                }
                let name = match opt {
                    "-his" | "--his" => "-his/--his",
                    "-stat" | "--stat" => "-stat/--stat",
                    "-partition" | "--partition" => "-partition/--partition",
                    "-qc" | "--qc" => "-qc/--qc",
                    _ => "-rdqc/--rd_qc",
                };
                let sizes = vals
                    .iter()
                    .map(|v| size(v, name))
                    .collect::<Result<Vec<_>, _>>()?;
                match opt {
                    "-his" | "--his" => cmd.his = sizes,
                    "-partition" | "--partition" => cmd.partition = sizes,
                    "-stat" | "--stat" => cmd.stat = true,
                    "-qc" | "--qc" => cmd.snp_qc = sizes.last().copied(),
                    _ => cmd.qc = sizes.last().copied(),
                }
            }
            _ => cmd.snp.parse(opt, attached, &mut iter)?,
        }
    }
    if cmd.root.as_os_str().is_empty()
        && !cmd.version
        && !joint_call(&cmd.calls)
        && !cmd.has_reports()
        && !cmd.trio_phase
        && !cmd.phase_parents
    {
        return Err("missing -root".into());
    }
    Ok(cmd)
}

// Pinned Viewer.qc evaluates the first and second moments separately.
// A present, all-zero matrix produces four NumPy diagnostics. An absent
// matrix or a matrix with no rows takes the silent branch instead.
fn warn_zero_length_mass() {
    for (line, moment, axis) in [
        (3642, "mrl", "read"),
        (3643, "mfl", "frag"),
        (3644, "mrl2", "read"),
        (3645, "mfl2", "frag"),
    ] {
        let index = format!(" * np.arange({axis}_size.size)");
        let factors = index.repeat(if moment.ends_with('2') { 2 } else { 1 });
        eprintln!(
            "cnvpytor/viewer.py:{line}: RuntimeWarning: invalid value encountered in scalar divide"
        );
        eprintln!("  {moment} = np.sum({axis}_size{factors}) / np.sum({axis}_size)");
    }
}

fn joint_call(values: &[String]) -> bool {
    matches!(
        values.first().map(String::as_str),
        Some("combined" | "subclones")
    )
}

// Unlike -partition, P0 defers conversion of -call values until dispatch.
fn call_bins(values: &[String]) -> Result<(Action, Vec<i64>), String> {
    let (action, values) = match values.split_first() {
        Some((v, rest)) if v == "mosaic" => (Action::Mosaic, rest),
        Some((v, _)) if matches!(v.as_str(), "baf" | "combined" | "subclones") => {
            return Err(format!("unsupported caller: {v}"));
        }
        _ => (Action::Call, values),
    };
    let bins = deferred_bins(values, Some(action))?;
    Ok((action, bins))
}

fn deferred_bins(values: &[String], caller: Option<Action>) -> Result<Vec<i64>, String> {
    let mut bins = Vec::new();
    for value in values {
        match size(value, "-call/--call") {
            Ok(n) => bins.push(n),
            Err(reason) => {
                let detail = if reason.contains("invalid binsize_type") {
                    format!(
                        "360, in binsize_type\n    x = int(x)\n        ^^^^^^\nValueError: invalid literal for int() with base 10: '{value}'"
                    )
                } else {
                    "362, in binsize_type\n    raise ArgumentTypeError(\"Bin size should be positive integer divisible by 100!\")\nargparse.ArgumentTypeError: Bin size should be positive integer divisible by 100!".into()
                };
                let frame = if caller.is_none() {
                    "250, in main\n    view.genotype_prompt(list(map(binsize_type, args.genotype)), all=args.all)\n                         ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^"
                } else if caller == Some(Action::Mosaic) {
                    "447, in main\n    app.call_mosaic(list(map(binsize_type, args.call[1:])), chroms=args.chrom,\n                    ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^"
                } else {
                    "482, in main\n    app.call(list(map(binsize_type, args.call)), chroms=args.chrom, print_calls=True,\n             ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^"
                };
                return Err(format!(
                    r#"Traceback (most recent call last):
  File "<frozen runpy>", line 198, in _run_module_as_main
  File "<frozen runpy>", line 88, in _run_code
  File "cnvpytor/__main__.py", line 487, in <module>
    main()
  File "cnvpytor/__main__.py", line {frame}
  File "cnvpytor/utils.py", line {detail}"#
                ));
            }
        }
    }
    Ok(bins)
}

fn run_trio(cmd: &Analysis) -> Result<(), ExitCode> {
    use cnvpytor_core::store::trio::{PhaseStop, trio_phase};
    let mut paths = vec![cmd.root.clone()];
    paths.extend(cmd.others.clone());
    trio_phase(&paths, cmd.phase_parents, None, log_line).map_err(|error| match error {
        PhaseStop::BadArity => {
            eprintln!("Exception: Trio object requires 3 filenames");
            ExitCode::FAILURE
        }
        // P0 exits immediately even though the status is zero.
        PhaseStop::IoLogged => ExitCode::SUCCESS,
        PhaseStop::Failed => ExitCode::FAILURE,
    })
}

impl Analysis {
    fn after_viewer(&self) -> ExitCode {
        // The stdin prompt follows -genotype and QC. A preceding Show/Viewer
        // prevents reopening the same file for -rd or -rg.
        if self.bam.is_none()
            && self.rg.is_none()
            && let Some(bin) = self.view
        {
            let roots = std::iter::once(&self.root)
                .chain(&self.others)
                .cloned()
                .collect::<Vec<_>>();
            if let Err(error) = view::run(self, &roots, bin) {
                return finish_input(None, error);
            }
        }
        if self.trio_phase
            && self.others.len() != 2
            && self.bam.is_none()
            && self.rg.is_none()
            && !self.snp.before_trio()
        {
            eprintln!("Exception: Trio object requires 3 filenames");
            return ExitCode::FAILURE;
        }
        if self.trio_phase
            || self.snp.mutates()
            || self.bam.is_some()
            || self.rg.is_some()
            || self.stat
            || !self.his.is_empty()
            || !self.partition.is_empty()
            || !self.calls.is_empty()
        {
            log_io_error(&format!("Unable to open file {}!", self.root.display()));
        }
        ExitCode::SUCCESS
    }
}

fn finish_input(
    chain: Option<cnvpytor_core::store::analysis::PartitionChain>,
    error: cnvpytor_core::Error,
) -> ExitCode {
    use cnvpytor_core::Error;
    if matches!(error, Error::SnpInput(_) | Error::SnpMissingFile)
        && let Some(chain) = chain
        && let Err(e) = chain.publish()
    {
        eprintln!("{e}");
        return ExitCode::FAILURE;
    }
    if matches!(error, Error::SnpMissingFile) {
        return ExitCode::SUCCESS;
    }
    eprintln!("{error}");
    ExitCode::FAILURE
}

impl Analysis {
    fn has_reports(&self) -> bool {
        self.rg_info
            || self.gc_info
            || self.metadata
            || self.info.is_some()
            || !self.export.is_empty()
            || self.view.is_some()
    }

    fn reports(&self, roots: &[PathBuf]) -> cnvpytor_core::Result<()> {
        use cnvpytor_core::store::info;
        if self.gc_info {
            print!("{}", info::gc_info(roots)?);
        }
        self.export_tracks(roots)?;
        if self.metadata {
            print!("{}", info::meta(roots)?);
        }
        if let Some(bins) = &self.info {
            let mut text = String::new();
            let result = info::info_into(&mut text, roots, bins);
            print!("{text}");
            result?;
        }

        Ok(())
    }

    fn export_tracks(&self, roots: &[PathBuf]) -> cnvpytor_core::Result<()> {
        let Some(program) = self.export.first() else {
            return Ok(());
        };
        match program.to_ascii_lowercase().as_str() {
            "jbrowse" => {
                let dir = self.export.get(1).map_or("", String::as_str);
                let directory = std::path::Path::new(dir);
                let result = cnvpytor_core::store::jbrowse::export(roots, directory, log_line);
                if result.is_ok() {
                    cnvpytor_core::store::jbrowse::log_completion(directory, log_line);
                    for root in roots.iter().rev() {
                        log_line(
                            "io",
                            "DEBUG",
                            &format!("Closing h5 file '{}'", root.display()),
                        );
                    }
                }
                result?;
            }
            "cnvnator" => super::log_line_named("cnvpytor", "INFO", "Under Development"),
            _ => log_main_error("Incorrect export program name"),
        }
        Ok(())
    }
}

pub(super) fn argument_error(msg: &str) -> ExitCode {
    eprint!("{}", include_str!("p0-usage.txt"));
    eprintln!("__main__.py: error: {msg}");
    ExitCode::from(2)
}

pub fn run(args: &[OsString]) -> ExitCode {
    let mut cmd = match parse(args) {
        Ok(cmd) => cmd,
        Err(msg) => return argument_error(&msg),
    };
    if cmd.version {
        return super::print_metadata(&super::version_text());
    }
    if let Some(v) = cmd.verbosity.as_deref() {
        super::set_verbosity(v);
        super::log_line_named("cnvpytor", "DEBUG", "Start logging...");
        log_line(
            "genome",
            "DEBUG",
            "Checking reference genome resource files.",
        );
    }
    if cmd.rg_info {
        print!("{}", cnvpytor_core::store::info::rg_info());
    }
    if cmd.root.as_os_str().is_empty() {
        return ExitCode::SUCCESS;
    }
    let Some(data) = bundled_resource_dir().filter(|p| resources_present(p)) else {
        log_main_error(MISSING_RESOURCES_MESSAGE);
        return ExitCode::SUCCESS;
    };
    if cmd.list
        || cmd.genotype.is_some()
        || cmd.gc_info
        || cmd.metadata
        || cmd.info.is_some()
        || (cmd.view.is_some() && cmd.bam.is_none() && cmd.rg.is_none())
        || cmd
            .export
            .first()
            .is_some_and(|v| v.eq_ignore_ascii_case("jbrowse"))
    {
        // Viewer opens every input before emitting any output.
        for root in std::iter::once(&cmd.root).chain(&cmd.others) {
            if hdf5::File::open(root).is_err() {
                log_io_error(&format!("Unable to open file {}!", root.display()));
                if cmd
                    .export
                    .first()
                    .is_some_and(|v| v.eq_ignore_ascii_case("jbrowse"))
                {
                    let dir = cmd.export.get(1).map_or("", String::as_str);
                    cnvpytor_core::store::jbrowse::log_completion(
                        std::path::Path::new(dir),
                        log_line,
                    );
                }
                return ExitCode::SUCCESS;
            }
        }
    }
    if cmd.list {
        for root in std::iter::once(&cmd.root).chain(&cmd.others) {
            match cnvpytor_core::store::snp::listing(root) {
                Ok(out) => print!("{out}"),
                Err(_) => {
                    log_io_error(&format!("Unable to open file {}!", root.display()));
                    return ExitCode::SUCCESS;
                }
            }
        }
    }
    if cmd.list || cmd.has_reports() {
        let roots: Vec<_> = std::iter::once(&cmd.root)
            .chain(&cmd.others)
            .cloned()
            .collect();
        if let Err(err) = cmd.reports(&roots) {
            if matches!(err, cnvpytor_core::Error::SnpMissingFile) {
                return ExitCode::SUCCESS;
            }
            eprintln!("{err}");
            // Only a started export emits the P0 finalizer. A malformed
            // fixed-step signal fails in preflight before any output exists.
            if !matches!(err, cnvpytor_core::Error::Format(_))
                && cmd
                    .export
                    .first()
                    .is_some_and(|v| v.eq_ignore_ascii_case("jbrowse"))
            {
                let dir = cmd.export.get(1).map_or("", String::as_str);
                cnvpytor_core::store::jbrowse::log_completion(std::path::Path::new(dir), log_line);
            }
            return ExitCode::FAILURE;
        }
        let early_viewer =
            cmd.list || cmd.gc_info || cmd.metadata || cmd.info.is_some() || !cmd.export.is_empty();
        let prompt_only = cmd.view.is_some() && cmd.bam.is_none() && cmd.rg.is_none();
        if (early_viewer || prompt_only)
            && cmd.genotype.is_none()
            && cmd.qc.is_none()
            && cmd.snp_qc.is_none()
        {
            return cmd.after_viewer();
        }
    }
    if (cmd.qc.is_none() && cmd.snp_qc.is_none() || cmd.genotype.is_some())
        && cmd.bam.is_none()
        && !cmd.root.is_file()
        && (!cmd.snp.creates() || cmd.genotype.is_some())
        && (!cmd.trio_phase || cmd.rg.is_some() || cmd.snp.before_trio())
        && !(cmd.phase_parents
            && !cmd.snp.mutates()
            && !cmd.stat
            && cmd.his.is_empty()
            && cmd.rg.is_none()
            && cmd.partition.is_empty()
            && cmd.calls.is_empty())
    {
        log_io_error(&format!("File {} is missing!", cmd.root.display()));
        return ExitCode::SUCCESS;
    }
    if let Some(values) = &cmd.genotype {
        let bins = match deferred_bins(values, None) {
            Ok(bins) => bins,
            Err(e) => {
                eprintln!("{e}");
                return ExitCode::FAILURE;
            }
        };
        // P0 passes mask and ID filters to Viewer, but leaves snp_use_phase at its default.
        let mut selection = cmd.snp.selection();
        selection.phase = false;
        if let Err(err) = cnvpytor_core::store::genotype::genotype_with_snps(
            &cmd.root,
            &data,
            &bins,
            cmd.mask,
            cmd.all,
            selection,
            std::io::stdin().lock(),
            std::io::stdout().lock(),
        ) {
            use cnvpytor_core::store::genotype::Failure;
            if let cnvpytor_core::Error::Genotype(cause) = err {
                let diagnostic = match cause {
                    Failure::EmptyDistance => include_str!("p0-genotype-min.txt"),
                    Failure::OutOfRange => include_str!("p0-genotype-fmax.txt"),
                    Failure::EmptyDepth => include_str!("p0-genotype-max.txt"),
                    Failure::MissingLikelihood => {
                        "AttributeError: 'list' object has no attribute 'astype'\n"
                    }
                    Failure::MissingNormalLevel => include_str!("p0-genotype-zero.txt"),
                };
                eprint!("{diagnostic}");
            } else {
                eprintln!("{err}");
            }
            return ExitCode::FAILURE;
        }
        if cmd.qc.is_none() && cmd.snp_qc.is_none() {
            return cmd.after_viewer();
        }
    }
    if cmd.snp_qc.is_some() || cmd.qc.is_some() {
        let mut files = Vec::new();
        for root in std::iter::once(&cmd.root).chain(&cmd.others) {
            let Ok(file) = hdf5::File::open(root) else {
                log_io_error(&format!("Unable to open file {}!", root.display()));
                return ExitCode::SUCCESS;
            };
            files.push((root, file));
        }
        let mut warned = false;
        let mut warned_empty_qc = false;
        for (snp, size) in [(true, cmd.snp_qc), (false, cmd.qc)] {
            let Some(size) = size else { continue };
            if snp {
                println!(
                    "{}meanC\tdC\tNdC\tNdBAF\tALT/REF\t",
                    qc::HEADER.trim_end_matches('\n')
                );
            } else {
                print!("{}", qc::HEADER);
            }
            for (root, file) in &files {
                let report = match qc::report_from(file, &root.to_string_lossy(), size) {
                    Ok(row) => row,
                    Err(err) => {
                        if matches!(err, cnvpytor_core::Error::LevelLength(_)) {
                            // Preserve pinned Viewer.qc's exception output, using relative package paths.
                            eprint!("{}", include_str!("p0-qc-unpack.txt"));
                        }
                        eprintln!("{err}");
                        return ExitCode::FAILURE;
                    }
                };
                if report.zero_length_mass && !warned {
                    warn_zero_length_mass();
                    warned = true;
                }
                if snp {
                    let values = match cnvpytor_core::store::snp::quality(
                        file,
                        &cmd.chroms,
                        cmd.snp.selection(),
                    ) {
                        Ok(values) => values,
                        Err(e) => {
                            eprintln!("{e}");
                            return ExitCode::FAILURE;
                        }
                    };
                    // NumPy warns once when no depth passes the strict QC window.
                    if values[3].is_nan() && !warned_empty_qc {
                        eprintln!("RuntimeWarning: Degrees of freedom <= 0 for slice");
                        eprintln!("RuntimeWarning: invalid value encountered in divide");
                        eprintln!("RuntimeWarning: invalid value encountered in scalar divide");
                        warned_empty_qc = true;
                    }
                    print!("{}", report.row.trim_end_matches('\n'));
                    for value in values {
                        if value.is_nan() {
                            print!("\tnan");
                        } else {
                            print!("\t{value:.6}");
                        }
                    }
                    println!();
                } else {
                    print!("{}", report.row);
                }
            }
        }
        // Viewer holds the roots read-only. P0 cannot reopen the first for writing.
        return cmd.after_viewer();
    }
    // P0 dispatches combined and subclones after all upstream operations.
    let joint = joint_call(&cmd.calls);
    let snp_caller = joint || cmd.calls.first().is_some_and(|v| v == "baf");
    let mut deferred = if joint {
        std::mem::take(&mut cmd.calls)
    } else {
        Vec::new()
    };
    if let Err(err) = cmd.snp.take_call(&mut cmd.calls) {
        eprintln!("{err}");
        return ExitCode::FAILURE;
    }
    let (caller, calls) = match call_bins(&cmd.calls) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::FAILURE;
        }
    };
    let upstream = cmd.bam.is_some() || cmd.stat || !cmd.his.is_empty() || cmd.rg.is_some();
    let combined = (upstream && (!cmd.partition.is_empty() || !calls.is_empty()))
        || (!cmd.partition.is_empty() && !calls.is_empty());
    let original = cmd.root.clone();

    let read_only = deferred.first().is_some_and(|c| c == "subclones")
        && !cmd.trio_phase
        && !upstream
        && cmd.partition.is_empty()
        && !cmd.snp.mutates();
    let mut chain = if cmd.view.is_none() && (combined || joint || cmd.snp.mutates()) {
        match cnvpytor_core::store::analysis::PartitionChain::begin(&cmd.root) {
            Ok(Some(chain)) => {
                cmd.root = chain.path().to_owned();
                Some(chain)
            }
            Ok(None) => {
                log_io_error(&format!("Unable to open file {}!", cmd.root.display()));
                return ExitCode::SUCCESS;
            }
            Err(e) => {
                eprintln!("{e}");
                return ExitCode::FAILURE;
            }
        }
    } else {
        None
    };
    let mut corrected = false;
    if let Some(bam) = cmd.bam.take() {
        match super::run_rd(
            super::RdInvocation {
                root: cmd.root.clone(),
                bam,
                reference: cmd.snp.reference.clone(),
                workers: cmd.workers.unwrap_or(super::DEFAULT_WORKERS),
            },
            Some(&data),
            &cmd.chroms,
        ) {
            Ok(value) => corrected = value,
            Err(code) => return code,
        }
    }
    if let Some(build) = cmd.rg.take() {
        let result = run_rg(RgInvocation {
            root: cmd.root.clone(),
            build,
        });
        if result != ExitCode::SUCCESS {
            return result;
        }
    }
    if cmd.view.is_some() {
        return cmd.after_viewer();
    }
    let ctx = cnvpytor_core::store::snp::Context {
        root: &cmd.root,
        original: &original,
        data: &data,
        chroms: &cmd.chroms,
        log: log_line,
    };
    if let Err(e) = cmd
        .snp
        .import(&ctx, cmd.workers.unwrap_or(super::DEFAULT_WORKERS))
    {
        return finish_input(chain, e);
    }
    // Phase the imported child before downstream analysis. When the child is
    // staged, all later operations must see the same phased copy.
    if cmd.trio_phase
        && let Err(code) = run_trio(&cmd)
    {
        if let Some(chain) = chain
            && let Err(e) = chain.publish()
        {
            eprintln!("{e}");
            return ExitCode::FAILURE;
        }
        return code;
    }
    // Parents have already been published. Preserve the phased child as
    // well if a subsequent histogram or caller fails.
    if cmd.trio_phase
        && cmd.phase_parents
        && let Some(staged) = chain.take()
    {
        if let Err(e) = staged.publish() {
            eprintln!("{e}");
            return ExitCode::FAILURE;
        }
        cmd.root.clone_from(&original);
    }
    let ctx = cnvpytor_core::store::snp::Context {
        root: &cmd.root,
        original: &original,
        data: &data,
        chroms: &cmd.chroms,
        log: log_line,
    };
    let modes = cmd
        .stat
        .then_some(Mode::Stat)
        .into_iter()
        .chain(cmd.his.into_iter().map(Mode::His));
    for mode in modes {
        match analyze(
            &cmd.root,
            &data,
            mode,
            &cmd.chroms,
            cmd.auto,
            cmd.trim,
            log_line,
        ) {
            Ok(value) => corrected |= value,
            Err(e) => {
                eprintln!("{e}");
                return ExitCode::FAILURE;
            }
        }
    }
    if let Err(e) = cmd.snp.histograms(&ctx, cmd.auto, cmd.trim) {
        return finish_input(chain, e);
    }
    let mut warnings = std::collections::HashSet::new();
    // Rows describe committed results. A late HDF5 failure rolls back the run.
    let mut rows = Vec::new();
    for (action, bins) in [(Action::Partition, &cmd.partition), (caller, &calls)] {
        if bins.is_empty() {
            continue;
        }
        let result = process(
            &cmd.root,
            &data,
            bins,
            &cmd.chroms,
            PartitionOptions {
                gc: !cmd.no_gc,
                mask: cmd.mask,
                filter_nan: cmd.filter_nan,
            },
            action,
            |event| report_partition(event, &cmd.root, corrected, &mut warnings, &mut rows),
        );
        if let Err(e) = result {
            eprintln!("{e}");
            return ExitCode::FAILURE;
        }
    }
    if joint && let Err(err) = cmd.snp.take_call(&mut deferred) {
        return finish_input(
            chain.filter(|_| !read_only),
            cnvpytor_core::Error::SnpInput(err),
        );
    }
    let result = cmd.snp.call(&ctx, !cmd.no_gc, cmd.mask, &mut rows);
    // P0 emits completed rows on caller input errors. Never emit rows
    // for an internal failure or a staging file that failed to publish.
    if let Err(ref e) = result
        && !(snp_caller && matches!(e, cnvpytor_core::Error::SnpInput(_)))
    {
        eprintln!("{e}");
        return ExitCode::FAILURE;
    }
    if let Some(chain) = chain.filter(|_| !read_only)
        && let Err(e) = chain.publish()
    {
        eprintln!("{e}");
        return ExitCode::FAILURE;
    }
    for row in rows {
        println!("{row}");
    }
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => finish_input(None, e),
    }
}

// NumPy issues each warning once per source location and message.
fn report_partition(
    event: PartitionEvent<'_>,
    root: &std::path::Path,
    corrected: bool,
    seen: &mut std::collections::HashSet<&'static str>,
    rows: &mut Vec<String>,
) {
    let mut warn = |message| {
        if seen.insert(message) {
            eprintln!("{message}");
        }
    };
    match event {
        PartitionEvent::Info(message) => log_line("root", "INFO", message),
        PartitionEvent::Row(row) => rows.push(row),
        PartitionEvent::Warning(message) => warn(message),
        PartitionEvent::Unavailable => {
            log_io_error(&format!("Unable to open file {}!", root.display()))
        }
        // calculate_gc_correction sets NumPy's divide/invalid policy for the process.
        PartitionEvent::ZeroSigma { .. } if corrected => {}
        PartitionEvent::Empty if corrected => warn(
            "numpy/_core/fromnumeric.py:3862: RuntimeWarning: Mean of empty slice\n  return _methods._mean(a, axis=axis, dtype=dtype,",
        ),
        PartitionEvent::Calculating { bin, chrom } => log_line(
            "root",
            "INFO",
            &format!("Calculating partition using bin size {bin} for chromosome '{chrom}'."),
        ),
        PartitionEvent::Empty => warn(
            "numpy/_core/fromnumeric.py:3862: RuntimeWarning: Mean of empty slice\n  return _methods._mean(a, axis=axis, dtype=dtype,\nnumpy/_core/_methods.py:142: RuntimeWarning: invalid value encountered in scalar divide\n  ret = ret.dtype.type(ret / rcount)",
        ),
        PartitionEvent::ZeroSigma { zero_mean, count } => {
            if count > 0 {
                warn(
                    "cnvpytor/root.py:1472: RuntimeWarning: divide by zero encountered in divide\n  isig = np.ones_like(nm_levels) * 4. / std ** 2",
                );
            }
            if zero_mean {
                warn(
                    "cnvpytor/root.py:1473: RuntimeWarning: invalid value encountered in scalar divide\n  isig[nm_levels >= (mean / 4)] = mean / std ** 2 / nm_levels[nm_levels >= (mean / 4)]",
                );
            } else {
                warn(
                    "cnvpytor/root.py:1473: RuntimeWarning: divide by zero encountered in scalar divide\n  isig[nm_levels >= (mean / 4)] = mean / std ** 2 / nm_levels[nm_levels >= (mean / 4)]",
                );
                if count > 1 {
                    warn(
                        "cnvpytor/root.py:1478: RuntimeWarning: invalid value encountered in multiply\n  np.exp(-0.5 * (nm_levels - np.roll(nm_levels, -k)) ** 2 * isig)[:-k],\ncnvpytor/root.py:1481: RuntimeWarning: invalid value encountered in multiply\n  np.exp(-0.5 * (nm_levels - np.roll(nm_levels,",
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod routing_tests {
    use super::requested;
    use std::ffi::OsString;

    fn os(words: &[&str]) -> Vec<OsString> {
        words.iter().map(|s| OsString::from(*s)).collect()
    }

    #[test]
    fn rd_import_stays_off_analysis_path() {
        assert!(!requested(&os(&[
            "-root",
            "out.pytor",
            "-rd",
            "sample.bam"
        ])));
        assert!(!requested(&os(&[
            "-root",
            "out.pytor",
            "-rd",
            "sample.bam",
            "-j",
            "1"
        ])));
    }

    #[test]
    fn reference_genome_stays_off_analysis_path() {
        assert!(!requested(&os(&["-root", "sample.pytor", "-rg", "hg38"])));
        assert!(!requested(&os(&[
            "--root",
            "sample.pytor",
            "--reference_genome",
            "kn99"
        ])));
    }

    #[test]
    fn trio_and_multi_root_use_analysis_path() {
        assert!(requested(&os(&[
            "-root",
            "child.pytor",
            "p1.pytor",
            "p2.pytor",
            "-trio_phase"
        ])));
        assert!(requested(&os(&[
            "-root",
            "child.pytor",
            "p1.pytor",
            "p2.pytor",
            "--trio-phase",
        ])));
        assert!(requested(&os(&["-trio_phase"])));
        assert!(requested(&os(&[
            "-root",
            "child.pytor",
            "p1.pytor",
            "-parents"
        ])));
    }

    #[test]
    fn analysis_flags_without_rd_still_route() {
        assert!(requested(&os(&["-root", "a.pytor", "-stat"])));
        assert!(requested(&os(&[
            "-root", "a.pytor", "-rd", "a.bam", "-rg", "hg38"
        ])));
    }
}
