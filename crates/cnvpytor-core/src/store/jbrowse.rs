//! JBrowse export (`export.py` `ExportJBrowse`).

use std::collections::HashSet;
use std::fs;
use std::io::Write;
use std::path::{Component, Path, PathBuf};

use hdf5::File;
use serde_json::{Value, json};

use crate::{Error, Result};

use super::map_h5;
use super::read_fixed_ascii_column;

const FLAG_GC_CORR: u32 = 0x0010;
const FLAG_AT_CORR: u32 = 0x0020;
const FLAG_USEMASK: u32 = 0x0100;

const PYBIGWIG_INVALID_ENTRIES: &str = "RuntimeError: You must provide a valid set of entries. These can be comprised of any of the following: \n1. A list of each of chromosomes, start positions, end positions and values.\n2. A list of each of start positions and values. Also, a chromosome and span must be specified.\n3. A list values, in which case a single chromosome, start position, span and step must be specified.\n";

const NUMPY_OFFSET_CAST: &str = "numpy._core._exceptions._UFuncOutputCastingError: Cannot cast ufunc 'add' output from dtype('float64') to dtype('int64') with casting rule 'same_kind'";

type Log = fn(&str, &str, &str);

/// Match ExportJBrowse.__del__, which evaluates the directory again after creation.
pub fn log_completion(directory: &Path, log: Log) {
    log("export", "INFO", "JBrowse export: complete");
    let parent = if directory.is_dir() {
        directory
    } else {
        directory.parent().unwrap_or(Path::new(""))
    };
    let name = parent
        .components()
        .next_back()
        .filter(|c| matches!(c, Component::Normal(_) | Component::ParentDir))
        .and_then(|c| c.as_os_str().to_str())
        .unwrap_or("");
    log(
        "export",
        "INFO",
        &format!(
            "Copy this directory to jbrowse directory if export path is not set to JBrowse path, To access this via localhost: http://localhost/jbrowse/?data={name}"
        ),
    );
}

/// Export CNVpytor roots to a JBrowse data directory (P0 `ExportJBrowse`).
pub fn export(roots: &[PathBuf], directory: &Path, log: Log) -> Result<()> {
    if roots.is_empty() {
        return Err(Error::InvalidInput("no export roots".into()));
    }
    // A 2-D RD array has no fixed-step interpretation. Validate all roots
    // before creating the export tree, including when a later root is invalid.
    for root in roots {
        log(
            "io",
            "DEBUG",
            &format!("Opening h5 file '{}'", root.display()),
        );
        let file = File::open(root).map_err(map_h5)?;
        log(
            "io",
            "DEBUG",
            &format!(
                "File '{}' successfully opened in read-only mode.",
                root.display()
            ),
        );
        check_track_dimensions(&file)?;
    }
    let stems = pytor_stems(roots)?;
    let export_dir = resolve_export_directory(roots, directory, log)?;
    let export_root = canonical_export_root(&export_dir).map_err(|error| match error {
        Error::Io(e) if e.kind() == std::io::ErrorKind::AlreadyExists => Error::SnpInput(format!(
            "FileExistsError: [Errno 17] File exists: '{}'",
            export_dir.display()
        )),
        Error::Io(e) if e.kind() == std::io::ErrorKind::PermissionDenied => {
            Error::SnpInput(format!(
                "PermissionError: [Errno 13] Permission denied: '{}'",
                export_dir.display()
            ))
        }
        other => other,
    })?;
    log(
        "export",
        "INFO",
        &format!(
            "CNVpytor data exporting for JBrowse view in {}",
            export_path_for_log(&export_dir)
        ),
    );

    let bw_dirs = create_bw_dirs(&export_root, &stems)?;
    log("export", "DEBUG", "Exporting reference details");
    let first = File::open(&roots[0]).map_err(map_h5)?;
    write_ref_seqs_json(&first, &export_root)?;

    log("export", "DEBUG", "Create Read depth related signals");
    for (idx, root) in roots.iter().enumerate() {
        let file = File::open(root).map_err(map_h5)?;
        let stem = &stems[idx];
        log(
            "export",
            "INFO",
            &format!("JBrowse export: RD related data for {stem}"),
        );
        write_rd_bigwigs(&file, &bw_dirs[idx], stem, log)?;
        if bw_dirs[idx].exists() {
            for dir in &bw_dirs {
                fs::create_dir_all(dir).map_err(Error::Io)?;
            }
        }
    }
    log("export", "DEBUG", "Create SNP related signals");
    for (idx, root) in roots.iter().enumerate() {
        let file = File::open(root).map_err(map_h5)?;
        let stem = &stems[idx];
        log(
            "export",
            "INFO",
            &format!("JBrowse export: SNP related data for {stem}"),
        );
        write_snp_bigwigs(&file, &bw_dirs[idx], stem, log)?;
    }

    let mut opened = Vec::with_capacity(roots.len());
    for root in roots {
        opened.push(File::open(root).map_err(map_h5)?);
    }
    log(
        "export",
        "DEBUG",
        &format!(
            "Creates config file: {}",
            export_dir.join("trackList.json").display()
        ),
    );
    log("export", "DEBUG", "Get RD config track");
    log("export", "DEBUG", "Get SNP config track info");
    let track_list = build_track_list(&opened, &stems, &bw_dirs)?;
    write_track_list_json(&track_list, &export_root)?;

    Ok(())
}

fn resolve_export_directory(
    roots: &[PathBuf],
    directory: &Path,
    mut log: impl FnMut(&str, &str, &str),
) -> Result<PathBuf> {
    if directory.as_os_str().is_empty() || directory.is_dir() {
        let base = if roots.len() > 1 {
            directory.join("cnvpytor_jbrowse_export")
        } else {
            let stem = pytor_stems(roots)?[0].clone();
            directory.join(format!("jbrowse_{stem}"))
        };
        Ok(unique_subdirectory(directory, base))
    } else if directory
        .parent()
        .is_some_and(|p| p.as_os_str().is_empty() || p.exists())
    {
        Ok(directory.to_path_buf())
    } else {
        let message = format!("Error: incorrect export path: {}", directory.display());
        log("export", "ERROR", &message);
        log("export", "INFO", "JBrowse export: complete");
        log("export", "ERROR", &message);
        eprintln!("Exception ignored in: <function ExportJBrowse.__del__ at 0x0>\nSystemExit: 0");
        Err(Error::SnpMissingFile)
    }
}

fn unique_subdirectory(parent: &Path, mut candidate: PathBuf) -> PathBuf {
    if !candidate.exists() {
        return candidate;
    }
    let base_name = candidate
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| "jbrowse".into());
    let mut i = 1;
    while candidate.exists() {
        let tagged = format!("{base_name}({i})");
        candidate = parent.join(tagged);
        i += 1;
    }
    candidate
}

fn pytor_stems(roots: &[PathBuf]) -> Result<Vec<String>> {
    roots
        .iter()
        .map(|p| {
            let resolved = resolve_pytor_path(p)?;
            let stem = resolved
                .file_stem()
                .and_then(|s| s.to_str())
                .ok_or_else(|| Error::InvalidInput("invalid sample filename".into()))?;
            validate_path_segment(stem)?;
            Ok(stem.to_owned())
        })
        .collect()
}

fn canonical_export_root(path: &Path) -> Result<PathBuf> {
    fs::create_dir_all(path).map_err(Error::Io)?;
    fs::canonicalize(path).map_err(Error::Io)
}

fn resolve_pytor_path(path: &Path) -> Result<PathBuf> {
    match fs::canonicalize(path) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(path.to_owned()),
        result => result.map_err(Error::Io),
    }
}

fn export_path_for_log(path: &Path) -> String {
    path.strip_prefix(".").unwrap_or(path).display().to_string()
}

fn validate_path_segment(segment: &str) -> Result<()> {
    if matches!(segment, "" | "." | "..") || segment.contains(['/', '\0']) {
        return Err(Error::InvalidInput("invalid path segment".into()));
    }
    Ok(())
}

fn validate_bigwig_filename(name: &str) -> Result<()> {
    if !name.ends_with(".bw") {
        return Err(Error::Format("invalid bigwig filename".into()));
    }
    let stem = name.strip_suffix(".bw").unwrap_or(name);
    if stem.is_empty() || stem.contains("..") || stem.contains('/') || stem.contains('\\') {
        return Err(Error::Format("invalid bigwig filename".into()));
    }
    for b in stem.bytes() {
        if !(b.is_ascii_alphanumeric() || b == b'_' || b == b'-' || b == b'.') {
            return Err(Error::Format("invalid bigwig filename".into()));
        }
    }
    Ok(())
}

/// Join path segments under a canonical export root; blocks `..`, separators, and symlink escapes.
fn export_child_path(root: &Path, segments: &[&str]) -> Result<PathBuf> {
    for seg in segments {
        validate_path_segment(seg)?;
    }
    let mut path = root.to_path_buf();
    for seg in segments {
        path.push(seg);
    }
    if !path.starts_with(root) {
        return Err(Error::InvalidInput(
            "export path escapes export directory".into(),
        ));
    }
    if path.symlink_metadata().is_ok() {
        let canon = fs::canonicalize(&path).map_err(Error::Io)?;
        if !canon.starts_with(root) {
            return Err(Error::InvalidInput(
                "export path escapes export directory".into(),
            ));
        }
        return Ok(canon);
    }
    if let Some(parent) = path.parent()
        && parent.exists()
    {
        let parent_canon = fs::canonicalize(parent).map_err(Error::Io)?;
        if !parent_canon.starts_with(root) {
            return Err(Error::InvalidInput(
                "export path escapes export directory".into(),
            ));
        }
        if let Some(name) = path.file_name() {
            return Ok(parent_canon.join(name));
        }
    }
    Ok(path)
}

fn create_bw_dirs(export_root: &Path, stems: &[String]) -> Result<Vec<PathBuf>> {
    let mut out = Vec::with_capacity(stems.len());
    for stem in stems {
        let dir = export_child_path(export_root, &["bw", stem])?;

        out.push(dir);
    }
    Ok(out)
}

fn suffix_rd_flag(flags: u32) -> String {
    let mut s = String::new();
    if flags & FLAG_AT_CORR != 0 {
        s.push_str("_AT");
    }
    if flags & FLAG_GC_CORR != 0 {
        s.push_str("_GC");
    }
    if flags & FLAG_USEMASK != 0 {
        s.push_str("_mask");
    }
    s
}

fn suffix_snp_flag(flags: u32) -> String {
    let mut s = String::new();
    if flags & FLAG_USEMASK != 0 {
        s.push_str("_mask");
    }
    if flags & 0x0200 != 0 {
        s.push_str("_id");
    }
    if flags & 0x0400 != 0 {
        s.push_str("_hap");
    }
    s
}

fn io_signal_name(chrom: &str, bin: i64, signal: &str, flags: u32) -> Option<String> {
    let rd = suffix_rd_flag(flags);
    let snp = suffix_snp_flag(flags);
    Some(match signal {
        "RD" => format!("his_rd_p_{chrom}_{bin}{rd}"),
        "RD partition" => format!("his_rd_p_{chrom}_{bin}_partition{rd}"),
        "RD call" => format!("his_rd_p_{chrom}_{bin}_partition{rd}_merge"),
        "SNP baf" => format!("snp_baf_{chrom}_{bin}{snp}"),
        "SNP maf" => format!("snp_maf_{chrom}_{bin}{snp}"),
        "SNP i1" => format!("snp_i1_{chrom}_{bin}{snp}"),
        "SNP likelihood" => format!("snp_likelihood_{chrom}_{bin}{snp}"),
        _ => return None,
    })
}

fn export_bw_filename(bin: i64, signal: &str, flags: u32) -> Option<String> {
    let rd = suffix_rd_flag(flags);
    let snp = suffix_snp_flag(flags);
    Some(match signal {
        "RD" => format!("his_rd_p_{bin}{rd}"),
        "RD partition" => format!("his_rd_p_{bin}_partition{rd}"),
        "RD call" => format!("his_rd_p_{bin}_partition{rd}_merge"),
        "SNP baf" => format!("snp_baf_{bin}{snp}"),
        "SNP maf" => format!("snp_maf_{bin}{snp}"),
        "SNP i1" => format!("snp_i1_{bin}{snp}"),
        _ => return None,
    })
}

fn chromosomes_bin_sizes_with_signal(
    file: &File,
    signal: &str,
    flags: u32,
) -> Result<Vec<(String, u32)>> {
    let names = file.member_names().map_err(map_h5)?;
    let mut pairs = Vec::new();
    for key in names {
        if let Some((chrom, bin_s)) = parse_signal_key_p0(&key, signal, flags) {
            let bin = parse_bin_literal(&bin_s)?;
            pairs.push((chrom, bin));
        }
    }
    if signal == "SNP likelihood" {
        for pair in &mut pairs {
            pair.0 = pair.0.replace("half_", "");
        }
    }
    Ok(pairs)
}

fn parse_bin_literal(bin_s: &str) -> Result<u32> {
    bin_s.parse::<u32>().map_err(|_| {
        Error::SnpInput(format!(
            "ValueError: invalid literal for int() with base 10: '{bin_s}'"
        ))
    })
}

/// P0 `io.IO.chromosomes_bin_sizes_with_signal` `(.*)_(.[0-9]*)` tail match.
fn split_chrom_bin_p0(rest: &str) -> Option<(String, String)> {
    let idx = rest.rfind('_')?;
    let (chrom, bin) = rest.split_at(idx);
    let bin = &bin[1..];
    if chrom.is_empty() || bin.is_empty() {
        return None;
    }
    let mut chars = bin.chars();
    chars.next()?;
    if chars.all(|c| c.is_ascii_digit()) {
        Some((chrom.to_string(), bin.to_string()))
    } else {
        None
    }
}

fn parse_signal_key_p0(key: &str, signal: &str, flags: u32) -> Option<(String, String)> {
    match signal {
        "RD" if flags == 0 => {
            let rest = key.strip_prefix("his_rd_p_")?;
            split_chrom_bin_p0(rest)
        }
        "SNP likelihood" => {
            let snp = suffix_snp_flag(flags);
            let rest = key.strip_prefix("snp_likelihood_")?;
            let rest = rest.strip_suffix(&snp)?;
            split_chrom_bin_p0(rest)
        }
        _ => None,
    }
}

fn unique_bin_sizes(pairs: &[(String, u32)]) -> Vec<u32> {
    let mut seen = HashSet::new();
    let mut bss = Vec::new();
    for (_, bin) in pairs {
        if seen.insert(*bin) {
            bss.push(*bin);
        }
    }
    bss
}

/// Only exported fixed-step tracks must be vectors. SNP likelihoods are
/// matrices used for bin discovery and never passed to the BigWig writer.
fn check_track_dimensions(file: &File) -> Result<()> {
    let keys: HashSet<_> = file.member_names().map_err(map_h5)?.into_iter().collect();
    let lengths = read_fixed_ascii_column(file, "chr_len")?.unwrap_or_default();
    for (signal, flag, tracks) in [
        (
            "RD",
            0,
            &[
                ("RD", 0),
                ("RD", FLAG_GC_CORR),
                ("RD partition", FLAG_GC_CORR),
                ("RD call", FLAG_GC_CORR),
            ][..],
        ),
        (
            "SNP likelihood",
            FLAG_USEMASK,
            &[("SNP baf", FLAG_USEMASK), ("SNP i1", FLAG_USEMASK)][..],
        ),
    ] {
        // Malformed bin labels and lengths are diagnosed in P0 order later.
        let bins: std::collections::BTreeSet<_> = keys
            .iter()
            .filter_map(|key| {
                parse_signal_key_p0(key, signal, flag)?
                    .1
                    .parse::<u32>()
                    .ok()
            })
            .collect();
        for bin in bins {
            for [chrom, _] in lengths.as_chunks::<2>().0 {
                for &(track, flags) in tracks {
                    if let Some(name) = io_signal_name(chrom, i64::from(bin), track, flags)
                        && keys.contains(&name)
                        && file.dataset(&name).map_err(map_h5)?.ndim() != 1
                    {
                        return Err(Error::Format(format!("{name}: expected one dimension")));
                    }
                }
            }
        }
    }
    Ok(())
}

fn chromosome_lengths(file: &File) -> Result<Vec<(String, u32)>> {
    let flat = read_fixed_ascii_column(file, "chr_len")?.ok_or_else(|| {
        Error::SnpInput("AttributeError: 'list' object has no attribute 'astype'".into())
    })?;
    if !flat.len().is_multiple_of(2) {
        return Err(Error::Format("chr_len length is not even".into()));
    }
    flat.as_chunks::<2>()
        .0
        .iter()
        .map(|pair| {
            let len: u32 = pair[1].parse().map_err(|_| {
                Error::SnpInput(format!(
                    "ValueError: invalid literal for int() with base 10: b'{}'",
                    pair[1]
                ))
            })?;
            Ok((pair[0].clone(), len))
        })
        .collect()
}

#[derive(Clone, Copy)]
enum SignalStorage {
    F32,
    F64,
    I32,
    I64,
}

const INVALID_ORDER: &str = "RuntimeError: The entries you tried to add are out of order, precede already added entries, or otherwise use illegal values.\n Please correct this and try again.\n";
const FLOAT_OVERFLOW: &str =
    "RuntimeError: Received a floating point value greater than possible for a 32-bit float!\n";

fn signal_storage_kind(file: &File, name: &str) -> Result<Option<SignalStorage>> {
    if !file.link_exists(name) {
        return Ok(None);
    }
    let dtype = file
        .dataset(name)
        .map_err(map_h5)?
        .dtype()
        .map_err(map_h5)?;
    Ok(Some(if dtype.is::<f32>() {
        SignalStorage::F32
    } else if dtype.is::<f64>() {
        SignalStorage::F64
    } else if dtype.is::<i32>() {
        SignalStorage::I32
    } else if dtype.is::<i64>() {
        SignalStorage::I64
    } else {
        return Err(Error::Format(format!("{name}: unsupported dataset dtype")));
    }))
}

fn read_signal_f32(
    file: &File,
    chrom: &str,
    bin: i64,
    signal: &str,
    flags: u32,
) -> Result<Option<Vec<f32>>> {
    let Some(name) = io_signal_name(chrom, bin, signal, flags) else {
        return Ok(None);
    };
    let Some(kind) = signal_storage_kind(file, &name)? else {
        return Ok(None);
    };
    let ds = file.dataset(&name).map_err(map_h5)?;
    if ds.ndim() != 1 {
        return Err(Error::SnpInput(format!("{name}: expected one dimension")));
    }
    let values: Vec<f32> = match kind {
        SignalStorage::F32 => ds.read_raw::<f32>().map_err(map_h5)?,
        SignalStorage::F64 => f64_to_f32_storage(&ds.read_raw::<f64>().map_err(map_h5)?),
        SignalStorage::I32 => ds
            .read_raw::<i32>()
            .map_err(map_h5)?
            .into_iter()
            .map(|x| x as f32)
            .collect(),
        SignalStorage::I64 => ds
            .read_raw::<i64>()
            .map_err(map_h5)?
            .into_iter()
            .map(|x| x as f32)
            .collect(),
    };
    if values.is_empty() {
        return Ok(None);
    }
    Ok(Some(values))
}

fn rd_bigwig_needs_empty_header(
    file: &File,
    chr_list: &[(String, u32)],
    bin: i64,
    signal: &str,
    flag: u32,
) -> Result<bool> {
    for (chrom, _) in chr_list {
        let Some(name) = io_signal_name(chrom, bin, signal, flag) else {
            continue;
        };
        if matches!(signal_storage_kind(file, &name)?, Some(SignalStorage::I32))
            && file.dataset(&name).map_err(map_h5)?.size() > 0
        {
            return Ok(true);
        }
    }
    Ok(false)
}

fn snp_offset_rejects_integer_storage(
    file: &File,
    chr_list: &[(String, u32)],
    bin: i64,
    signal: &str,
    flag: u32,
) -> Result<bool> {
    for (chrom, _) in chr_list {
        let Some(name) = io_signal_name(chrom, bin, signal, flag) else {
            continue;
        };
        if matches!(
            signal_storage_kind(file, &name)?,
            Some(SignalStorage::I32) | Some(SignalStorage::I64)
        ) && file.dataset(&name).map_err(map_h5)?.size() > 0
        {
            return Ok(true);
        }
    }
    Ok(false)
}

fn write_export_bigwig(
    path: &Path,
    chr_list: &[(String, u32)],
    bin: u32,
    values: &[Option<Vec<f32>>],
) -> Result<()> {
    if path.exists() {
        return Err(Error::SnpInput(
            "RuntimeError: Received an error in bwCreateHdr".into(),
        ));
    }
    // pyBigWig opens the file before validating each chromosome. Persist
    // only intervals accepted before the first invalid addEntries call.
    let mut seen = HashSet::new();
    for (index, ((name, _), column)) in chr_list.iter().zip(values).enumerate() {
        let Some(column) = column else { continue };
        let message = if bin == 0 || !seen.insert(name) {
            INVALID_ORDER
        } else if column.iter().any(|x| x.is_infinite()) {
            FLOAT_OVERFLOW
        } else {
            continue;
        };
        if values[..index].iter().any(Option::is_some) {
            let mut prefix = values[..index].to_vec();
            prefix.resize(chr_list.len(), None);
            super::bigwig::write(path, chr_list, bin, &prefix)?;
        } else {
            super::bigwig::write_empty(path, chr_list).map_err(Error::Io)?;
        }
        return Err(Error::SnpInput(message.into()));
    }
    super::bigwig::write(path, chr_list, bin, values)
}

/// NumPy `astype(float32)` on C-contiguous values (index order preserved).
fn f64_to_f32_storage(values: &[f64]) -> Vec<f32> {
    values
        .iter()
        .map(|&x| {
            if x.is_nan() {
                let sign = (x.to_bits() >> 32) as u32 & 0x8000_0000;
                f32::from_bits(sign | 0x7fc0_0000)
            } else {
                x as f32
            }
        })
        .collect()
}

fn apply_offset_f32(values: &mut [f32], offset: f32) {
    for v in values.iter_mut() {
        if *v != 0.0 {
            *v += offset;
        }
    }
    for v in values.iter_mut() {
        *v = v.abs();
    }
}

struct RdTrack {
    signal: &'static str,
    flags: &'static [u32],
    colors: &'static [&'static str],
}

const RD_TRACKS: &[RdTrack] = &[
    RdTrack {
        signal: "RD",
        flags: &[0, FLAG_GC_CORR],
        colors: &["gray", "black"],
    },
    RdTrack {
        signal: "RD partition",
        flags: &[FLAG_GC_CORR],
        colors: &["red"],
    },
    RdTrack {
        signal: "RD call",
        flags: &[FLAG_GC_CORR],
        colors: &["green"],
    },
];

struct SnpTrack {
    signal: &'static str,
    flags: &'static [u32],
    colors: &'static [&'static str],
    non_cont: &'static [bool],
    offsets: Option<&'static [f64]>,
}

const SNP_TRACKS: &[SnpTrack] = &[
    SnpTrack {
        signal: "SNP baf",
        flags: &[FLAG_USEMASK],
        colors: &["gray"],
        non_cont: &[true],
        offsets: None,
    },
    SnpTrack {
        signal: "SNP i1",
        flags: &[FLAG_USEMASK, FLAG_USEMASK],
        colors: &["red", "red"],
        non_cont: &[true, true],
        offsets: Some(&[0.5, -0.5]),
    },
];

fn bw_file_path(bw_dir: &Path, filename: &str) -> Result<PathBuf> {
    validate_bigwig_filename(filename)?;
    fs::create_dir_all(bw_dir).map_err(Error::Io)?;
    let path = bw_dir.join(filename);
    if path.file_name().and_then(|n| n.to_str()) != Some(filename) {
        return Err(Error::InvalidInput("invalid bigwig path".into()));
    }
    Ok(path)
}

fn write_rd_bigwigs(file: &File, bw_dir: &Path, stem: &str, log: Log) -> Result<()> {
    let pairs = chromosomes_bin_sizes_with_signal(file, "RD", 0)?;
    let bin_sizes = unique_bin_sizes(&pairs);
    let chr_list = chromosome_lengths(file)?;

    for track in RD_TRACKS {
        log(
            "export",
            "INFO",
            &format!("JBrowse export: RD signal {}", track.signal),
        );
        for (flag_idx, &flag) in track.flags.iter().enumerate() {
            for &bin in &bin_sizes {
                let Some(stem_name) = export_bw_filename(i64::from(bin), track.signal, flag) else {
                    continue;
                };
                let filename = format!("{stem_name}.bw");
                let path = bw_file_path(bw_dir, &filename)?;
                if rd_bigwig_needs_empty_header(
                    file,
                    &chr_list,
                    i64::from(bin),
                    track.signal,
                    flag,
                )? {
                    super::bigwig::write_empty(&path, &chr_list).map_err(Error::Io)?;
                    return Err(Error::SnpInput(PYBIGWIG_INVALID_ENTRIES.into()));
                }
                let values = collect_bigwig_columns(
                    file,
                    &chr_list,
                    i64::from(bin),
                    track.signal,
                    flag,
                    None,
                )?;
                write_export_bigwig(&path, &chr_list, bin, &values)?;
                let _ = flag_idx;
            }
        }
    }
    let _ = stem;
    Ok(())
}

fn write_snp_bigwigs(file: &File, bw_dir: &Path, stem: &str, log: Log) -> Result<()> {
    let pairs = chromosomes_bin_sizes_with_signal(file, "SNP likelihood", FLAG_USEMASK)?;
    let bin_sizes = unique_bin_sizes(&pairs);
    let chr_list = chromosome_lengths(file)?;

    for track in SNP_TRACKS {
        log(
            "export",
            "INFO",
            &format!("JBrowse export: SNP signal {}", track.signal),
        );
        for (flag_idx, &flag) in track.flags.iter().enumerate() {
            let offset = track.offsets.and_then(|o| o.get(flag_idx).copied());
            for &bin in &bin_sizes {
                if offset.is_some()
                    && snp_offset_rejects_integer_storage(
                        file,
                        &chr_list,
                        i64::from(bin),
                        track.signal,
                        flag,
                    )?
                {
                    return Err(Error::SnpInput(NUMPY_OFFSET_CAST.into()));
                }
                let path = if let Some(off) = offset {
                    let Some(stem_name) = export_bw_filename(i64::from(bin), track.signal, flag)
                    else {
                        continue;
                    };
                    let filename = format!("{stem_name}_offset{off}.bw");
                    bw_file_path(bw_dir, &filename)?
                } else {
                    let Some(stem_name) = export_bw_filename(i64::from(bin), track.signal, flag)
                    else {
                        continue;
                    };
                    let filename = format!("{stem_name}.bw");
                    bw_file_path(bw_dir, &filename)?
                };
                let values = collect_bigwig_columns(
                    file,
                    &chr_list,
                    i64::from(bin),
                    track.signal,
                    flag,
                    offset.map(|x| x as f32),
                )?;
                write_export_bigwig(&path, &chr_list, bin, &values)?;
            }
        }
    }
    let _ = stem;
    Ok(())
}

fn collect_bigwig_columns(
    file: &File,
    chr_list: &[(String, u32)],
    bin: i64,
    signal: &str,
    flag: u32,
    offset: Option<f32>,
) -> Result<Vec<Option<Vec<f32>>>> {
    let mut columns = Vec::with_capacity(chr_list.len());
    for (chrom, _) in chr_list {
        let column = match read_signal_f32(file, chrom, bin, signal, flag)? {
            None => None,
            Some(mut values) => {
                if let Some(off) = offset {
                    apply_offset_f32(&mut values, off);
                }
                Some(values)
            }
        };
        columns.push(column);
    }
    Ok(columns)
}

fn relative_bw_path(bw_dir: &Path, filename: &str) -> String {
    format!(
        "bw/{}/{}",
        bw_dir.file_name().unwrap().to_string_lossy(),
        filename
    )
}

fn build_track_list(files: &[File], stems: &[String], bw_dirs: &[PathBuf]) -> Result<Value> {
    let mut tracks = vec![reference_track()];

    for (idx, file) in files.iter().enumerate() {
        let stem = &stems[idx];
        let bw_dir = &bw_dirs[idx];
        if let Some(rd) = rd_config_track(file, stem, bw_dir)? {
            tracks.push(rd);
        }
    }
    for (idx, file) in files.iter().enumerate() {
        let stem = &stems[idx];
        let bw_dir = &bw_dirs[idx];
        if let Some(snp) = snp_config_track(file, stem, bw_dir)? {
            tracks.push(snp);
        }
    }

    Ok(json!({
        "formatVersion": 1,
        "plugins": ["MultiBigWig", "MultiScaleBigWig"],
        "tracks": tracks,
    }))
}

fn reference_track() -> Value {
    json!({
        "category": "Reference sequence",
        "chunkSize": 20000,
        "key": "Reference sequence",
        "label": "DNA",
        "seqType": "dna",
        "storeClass": "JBrowse/Store/Sequence/StaticChunked",
        "type": "SequenceTrack",
        "urlTemplates": "seq/{refseq_dirpath}/{refseq}-"
    })
}

fn rd_config_track(file: &File, stem: &str, bw_dir: &Path) -> Result<Option<Value>> {
    let pairs = chromosomes_bin_sizes_with_signal(file, "RD", 0)?;
    let bin_sizes = unique_bin_sizes(&pairs);
    let mut url_templates = Vec::new();

    for track in RD_TRACKS {
        for (flag_idx, &flag) in track.flags.iter().enumerate() {
            let suffix = suffix_rd_flag(flag);
            let signal_id = format!("{stem}_{}{suffix}", track.signal);
            let mut scales = serde_json::Map::new();
            for &bin in &bin_sizes {
                let Some(stem_name) = export_bw_filename(i64::from(bin), track.signal, flag) else {
                    continue;
                };
                let filename = format!("{stem_name}.bw");
                let path = bw_file_path(bw_dir, &filename)?;
                if path.exists() {
                    scales.insert(
                        bin.to_string(),
                        Value::String(relative_bw_path(bw_dir, &filename)),
                    );
                }
            }
            if !scales.is_empty() {
                url_templates.push(json!({
                    "storeClass": "MultiScaleBigWig/Store/SeqFeature/MultiScaleBigWig",
                    "scales": Value::Object(scales),
                    "name": signal_id,
                    "color": track.colors[flag_idx],
                }));
            }
        }
    }

    if url_templates.is_empty() {
        return Ok(None);
    }
    Ok(Some(json!({
        "category": stem,
        "autoscale": "local",
        "storeClass": "MultiBigWig/Store/SeqFeature/MultiBigWig",
        "showTooltips": true,
        "showLabels": true,
        "clickTooltips": true,
        "key": "RD",
        "label": format!("RD {stem}"),
        "type": "MultiBigWig/View/Track/MultiWiggle/MultiXYPlot",
        "useStdDev": true,
        "urlTemplates": url_templates,
    })))
}

fn snp_config_track(file: &File, stem: &str, bw_dir: &Path) -> Result<Option<Value>> {
    let pairs = chromosomes_bin_sizes_with_signal(file, "SNP likelihood", FLAG_USEMASK)?;
    let bin_sizes = unique_bin_sizes(&pairs);
    let mut url_templates = Vec::new();

    for track in SNP_TRACKS {
        for (flag_idx, &flag) in track.flags.iter().enumerate() {
            let suffix = suffix_snp_flag(flag);
            let offset = track.offsets.and_then(|o| o.get(flag_idx).copied());
            let signal_id = if let Some(off) = offset {
                format!("{}{suffix}{off}", track.signal)
            } else {
                format!("{}{suffix}", track.signal)
            };
            let mut scales = serde_json::Map::new();
            for &bin in &bin_sizes {
                let filename = if let Some(off) = offset {
                    let Some(stem_name) = export_bw_filename(i64::from(bin), track.signal, flag)
                    else {
                        continue;
                    };
                    format!("{stem_name}_offset{off}.bw")
                } else {
                    let Some(stem_name) = export_bw_filename(i64::from(bin), track.signal, flag)
                    else {
                        continue;
                    };
                    format!("{stem_name}.bw")
                };
                let path = bw_file_path(bw_dir, &filename)?;
                if path.exists() {
                    scales.insert(
                        bin.to_string(),
                        Value::String(relative_bw_path(bw_dir, &filename)),
                    );
                }
            }
            if !scales.is_empty() {
                url_templates.push(json!({
                    "storeClass": "MultiScaleBigWig/Store/SeqFeature/MultiScaleBigWig",
                    "scales": Value::Object(scales),
                    "name": signal_id,
                    "color": track.colors[flag_idx],
                    "nonCont": track.non_cont[flag_idx],
                }));
            }
        }
    }

    if url_templates.is_empty() {
        return Ok(None);
    }
    Ok(Some(json!({
        "category": stem,
        "autoscale": "local",
        "storeClass": "MultiBigWig/Store/SeqFeature/MultiBigWig",
        "showTooltips": true,
        "showLabels": true,
        "clickTooltips": true,
        "max_score": 1,
        "key": "SNP",
        "label": format!("SNP {stem}"),
        "type": "MultiBigWig/View/Track/MultiWiggle/MultiXYPlot",
        "urlTemplates": url_templates,
    })))
}

fn write_ref_seqs_json(file: &File, export_root: &Path) -> Result<()> {
    let flat = read_fixed_ascii_column(file, "chr_len")?.unwrap_or_default();
    // IO.get_chromosome_lengths returns a dict with last value and first insertion order.
    let mut lengths = serde_json::Map::new();
    for pair in flat.as_chunks::<2>().0 {
        lengths.insert(pair[0].clone(), Value::String(pair[1].clone()));
    }
    let list: Vec<Value> = lengths
        .into_iter()
        .map(|(name, len)| json!({"end":len,"length":len,"name":name,"start":0}))
        .collect();
    write_json_file(export_root, &["seq", "refSeqs.json"], &Value::Array(list))
}

fn write_track_list_json(track: &Value, export_root: &Path) -> Result<()> {
    write_json_file(export_root, &["trackList.json"], track)
}

fn write_json_file(root: &Path, segments: &[&str], value: &Value) -> Result<()> {
    let path = export_child_path(root, segments)?;
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(Error::Io)?;
    }
    // Match `json.dump(..., indent=2)` with default `ensure_ascii=True`.
    let pretty = serde_json::to_string_pretty(value).map_err(|e| Error::Format(e.to_string()))?;
    let mut f = std::io::BufWriter::new(fs::File::create_new(path).map_err(Error::Io)?);
    for unit in pretty.encode_utf16() {
        if unit < 0x7f {
            f.write_all(&[unit as u8]).map_err(Error::Io)?;
        } else {
            write!(f, "\\u{unit:04x}").map_err(Error::Io)?;
        }
    }
    f.flush().map_err(Error::Io)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn scratch_dir(label: &str) -> PathBuf {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("clock")
            .as_nanos();
        std::env::temp_dir().join(format!("cnvpytor_jbrowse_{label}_{nonce}"))
    }

    #[test]
    fn suffix_and_export_bw_stem_names() {
        assert_eq!(suffix_rd_flag(0), "");
        assert_eq!(suffix_rd_flag(FLAG_GC_CORR), "_GC");
        assert_eq!(suffix_snp_flag(FLAG_USEMASK), "_mask");
        assert_eq!(
            export_bw_filename(100, "RD", 0).as_deref(),
            Some("his_rd_p_100")
        );
        assert_eq!(
            export_bw_filename(100, "RD", FLAG_GC_CORR).as_deref(),
            Some("his_rd_p_100_GC")
        );
        assert_eq!(
            export_bw_filename(100, "SNP baf", FLAG_USEMASK).as_deref(),
            Some("snp_baf_100_mask")
        );
        assert_eq!(
            format!("sample_{}{}", "RD", suffix_rd_flag(FLAG_GC_CORR)),
            "sample_RD_GC"
        );
        assert_eq!(
            format!("SNP i1{}-0.5", suffix_snp_flag(FLAG_USEMASK)),
            "SNP i1_mask-0.5"
        );
    }

    #[test]
    fn parse_rd_keys_and_bin_order() {
        let keys = [
            "his_rd_p_chr1_100",
            "his_rd_p_chr1_500",
            "his_rd_p_chr1_100_GC",
            "his_rd_p_chr2_100_partition_GC",
        ];
        let mut pairs = Vec::new();
        for key in keys {
            if let Some((chrom, bin)) = parse_signal_key_p0(key, "RD", 0) {
                pairs.push((chrom, parse_bin_literal(&bin).unwrap()));
            }
        }
        assert_eq!(pairs, vec![("chr1".into(), 100), ("chr1".into(), 500)]);
        assert_eq!(unique_bin_sizes(&pairs), vec![100, 500]);
    }

    #[test]
    fn apply_offset_matches_p0_transform() {
        let mut v = vec![0.0_f32, 0.25, -0.25];
        apply_offset_f32(&mut v, 0.5);
        assert_eq!(v, vec![0.0, 0.75, 0.25]);
    }

    #[test]
    fn rejects_unsafe_path_segments_and_bigwig_names() {
        assert!(validate_path_segment("..").is_err());
        assert!(validate_path_segment("run:1..v2").is_ok());
        assert!(validate_path_segment("sample/sub").is_err());
        assert!(validate_bigwig_filename("his_rd_p_100").is_err());
        assert!(validate_bigwig_filename("../x.bw").is_err());
        assert!(validate_bigwig_filename("his_rd_p_100.bw").is_ok());
        assert!(validate_bigwig_filename("snp_i1_100_mask_offset-0.5.bw").is_ok());
    }

    #[test]
    fn export_child_path_stays_under_root() {
        let base = scratch_dir("root");
        fs::create_dir_all(&base).expect("tmpdir");
        let root = canonical_export_root(&base).expect("canonical root");
        let inside =
            export_child_path(&root, &["bw", "sample", "his_rd_p_100.bw"]).expect("inside");
        assert!(inside.starts_with(&root));
        assert_eq!(
            export_child_path(&root, &["bw", "..", "escape"])
                .expect_err("escape")
                .to_string(),
            "invalid input: invalid path segment"
        );
        let _ = fs::remove_dir_all(base);
    }

    #[test]
    fn unique_subdirectory_allocates_incrementing_names() {
        let base = scratch_dir("unique");
        fs::create_dir_all(&base).expect("tmpdir");
        let first = base.join("jbrowse_sample");
        fs::create_dir_all(&first).expect("first");
        let second = unique_subdirectory(&base, first);
        assert_eq!(
            second.file_name().unwrap().to_str(),
            Some("jbrowse_sample(1)")
        );
        let _ = fs::remove_dir_all(base);
    }

    #[test]
    fn incorrect_export_path_returns_snp_missing_file() {
        let mut logged = None;
        let log = |module: &str, level: &str, message: &str| {
            logged = Some((module.to_string(), level.to_string(), message.to_string()));
        };
        let roots = vec![PathBuf::from("sample.pytor")];
        let base = scratch_dir("bad_parent");
        fs::create_dir_all(&base).expect("tmpdir");
        let bad = base.join("missing_parent").join("jbrowse_out");
        let err = resolve_export_directory(&roots, &bad, log).expect_err("bad path");
        assert!(matches!(err, Error::SnpMissingFile));
        let (module, level, _) = logged.expect("logged");
        assert_eq!(module, "export");
        assert_eq!(level, "ERROR");
        let _ = fs::remove_dir_all(base);
    }

    #[test]
    fn pytor_stem_accepts_plain_names() {
        let roots = vec![PathBuf::from("sample.pytor")];
        assert_eq!(pytor_stems(&roots).expect("stem"), vec!["sample"]);
    }

    #[test]
    fn reference_track_shape() {
        let track = reference_track();
        assert_eq!(track["type"], "SequenceTrack");
        assert_eq!(track["key"], "Reference sequence");
    }
}
