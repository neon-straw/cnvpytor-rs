//! HDF5 exchange and safe in-place update.

use std::ffi::OsStr;
use std::fs;
use std::io;
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};
use std::str::FromStr;
use std::time::{SystemTime, UNIX_EPOCH};

use chrono::{Local, NaiveDateTime};
use hdf5::File;
use hdf5::types::{FixedAscii, TypeDescriptor, VarLenUnicode};

use crate::alignment::Input;
use crate::bam;
use crate::bam::Header;
use crate::genome;
use crate::rd::{Counts, HIST_REF_LEN_MAX, HIST_TLEN_MAX, Histogram};
use crate::{Error, Result};

pub mod analysis;
pub mod baf;
pub mod baf_call;
mod bigwig;
pub mod genotype;
pub mod info;
pub mod jbrowse;
pub mod pileup;
pub mod reference;
pub mod reports;
mod sites;
pub mod snp;
pub mod snp_rd;
pub mod trio;
pub mod variants;

const VERSION: &str = "1.3.2";
const HIST_CHUNK: (usize, usize) = (19, 313);

/// Validate existing root and incoming BAM header before any write.
pub fn preflight(root: &Path, header: &Header) -> Result<()> {
    check_existing(root, header, false)
}

fn check_existing(root: &Path, header: &Header, allow_reference: bool) -> Result<()> {
    let file = File::open(root).map_err(map_h5)?;
    if !allow_reference && file.link_exists("reference_genome") {
        return Err(Error::InvalidInput(
            "reference_genome present in existing root".into(),
        ));
    }
    let Some(rd_names) = read_fixed_ascii_column(&file, "rd_chromosomes")? else {
        reject_orphan_rd_data(&file)?;
        return Ok(());
    };
    let chr_len = read_fixed_ascii_column(&file, "chr_len")?
        .ok_or_else(|| Error::Format("chr_len missing while rd_chromosomes exists".into()))?;
    if chr_len.len() != rd_names.len() * 2 {
        return Err(Error::Format(
            "chr_len length does not match rd_chromosomes".into(),
        ));
    }

    let bam_names: Vec<&str> = header.iter().map(|(name, _)| name.as_str()).collect();
    let stored_names: Vec<&str> = rd_names.iter().map(String::as_str).collect();
    if stored_names != bam_names {
        return Err(Error::Format(
            "rd_chromosomes names or order do not match BAM header".into(),
        ));
    }

    for (idx, (name, length)) in header.iter().enumerate() {
        if chr_len[idx * 2] != *name {
            return Err(Error::Format(format!(
                "chr_len name mismatch for contig {name}"
            )));
        }
        if chr_len[idx * 2 + 1] != length.to_string() {
            return Err(Error::Format(format!(
                "chr_len length mismatch for contig {name}"
            )));
        }
    }

    verify_rd_invariants(&file, &rd_names, &chr_len)?;
    Ok(())
}

/// Merge decoded parity and unique counters for a repeat import.
pub fn merge(old: &Counts, new: &Counts) -> Result<Counts> {
    if old.parity.len() != old.unique.len() || new.parity.len() != new.unique.len() {
        return Err(Error::InvalidInput(
            "parity and unique vector lengths differ within merge operand".into(),
        ));
    }
    if old.parity.len() != new.parity.len() {
        return Err(Error::InvalidInput(
            "merge operands have different RD vector lengths".into(),
        ));
    }
    let mut parity = old.parity.clone();
    let mut unique = old.unique.clone();
    for i in 0..parity.len() {
        parity[i] = parity[i]
            .checked_add(new.parity[i])
            .ok_or(Error::Overflow)?;
        unique[i] = unique[i]
            .checked_add(new.unique[i])
            .ok_or(Error::Overflow)?;
    }
    Ok(Counts { parity, unique })
}

/// Events surfaced during BAM import, including automatic RD statistics.
pub enum ImportEvent<'a> {
    GcCorrected,
    ContigBegin { name: &'a str, length: u64 },
    Warning { message: &'a str },
    ContigDone { name: &'a str },
}

/// Import RD from `bam` into `root` using `workers` parallel contigs.
pub fn import(bam: &Path, root: &Path, workers: usize) -> Result<()> {
    import_with_observer(bam, root, workers, &mut |_| ())
}

/// Same as [`import`] with an observer for reading / warning / persist order.
pub fn import_with_observer(
    bam: &Path,
    root: &Path,
    workers: usize,
    on_event: &mut dyn FnMut(ImportEvent<'_>),
) -> Result<()> {
    import_selected(bam, root, workers, &[], None, on_event, |_, _, _| {})
}

/// Import RD from an indexed BAM path.
pub fn import_selected(
    bam: &Path,
    root: &Path,
    workers: usize,
    chroms: &[String],
    data: Option<&Path>,
    on_event: &mut dyn FnMut(ImportEvent<'_>),
    log: impl FnMut(&str, &str, &str),
) -> Result<()> {
    import_alignment(Input::Bam(bam), root, workers, chroms, data, on_event, log)
}

/// Recognize the full header before selecting contigs. With resources present,
/// commit the reference selection and automatic statistics with the RD update.
pub fn import_alignment(
    input: Input<'_>,
    root: &Path,
    workers: usize,
    chroms: &[String],
    data: Option<&Path>,
    on_event: &mut dyn FnMut(ImportEvent<'_>),
    mut log: impl FnMut(&str, &str, &str),
) -> Result<()> {
    let alignment_path = input.path();
    ensure_supported_root(root)?;
    let original = version(root)?;
    let root_existed = original.is_some();
    let mut header = match input.inspect_header() {
        Ok(header) => header,
        Err(err) => {
            return handle_pre_write_alignment_failure(input, root, root_existed, workers, err);
        }
    };

    let detected = genome::detect_genome(&header);
    if detected.is_some() && data.is_none() {
        return Err(Error::InvalidInput(
            "recognized reference genome in BAM header".into(),
        ));
    }

    header.retain(|(name, _)| chroms.is_empty() || chroms.contains(name));
    let mut output = header.clone();
    let mut active_build = detected;
    if root_existed && data.is_some() {
        let file = File::open(root).map_err(map_h5)?;
        if active_build.is_none() {
            active_build = reference::read_reference_selection(&file)?.0;
        }
        if let Some(names) = read_fixed_ascii_column(&file, "rd_chromosomes")? {
            let lengths = read_fixed_ascii_column(&file, "chr_len")?
                .ok_or_else(|| Error::Format("missing chr_len".into()))?;
            output = names
                .iter()
                .zip(lengths.as_chunks::<2>().0)
                .map(|(name, pair)| {
                    let len = pair[1]
                        .parse()
                        .map_err(|_| Error::Format("invalid chromosome length".into()))?;
                    Ok((name.clone(), len))
                })
                .collect::<Result<Header>>()?;
            check_existing(root, &output, true)?;
            for (name, len) in &header {
                match output.iter().find(|(c, _)| c == name) {
                    Some((_, prev)) if prev != len => {
                        return Err(Error::Format(format!(
                            "chr_len length mismatch for contig {name}"
                        )));
                    }
                    Some(_) => {}
                    None => output.push((name.clone(), *len)),
                }
            }
        } else {
            reject_orphan_rd_data(&file)?;
        }
    } else if root_existed {
        preflight(root, &header)?;
    }

    let mut contigs: Vec<(String, u64, Counts)> = Vec::new();
    let emit_begin = workers == 1;
    let emit_done = workers == 1;
    let hist = match bam::read_selected(input, workers, chroms, &mut |event| match event {
        bam::ReadEvent::ContigBegin { name, length } if emit_begin => {
            on_event(ImportEvent::ContigBegin { name, length });
            Ok(())
        }
        bam::ReadEvent::ContigBegin { .. } => Ok(()),
        bam::ReadEvent::Warning { message } => {
            on_event(ImportEvent::Warning { message });
            Ok(())
        }
        bam::ReadEvent::ContigCounts { name, counts } => {
            let length = header
                .iter()
                .find(|(chrom, _)| chrom == name)
                .map(|(_, len)| *len)
                .ok_or_else(|| Error::Format(format!("contig {name} missing from BAM header")))?;
            contigs.push((name.to_string(), length, counts));
            if emit_done {
                on_event(ImportEvent::ContigDone { name });
            }
            Ok(())
        }
    }) {
        Ok(hist) => hist,
        Err(err) => {
            return handle_pre_write_alignment_failure(input, root, root_existed, workers, err);
        }
    };

    let staging = reserve_staging_path(root)?;
    let mut publish = |staging_path: &Path| -> Result<()> {
        if root_existed {
            fs::copy(root, staging_path).map_err(Error::Io)?;
        } else {
            write_creation_meta_reserved(staging_path)?;
        }
        write_import(
            staging_path,
            alignment_path,
            &output,
            &contigs,
            &hist,
            active_build,
        )?;
        if let Some(data) = data {
            if workers != 1 {
                for (name, _) in &header {
                    on_event(ImportEvent::ContigDone { name });
                }
            }
            if let Some(build) = detected {
                reference::set_reference_genome(staging_path, build.id())?;
            }
            if let Some(build) = active_build {
                let resources = reference::Resources::for_import(staging_path, data, build)?;
                let id = build.id();
                if reference::mask_resource_name(build).is_some() {
                    log(
                        "root",
                        "INFO",
                        &format!("Strict mask for reference genome '{id}' found in database."),
                    );
                }
                log(
                    "root",
                    "INFO",
                    &format!("GC content for reference genome '{id}' found in database."),
                );
                if analysis::auto_stat(staging_path, &resources, &mut log)? {
                    on_event(ImportEvent::GcCorrected);
                }
            }
        }
        validate_published(staging_path, &output, data.is_some())?;
        atomic_replace(staging_path, root, original)
    };

    match publish(&staging) {
        Ok(()) => Ok(()),
        Err(err) => {
            let _ = fs::remove_file(&staging);
            Err(err)
        }
    }
}

fn handle_pre_write_alignment_failure(
    input: Input<'_>,
    root: &Path,
    root_existed: bool,
    workers: usize,
    err: Error,
) -> Result<()> {
    if matches!(input, Input::Cram { .. }) {
        return Err(err);
    }
    handle_pre_write_bam_failure(root, root_existed, workers, err)
}

fn handle_pre_write_bam_failure(
    root: &Path,
    root_existed: bool,
    workers: usize,
    err: Error,
) -> Result<()> {
    if root_existed {
        return Err(err);
    }
    let empty_shell = matches!(err, Error::MissingIndex | Error::TruncatedBam);
    if empty_shell && (workers == 1 || matches!(err, Error::TruncatedBam)) {
        write_creation_meta_new(root)?;
        return Err(err);
    }
    Err(err)
}

fn write_import(
    path: &Path,
    bam: &Path,
    header: &Header,
    contigs: &[(String, u64, Counts)],
    hist: &Histogram,
    detected: Option<genome::ReferenceGenome>,
) -> Result<()> {
    let file = File::open_rw(path).map_err(map_h5)?;
    set_bam_attribute(&file, bam)?;
    if contigs.is_empty() {
        return file.flush().map_err(map_h5);
    }

    let existing_rd = read_fixed_ascii_column(&file, "rd_chromosomes")?;
    let updating = existing_rd.is_some();
    // P0 add_rd leaves both index datasets and their attributes intact.
    // Earlier validation established that existing names form an exact prefix.
    if existing_rd
        .as_ref()
        .is_none_or(|names| names.len() != header.len())
    {
        let names: Vec<String> = header.iter().map(|(n, _)| n.clone()).collect();
        write_rd_chromosomes(&file, &names, rd_ascii_width(header, existing_rd.as_ref()))?;
        let mut chr_len_flat = Vec::with_capacity(header.len() * 2);
        for (name, length) in header {
            chr_len_flat.push(name.clone());
            chr_len_flat.push(length.to_string());
        }
        write_chr_len(&file, &chr_len_flat, chr_len_ascii_width(header)?)?;
    }

    for (name, _, new_counts) in contigs {
        let merged;
        let counts = if updating && existing_rd.as_ref().is_some_and(|v| v.contains(name)) {
            let old = read_stored_counts(&file, name)?;
            merged = merge(&old, new_counts)?;
            &merged
        } else {
            new_counts
        };
        write_rd_for_chrom(&file, name, counts, detected)?;
    }

    write_histogram(&file, hist)?;
    file.flush().map_err(map_h5)?;
    Ok(())
}

fn write_rd_for_chrom(
    file: &File,
    chrom: &str,
    counts: &Counts,
    detected: Option<genome::ReferenceGenome>,
) -> Result<()> {
    let parity_max = counts.parity.iter().copied().max().unwrap_or(0);
    let unsigned = genome::classify(detected, chrom) == genome::ChromosomeKind::Mitochondrial
        || parity_max > 65_535;
    let p_name = format!("{chrom}_rd_p");
    let u_name = format!("{chrom}_rd_u");
    if file.link_exists(&p_name) {
        file.unlink(&p_name).map_err(map_h5)?;
        injected_fault("after_rd_unlink")?;
    }
    if file.link_exists(&u_name) {
        file.unlink(&u_name).map_err(map_h5)?;
    }
    let stored_u: Vec<u32> = counts
        .parity
        .iter()
        .zip(counts.unique.iter())
        .map(|(p, u)| p.checked_sub(*u).ok_or(Error::Overflow))
        .collect::<Result<Vec<_>>>()?;

    if unsigned {
        write_rd_array_u32(file, &p_name, &counts.parity)?;
        write_rd_array_u32(file, &u_name, &stored_u)?;
    } else {
        let p16: Vec<u16> = counts
            .parity
            .iter()
            .map(|&v| u16::try_from(v).map_err(|_| Error::Overflow))
            .collect::<Result<_>>()?;
        let u16s: Vec<u16> = stored_u
            .iter()
            .map(|&v| u16::try_from(v).map_err(|_| Error::Overflow))
            .collect::<Result<_>>()?;
        write_rd_array_u16(file, &p_name, &p16)?;
        write_rd_array_u16(file, &u_name, &u16s)?;
    }
    Ok(())
}

/// Persist raw histograms for RD contigs already selected by the GC/region filter.
/// Publish only after all requested sizes and both channels have been written.
///
/// # Errors
/// Rejects invalid bin sizes, chromosome names, symlinks and malformed or
/// missing RD inputs. Filesystem and HDF5 failures are reported as I/O errors.
pub fn write_windows(root: &Path, chroms: &[&str], sizes: &[i64]) -> Result<()> {
    ensure_supported_root(root)?;
    for &size in sizes {
        crate::windows::ratio(size)?;
    }
    if chroms.is_empty() || sizes.is_empty() {
        return Ok(());
    }
    publish_staging_update(root, |file, _| {
        for &chrom in chroms {
            if chrom.is_empty() || chrom.contains(['/', '\0']) {
                return Err(Error::InvalidInput("invalid RD chromosome name".into()));
            }
            let counts = read_stored_counts(file, chrom)?;
            if counts.parity.is_empty() {
                return Err(Error::Format(format!("empty RD signal for {chrom}")));
            }
            for &size in sizes {
                let (p, u) = crate::windows::aggregate(&counts, size)?;
                for (channel, values) in [("p", p), ("u", u)] {
                    let name = format!("his_rd_{channel}_{chrom}_{size}");
                    unlink_if_dataset(file, &name)?;
                    file.new_dataset::<f64>()
                        .shape(values.len())
                        .chunk(values.len().min(8192))
                        .deflate(9)
                        .create(name.as_str())
                        .map_err(map_h5)?
                        .write_raw(&values)
                        .map_err(map_h5)?;
                }
            }
        }
        Ok(())
    })
}

fn read_stored_counts(file: &File, chrom: &str) -> Result<Counts> {
    let p_name = format!("{chrom}_rd_p");
    let u_name = format!("{chrom}_rd_u");
    if !file.link_exists(&p_name) || !file.link_exists(&u_name) {
        return Err(Error::Format(format!(
            "missing RD datasets for contig {chrom}"
        )));
    }
    let ds_p = file.dataset(&p_name).map_err(map_h5)?;
    let ds_u = file.dataset(&u_name).map_err(map_h5)?;
    let p_dtype = ds_p.dtype().map_err(map_h5)?;
    let u_dtype = ds_u.dtype().map_err(map_h5)?;
    let p_u32 = rd_dtype_is_u32(&p_dtype)?;
    let u_u32 = rd_dtype_is_u32(&u_dtype)?;
    if p_u32 != u_u32 {
        return Err(Error::Format(format!(
            "RD parity/unique dtype mismatch for {chrom}"
        )));
    }
    let parity = if p_u32 {
        let p: ndarray::Array1<u32> = ds_p.read().map_err(map_h5)?;
        p.to_vec()
    } else {
        let p: ndarray::Array1<u16> = ds_p.read().map_err(map_h5)?;
        p.iter().map(|&v| u32::from(v)).collect()
    };
    let stored_u = if u_u32 {
        let u: ndarray::Array1<u32> = ds_u.read().map_err(map_h5)?;
        u.to_vec()
    } else {
        let u: ndarray::Array1<u16> = ds_u.read().map_err(map_h5)?;
        u.iter().map(|&v| u32::from(v)).collect()
    };
    if parity.len() != stored_u.len() {
        return Err(Error::Format(format!(
            "RD parity/unique length mismatch for {chrom}"
        )));
    }
    let unique: Vec<u32> = parity
        .iter()
        .zip(stored_u.iter())
        .map(|(p, u)| p.checked_sub(*u).ok_or(Error::Overflow))
        .collect::<Result<Vec<_>>>()?;
    Ok(Counts { parity, unique })
}

fn verify_rd_invariants(file: &File, rd_names: &[String], chr_len: &[String]) -> Result<()> {
    for (idx, name) in rd_names.iter().enumerate() {
        let length: u64 = chr_len[idx * 2 + 1]
            .parse()
            .map_err(|_| Error::Format(format!("chr_len length not numeric for {name}")))?;
        let expected_bins = usize::try_from((length / 100) + 1).map_err(|_| Error::Overflow)?;
        let counts = read_stored_counts(file, name)?;
        if counts.parity.len() != expected_bins || counts.unique.len() != expected_bins {
            return Err(Error::Format(format!(
                "stored RD bin count mismatch for {name}"
            )));
        }
        for (p, u) in counts.parity.iter().zip(counts.unique.iter()) {
            if u > p {
                return Err(Error::Format(format!(
                    "stored unique exceeds parity for {name}"
                )));
            }
        }
    }
    validate_histogram_dataset(file)?;
    Ok(())
}

fn reject_orphan_rd_data(file: &File) -> Result<()> {
    if read_fixed_ascii_column(file, "chr_len")?.is_some() {
        return Err(Error::Format(
            "chr_len present without rd_chromosomes".into(),
        ));
    }
    if file.link_exists("read_frg_len") {
        return Err(Error::Format(
            "read_frg_len present without rd_chromosomes".into(),
        ));
    }
    for name in file.member_names().map_err(map_h5)? {
        if name.ends_with("_rd_p") || name.ends_with("_rd_u") {
            return Err(Error::Format(format!(
                "RD dataset {name} present without rd_chromosomes"
            )));
        }
    }
    Ok(())
}

fn validate_histogram_dataset(file: &File) -> Result<()> {
    if !file.link_exists("read_frg_len") {
        return Err(Error::Format("read_frg_len missing".into()));
    }
    let ds = file.dataset("read_frg_len").map_err(map_h5)?;
    let dtype = ds.dtype().map_err(map_h5)?;
    if !dtype.is::<f64>() {
        return Err(Error::Format("read_frg_len must be float64".into()));
    }
    let shape = ds.shape();
    if shape != [HIST_REF_LEN_MAX, HIST_TLEN_MAX] {
        return Err(Error::Format("read_frg_len shape mismatch".into()));
    }
    Ok(())
}

fn validate_published(path: &Path, header: &Header, allow_reference: bool) -> Result<()> {
    let file = File::open(path).map_err(map_h5)?;
    verify_root_attrs(&file)?;
    check_existing(path, header, allow_reference)?;
    Ok(())
}

fn verify_root_attrs(file: &File) -> Result<()> {
    let names = file.attr_names().map_err(map_h5)?;
    if !names.iter().any(|name| name == "Version") {
        return Err(Error::Format("Version attribute missing".into()));
    }
    if !names.iter().any(|name| name == "Date") {
        return Err(Error::Format("Date attribute missing".into()));
    }
    let version = file
        .attr("Version")
        .map_err(map_h5)?
        .read_scalar::<VarLenUnicode>()
        .map_err(map_h5)?;
    if version.as_str() != VERSION {
        return Err(Error::Format("Version attribute mismatch".into()));
    }
    let date = file
        .attr("Date")
        .map_err(map_h5)?
        .read_scalar::<VarLenUnicode>()
        .map_err(map_h5)?;
    if !date_format_ok(date.as_str()) {
        return Err(Error::Format("Date attribute format mismatch".into()));
    }
    Ok(())
}

/// Version/Date on a path we already reserved with `File::create_excl` (staging).
fn write_creation_meta_reserved(path: &Path) -> Result<()> {
    let file = File::open_rw(path).map_err(map_h5)?;
    write_version_date_attrs(&file)?;
    file.flush().map_err(map_h5)?;
    Ok(())
}

/// Empty HDF5 shell for a new error-path root; must not clobber an existing file.
fn write_creation_meta_new(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(Error::Io)?;
    }
    let file = File::create_excl(path).map_err(map_h5)?;
    write_version_date_attrs(&file)?;
    file.flush().map_err(map_h5)?;
    Ok(())
}

fn write_version_date_attrs(file: &File) -> Result<()> {
    let version = VarLenUnicode::from_str(VERSION).map_err(|_| Error::Format("Version".into()))?;
    let names = file.attr_names().map_err(map_h5)?;
    if names.iter().any(|name| name == "Version") {
        file.attr("Version")
            .map_err(map_h5)?
            .write_scalar(&version)
            .map_err(map_h5)?;
    } else {
        file.new_attr::<VarLenUnicode>()
            .create("Version")
            .map_err(map_h5)?
            .write_scalar(&version)
            .map_err(map_h5)?;
    }
    let date =
        VarLenUnicode::from_str(&now_date_string()).map_err(|_| Error::Format("Date".into()))?;
    if names.iter().any(|name| name == "Date") {
        file.attr("Date")
            .map_err(map_h5)?
            .write_scalar(&date)
            .map_err(map_h5)?;
    } else {
        file.new_attr::<VarLenUnicode>()
            .create("Date")
            .map_err(map_h5)?
            .write_scalar(&date)
            .map_err(map_h5)?;
    }
    Ok(())
}

fn set_bam_attribute(file: &File, bam: &Path) -> Result<()> {
    let text = bam_to_attr_string(bam);
    let value =
        VarLenUnicode::from_str(&text).map_err(|_| Error::Format("BAM attribute".into()))?;
    let names = file.attr_names().map_err(map_h5)?;
    if names.iter().any(|name| name == "BAM") {
        file.attr("BAM")
            .map_err(map_h5)?
            .write_scalar(&value)
            .map_err(map_h5)?;
    } else {
        file.new_attr::<VarLenUnicode>()
            .create("BAM")
            .map_err(map_h5)?
            .write_scalar(&value)
            .map_err(map_h5)?;
    }
    Ok(())
}

fn bam_to_attr_string(bam: &Path) -> String {
    bam.to_string_lossy().into_owned()
}

fn write_histogram(file: &File, hist: &[f64]) -> Result<()> {
    if file.link_exists("read_frg_len") {
        file.unlink("read_frg_len").map_err(map_h5)?;
    }
    if hist.len() != HIST_REF_LEN_MAX * HIST_TLEN_MAX {
        return Err(Error::Format("histogram length contract violated".into()));
    }
    file.new_dataset::<f64>()
        .shape((HIST_REF_LEN_MAX, HIST_TLEN_MAX))
        .chunk(HIST_CHUNK)
        .deflate(9)
        .create("read_frg_len")
        .map_err(map_h5)?
        .write_raw(hist)
        .map_err(map_h5)?;
    Ok(())
}

fn write_rd_chromosomes(file: &File, names: &[String], width: usize) -> Result<()> {
    if file.link_exists("rd_chromosomes") {
        file.unlink("rd_chromosomes").map_err(map_h5)?;
    }
    write_fixed_ascii_1d(file, "rd_chromosomes", names, width)
}

fn write_chr_len(file: &File, pairs_flat: &[String], width: usize) -> Result<()> {
    if file.link_exists("chr_len") {
        file.unlink("chr_len").map_err(map_h5)?;
    }
    write_fixed_ascii_1d(file, "chr_len", pairs_flat, width)
}

const FIXED_ASCII_CAP: usize = 256;

fn validate_fixed_ascii_width(width: usize, name: &str) -> Result<()> {
    if width == 0 || width > FIXED_ASCII_CAP {
        return Err(Error::Format(format!(
            "fixed-ascii width {width} out of supported range 1..={FIXED_ASCII_CAP} for {name}"
        )));
    }
    Ok(())
}

fn validate_fixed_ascii_strings(strings: &[String], width: usize, name: &str) -> Result<()> {
    validate_fixed_ascii_width(width, name)?;
    for s in strings {
        if s.len() > width {
            return Err(Error::Format(format!(
                "string too long for |S{width} in {name}"
            )));
        }
        FixedAscii::<FIXED_ASCII_CAP>::from_ascii(s.as_bytes())
            .map_err(|_| Error::Format(format!("non-ascii string in {name}")))?;
    }
    Ok(())
}

fn write_fixed_ascii_1d(file: &File, name: &str, strings: &[String], width: usize) -> Result<()> {
    validate_fixed_ascii_strings(strings, width, name)?;
    let data: Vec<FixedAscii<FIXED_ASCII_CAP>> = strings
        .iter()
        .map(|s| {
            FixedAscii::from_ascii(s.as_bytes())
                .map_err(|_| Error::Format(format!("string too long for |S{width} in {name}")))
        })
        .collect::<Result<_>>()?;
    let chunk = data.len().max(1);
    file.new_dataset_builder()
        .empty_as(TypeDescriptor::FixedAscii(width))
        .shape([data.len()])
        .chunk([chunk])
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write(&ndarray::Array1::from_vec(data))
        .map_err(map_h5)?;
    Ok(())
}

fn write_rd_array_u16(file: &File, name: &str, data: &[u16]) -> Result<()> {
    let chunk = data.len().max(1);
    file.new_dataset::<u16>()
        .shape((data.len(),))
        .chunk((chunk,))
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write_raw(data)
        .map_err(map_h5)?;
    Ok(())
}

fn write_rd_array_u32(file: &File, name: &str, data: &[u32]) -> Result<()> {
    let chunk = data.len().max(1);
    file.new_dataset::<u32>()
        .shape((data.len(),))
        .chunk((chunk,))
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write_raw(data)
        .map_err(map_h5)?;
    Ok(())
}

pub fn read_fixed_ascii_column(file: &File, name: &str) -> Result<Option<Vec<String>>> {
    if !file.link_exists(name) {
        return Ok(None);
    }
    let ds = file.dataset(name).map_err(map_h5)?;
    let width = fixed_ascii_width(&ds)?;
    let strings = read_fixed_ascii_at(width, &ds)?;
    Ok(Some(strings))
}

fn read_fixed_ascii_at(width: usize, ds: &hdf5::Dataset) -> Result<Vec<String>> {
    validate_fixed_ascii_width(width, &ds.name())?;
    read_fixed_ascii_column_at::<FIXED_ASCII_CAP>(ds)
}

fn read_fixed_ascii_column_at<const N: usize>(ds: &hdf5::Dataset) -> Result<Vec<String>> {
    let data: ndarray::Array1<FixedAscii<N>> = ds.read().map_err(map_h5)?;
    Ok(data
        .iter()
        .map(fixed_ascii_to_string)
        .collect::<Vec<String>>())
}

fn fixed_ascii_width(ds: &hdf5::Dataset) -> Result<usize> {
    match ds
        .dtype()
        .map_err(map_h5)?
        .to_descriptor()
        .map_err(map_h5)?
    {
        TypeDescriptor::FixedAscii(w) => Ok(w),
        other => Err(Error::Format(format!(
            "expected fixed ascii dataset, got {other:?}"
        ))),
    }
}

fn fixed_ascii_to_string<const N: usize>(value: &FixedAscii<N>) -> String {
    let bytes = value.as_bytes();
    let end = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
    String::from_utf8(bytes[..end].to_vec()).unwrap_or_default()
}

fn rd_ascii_width(header: &Header, existing: Option<&Vec<String>>) -> usize {
    let mut width = header.iter().map(|(name, _)| name.len()).max().unwrap_or(1);
    if let Some(names) = existing {
        width = width.max(names.iter().map(String::len).max().unwrap_or(0));
    }
    width
}

fn chr_len_ascii_width(header: &Header) -> Result<usize> {
    let mut width = 1_usize;
    for (name, len) in header {
        width = width.max(name.len());
        width = width.max(len.to_string().len());
    }
    Ok(width)
}

fn staging_path(root: &Path) -> Result<PathBuf> {
    let stem = root
        .file_name()
        .and_then(OsStr::to_str)
        .ok_or_else(|| Error::Format("root path has no file name".into()))?;
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(|_| Error::Io(io::Error::other("system clock before UNIX epoch")))?
        .as_nanos();
    Ok(root.with_file_name(format!("{stem}.stage-{nanos}")))
}

// Coordinate the final check and rename across processes. The parent directory
// is stable even though every successful write replaces the root inode.
#[derive(PartialEq, Eq, Clone, Copy)]
struct Version {
    device: u64,
    inode: u64,
    seconds: i64,
    nanos: i64,
}

fn version(root: &Path) -> Result<Option<Version>> {
    match fs::symlink_metadata(root) {
        Ok(m) => Ok(Some(Version {
            device: m.dev(),
            inode: m.ino(),
            seconds: m.ctime(),
            nanos: m.ctime_nsec(),
        })),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(Error::Io(e)),
    }
}

fn atomic_replace(staging: &Path, root: &Path, original: Option<Version>) -> Result<()> {
    let dir = root
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let lock = fs::File::open(dir).map_err(Error::Io)?;
    lock.lock().map_err(Error::Io)?;
    if version(root)? != original {
        return Err(Error::InvalidInput("root changed during update".into()));
    }
    fs::rename(staging, root).map_err(Error::Io)
}

fn now_date_string() -> String {
    Local::now().format("%Y-%m-%d %H:%M").to_string()
}

fn date_format_ok(value: &str) -> bool {
    NaiveDateTime::parse_from_str(value, "%Y-%m-%d %H:%M").is_ok()
}

fn ensure_supported_root(root: &Path) -> Result<()> {
    if root.is_symlink() {
        return Err(Error::InvalidInput("root must not be a symlink".into()));
    }
    Ok(())
}

fn reserve_staging_path(root: &Path) -> Result<PathBuf> {
    let staging = staging_path(root)?;
    if let Some(parent) = staging.parent() {
        fs::create_dir_all(parent).map_err(Error::Io)?;
    }
    let _reserved = File::create_excl(&staging).map_err(map_h5)?;
    Ok(staging)
}

/// Copy `root` to a reserved staging file, apply `update`, then atomically publish.
fn publish_staging_update<T>(
    root: &Path,
    update: impl FnOnce(&File, &Path) -> Result<T>,
) -> Result<T> {
    stage_if_changed(root, |file, path| update(file, path).map(|v| (v, true)))
}

fn stage_if_changed<T>(
    root: &Path,
    update: impl FnOnce(&File, &Path) -> Result<(T, bool)>,
) -> Result<T> {
    ensure_supported_root(root)?;
    let original = version(root)?;
    let staging = reserve_staging_path(root)?;
    let result = (|| {
        fs::copy(root, &staging).map_err(Error::Io)?;
        let file = File::open_rw(&staging).map_err(map_h5)?;
        let (value, changed) = update(&file, &staging)?;
        file.flush().map_err(map_h5)?;
        file.close().map_err(map_h5)?;
        if changed {
            atomic_replace(&staging, root, original)?;
        } else {
            fs::remove_file(&staging).map_err(Error::Io)?;
        }
        Ok(value)
    })();
    if result.is_err() {
        let _ = fs::remove_file(&staging);
    }
    result
}

/// Remove an existing HDF5 link only when it is a dataset.
fn unlink_if_dataset(file: &File, name: &str) -> Result<()> {
    if file.link_exists(name) {
        file.dataset(name).map_err(map_h5)?;
        file.unlink(name).map_err(map_h5)?;
    }
    Ok(())
}

fn rd_dtype_is_u32(dtype: &hdf5::datatype::Datatype) -> Result<bool> {
    if dtype.is::<u32>() {
        Ok(true)
    } else if dtype.is::<u16>() {
        Ok(false)
    } else {
        Err(Error::Format(
            "RD counter dataset must be uint16 or uint32".into(),
        ))
    }
}

pub(crate) fn map_h5(err: hdf5::Error) -> Error {
    Error::Io(io::Error::other(err))
}

/// Production no-op; tests override via `#[cfg(test)]` below.
#[cfg(not(test))]
pub(crate) fn injected_fault(_step: &str) -> Result<()> {
    Ok(())
}

/// Test-only hook; production `import` calls this at defined commit points.
#[cfg(test)]
pub(crate) fn injected_fault(step: &str) -> Result<()> {
    if step == "after_rd_unlink" && fail_after_rd_unlink_enabled() {
        return Err(crate::Error::InvalidInput(
            "injected store fault at after_rd_unlink".to_string(),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod failpoint {
    use std::cell::Cell;

    thread_local! {
        static FAIL_AFTER_RD_UNLINK: Cell<bool> = const { Cell::new(false) };
    }

    pub(super) fn set(enabled: bool) {
        FAIL_AFTER_RD_UNLINK.with(|flag| flag.set(enabled));
    }

    pub(super) fn enabled() -> bool {
        FAIL_AFTER_RD_UNLINK.with(|flag| flag.get())
    }
}

#[cfg(test)]
fn fail_after_rd_unlink_enabled() -> bool {
    failpoint::enabled()
}

#[cfg(test)]
pub(crate) fn set_fail_after_rd_unlink(enabled: bool) {
    failpoint::set(enabled);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::{self, Header as BamHeader};
    use crate::rd::{Counts, HIST_REF_LEN_MAX, HIST_TLEN_MAX};
    use hdf5::filters::Filter;
    use hdf5::types::{FixedAscii, VarLenUnicode};
    use hdf5::{File, Result as H5Result};
    use ndarray::{Array1, Array2};
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::str::FromStr;

    const VERSION: &str = "1.3.2";
    const TOY_BINS: usize = 11;
    const HIST_ROWS: usize = HIST_REF_LEN_MAX;
    const HIST_COLS: usize = HIST_TLEN_MAX;

    const A_PARITY_U16: [u16; TOY_BINS] = [65535, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    const A_RD_U_U16: [u16; TOY_BINS] = [0; TOY_BINS];
    const AB_PARITY_U32: [u32; TOY_BINS] = [65536, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    const AB_RD_U_U32: [u32; TOY_BINS] = [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    const MT_RD: [u32; 3] = [1, 0, 0];
    const INJECTED_FAULT_AFTER_RD_UNLINK: &str = "injected store fault at after_rd_unlink";

    // Expected histogram cells for the synthetic edge fixture.
    const EDGE_PARITY: [u16; 18] = [1, 1, 1, 2, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1, 0];
    const EDGE_NON_UNIQUE: [u16; 18] = [1, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    const EDGE_HIST_NONZERO: [(usize, usize); 10] = [
        (20, 100),
        (24, 101),
        (24, 102),
        (16, 103),
        (16, 104),
        (20, 105),
        (20, 106),
        (20, 107),
        (20, 4999),
        (299, 108),
    ];

    use crate::test_support::{cases_dir, unique_scratch};

    #[test]
    fn combined_partition_locks_original_and_discards_unpublished_steps() {
        let scratch = unique_scratch("partition-lock");
        let root = copy_fixture("A.pytor", "root.pytor", &scratch);
        let before = fs::read(&root).unwrap();
        let chain = analysis::PartitionChain::begin(&root).unwrap().unwrap();
        reference::set_reference_genome(chain.path(), "hg38").unwrap();
        assert!(fs::File::open(&root).unwrap().try_lock_shared().is_err());
        assert_eq!(fs::read(&root).unwrap(), before);
        drop(chain);
        assert_eq!(fs::read(&root).unwrap(), before);
        fs::File::open(&root).unwrap().try_lock_shared().unwrap();
    }

    #[test]
    fn concurrent_update_never_replaces_a_newer_root() {
        let scratch = unique_scratch("conflict");
        let root = copy_fixture("A.pytor", "root.pytor", &scratch);
        let update = publish_staging_update(&root, |_, _| {
            reference::set_reference_genome(&root, "hg38")?;
            Ok(())
        });
        assert!(update.is_err());
        let file = File::open(root).unwrap();
        assert!(file.link_exists("reference_genome"));
    }

    fn cases_a_pytor_bytes() -> Vec<u8> {
        read_bytes(&cases_dir().join("A.pytor"))
    }

    fn assert_cases_a_pytor_unchanged(before: &[u8]) {
        assert_eq!(
            cases_a_pytor_bytes(),
            before,
            "tests/fixtures/A.pytor must stay read-only"
        );
    }

    fn edge_pytor_fixture() -> PathBuf {
        cases_dir().join("edge.pytor")
    }

    fn read_bytes(path: &Path) -> Vec<u8> {
        fs::read(path).expect("read file bytes")
    }

    fn assert_bytes_unchanged(path: &Path, before: &[u8]) {
        assert_eq!(
            read_bytes(path),
            before,
            "on-disk bytes must be preserved: {}",
            path.display()
        );
    }

    fn copy_fixture(name: &str, dest_name: &str, scratch: &Path) -> PathBuf {
        let src = cases_dir().join(name);
        assert!(src.is_file(), "missing fixture {name} under tests/fixtures");
        let dest = scratch.join(dest_name);
        assert!(
            !dest.exists(),
            "scratch destination must be fresh: {}",
            dest.display()
        );
        fs::copy(&src, &dest).expect("copy fixture into scratch");
        dest
    }

    fn copy_edge_pytor(dest_name: &str, scratch: &Path) -> PathBuf {
        let src = edge_pytor_fixture();
        let dest = scratch.join(dest_name);
        assert!(
            !dest.exists(),
            "scratch edge copy must be fresh: {}",
            dest.display()
        );
        fs::copy(&src, &dest).expect("copy Python edge.pytor into scratch");
        dest
    }

    fn fixed_ascii_string<const N: usize>(value: &FixedAscii<N>) -> String {
        let bytes = value.as_bytes();
        let end = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
        String::from_utf8(bytes[..end].to_vec()).expect("utf8 fixed ascii from pytor")
    }

    fn assert_gzip9(dataset: &hdf5::Dataset) {
        assert!(
            dataset
                .filters()
                .iter()
                .any(|f| matches!(*f, Filter::Deflate(9))),
            "expected gzip level 9 on dataset {}",
            dataset.name()
        );
    }

    fn date_attr_ok(value: &str) -> bool {
        let Some((day, time)) = value.split_once(' ') else {
            return false;
        };
        day.len() == 10
            && time.len() == 5
            && day.as_bytes().get(4) == Some(&b'-')
            && day.as_bytes().get(7) == Some(&b'-')
            && time.as_bytes().get(2) == Some(&b':')
    }

    fn is_empty_hdf5(path: &Path) -> bool {
        let file = File::open(path).expect("open HDF5 for empty check");
        file.member_names()
            .map(|names| names.is_empty())
            .expect("list HDF5 members")
    }

    fn assert_rejects_import_preserving(bam: &Path, root: &Path, before: &[u8]) {
        assert!(
            import(bam, root, 8).is_err(),
            "import must fail for unsupported input (workers=8)"
        );
        assert_bytes_unchanged(root, before);
        assert!(
            import(bam, root, 1).is_err(),
            "import must fail for unsupported input (workers=1)"
        );
        assert_bytes_unchanged(root, before);
    }

    const RECOGNIZED_GENOME_REJECT: &str = "recognized reference genome in BAM header";
    const REFERENCE_GENOME_REJECT: &str = "reference_genome present in existing root";

    fn assert_genome_rejection(bam: &Path, root: &Path, expected: &str) {
        let before = root.exists().then(|| read_bytes(root));
        for workers in [1, 8] {
            let err = import(bam, root, workers).expect_err("unsupported genome must be rejected");
            assert!(
                matches!(err, Error::InvalidInput(ref msg) if msg == expected),
                "expected {expected} with {workers} workers, got {err:?}"
            );
            if let Some(bytes) = &before {
                assert_bytes_unchanged(root, bytes);
            } else {
                assert!(!root.exists(), "rejected import created a file");
            }
        }
    }

    fn assert_stack_a(path: &Path, bam: &Path) -> H5Result<()> {
        let file = File::open(path)?;
        let version = file.attr("Version")?.read_scalar::<VarLenUnicode>()?;
        assert_eq!(version.as_str(), VERSION);
        let stored_bam = file.attr("BAM")?.read_scalar::<VarLenUnicode>()?;
        assert_eq!(stored_bam.as_str(), bam.to_string_lossy());
        let date = file.attr("Date")?.read_scalar::<VarLenUnicode>()?;
        assert!(
            date_attr_ok(date.as_str()),
            "Date attr must be %Y-%m-%d %H:%M, got {:?}",
            date.as_str()
        );

        let rd_names: Array1<FixedAscii<3>> = file.dataset("rd_chromosomes")?.read()?;
        assert_gzip9(&file.dataset("rd_chromosomes")?);
        assert_eq!(rd_names.len(), 1);
        assert_eq!(fixed_ascii_string(&rd_names[0]), "toy");

        let chr_len: Array1<FixedAscii<4>> = file.dataset("chr_len")?.read()?;
        assert_gzip9(&file.dataset("chr_len")?);
        assert_eq!(chr_len.len(), 2);
        assert_eq!(fixed_ascii_string(&chr_len[0]), "toy");
        assert_eq!(fixed_ascii_string(&chr_len[1]), "1000");

        let ds_p = file.dataset("toy_rd_p")?;
        let ds_u = file.dataset("toy_rd_u")?;
        assert!(
            ds_p.dtype().expect("dtype").is::<u16>(),
            "toy_rd_p must stay uint16"
        );
        assert!(
            ds_u.dtype().expect("dtype").is::<u16>(),
            "toy_rd_u must stay uint16"
        );
        assert_gzip9(&ds_p);
        assert_gzip9(&ds_u);
        let parity: Array1<u16> = ds_p.read()?;
        let rd_u: Array1<u16> = ds_u.read()?;
        assert_eq!(parity.as_slice().unwrap(), &A_PARITY_U16);
        assert_eq!(rd_u.as_slice().unwrap(), &A_RD_U_U16);

        let hist: Array2<f64> = file.dataset("read_frg_len")?.read()?;
        assert_gzip9(&file.dataset("read_frg_len")?);
        assert_eq!(hist.shape(), &[HIST_ROWS, HIST_COLS]);
        assert_eq!(hist[[20, 200]], 65535.0);
        let nonzero = hist.iter().filter(|&&v| v != 0.0).count();
        assert_eq!(nonzero, 1, "A histogram has a single populated cell");
        Ok(())
    }

    fn assert_stack_ab(path: &Path) -> H5Result<()> {
        let file = File::open(path)?;
        let ds_p = file.dataset("toy_rd_p")?;
        let ds_u = file.dataset("toy_rd_u")?;
        assert!(
            ds_p.dtype().expect("dtype").is::<u32>(),
            "toy_rd_p must widen to uint32"
        );
        assert!(
            ds_u.dtype().expect("dtype").is::<u32>(),
            "toy_rd_u must widen to uint32"
        );
        assert_gzip9(&ds_p);
        assert_gzip9(&ds_u);
        let parity: Array1<u32> = ds_p.read()?;
        let rd_u: Array1<u32> = ds_u.read()?;
        assert_eq!(parity.as_slice().unwrap(), &AB_PARITY_U32);
        assert_eq!(rd_u.as_slice().unwrap(), &AB_RD_U_U32);

        let hist: Array2<f64> = file.dataset("read_frg_len")?.read()?;
        assert_eq!(hist[[20, 300]], 1.0);
        let nonzero = hist.iter().filter(|&&v| v != 0.0).count();
        assert_eq!(nonzero, 1, "A+B histogram replaces prior counts");
        Ok(())
    }

    fn assert_stack_ab0_hist_zero(path: &Path) -> H5Result<()> {
        let file = File::open(path)?;
        let hist: Array2<f64> = file.dataset("read_frg_len")?.read()?;
        assert!(
            hist.iter().all(|&v| v == 0.0),
            "A+B0 must zero the replaced histogram"
        );
        Ok(())
    }

    fn add_sentinel(path: &Path) -> H5Result<()> {
        let file = File::open_rw(path)?;
        assert!(
            file.dataset("sentinel").is_err(),
            "sentinel must not exist on fresh stack A"
        );
        let data = Array1::from_vec(vec![42_i64]);
        let ds = file
            .new_dataset::<i64>()
            .shape((1,))
            .chunk((1,))
            .deflate(9)
            .create("sentinel")?;
        ds.write(&data)?;
        assert_gzip9(&ds);
        let note = VarLenUnicode::from_str("keep").expect("sentinel note literal");
        file.dataset("sentinel")?
            .new_attr::<VarLenUnicode>()
            .create("note")?
            .write_scalar(&note)?;
        file.flush()?;
        Ok(())
    }

    fn assert_sentinel(path: &Path) -> H5Result<()> {
        let file = File::open(path)?;
        let values: Array1<i64> = file.dataset("sentinel")?.read()?;
        assert_gzip9(&file.dataset("sentinel")?);
        assert_eq!(values.as_slice().unwrap(), &[42]);
        let note = file
            .dataset("sentinel")?
            .attr("note")?
            .read_scalar::<VarLenUnicode>()?;
        assert_eq!(note.as_str(), "keep");
        Ok(())
    }

    fn remove_rd_chromosomes_only(path: &Path) -> H5Result<()> {
        let file = File::open_rw(path)?;
        if file.link_exists("rd_chromosomes") {
            file.unlink("rd_chromosomes")?;
        }
        file.flush()?;
        Ok(())
    }

    fn replace_histogram_with_u16_gzip9(path: &Path) -> H5Result<()> {
        let file = File::open_rw(path)?;
        if file.link_exists("read_frg_len") {
            file.unlink("read_frg_len")?;
        }
        let zeros = Array2::<u16>::zeros((HIST_ROWS, HIST_COLS));
        file.new_dataset::<u16>()
            .shape((HIST_ROWS, HIST_COLS))
            .chunk(HIST_CHUNK)
            .deflate(9)
            .create("read_frg_len")?
            .write(&zeros)?;
        file.flush()?;
        Ok(())
    }

    fn install_reference_genome(path: &Path, genome_id: &str) -> H5Result<()> {
        let file = File::open_rw(path)?;
        let _ = file.unlink("reference_genome");
        let label = FixedAscii::<8>::from_ascii(genome_id.as_bytes())
            .expect("reference_genome label fits FixedAscii<8>");
        let data = Array1::from_elem(1, label);
        let ds = file
            .new_dataset::<FixedAscii<8>>()
            .shape((1,))
            .chunk((1,))
            .deflate(9)
            .create("reference_genome")?;
        ds.write(&data)?;
        file.flush()?;
        Ok(())
    }

    fn assert_stack_edge(path: &Path) -> H5Result<()> {
        let file = File::open(path)?;
        let rd_names: Array1<FixedAscii<5>> = file.dataset("rd_chromosomes")?.read()?;
        assert_gzip9(&file.dataset("rd_chromosomes")?);
        assert_eq!(fixed_ascii_string(&rd_names[0]), "edge");
        assert_eq!(fixed_ascii_string(&rd_names[1]), "empty");

        let chr_len: Array1<FixedAscii<5>> = file.dataset("chr_len")?.read()?;
        assert_gzip9(&file.dataset("chr_len")?);
        let lengths: Vec<String> = chr_len.iter().map(fixed_ascii_string).collect();
        assert_eq!(
            lengths,
            vec!["edge", "1701", "empty", "200"],
            "chr_len pairs"
        );

        for (name, values) in [
            ("edge_rd_p", &EDGE_PARITY[..]),
            ("edge_rd_u", &EDGE_NON_UNIQUE[..]),
            ("empty_rd_p", &[0_u16, 0, 0][..]),
            ("empty_rd_u", &[0_u16, 0, 0][..]),
        ] {
            let ds = file.dataset(name)?;
            assert!(
                ds.dtype().expect("dtype").is::<u16>(),
                "{name} must be uint16"
            );
            assert_gzip9(&ds);
            let data: Array1<u16> = ds.read()?;
            assert_eq!(data.as_slice().unwrap(), values);
        }

        let hist_ds = file.dataset("read_frg_len")?;
        assert_gzip9(&hist_ds);
        let hist: Array2<f64> = hist_ds.read()?;
        assert_eq!(hist.shape(), &[HIST_ROWS, HIST_COLS]);
        for &(row, col) in &EDGE_HIST_NONZERO {
            assert_eq!(hist[[row, col]], 1.0, "hist cell [{row}, {col}]");
        }
        let nonzero = hist.iter().filter(|&&v| v != 0.0).count();
        assert_eq!(nonzero, EDGE_HIST_NONZERO.len());
        Ok(())
    }

    fn permute_edge_contigs(path: &Path) -> H5Result<()> {
        let file = File::open_rw(path)?;
        let swapped_names = Array1::from(vec![
            FixedAscii::<5>::from_ascii(b"empty").unwrap(),
            FixedAscii::<5>::from_ascii(b"edge").unwrap(),
        ]);
        file.dataset("rd_chromosomes")?.write(&swapped_names)?;
        let swapped_len = Array1::from(vec![
            FixedAscii::<5>::from_ascii(b"empty").unwrap(),
            FixedAscii::<5>::from_ascii(b"200").unwrap(),
            FixedAscii::<5>::from_ascii(b"edge").unwrap(),
            FixedAscii::<5>::from_ascii(b"1701").unwrap(),
        ]);
        file.dataset("chr_len")?.write(&swapped_len)?;
        file.flush()?;
        Ok(())
    }

    fn mismatch_edge_contig_length(path: &Path) -> H5Result<()> {
        let file = File::open_rw(path)?;
        let bad_len = Array1::from(vec![
            FixedAscii::<5>::from_ascii(b"edge").unwrap(),
            FixedAscii::<5>::from_ascii(b"1702").unwrap(),
            FixedAscii::<5>::from_ascii(b"empty").unwrap(),
            FixedAscii::<5>::from_ascii(b"200").unwrap(),
        ]);
        file.dataset("chr_len")?.write(&bad_len)?;
        file.flush()?;
        Ok(())
    }

    fn snp_pseudonym_contig_name(path: &Path) -> H5Result<()> {
        let file = File::open_rw(path)?;
        file.unlink("rd_chromosomes")?;
        file.unlink("chr_len")?;
        let alias = Array1::from(vec![FixedAscii::<6>::from_ascii(b"chrToy").unwrap()]);
        file.new_dataset::<FixedAscii<6>>()
            .shape((1,))
            .chunk((1,))
            .deflate(9)
            .create("rd_chromosomes")?
            .write(&alias)?;
        let chr_len = Array1::from(vec![
            FixedAscii::<6>::from_ascii(b"chrToy").unwrap(),
            FixedAscii::<6>::from_ascii(b"1000").unwrap(),
        ]);
        file.new_dataset::<FixedAscii<6>>()
            .shape((2,))
            .chunk((2,))
            .deflate(9)
            .create("chr_len")?
            .write(&chr_len)?;
        file.unlink("toy_rd_p")?;
        file.unlink("toy_rd_u")?;
        let zeros = Array1::from(vec![0_u16; TOY_BINS]);
        file.new_dataset::<u16>()
            .shape((TOY_BINS,))
            .chunk((TOY_BINS,))
            .deflate(9)
            .create("chrToy_rd_p")?
            .write(&zeros)?;
        file.new_dataset::<u16>()
            .shape((TOY_BINS,))
            .chunk((TOY_BINS,))
            .deflate(9)
            .create("chrToy_rd_u")?
            .write(&zeros)?;
        file.flush()?;
        Ok(())
    }

    fn set_toy_parity_max_u32(path: &Path) -> H5Result<()> {
        let file = File::open_rw(path)?;
        file.unlink("toy_rd_p")?;
        file.unlink("toy_rd_u")?;
        let maxed = Array1::from(vec![u32::MAX; TOY_BINS]);
        let rd_u = Array1::from(vec![0_u32; TOY_BINS]);
        file.new_dataset::<u32>()
            .shape((TOY_BINS,))
            .chunk((TOY_BINS,))
            .deflate(9)
            .create("toy_rd_p")?
            .write(&maxed)?;
        file.new_dataset::<u32>()
            .shape((TOY_BINS,))
            .chunk((TOY_BINS,))
            .deflate(9)
            .create("toy_rd_u")?
            .write(&rd_u)?;
        file.flush()?;
        Ok(())
    }

    fn header_for(path: &Path) -> BamHeader {
        bam::inspect(path).expect("inspect BAM for preflight")
    }

    #[test]
    fn reject_before_write_partial_hg19_bam_does_not_create_root() {
        let scratch = unique_scratch("reject-partial-new");
        let bam = cases_dir().join("partial_hg19.bam");
        let root = scratch.join("new.pytor");
        assert!(!root.exists());
        assert_genome_rejection(&bam, &root, RECOGNIZED_GENOME_REJECT);
    }

    #[test]
    fn reject_before_write_partial_hg19_without_bai_does_not_create_root() {
        let scratch = unique_scratch("reject-partial-no-bai-new");
        let bam = copy_fixture("partial_hg19.bam", "partial_no_bai.bam", &scratch);
        assert!(
            !scratch.join("partial_no_bai.bam.bai").exists(),
            "partial_hg19 without BAI must not carry a sidecar index"
        );
        let root = scratch.join("new.pytor");
        assert!(!root.exists());
        assert_genome_rejection(&bam, &root, RECOGNIZED_GENOME_REJECT);
    }

    #[test]
    fn reject_before_write_partial_hg19_on_existing_a_preserves_bytes() {
        let scratch = unique_scratch("reject-partial-existing");
        let root = copy_fixture("A.pytor", "a.pytor", &scratch);
        let before = read_bytes(&root);
        let bam = cases_dir().join("partial_hg19.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn reject_before_write_partial_hg19_without_bai_preserves_bytes() {
        let scratch = unique_scratch("reject-partial-no-bai-existing");
        let root = copy_fixture("A.pytor", "a.pytor", &scratch);
        let bam = copy_fixture("partial_hg19.bam", "partial_no_bai.bam", &scratch);
        assert!(
            !scratch.join("partial_no_bai.bam.bai").exists(),
            "partial_hg19 without BAI must not carry a sidecar index"
        );
        assert_genome_rejection(&bam, &root, RECOGNIZED_GENOME_REJECT);
    }

    #[test]
    fn reject_before_write_reference_genome_with_no_index_bam_preserves_bytes() {
        let scratch = unique_scratch("reject-ref-genome-no-bai");
        let root = copy_fixture("A.pytor", "with-rg.pytor", &scratch);
        install_reference_genome(&root, "hg19").expect("install reference_genome control");
        let bam = copy_fixture("no_index.bam", "no_index_copy.bam", &scratch);
        assert!(
            !scratch.join("no_index_copy.bam.bai").exists(),
            "no_index BAM fixture must lack a BAI sidecar"
        );
        assert_genome_rejection(&bam, &root, REFERENCE_GENOME_REJECT);
    }

    #[test]
    fn reject_before_write_reference_genome_only_in_root_preserves_bytes() {
        let scratch = unique_scratch("reject-ref-genome");
        let root = copy_fixture("A.pytor", "with-rg.pytor", &scratch);
        install_reference_genome(&root, "hg19").expect("install reference_genome control");
        let before = read_bytes(&root);
        let bam = cases_dir().join("seed.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
        let header = header_for(&bam);
        assert!(preflight(&root, &header).is_err());
    }

    #[test]
    fn reject_before_write_permuted_contigs_preserves_bytes() {
        let scratch = unique_scratch("reject-permutation");
        let root = copy_edge_pytor("edge.pytor", &scratch);
        assert_stack_edge(&root).expect("valid Python edge root before mutation");
        permute_edge_contigs(&root).expect("permute contig order");
        let before = read_bytes(&root);
        let bam = cases_dir().join("edge.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn reject_before_write_length_mismatch_preserves_bytes() {
        let scratch = unique_scratch("reject-length");
        let root = copy_edge_pytor("edge.pytor", &scratch);
        assert_stack_edge(&root).expect("valid Python edge root before mutation");
        mismatch_edge_contig_length(&root).expect("change chr_len");
        let before = read_bytes(&root);
        let bam = cases_dir().join("edge.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn reject_before_write_snp_pseudonym_without_mapping_preserves_bytes() {
        let scratch = unique_scratch("reject-snp-alias");
        let root = copy_fixture("A.pytor", "alias.pytor", &scratch);
        snp_pseudonym_contig_name(&root).expect("rename toy to chrToy without SNP mapping");
        let before = read_bytes(&root);
        let bam = cases_dir().join("A.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn reject_before_write_corrupt_root_preserves_bytes() {
        let scratch = unique_scratch("reject-corrupt");
        let root = scratch.join("corrupt.pytor");
        fs::write(&root, b"not-hdf5").expect("write corrupt bytes");
        let before = read_bytes(&root);
        let bam = cases_dir().join("A.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn reject_before_write_merge_overflow_preserves_bytes() {
        let scratch = unique_scratch("reject-overflow");
        let root = copy_fixture("A.pytor", "maxed.pytor", &scratch);
        set_toy_parity_max_u32(&root).expect("saturate toy_rd_p");
        let before = read_bytes(&root);
        let bam = cases_dir().join("B.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn reject_before_write_missing_rd_chromosomes_preserves_bytes() {
        let scratch = unique_scratch("reject-no-rd-chromosomes");
        let root = copy_fixture("A.pytor", "no-rd-chrom.pytor", &scratch);
        remove_rd_chromosomes_only(&root).expect("unlink rd_chromosomes only");
        let file = File::open(&root).expect("reopen mutated A copy");
        assert!(!file.link_exists("rd_chromosomes"));
        assert!(file.link_exists("toy_rd_p"));
        assert!(file.link_exists("toy_rd_u"));
        let before = read_bytes(&root);
        let bam = cases_dir().join("B.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn reject_before_write_integer_read_frg_len_preserves_bytes() {
        let scratch = unique_scratch("reject-u16-histogram");
        let root = copy_fixture("A.pytor", "u16-histogram.pytor", &scratch);
        replace_histogram_with_u16_gzip9(&root).expect("install gzip9 uint16 read_frg_len");
        let file = File::open(&root).expect("reopen mutated A copy");
        let ds = file.dataset("read_frg_len").expect("read_frg_len");
        assert!(ds.dtype().expect("dtype").is::<u16>());
        assert_gzip9(&ds);
        let before = read_bytes(&root);
        let bam = cases_dir().join("B.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn fixed_ascii_wide_width_round_trip_preserves_disk_type() {
        const WIDTH: usize = 18;
        let scratch = unique_scratch("fixed-ascii-wide");
        let path = scratch.join("wide_ascii.pytor");
        let strings = vec!["abcdefghijklmnopqr".to_string(), "nc_000001.11".to_string()];
        {
            let file = File::create(&path).expect("create scratch HDF5");
            write_fixed_ascii_1d(&file, "wide_col", &strings, WIDTH)
                .expect("write wide fixed-ascii column");
            file.flush().expect("flush wide ascii");
        }
        let file = File::open(&path).expect("reopen wide ascii");
        let ds = file.dataset("wide_col").expect("wide_col dataset");
        assert_eq!(
            fixed_ascii_width(&ds).expect("dtype descriptor"),
            WIDTH,
            "on-disk fixed-ascii width must match writer width"
        );
        let roundtrip = read_fixed_ascii_column(&file, "wide_col")
            .expect("read wide column")
            .expect("wide_col must exist");
        assert_eq!(roundtrip, strings);
    }

    #[test]
    fn failed_replace_after_dataset_unlink_preserves_original_bytes() {
        let scratch = unique_scratch("failed-replace");
        let root = copy_fixture("A.pytor", "staging.pytor", &scratch);
        let before = read_bytes(&root);
        set_fail_after_rd_unlink(true);
        let result = import(&cases_dir().join("B.bam"), &root, 1);
        set_fail_after_rd_unlink(false);
        let err = result.expect_err("injected fault must abort publish");
        assert!(
            matches!(
                err,
                crate::Error::InvalidInput(ref msg) if msg == INJECTED_FAULT_AFTER_RD_UNLINK
            ),
            "unexpected error: {err:?}"
        );
        assert_bytes_unchanged(&root, &before);
    }

    #[test]
    fn merge_overflow_rejects_parity_above_u32_max() {
        let maxed = Counts {
            parity: vec![u32::MAX],
            unique: vec![0],
        };
        let one = Counts {
            parity: vec![1],
            unique: vec![0],
        };
        assert!(merge(&maxed, &one).is_err());
    }

    #[test]
    fn width_and_reset_a_plus_b_promotes_uint32_and_replaces_histogram() {
        let scratch = unique_scratch("width-a-plus-b");
        let root = scratch.join("ab.pytor");
        let a_bam = cases_dir().join("A.bam");
        import(&a_bam, &root, 1).expect("create A");
        import(&cases_dir().join("B.bam"), &root, 1).expect("update with B");
        assert_stack_ab(&root).expect("A+B stack layout");
    }

    #[test]
    fn width_and_reset_a_plus_b0_clears_histogram() {
        let scratch = unique_scratch("width-a-plus-b0");
        let root = scratch.join("ab0.pytor");
        import(&cases_dir().join("A.bam"), &root, 8).expect("create A with 8 workers");
        import(&cases_dir().join("B0.bam"), &root, 8).expect("update with B0");
        assert_stack_ab0_hist_zero(&root).expect("zero histogram");
        let file = File::open(&root).expect("reopen ab0");
        let ds_p = file.dataset("toy_rd_p").expect("toy_rd_p");
        let ds_u = file.dataset("toy_rd_u").expect("toy_rd_u");
        assert!(ds_p.dtype().expect("dtype").is::<u32>());
        assert!(ds_u.dtype().expect("dtype").is::<u32>());
        let parity: Array1<u32> = ds_p.read().expect("read parity");
        let rd_u: Array1<u32> = ds_u.read().expect("read rd_u");
        assert_eq!((parity[0], rd_u[0]), (65536, 1));
    }

    #[test]
    fn width_and_reset_mt_import_uses_uint32_at_count_one() {
        let scratch = unique_scratch("width-mt");
        let root = scratch.join("mt.pytor");
        let bam = cases_dir().join("MT.bam");
        import(&bam, &root, 1).expect("import MT.bam");
        let file = File::open(&root).expect("open mt root");
        for key in ["MT_rd_p", "MT_rd_u"] {
            let ds = file.dataset(key).expect("MT rd dataset");
            assert!(
                ds.dtype().expect("dtype").is::<u32>(),
                "{key} must be uint32 for MT"
            );
            assert_gzip9(&ds);
            let values: Array1<u32> = ds.read().expect("read MT rd");
            assert_eq!(values.as_slice().unwrap(), &MT_RD);
        }
        let hist_ds = file.dataset("read_frg_len").expect("read_frg_len");
        let hist: Array2<f64> = hist_ds.read().expect("MT histogram read");
        assert_eq!(hist.shape(), &[HIST_ROWS, HIST_COLS]);
        assert!(hist.iter().all(|&v| v == 0.0));
    }

    #[test]
    fn import_a_workers_1_matches_python_stack_and_metadata() {
        let scratch = unique_scratch("import-a-j1");
        let root = scratch.join("a-j1.pytor");
        let bam = cases_dir().join("A.bam");
        import(&bam, &root, 1).expect("import A -j 1");
        assert_stack_a(&root, &bam).expect("A metadata and gzip9");
    }

    #[test]
    fn import_a_workers_8_matches_python_stack_and_metadata() {
        let scratch = unique_scratch("import-a-j8");
        let root = scratch.join("a-j8.pytor");
        let bam = cases_dir().join("A.bam");
        import(&bam, &root, 8).expect("import A default workers");
        assert_stack_a(&root, &bam).expect("A metadata and gzip9");
    }

    #[test]
    fn raw_windows_preserve_inputs_and_rollback_on_late_failure() {
        let scratch = unique_scratch("raw-windows");
        let root = copy_edge_pytor("windows.pytor", &scratch);
        add_sentinel(&root).unwrap();
        let before = read_bytes(&root);
        assert!(write_windows(&root, &["edge", "missing"], &[200]).is_err());
        assert_eq!(read_bytes(&root), before);
        assert_eq!(scratch.read_dir().unwrap().count(), 1);
        for _ in 0..2 {
            write_windows(&root, &["edge"], &[200]).unwrap();
            assert_stack_edge(&root).unwrap();
            assert_sentinel(&root).unwrap();
            let file = File::open(&root).unwrap();
            assert!(!file.link_exists("his_rd_p_empty_200"));
            for (name, values) in [
                (
                    "his_rd_p_edge_200",
                    [2., 3., 1., 1., 2., 2., 1., 1., 1., 0.],
                ),
                (
                    "his_rd_u_edge_200",
                    [1., 2., 1., 1., 1., 2., 1., 1., 1., 0.],
                ),
            ] {
                let signal = file.dataset(name).unwrap();
                assert_gzip9(&signal);
                assert!(signal.dtype().unwrap().is::<f64>());
                assert_eq!(signal.shape(), [values.len()]);
                assert_eq!(signal.read_raw::<f64>().unwrap(), values);
            }
        }
    }

    #[test]
    fn raw_windows_preserve_inputs_on_his_rd_u_group_collision_second_series() {
        let scratch = unique_scratch("raw-windows-u-group-collision");
        let root = copy_edge_pytor("windows.pytor", &scratch);
        write_windows(&root, &["edge"], &[200]).expect("first histogram series");

        // Second series must refuse to replace a non-dataset object at his_rd_u_edge_200.
        {
            let file = File::open_rw(&root).expect("open for group collision");
            file.unlink("his_rd_u_edge_200")
                .expect("drop u dataset from first series");
            file.create_group("his_rd_u_edge_200")
                .expect("install colliding group");
            file.flush().expect("flush group collision");
        }

        let before = read_bytes(&root);
        assert!(
            write_windows(&root, &["edge"], &[200]).is_err(),
            "second series must fail when his_rd_u_edge_200 is a group"
        );
        assert_eq!(read_bytes(&root), before, "root must stay bit-identical");
        assert_eq!(
            scratch.read_dir().expect("scratch listing").count(),
            1,
            "no staging residue beside the root file"
        );

        let file = File::open(&root).expect("reopen after rejected second series");
        file.group("his_rd_u_edge_200")
            .expect("collision group must remain");
        assert!(
            file.dataset("his_rd_u_edge_200").is_err(),
            "his_rd_u_edge_200 must not become a dataset"
        );
        let parity = file
            .dataset("his_rd_p_edge_200")
            .expect("p series untouched");
        assert_gzip9(&parity);
        assert_eq!(
            parity.read_raw::<f64>().expect("read p histogram"),
            [2., 3., 1., 1., 2., 2., 1., 1., 1., 0.]
        );
    }

    #[test]
    fn update_b_preserves_sentinel_dataset_and_attribute() {
        let scratch = unique_scratch("sentinel-b");
        let root = copy_fixture("A.pytor", "chain.pytor", &scratch);
        add_sentinel(&root).expect("control signal on A copy");
        import(&cases_dir().join("B.bam"), &root, 1).expect("update with B");
        assert_sentinel(&root).expect("sentinel unchanged");
        assert_stack_ab(&root).expect("stack after B");
    }

    #[test]
    fn update_b0_preserves_sentinel_on_workers_8() {
        let scratch = unique_scratch("sentinel-b0");
        let root = copy_fixture("A.pytor", "chain-b0.pytor", &scratch);
        add_sentinel(&root).expect("control signal on A copy");
        import(&cases_dir().join("B0.bam"), &root, 8).expect("update with B0");
        assert_sentinel(&root).expect("sentinel unchanged");
    }

    #[test]
    fn invalid_input_no_index_workers_8_no_new_file() {
        let scratch = unique_scratch("invalid-no-index-8-new");
        let root = scratch.join("missing.pytor");
        let bam = cases_dir().join("no_index.bam");
        assert!(!root.exists());
        assert!(import(&bam, &root, 8).is_err());
        assert!(!root.exists());
    }

    #[test]
    fn invalid_input_no_index_workers_1_empty_new_file() {
        let scratch = unique_scratch("invalid-no-index-1-new");
        let root = scratch.join("empty.pytor");
        let bam = cases_dir().join("no_index.bam");
        assert!(!root.exists());
        assert!(import(&bam, &root, 1).is_err());
        assert!(root.is_file());
        assert!(
            is_empty_hdf5(&root),
            "single-worker missing index must leave empty HDF5"
        );
    }

    #[test]
    fn invalid_input_truncated_workers_8_empty_new_file() {
        let scratch = unique_scratch("invalid-trunc-8-new");
        let root = scratch.join("trunc-new.pytor");
        let bam = cases_dir().join("truncated.bam");
        assert!(!root.exists());
        assert!(import(&bam, &root, 8).is_err());
        assert!(is_empty_hdf5(&root));
    }

    #[test]
    fn invalid_input_truncated_workers_1_empty_new_file() {
        let scratch = unique_scratch("invalid-trunc-1-new");
        let root = scratch.join("trunc-single.pytor");
        let bam = cases_dir().join("truncated.bam");
        assert!(!root.exists());
        assert!(import(&bam, &root, 1).is_err());
        assert!(is_empty_hdf5(&root));
    }

    #[test]
    fn invalid_input_no_index_preserves_existing_root_both_worker_modes() {
        let scratch = unique_scratch("invalid-no-index-preserve");
        let root = copy_fixture("A.pytor", "existing.pytor", &scratch);
        let before = read_bytes(&root);
        let bam = cases_dir().join("no_index.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[test]
    fn cram_read_failure_does_not_create_root() {
        let qa = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cram");
        let scratch = unique_scratch("cram-no-root");
        let root = scratch.join("reject.pytor");
        let cram = scratch.join("missing.cram");
        fs::copy(qa.join("external-3.0.cram"), &cram).unwrap();
        let reference = qa.join("ref.fa");
        assert!(!root.exists());
        let input = Input::Cram {
            path: &cram,
            reference: Some(&reference),
        };
        assert!(
            import_alignment(input, &root, 1, &[], None, &mut |_| (), |_, _, _| {}).is_err(),
            "missing CRAM index must fail"
        );
        assert!(
            !root.exists(),
            "CRAM failure must not write or create the root file"
        );
    }

    #[test]
    fn import_alignment_bam_matches_import_selected() {
        let scratch = unique_scratch("import-alignment-bam");
        let root = scratch.join("a.pytor");
        let bam = cases_dir().join("A.bam");
        import_alignment(
            Input::Bam(&bam),
            &root,
            1,
            &[],
            None,
            &mut |_| (),
            |_, _, _| {},
        )
        .expect("import_alignment BAM");
        assert_stack_a(&root, &bam).expect("stack after import_alignment");
    }

    #[test]
    fn invalid_input_truncated_preserves_existing_root_both_worker_modes() {
        let scratch = unique_scratch("invalid-trunc-preserve");
        let root = copy_fixture("A.pytor", "existing.pytor", &scratch);
        let before = read_bytes(&root);
        let bam = cases_dir().join("truncated.bam");
        assert_rejects_import_preserving(&bam, &root, &before);
    }

    #[derive(Clone, Copy)]
    enum ASource {
        RustImport,
        PythonCopy,
    }

    #[derive(Clone, Copy)]
    enum StackUpdate {
        B,
        B0,
    }

    struct MatrixRow {
        label: &'static str,
        a_source: ASource,
        workers: usize,
        update: StackUpdate,
    }

    fn seed_root(scratch: &Path, a_source: ASource, workers: usize) -> PathBuf {
        let leaf = match a_source {
            ASource::RustImport => "rust-a.pytor",
            ASource::PythonCopy => "python-a.pytor",
        };
        let root = scratch.join(leaf);
        assert!(
            !root.exists(),
            "matrix root must start absent: {}",
            root.display()
        );
        match a_source {
            ASource::RustImport => {
                import(&cases_dir().join("A.bam"), &root, workers).expect("import A from BAM");
            }
            ASource::PythonCopy => {
                fs::copy(cases_dir().join("A.pytor"), &root).expect("copy Python A.pytor");
            }
        }
        root
    }

    #[test]
    fn matrix_a_sources_workers_b_and_b0_sentinel_and_publish() {
        let cases_a_before = cases_a_pytor_bytes();
        let rows = [
            MatrixRow {
                label: "rust-j1-b",
                a_source: ASource::RustImport,
                workers: 1,
                update: StackUpdate::B,
            },
            MatrixRow {
                label: "rust-j8-b",
                a_source: ASource::RustImport,
                workers: 8,
                update: StackUpdate::B,
            },
            MatrixRow {
                label: "rust-j1-b0",
                a_source: ASource::RustImport,
                workers: 1,
                update: StackUpdate::B0,
            },
            MatrixRow {
                label: "rust-j8-b0",
                a_source: ASource::RustImport,
                workers: 8,
                update: StackUpdate::B0,
            },
            MatrixRow {
                label: "python-j1-b",
                a_source: ASource::PythonCopy,
                workers: 1,
                update: StackUpdate::B,
            },
            MatrixRow {
                label: "python-j8-b",
                a_source: ASource::PythonCopy,
                workers: 8,
                update: StackUpdate::B,
            },
            MatrixRow {
                label: "python-j1-b0",
                a_source: ASource::PythonCopy,
                workers: 1,
                update: StackUpdate::B0,
            },
            MatrixRow {
                label: "python-j8-b0",
                a_source: ASource::PythonCopy,
                workers: 8,
                update: StackUpdate::B0,
            },
        ];

        for row in rows {
            let scratch = unique_scratch(&format!("matrix-{}", row.label));
            let root = seed_root(&scratch, row.a_source, row.workers);
            if matches!(row.a_source, ASource::RustImport) {
                assert_stack_a(&root, &cases_dir().join("A.bam")).expect("rust A stack");
            } else {
                assert_stack_a(&root, Path::new("A.bam")).expect("python A stack");
            }
            add_sentinel(&root).expect("install gzip-9 sentinel + note attr");
            let bam = match row.update {
                StackUpdate::B => cases_dir().join("B.bam"),
                StackUpdate::B0 => cases_dir().join("B0.bam"),
            };
            import(&bam, &root, row.workers).expect("stack update import");
            assert_sentinel(&root).expect("sentinel preserved");
            match row.update {
                StackUpdate::B => assert_stack_ab(&root).expect("A+B layout"),
                StackUpdate::B0 => {
                    assert_stack_ab0_hist_zero(&root).expect("A+B0 histogram cleared");
                    let file = File::open(&root).expect("reopen after B0");
                    let ds_p = file.dataset("toy_rd_p").expect("toy_rd_p");
                    let ds_u = file.dataset("toy_rd_u").expect("toy_rd_u");
                    assert!(ds_p.dtype().expect("dtype").is::<u32>());
                    assert!(ds_u.dtype().expect("dtype").is::<u32>());
                    let parity: Array1<u32> = ds_p.read().expect("read parity");
                    let rd_u: Array1<u32> = ds_u.read().expect("read rd_u");
                    assert_eq!((parity[0], rd_u[0]), (65536, 1));
                }
            }
        }

        assert_cases_a_pytor_unchanged(&cases_a_before);
    }

    #[test]
    fn import_edge_workers_8_publishes_multi_contig_root() {
        let cases_a_before = cases_a_pytor_bytes();
        let scratch = unique_scratch("edge-import-j8");
        let root = scratch.join("edge-rust.pytor");
        let edge_bam = cases_dir().join("edge.bam");
        import(&edge_bam, &root, 8).expect("import edge.bam with 8 workers");
        assert_stack_edge(&root).expect("multi-contig edge HDF5 contract");
        assert_cases_a_pytor_unchanged(&cases_a_before);
    }
}
