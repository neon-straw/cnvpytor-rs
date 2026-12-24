//! RD statistics, histograms, and partition levels for an existing root.
use super::reference::Resources;
use super::{
    map_h5, publish_staging_update, read_fixed_ascii_column, read_stored_counts, unlink_if_dataset,
};
use crate::gc::{self, CATEGORIES};
use crate::genome::{self, ChromosomeKind as Kind};
use crate::mask::masked_windows;
use crate::stats::{self, Depth, Mode};
use crate::windows::aggregate;
use crate::{Error, Result};
use hdf5::File;
use std::collections::{HashMap, HashSet};
use std::path::Path;

type Logger<'a> = dyn FnMut(&str, &str, &str) + 'a;

/// P0 IO.rd_normal_level uses the fitted level, then autosome or sex statistics.
pub(super) fn rd_normal_level(file: &File, bin: i64, use_gc: bool) -> Result<(f64, f64)> {
    // Distribution flags exclude the mask (IO.suffix_flag).
    let suffix = if use_gc { "_GC" } else { "" };
    for key in [
        format!("rd_level_{bin}{suffix}"),
        format!("rd_stat_{bin}_auto{suffix}"),
        format!("rd_stat_{bin}_sex{suffix}"),
    ] {
        if !file.link_exists(&key) {
            continue;
        }
        let ds = file.dataset(&key).map_err(map_h5)?;
        let offset = if key.starts_with("rd_level_") {
            if ds.size() != 2 {
                return Err(Error::Format(format!("invalid {key} shape")));
            }
            0
        } else if ds.shape() == [6] {
            4
        } else {
            return Err(Error::Format(format!("invalid {key} shape")));
        };
        let v = ds.read_raw::<f64>().map_err(map_h5)?;
        return Ok((v[offset], v[offset + 1]));
    }
    Ok((0., 0.))
}

struct Chromosome {
    name: String,
    kind: Kind,
    gc_label: String,
    mask_label: Option<String>,
    parity: Vec<f64>,
    unique: Vec<f64>,
}

impl Chromosome {
    fn depth(&self) -> Depth<'_> {
        Depth {
            kind: self.kind,
            parity: &self.parity,
            unique: &self.unique,
        }
    }
}

/// Returns whether GC correction changed the reference process's warning policy.
pub fn analyze(
    root: &Path,
    data: &Path,
    mode: Mode,
    chroms: &[String],
    gc_auto: bool,
    trim: bool,
    mut log: impl FnMut(&str, &str, &str),
) -> Result<bool> {
    publish_staging_update(root, |file, _| {
        let resources = Resources::open(root, data)?;
        Pass {
            file,
            resources: &resources,
            mode,
            gc_auto,
            trim,
            log: &mut log,
        }
        .run(chroms)
    })
}

/// GC/mask and NaN handling for mean-shift partition (`root.py` `partition`).
#[derive(Clone, Copy, Debug)]
pub struct PartitionOptions {
    pub gc: bool,
    pub mask: bool,
    pub filter_nan: bool,
}

pub enum PartitionEvent<'a> {
    Info(&'a str),
    Row(String),
    Warning(&'static str),
    Unavailable,
    Calculating { bin: i64, chrom: &'a str },
    Empty,
    ZeroSigma { zero_mean: bool, count: usize },
}

// Combined operations normally publish after each step. Keep those intermediate
// commits private so a reader cannot open the original between -his and -partition.
pub struct PartitionChain {
    _guard: Option<std::fs::File>,
    root: std::path::PathBuf,
    original: Option<super::Version>,
    staging: std::path::PathBuf,
}

impl PartitionChain {
    pub fn begin(root: &Path) -> Result<Option<Self>> {
        super::ensure_supported_root(root)?;
        let original = super::version(root)?;
        let guard = if original.is_some() {
            let Some(lock) = lock_root(root) else {
                return Ok(None);
            };
            Some(lock)
        } else {
            None
        };
        let chain = Self {
            _guard: guard,
            root: root.to_owned(),
            original,
            staging: super::reserve_staging_path(root)?,
        };
        if original.is_some() {
            std::fs::copy(root, &chain.staging).map_err(Error::Io)?;
        } else {
            super::write_creation_meta_reserved(&chain.staging)?;
        }
        Ok(Some(chain))
    }

    pub fn path(&self) -> &Path {
        &self.staging
    }

    pub fn publish(self) -> Result<()> {
        super::atomic_replace(&self.staging, &self.root, self.original)
    }
}

impl Drop for PartitionChain {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.staging);
    }
}

fn lock_root(root: &Path) -> Option<std::fs::File> {
    // Avoid setting the v3 superblock's write-open bit before copying it.
    drop(File::open(root).ok()?);
    let guard = std::fs::File::options()
        .read(true)
        .write(true)
        .open(root)
        .ok()?;
    guard.try_lock().ok()?;
    Some(guard)
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Action {
    Partition,
    Call,
    Mosaic,
}

/// Mean-shift partition levels written as `his_rd_p_*_partition*` datasets.
pub fn partition(
    root: &Path,
    data: &Path,
    sizes: &[i64],
    chroms: &[String],
    options: PartitionOptions,
    notify: impl FnMut(PartitionEvent<'_>),
) -> Result<()> {
    process(
        root,
        data,
        sizes,
        chroms,
        options,
        Action::Partition,
        notify,
    )
}

pub fn process(
    root: &Path,
    data: &Path,
    sizes: &[i64],
    chroms: &[String],
    options: PartitionOptions,
    action: Action,
    mut notify: impl FnMut(PartitionEvent<'_>),
) -> Result<()> {
    let Some(_guard) = lock_root(root) else {
        notify(PartitionEvent::Unavailable);
        return Ok(());
    };
    super::stage_if_changed(root, |file, staging| {
        let mut changed = false;
        let resources = Resources::open(staging, data)?;
        let names = read_fixed_ascii_column(file, "rd_chromosomes")?.unwrap_or_default();
        let mut gc = HashMap::new();
        for label in list_suffix_members(&resources.gc, "_gc")? {
            if let Some(name) = genome::rd_chromosome_name(&names, &label) {
                gc.insert(name, label);
            }
        }
        let masks: HashSet<_> = list_suffix_members(&resources.mask, "_mask")?
            .iter()
            .filter_map(|label| genome::rd_chromosome_name(&names, label))
            .collect();
        let gc_tag = if options.gc { "_GC" } else { "" };
        let mask_tag = if options.mask { "_mask" } else { "" };
        for &bin in sizes {
            if bin <= 0 || bin % 100 != 0 {
                return Err(Error::Format("invalid bin size".into()));
            }
            for name in &names {
                if (options.gc && !gc.contains_key(name.as_str()))
                    || (options.mask && !masks.contains(name.as_str()))
                    || (!chroms.is_empty() && !chroms.contains(name))
                {
                    continue;
                }
                if name.is_empty() || name.contains(['/', '\0']) {
                    return Err(Error::Format("invalid RD chromosome".into()));
                }
                let kind = suffix(genome::classify(resources.build, name));
                let stat_name = format!("rd_stat_{bin}_{kind}{gc_tag}");
                let prefix = format!("his_rd_p_{name}_{bin}");
                let rd_name = format!("{prefix}{gc_tag}{mask_tag}");
                if !file.link_exists(&stat_name) || !file.link_exists(&rd_name) {
                    continue;
                }
                let levels_name = format!("{prefix}_partition{gc_tag}{mask_tag}");
                if action == Action::Call && !file.link_exists(&levels_name) {
                    continue;
                }
                let stat = read_vector(file, &stat_name)?;
                if stat.len() != 6 {
                    return Err(Error::Format(format!(
                        "{stat_name}: expected six stat values"
                    )));
                }
                let rd = read_vector(file, &rd_name)?;

                let signal = Signal {
                    file,
                    bin,
                    chrom: name,
                    center: stat[4],
                    sigma: stat[5],
                    rd: &rd,
                    single: file
                        .dataset(&rd_name)
                        .map_err(map_h5)?
                        .dtype()
                        .map_err(map_h5)?
                        .is::<f32>(),
                };
                match action {
                    Action::Mosaic => {
                        changed |= signal.mosaic(&levels_name, &mut notify)?;
                        continue;
                    }
                    Action::Call => {
                        let gaps = gc
                            .get(name.as_str())
                            .map(|label| crate::calling::Gaps::new(&resources.read_gc(label)?))
                            .transpose()?;
                        let auto = format!("rd_stat_{bin}_auto{gc_tag}");
                        let haploid = kind == "sex"
                            && file.link_exists(&auto)
                            && read_vector(file, &auto)?
                                .get(4)
                                .is_some_and(|avg| avg * 0.66 > stat[4]);
                        changed = true;
                        signal.calls(
                            &levels_name,
                            &format!("calls_{name}_{bin}{gc_tag}{mask_tag}"),
                            gaps.as_ref(),
                            haploid,
                            options.filter_nan,
                            &mut notify,
                        )?;
                        continue;
                    }
                    Action::Partition => notify(PartitionEvent::Calculating { bin, chrom: name }),
                }
                let count = if options.filter_nan {
                    rd.iter().filter(|x| !x.is_nan()).count()
                } else {
                    rd.len()
                };
                if stat[5] == 0. {
                    notify(PartitionEvent::ZeroSigma {
                        zero_mean: stat[4] == 0.,
                        count,
                    });
                }
                if count == 0 {
                    notify(PartitionEvent::Empty);
                }
                let levels =
                    crate::partition::levels(&rd, stat[4], stat[5], bin, options.filter_nan);
                write(file, &levels_name, &levels)?;
                changed = true;
            }
        }
        Ok(((), changed))
    })
}

struct Signal<'a> {
    file: &'a File,
    bin: i64,
    chrom: &'a str,
    center: f64,
    sigma: f64,
    rd: &'a [f64],
    single: bool,
}

impl Signal<'_> {
    fn calls(
        &self,
        levels_name: &str,
        calls_name: &str,
        gaps: Option<&crate::calling::Gaps>,
        haploid: bool,
        filter: bool,
        notify: &mut impl FnMut(PartitionEvent<'_>),
    ) -> Result<()> {
        use crate::calling::{Model, Signals, scientific};
        let raw = typed_histogram(self.file, &format!("his_rd_p_{}_{}", self.chrom, self.bin))?;
        let unique = typed_histogram(self.file, &format!("his_rd_u_{}_{}", self.chrom, self.bin))?;
        let model = Model {
            center: self.center,
            sigma: self.sigma,
            bin: self.bin as usize,
            haploid,
            single: self.single,
        };
        let output = model.call(
            Signals {
                rd: self.rd,
                levels: &read_vector(self.file, levels_name)?,
                raw: (&raw.0, raw.1),
                unique: (&unique.0, unique.1),
                gaps,
            },
            filter,
        )?;
        for warning in output.warnings {
            notify(PartitionEvent::Warning(warning));
        }
        // P0 starts with rd.copy(), preserving the signal's storage type.
        let key = format!("{levels_name}_merge");
        if self.single {
            let values: Vec<_> = output.merged.iter().map(|&x| x as f32).collect();
            write_vector(self.file, &key, &values)?;
        } else {
            write(self.file, &key, &output.merged)?;
        }
        let mut values = Vec::with_capacity(output.rows.len());
        for row in &output.rows {
            let [_, kind, _, _, _, cnv, e1, e2, e3, e4, q0, pn, dg] = row.fields;
            let (start, end) = (row.start, row.end);
            let size = end - start + 1;
            values.push(row.fields);
            let label = if kind < 0. { "deletion" } else { "duplication" };
            notify(PartitionEvent::Row(format!(
                "{label}\t{}:{start}-{end}\t{size}\t{cnv:.4}\t{}\t{}\t{}\t{}\t{q0:.4}\t{pn:.4}\t{dg:.0}",
                self.chrom,
                scientific(e1),
                scientific(e2),
                scientific(e3),
                scientific(e4)
            )));
        }
        if output.rows.is_empty() {
            return write(self.file, calls_name, &[]);
        }
        unlink_if_dataset(self.file, calls_name)?;
        self.file
            .new_dataset::<f64>()
            .shape((output.rows.len(), 13))
            .deflate(9)
            .create(calls_name)
            .map_err(map_h5)?
            .write_raw(values.as_flattened())
            .map_err(map_h5)
    }

    fn mosaic(&self, prefix: &str, notify: &mut impl FnMut(PartitionEvent<'_>)) -> Result<bool> {
        let bin = self.bin;
        let c = self.chrom;
        notify(PartitionEvent::Info(&format!(
            "Calculating mosaic calls using bin size {bin} for chromosome '{c}'."
        )));
        let Some(m) = crate::mosaic::compute(self.rd, self.sigma, bin, self.single, |line| {
            notify(PartitionEvent::Info(line))
        }) else {
            return Ok(false);
        };
        let mut encoded = Vec::new();
        for ((segment, level), error) in m.segments.iter().zip(&m.levels).zip(&m.errors) {
            for &index in segment {
                encoded.push(u32::try_from(index).map_err(|_| Error::Overflow)?);
            }
            encoded.push(u32::MAX);
            let ratio = level / self.center;
            let n = segment.len() as f64;
            let sd = if *error == 0. { 1. } else { *error };
            let p = crate::partition::tail((self.center - level) / sd * n.sqrt(), n - 1.);
            if p < 0.05 * bin as f64 / 3e9 && (ratio - 1.).abs() > 0.01 {
                let start = segment[0] as u128 * bin as u128 + 1;
                let end = (*segment.last().unwrap() as u128 + 1) * bin as u128;
                notify(PartitionEvent::Row(format!(
                    "{c}:{start}-{end} {} {bin} {} {} {}",
                    end - start + 1,
                    segment.len(),
                    python_float(ratio),
                    python_float(p)
                )));
            }
        }
        let segments = format!("{prefix}_mosaic_segments");
        unlink_if_dataset(self.file, &segments)?;
        self.file
            .new_dataset::<u32>()
            .shape(encoded.len())
            .deflate(9)
            .create(segments.as_str())
            .map_err(map_h5)?
            .write_raw(&encoded)
            .map_err(map_h5)?;
        let values: Vec<_> = m
            .levels
            .iter()
            .chain(&m.errors)
            .map(|&x| x as f32)
            .collect();
        let calls = format!("{prefix}_mosaic_call");
        unlink_if_dataset(self.file, &calls)?;
        self.file
            .new_dataset::<f32>()
            .shape((2, m.levels.len()))
            .deflate(9)
            .create(calls.as_str())
            .map_err(map_h5)?
            .write_raw(&values)
            .map_err(map_h5)?;
        Ok(true)
    }
}

fn python_float(x: f64) -> String {
    let value = format!("{x:?}");
    match value.split_once('e') {
        Some((m, e)) => format!("{m}e{:+03}", e.parse::<i32>().expect("formatted exponent")),
        None => value,
    }
}

pub(super) fn histogram(file: &File, name: &str) -> Result<(Vec<f64>, bool)> {
    let (values, dtype) = typed_histogram(file, name)?;
    Ok((values, dtype == crate::calling::RawType::F32))
}

fn typed_histogram(file: &File, name: &str) -> Result<(Vec<f64>, crate::calling::RawType)> {
    use crate::calling::RawType;
    if !file.link_exists(name) {
        return Ok((Vec::new(), RawType::F64));
    }
    let dt = file
        .dataset(name)
        .map_err(map_h5)?
        .dtype()
        .map_err(map_h5)?;
    let dtype = if dt.is::<f32>() {
        RawType::F32
    } else if dt.is::<u16>() {
        RawType::U16
    } else {
        RawType::F64
    };
    Ok((read_vector(file, name)?, dtype))
}

pub(super) fn read_vector(file: &File, name: &str) -> Result<Vec<f64>> {
    let ds = file.dataset(name).map_err(map_h5)?;
    if ds.ndim() != 1 {
        return Err(Error::Format(format!("{name}: expected one dimension")));
    }
    ds.read_raw::<f64>().map_err(map_h5)
}

/// Import already owns a staging file. Never publish it before validation.
pub(super) fn auto_stat(
    staging: &Path,
    resources: &Resources,
    log: &mut Logger<'_>,
) -> Result<bool> {
    let file = File::open_rw(staging).map_err(map_h5)?;
    let corrected = Pass {
        file: &file,
        resources,
        mode: Mode::Stat,
        gc_auto: false,
        trim: false,
        log,
    }
    .run(&[])?;
    file.flush().map_err(map_h5)?;
    file.close().map_err(map_h5)?;
    Ok(corrected)
}

struct Pass<'a> {
    file: &'a File,
    resources: &'a Resources,
    mode: Mode,
    gc_auto: bool,
    trim: bool,
    log: &'a mut Logger<'a>,
}

impl Pass<'_> {
    fn run(&mut self, chroms: &[String]) -> Result<bool> {
        let names = read_fixed_ascii_column(self.file, "rd_chromosomes")?.unwrap_or_default();
        let mut order = Vec::new();
        let mut gc_labels = HashMap::new();
        for label in list_suffix_members(&self.resources.gc, "_gc")? {
            if let Some(rd) = genome::rd_chromosome_name(&names, &label) {
                if !chroms.is_empty()
                    && !chroms
                        .iter()
                        .any(|c| c == rd || (self.mode != Mode::Stat && c == &label))
                {
                    continue;
                }
                if gc_labels.insert(rd, label).is_none() {
                    order.push(rd);
                }
            }
        }
        // rd_stat walks GC keys. calculate_histograms walks the RD index.
        let mut masks = HashMap::new();
        if self.mode != Mode::Stat {
            order = names.iter().map(String::as_str).collect();
            for label in list_suffix_members(&self.resources.mask, "_mask")? {
                if let Some(rd) = genome::rd_chromosome_name(&names, &label)
                    && (chroms.is_empty() || chroms.iter().any(|c| c == rd || c == &label))
                {
                    masks.insert(rd, label);
                }
            }
        }
        let mut signals = Vec::new();
        let mut fits = Vec::new();
        let bin = match self.mode {
            Mode::Stat => 100,
            Mode::His(bin) => bin,
        };
        if bin <= 0 || bin % 100 != 0 {
            return Err(Error::Format("invalid bin size".into()));
        }
        let ratio = usize::try_from(bin / 100).map_err(|_| Error::Overflow)?;
        for name in order {
            let Some(gc_label) = gc_labels.remove(name) else {
                continue;
            };
            if name.is_empty() || name.contains(['/', '\0']) {
                return Err(Error::Format("invalid RD chromosome".into()));
            }
            let counts = read_stored_counts(self.file, name)?;
            if self.mode != Mode::Stat {
                (self.log)(
                    "root",
                    "INFO",
                    &format!(
                        "Calculating histograms using bin size {bin} for chromosome '{name}'."
                    ),
                );
            }
            let (parity, unique) = aggregate(&counts, bin)?;
            if self.mode != Mode::Stat {
                write(self.file, &format!("his_rd_p_{name}_{bin}"), &parity)?;
                write(self.file, &format!("his_rd_u_{name}_{bin}"), &unique)?;
            }
            let chromosome = Chromosome {
                name: name.to_owned(),
                kind: genome::classify(self.resources.build, name),
                gc_label,
                mask_label: masks.remove(name),
                parity,
                unique,
            };
            let fit = stats::chromosome_fits(chromosome.depth(), self.mode);
            for f in &fit {
                log_warning(self.log, f.branch);
            }
            let prefix = match self.mode {
                Mode::Stat => String::new(),
                Mode::His(n) => format!(" bin size {n}"),
            };
            for (label, f) in ["parity", "unique"].into_iter().zip(&fit) {
                let [_, m, s] = f.result;
                (self.log)(
                    "root",
                    "INFO",
                    &format!(
                        "Chromosome '{name}'{prefix} stat - RD {label} distribution gaussian fit:  {m:.2} +- {s:.2}"
                    ),
                );
            }
            signals.push(chromosome);
            fits.push(fit);
        }
        if self.mode == Mode::Stat {
            for c in &signals {
                (self.log)("root", "INFO", &format!("Chromosome '{}' stat ", c.name));
            }
        } else {
            (self.log)("root", "INFO", "Calculating global statistics.");
        }
        let depths: Vec<_> = signals.iter().map(Chromosome::depth).collect();
        let groups = stats::groups_from_fits(self.mode, &depths, &fits);
        let mut auto = None;
        for group in &groups {
            let kind = group.kind;
            let tag = format!("{bin}_{}", suffix(kind));
            let stat = group.stat;
            let width = stat[1] as usize;
            let rows = group.parity.len();
            let mut table = vec![0.; rows * CATEGORIES];
            for c in signals.iter().filter(|c| c.kind == kind) {
                let gc = gc::percentages(&self.resources.read_gc(&c.gc_label)?, ratio)?;
                gc::accumulate(&mut table, width, &c.parity, &gc)?;
            }
            write(self.file, &format!("dist_rd_p_{tag}"), &group.parity)?;
            write(self.file, &format!("dist_rd_u_{tag}"), &group.unique)?;
            write_stat(self.file, &format!("rd_stat_{tag}"), &stat)?;
            let name = format!("dist_rd_gc_{tag}");
            unlink_if_dataset(self.file, &name)?;
            if rows == 0 {
                self.file
                    .new_dataset::<f64>()
                    .shape((0, CATEGORIES))
                    .chunk(super::snp::matrix_chunk::<f64>(0, CATEGORIES))
                    .deflate(9)
                    .create(name.as_str())
                    .map_err(map_h5)?;
            } else {
                self.file
                    .new_dataset::<f64>()
                    .shape((rows, CATEGORIES))
                    .chunk(super::snp::matrix_chunk::<f64>(rows, CATEGORIES))
                    .deflate(9)
                    .create(name.as_str())
                    .map_err(map_h5)?
                    .write_raw(&table)
                    .map_err(map_h5)?;
            }
            let factors = gc::correction(&table, stat[4], stat[5], width, self.trim)?;
            write(self.file, &format!("gc_corr_{tag}"), &factors)?;
            report(self.log, kind, false, &stat, &mut auto);
        }
        if self.mode != Mode::Stat {
            self.correct(&signals, &groups, bin, ratio)?;
        }
        Ok(!groups.is_empty())
    }

    fn correct(
        &mut self,
        signals: &[Chromosome],
        groups: &[stats::Group],
        bin: i64,
        ratio: usize,
    ) -> Result<()> {
        let mut merged = HashMap::<Kind, Vec<f64>>::new();
        for c in signals {
            if c.kind == Kind::Mitochondrial && bin > 1000 {
                continue;
            }
            let name = &c.name;
            (self.log)(
                "root",
                "INFO",
                &format!(
                    "Calculating GC corrected RD histogram using bin size {bin} for chromosome '{name}'."
                ),
            );
            let corrected = self.corrected(c, &c.parity, bin, ratio)?;
            write(self.file, &format!("his_rd_p_{name}_{bin}_GC"), &corrected)?;
            merged.entry(c.kind).or_default().extend(corrected);
        }
        // Restrict refits to this pass even when the root has older unselected groups.
        let mut auto = None;
        for group in groups {
            let kind = group.kind;
            let tag = format!("{bin}_{}_GC", suffix(kind));
            let values = merged
                .remove(&kind)
                .ok_or_else(|| Error::Format("missing corrected RD".into()))?;
            let (dist, stat) = stats::refit(&group.stat, &values);
            write(self.file, &format!("dist_rd_p_{tag}"), &dist)?;
            write_stat(self.file, &format!("rd_stat_{tag}"), &stat)?;
            if kind == Kind::Autosome || (kind == Kind::Sex && auto.is_none()) {
                let level = format!("rd_level_{bin}_GC");
                if stat[3..] == [0.; 3] {
                    unlink_if_dataset(self.file, &level)?;
                    self.file
                        .new_dataset::<i64>()
                        .shape(2)
                        .deflate(9)
                        .create(level.as_str())
                        .map_err(map_h5)?
                        .write_raw(&[0_i64, 0])
                        .map_err(map_h5)?;
                } else {
                    write(self.file, &level, &stat[4..])?;
                }
            }
            report(self.log, kind, true, &stat, &mut auto);
        }
        for c in signals {
            let Some(label) = &c.mask_label else { continue };
            let name = &c.name;
            (self.log)(
                "root",
                "INFO",
                &format!(
                    "Calculating P-mask histograms using bin size {bin} for chromosome '{name}'."
                ),
            );
            let counts = read_stored_counts(self.file, name)?;
            let (p, u) = aggregate(&counts, 100)?;
            let mask = self.resources.read_mask(label)?;
            let (masked_p, masked_u) = masked_windows(&p, &u, &mask, ratio)?;
            let corrected = self.corrected(c, &masked_p, bin, ratio)?;
            write(self.file, &format!("his_rd_p_{name}_{bin}_mask"), &masked_p)?;
            write(self.file, &format!("his_rd_u_{name}_{bin}_mask"), &masked_u)?;
            write(
                self.file,
                &format!("his_rd_p_{name}_{bin}_GC_mask"),
                &corrected,
            )?;
        }
        Ok(())
    }

    fn corrected(&self, c: &Chromosome, depth: &[f64], bin: i64, ratio: usize) -> Result<Vec<f64>> {
        let kind = if self.gc_auto { Kind::Autosome } else { c.kind };
        let name = format!("gc_corr_{bin}_{}", suffix(kind));
        let factors = self
            .file
            .dataset(&name)
            .map_err(map_h5)?
            .read_raw::<f64>()
            .map_err(map_h5)?;
        let gc = gc::percentages(&self.resources.read_gc(&c.gc_label)?, ratio)?;
        gc::correct(depth, &gc, &factors)
    }
}

fn suffix(kind: Kind) -> &'static str {
    match kind {
        Kind::Autosome | Kind::Other => "auto",
        Kind::Sex => "sex",
        Kind::Mitochondrial => "mt",
    }
}

fn write_stat(file: &File, name: &str, stat: &[f64; 6]) -> Result<()> {
    // fit_normal returns integer literals on zero mass, so NumPy infers int64.
    if stat[3..] == [0.; 3] {
        unlink_if_dataset(file, name)?;
        return file
            .new_dataset::<i64>()
            .shape(6)
            .deflate(9)
            .create(name)
            .map_err(map_h5)?
            .write_raw(&stat.map(|v| v as i64))
            .map_err(map_h5);
    }
    write(file, name, stat)
}

fn write(file: &File, name: &str, values: &[f64]) -> Result<()> {
    write_vector(file, name, values)
}

fn write_vector<T: hdf5::H5Type>(file: &File, name: &str, values: &[T]) -> Result<()> {
    unlink_if_dataset(file, name)?;
    if values.is_empty() {
        file.new_dataset::<T>()
            .shape(0)
            .chunk(1)
            .deflate(9)
            .create(name)
            .map_err(map_h5)?;
        return Ok(());
    }
    file.new_dataset::<T>()
        .shape(values.len())
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write_raw(values)
        .map_err(map_h5)
}

fn log_warning(log: &mut Logger<'_>, branch: &str) {
    let reason = match branch {
        "nonpositive_mean" => "negative mean",
        "insufficient_points" => "insufficient data points",
        "value_error" => "Value Error",
        "runtime_error" => "Runtime Error",
        _ => return,
    };
    log(
        "utils",
        "WARNING",
        &format!("Problem with fit: {reason}. Using mean and std instead fitting parameters!"),
    );
}

fn report(
    log: &mut Logger<'_>,
    kind: Kind,
    after_gc: bool,
    stat: &[f64; 6],
    auto: &mut Option<(f64, f64)>,
) {
    log_group_fit(log, kind, after_gc, stat[4], stat[5]);
    match (kind, *auto) {
        (Kind::Autosome, _) => *auto = Some((stat[4], stat[5])),
        (Kind::Mitochondrial, Some((m, s))) => log_mt_cells(log, stat[4], stat[5], m, s, after_gc),
        _ => {}
    }
}
pub(super) fn list_suffix_members(path: &Path, suffix: &str) -> Result<Vec<String>> {
    let file = File::open(path).map_err(super::map_h5)?;
    let names = file.member_names().map_err(super::map_h5)?;
    Ok(names
        .into_iter()
        .filter_map(|name| name.strip_suffix(suffix).map(str::to_string))
        .collect())
}

fn log_group_fit(
    log: &mut dyn FnMut(&str, &str, &str),
    kind: Kind,
    after_gc: bool,
    mean: f64,
    sigma: f64,
) {
    let label = match kind {
        Kind::Autosome => "Autosomes",
        Kind::Sex => "Sex chromosomes",
        Kind::Mitochondrial => "Mitochondria",
        Kind::Other => return,
    };
    let suffix = if after_gc { " after GC correction" } else { "" };
    log(
        "root",
        "INFO",
        &format!(
            "{label} stat - RD parity distribution gaussian fit{suffix}:  {mean:.2} +- {sigma:.2}"
        ),
    );
}

/// One chromosome's SNP-derived RD histogram inputs (`-snp2his` per-chromosome pass).
pub(super) struct SnpDepth {
    pub name: String,
    pub kind: Kind,
    pub gc_label: String,
    pub mask_label: Option<String>,
    pub parity: Vec<f64>,
    pub unique: Vec<f64>,
}

/// Global statistics, GC correction, and per-chromosome writes for `-snp2his`.
pub(super) fn snp_histogram_bin(
    file: &File,
    resources: &Resources,
    bin: i64,
    chroms: &[SnpDepth],
    gc_auto: bool,
    trim: bool,
    log: &mut Logger<'_>,
) -> Result<()> {
    if chroms.is_empty() {
        return Ok(());
    }
    let mode = Mode::His(bin);
    let ratio = usize::try_from(bin / 100).map_err(|_| Error::Overflow)?;
    let mut depths = Vec::new();
    let mut fits = Vec::new();
    for chrom in chroms {
        log(
            "root",
            "INFO",
            &format!(
                "Calculating histograms from SNP counts using bin size {bin} for chromosome '{}'.",
                chrom.name
            ),
        );
        write(
            file,
            &format!("his_rd_p_{}_{}", chrom.name, bin),
            &chrom.parity,
        )?;
        write(
            file,
            &format!("his_rd_u_{}_{}", chrom.name, bin),
            &chrom.unique,
        )?;
        append_rd_chromosome_list(file, &chrom.name)?;
        if chrom.parity.iter().all(|v| v.is_nan()) {
            eprintln!("RuntimeWarning: Mean of empty slice");
            return Err(Error::SnpInput(
                "ValueError: cannot convert float NaN to integer".into(),
            ));
        }
        let depth = Depth {
            kind: chrom.kind,
            parity: &chrom.parity,
            unique: &chrom.unique,
        };
        let fit = stats::chromosome_fits(depth, mode);
        for f in &fit {
            log_warning(log, f.branch);
        }
        for (label, f) in ["parity", "unique"].into_iter().zip(&fit) {
            let [_, m, s] = f.result;
            log(
                "root",
                "INFO",
                &format!(
                    "Chromosome '{}' bin size {} stat - RD {label} distribution gaussian fit:  {m:.2} +- {s:.2}",
                    chrom.name, bin
                ),
            );
        }
        depths.push(depth);
        fits.push(fit);
    }
    log("root", "INFO", "Calculating global statistics.");
    let groups = stats::groups_from_fits(mode, &depths, &fits);
    let mut merged_gc = std::collections::HashMap::<Kind, Vec<f64>>::new();
    let mut auto_level: Option<(f64, f64)> = None;
    for group in &groups {
        let kind = group.kind;
        let tag = format!("{bin}_{}", suffix(kind));
        let stat = group.stat;
        let width = stat[1] as usize;
        let rows = group.parity.len();
        let mut table = vec![0.; rows * CATEGORIES];
        for chrom in chroms.iter().filter(|c| c.kind == kind) {
            let gc = gc::percentages(&resources.read_gc(&chrom.gc_label)?, ratio)?;
            gc::accumulate(&mut table, width, &chrom.parity, &gc)?;
        }
        write(file, &format!("dist_rd_p_{tag}"), &group.parity)?;
        write(file, &format!("dist_rd_u_{tag}"), &group.unique)?;
        write_stat(file, &format!("rd_stat_{tag}"), &stat)?;
        let gc_name = format!("dist_rd_gc_{tag}");
        unlink_if_dataset(file, &gc_name)?;
        if rows == 0 {
            file.new_dataset::<f64>()
                .shape((0, CATEGORIES))
                .chunk(super::snp::matrix_chunk::<f64>(0, CATEGORIES))
                .deflate(9)
                .create(gc_name.as_str())
                .map_err(map_h5)?;
        } else {
            file.new_dataset::<f64>()
                .shape((rows, CATEGORIES))
                .chunk(super::snp::matrix_chunk::<f64>(rows, CATEGORIES))
                .deflate(9)
                .create(gc_name.as_str())
                .map_err(map_h5)?
                .write_raw(&table)
                .map_err(map_h5)?;
        }
        let factors = gc::correction(&table, stat[4], stat[5], width, trim)?;
        write(file, &format!("gc_corr_{tag}"), &factors)?;
        report(log, kind, false, &stat, &mut auto_level);
        if kind == Kind::Autosome {
            write_rd_level(file, bin, false, &stat)?;
        }
    }
    for chrom in chroms {
        if chrom.kind == Kind::Mitochondrial && bin > 1000 {
            continue;
        }
        log(
            "root",
            "INFO",
            &format!(
                "Calculating GC corrected RD histogram using bin size {bin} for chromosome '{}'.",
                chrom.name
            ),
        );
        let kind = if gc_auto { Kind::Autosome } else { chrom.kind };
        let corrected = snp_apply_gc(
            file,
            resources,
            bin,
            ratio,
            kind,
            &chrom.parity,
            &chrom.gc_label,
        )?;
        write(
            file,
            &format!("his_rd_p_{}_{bin}_GC", chrom.name),
            &corrected,
        )?;
        merged_gc.entry(chrom.kind).or_default().extend(&corrected);
    }
    for group in &groups {
        let kind = group.kind;
        let tag = format!("{bin}_{}_GC", suffix(kind));
        let values = merged_gc
            .remove(&kind)
            .ok_or_else(|| Error::Format("missing corrected SNP RD".into()))?;
        let (dist, stat) = stats::refit(&group.stat, &values);
        write(file, &format!("dist_rd_p_{tag}"), &dist)?;
        write_stat(file, &format!("rd_stat_{tag}"), &stat)?;
        report(log, kind, true, &stat, &mut auto_level);
        if kind == Kind::Autosome || (kind == Kind::Sex && auto_level.is_none()) {
            write_rd_level(file, bin, true, &stat)?;
        }
    }
    Ok(())
}

/// P-mask branch of `-snp2his` (uses stored 100 bp RD).
pub(super) fn snp_mask_histograms(
    file: &File,
    resources: &Resources,
    bin: i64,
    chrom: &SnpDepth,
    mask_label: &str,
    gc_auto: bool,
    _log: &mut Logger<'_>,
) -> Result<()> {
    use super::snp_rd::read_stored_depth;

    let ratio = usize::try_from(bin / 100).map_err(|_| Error::Overflow)?;
    let (rd_p, rd_u) = read_stored_depth(file, &chrom.name)?;
    let mask = resources.read_mask(mask_label)?;
    // masked_windows already omits the extra 100 bp sentinel in P0.
    let (parity, unique) = masked_windows(&rd_p, &rd_u, &mask, ratio)?;
    write(
        file,
        &format!("his_rd_p_{}_{bin}_mask", chrom.name),
        &parity,
    )?;
    write(
        file,
        &format!("his_rd_u_{}_{bin}_mask", chrom.name),
        &unique,
    )?;
    let kind = if gc_auto { Kind::Autosome } else { chrom.kind };
    let corrected = snp_apply_gc(file, resources, bin, ratio, kind, &parity, &chrom.gc_label)?;
    write(
        file,
        &format!("his_rd_p_{}_{bin}_GC_mask", chrom.name),
        &corrected,
    )?;
    let _ = gc_auto;
    Ok(())
}

fn snp_apply_gc(
    file: &File,
    resources: &Resources,
    bin: i64,
    ratio: usize,
    kind: Kind,
    depth: &[f64],
    gc_label: &str,
) -> Result<Vec<f64>> {
    let name = format!("gc_corr_{bin}_{}", suffix(kind));
    let factors = file
        .dataset(&name)
        .map_err(map_h5)?
        .read_raw::<f64>()
        .map_err(map_h5)?;
    let gc = gc::percentages(&resources.read_gc(gc_label)?, ratio)?;
    gc::correct(depth, &gc, &factors)
}

fn write_rd_level(file: &File, bin: i64, after_gc: bool, stat: &[f64; 6]) -> Result<()> {
    let suffix = if after_gc { "_GC" } else { "" };
    let level = format!("rd_level_{bin}{suffix}");
    if stat[3..] == [0.; 3] {
        unlink_if_dataset(file, level.as_str())?;
        file.new_dataset::<i64>()
            .shape(2)
            .deflate(9)
            .create(level.as_str())
            .map_err(map_h5)?
            .write_raw(&[0_i64, 0])
            .map_err(map_h5)?;
    } else {
        write(file, &level, &stat[4..])?;
    }
    Ok(())
}

fn append_rd_chromosome_list(file: &File, chrom: &str) -> Result<()> {
    let mut names = read_fixed_ascii_column(file, "rd_chromosomes")?.unwrap_or_default();
    if names.iter().any(|n| n == chrom) {
        return Ok(());
    }
    names.push(chrom.to_string());
    let width = names
        .iter()
        .map(String::len)
        .max()
        .unwrap_or(1)
        .max(chrom.len());
    if file.link_exists("rd_chromosomes") {
        unlink_if_dataset(file, "rd_chromosomes")?;
    }
    super::write_fixed_ascii_1d(file, "rd_chromosomes", &names, width)
}

fn log_mt_cells(
    log: &mut dyn FnMut(&str, &str, &str),
    m_mt: f64,
    s_mt: f64,
    m_auto: f64,
    s_auto: f64,
    after_gc: bool,
) {
    let suffix = if after_gc { " after GC correction" } else { "" };
    let mean = 2.0 * m_mt / m_auto;
    let sigma = 2.0 * s_mt / m_auto + s_auto * m_mt / (m_auto * m_auto);
    log(
        "root",
        "INFO",
        &format!(
            "Mitochondria stat - number of mitochondria per cell{suffix}:  {mean:.2} +- {sigma:.2}"
        ),
    );
}
