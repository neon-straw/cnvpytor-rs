//! Interactive RD genotyping from stdin (`viewer.py` `genotype` / `genotype_all`).

use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};
use std::path::Path;

use hdf5::File;
use ndarray::Array2;

use crate::calling::{self, Gaps};
use crate::genome;
use crate::{Error, Result};

use super::analysis::{histogram, list_suffix_members};
use super::reference::Resources;
use super::snp::Selection;
use super::{map_h5, read_fixed_ascii_column};

const MAX_REGION_SIZE: i64 = 1_000_000_000;
const GENOME_SIZE: f64 = 2.9e9;

#[derive(Debug)]
pub enum Failure {
    EmptyDepth,
    OutOfRange,
    EmptyDistance,
    MissingNormalLevel,
    MissingLikelihood,
}

/// Pinned `decode_position` (`utils.py`).
fn decode_position(raw: &str) -> Result<i64> {
    let expanded = raw.replace(['K', 'k'], "000").replace(['M', 'm'], "000000");
    let trimmed = expanded.trim();
    if trimmed.split('_').any(str::is_empty) {
        return Err(Error::SnpInput(format!(
            "ValueError: invalid literal for int() with base 10: '{expanded}'"
        )));
    }
    trimmed.replace('_', "").parse().map_err(|_| {
        Error::SnpInput(format!(
            "ValueError: invalid literal for int() with base 10: '{expanded}'"
        ))
    })
}

/// Pinned `decode_region` (`utils.py`).
pub(crate) fn decode_region(region: &str, max_size: i64) -> Result<Vec<(String, i64, i64)>> {
    let mut out = Vec::new();
    for part in region.split(',') {
        let mut chr_interval = part.splitn(2, ':');
        let chrom = chr_interval.next().unwrap_or("").to_string();
        if chrom.contains(['/', '\0']) {
            return Err(Error::Format("invalid chromosome in region".into()));
        }
        if let Some(interval) = chr_interval.next() {
            let mut bounds = interval.splitn(2, '-');
            let start = decode_position(bounds.next().unwrap_or(""))?;
            let end = decode_position(bounds.next().unwrap_or(""))?;
            if start < 0 || end < start || end > i64::MAX - max_size {
                return Err(Error::Format("invalid region".into()));
            }
            out.push((chrom, start, end));
        } else {
            out.push((chrom, 1, max_size));
        }
    }
    Ok(out)
}

fn rd_suffix(mask: bool) -> String {
    if mask {
        "_GC_mask".to_string()
    } else {
        "_GC".to_string()
    }
}

fn chromosome_length(file: &File, chrom: &str) -> Result<Option<i64>> {
    let Some(chr_len) = read_fixed_ascii_column(file, "chr_len")? else {
        return Ok(None);
    };
    for pair in chr_len.as_chunks::<2>().0 {
        if pair[0] == chrom {
            let len: i64 = pair[1]
                .parse()
                .map_err(|_| Error::Format(format!("invalid chr_len for {chrom}")))?;
            return Ok(Some(len));
        }
    }
    Ok(None)
}

fn read_rd_histogram(file: &File, chrom: &str, bin: i64, mask: bool) -> Result<(Vec<f64>, bool)> {
    histogram(file, &format!("his_rd_p_{chrom}_{bin}{}", rd_suffix(mask)))
}

fn resolve_pos2(file: &File, chrom: &str, pos2: i64) -> Result<i64> {
    if pos2 == MAX_REGION_SIZE
        && let Some(len) = chromosome_length(file, chrom)?
    {
        return Ok(len);
    }
    Ok(pos2)
}

// A zero coordinate gives index -1 in Python, which selects the last bin.
fn bin_value<T>(values: &[T], index: i64) -> Option<&T> {
    if index == -1 {
        values.last()
    } else {
        values.get(index as usize)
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
        if let Some(&v) = bin_value(his_p, bin1) {
            rc = part(pos2 - pos1 + 1, v);
        }
    } else {
        if let Some(&v) = bin_value(his_p, bin1) {
            rc = part(bin1 * bs - pos1 + 1 + bs, v);
        }
        if let Some(&v) = bin_value(his_p, bin2) {
            rc = add(rc, part(pos2 - bin2 * bs, v));
        }
        for ix in (bin1 + 1)..bin2.min(his_p.len() as i64) {
            if let Some(&v) = his_p.get(ix as usize) {
                rc = add(rc, v);
            }
        }
    }
    rc
}

struct RdWindow {
    rc: f64,
    sp: f64,
    su: f64,
    nansize: i64,
}

fn accumulate(sum: &mut f64, value: f64, span: Option<i64>, bs: i64, single: bool) {
    *sum = if single {
        let v = value as f32;
        f64::from(*sum as f32 + span.map_or(v, |n| n as f32 * v / bs as f32))
    } else {
        *sum + span.map_or(value, |n| n as f64 * value / bs as f64)
    };
}

fn rd_window(state: &ChromState, bs: i64, pos1: i64, pos2: i64) -> RdWindow {
    let bin1 = (pos1 - 1).div_euclid(bs);
    let bin2 = (pos2 - 1).div_euclid(bs);
    let mut win = RdWindow {
        rc: 0.,
        sp: 0.,
        su: 0.,
        nansize: 0,
    };
    // A failed index stops the current Python try block after any successful
    // numerator updates. Only bins with all three values contribute to nansize.
    let mut add = |i, span| -> Option<()> {
        let &v = bin_value(&state.his_p, i)?;
        if v.is_nan() {
            return Some(());
        }
        accumulate(&mut win.rc, v, span, bs, state.single);
        accumulate(
            &mut win.sp,
            *bin_value(&state.qrd_p, i)?,
            span,
            bs,
            state.parity_single,
        );
        accumulate(
            &mut win.su,
            *bin_value(&state.qrd_u, i)?,
            span,
            bs,
            state.unique_single,
        );
        win.nansize += span.unwrap_or(bs);
        Some(())
    };
    if bin1 == bin2 {
        add(bin1, Some(pos2 - pos1 + 1));
    } else {
        if add(bin1, Some(bin1 * bs - pos1 + 1 + bs)).is_some() {
            add(bin2, Some(pos2 - bin2 * bs));
        }
        for i in bin1 + 1..bin2.min(state.his_p.len() as i64) {
            add(i, None);
        }
    }
    win
}

fn gc_p_n(counts: &[i64], pos1: i64, pos2: i64, sbin1: i64, sbin2: i64, same_bin: bool) -> f64 {
    let mut p_n = 0.0;
    if same_bin {
        if let Some(&c) = bin_value(counts, sbin1) {
            p_n = (pos2 - pos1 + 1) as f64 * c as f64 / 100.0;
        }
    } else {
        if let Some(&c) = bin_value(counts, sbin1) {
            p_n += (sbin1 * 100 - pos1 + 101) as f64 * c as f64 / 100.0;
        }
        if let Some(&c) = bin_value(counts, sbin2) {
            p_n += (pos2 - sbin2 * 100) as f64 * c as f64 / 100.0;
        }
        for ix in (sbin1 + 1)..sbin2.min(counts.len() as i64) {
            if let Some(&c) = counts.get(ix as usize) {
                p_n += c as f64;
            }
        }
    }
    p_n
}

fn slice_bound(index: i64, len: usize) -> usize {
    if index < 0 {
        len.saturating_sub(index.unsigned_abs() as usize)
    } else {
        (index as usize).min(len)
    }
}

fn gap_distance_min(gaps: &Gaps, sbin1: i64, sbin2: i64) -> Result<i64> {
    let end = slice_bound(sbin2, gaps.distance.len());
    gaps.distance
        .get(slice_bound(sbin1, gaps.distance.len())..end)
        .and_then(|slice| slice.iter().copied().min())
        .ok_or(Error::Genotype(Failure::EmptyDistance))
}

#[derive(Default)]
struct ChromState {
    parity_single: bool,
    unique_single: bool,
    his_p: Vec<f64>,
    single: bool,
    qrd_p: Vec<f64>,
    qrd_u: Vec<f64>,
    mean: f64,
    stdev: f64,
    gaps: Option<Gaps>,
}

/// Per-bin SNP histograms for one chromosome (`viewer.py` `genotype_all` reload guard).
struct SnpChromData {
    likelihood: Array2<f64>,
    hets: Vec<f64>,
    homs: Vec<f64>,
}

#[derive(Default)]
struct AllChromCache {
    chrom: String,
    mask: bool,
    selection: Selection,
    states: HashMap<i64, ChromState>,
    snp: HashMap<i64, SnpChromData>,
}

struct Session<'a> {
    file: &'a File,
    resources: &'a Resources,
    gc_map: HashMap<String, String>,
    snp_chroms: HashSet<String>,
    all_cache: AllChromCache,
    warned_nan: bool,
    warned_zero: [bool; 2],
}

impl<'a> Session<'a> {
    fn new(file: &'a File, resources: &'a Resources) -> Result<Self> {
        let rd_names = read_fixed_ascii_column(file, "rd_chromosomes")?.unwrap_or_default();
        let mut gc_map = HashMap::new();
        for label in list_suffix_members(&resources.gc, "_gc")? {
            if let Some(rd) = genome::rd_chromosome_name(&rd_names, &label) {
                gc_map.insert(rd.to_string(), label);
            }
        }
        let snp_chroms = read_snp_chromosomes(file)?;
        Ok(Self {
            file,
            resources,
            gc_map,
            snp_chroms,
            all_cache: AllChromCache::default(),
            warned_nan: false,
            warned_zero: [false; 2],
        })
    }

    fn load_chrom(&self, chrom: &str, bin: i64, mask: bool) -> Result<ChromState> {
        let (his_p, single) = read_rd_histogram(self.file, chrom, bin, mask)?;
        let (qrd_p, parity_single) = histogram(self.file, &format!("his_rd_p_{chrom}_{bin}"))?;
        let (qrd_u, unique_single) = histogram(self.file, &format!("his_rd_u_{chrom}_{bin}"))?;
        let (mean, stdev) = super::analysis::rd_normal_level(self.file, bin, true)?;
        let gaps = self.gaps_for(chrom)?;
        Ok(ChromState {
            parity_single,
            unique_single,
            single,
            his_p,
            qrd_p,
            qrd_u,
            mean,
            stdev,
            gaps,
        })
    }

    fn gaps_for(&self, chrom: &str) -> Result<Option<Gaps>> {
        let Some(label) = self.gc_map.get(chrom) else {
            return Ok(None);
        };
        let gc_name = format!("{label}_gc");
        if !File::open(&self.resources.gc)
            .map_err(map_h5)?
            .link_exists(&gc_name)
        {
            return Ok(None);
        }
        let raw = self.resources.read_gc(label)?;
        Ok(Some(Gaps::new(&raw)?))
    }
}

fn read_snp_chromosomes(file: &File) -> Result<HashSet<String>> {
    let Some(names) = read_fixed_ascii_column(file, "snp_chromosomes")? else {
        return Ok(HashSet::new());
    };
    Ok(names.into_iter().collect())
}

fn read_snp_count_vector(file: &File, name: &str) -> Result<Vec<f64>> {
    if !file.link_exists(name) {
        return Ok(Vec::new());
    }
    let ds = file.dataset(name).map_err(map_h5)?;
    let dtype = ds.dtype().map_err(map_h5)?;
    if dtype.is::<u64>() {
        let values: ndarray::Array1<u64> = ds.read().map_err(map_h5)?;
        Ok(values.iter().map(|&v| v as f64).collect())
    } else if dtype.is::<u32>() {
        let values: ndarray::Array1<u32> = ds.read().map_err(map_h5)?;
        Ok(values.iter().map(|&v| f64::from(v)).collect())
    } else {
        ds.read_raw::<f64>().map_err(map_h5)
    }
}

fn load_snp_chrom_data(
    file: &File,
    chrom: &str,
    bin: i64,
    selection: Selection,
) -> Result<SnpChromData> {
    let flag = crate::store::baf::suffix(selection);
    let c01 = read_snp_count_vector(file, &format!("snp_bafc_01_{chrom}_{bin}{flag}"))?;
    let c10 = read_snp_count_vector(file, &format!("snp_bafc_10_{chrom}_{bin}{flag}"))?;
    let homs = read_snp_count_vector(file, &format!("snp_bafc_11_{chrom}_{bin}{flag}"))?;
    let len = c01.len().max(c10.len()).max(homs.len());
    let mut hets = vec![0.; len];
    for (idx, het) in hets.iter_mut().enumerate() {
        let a = c01.get(idx).copied().unwrap_or(0.);
        let b = c10.get(idx).copied().unwrap_or(0.);
        *het = a + b;
    }
    Ok(SnpChromData {
        likelihood: crate::store::baf::likelihood(file, chrom, bin, selection)?
            .ok_or(Error::Genotype(Failure::MissingLikelihood))?,
        hets,
        homs,
    })
}

fn sum_slice(values: &[f64], start: i64, end_inclusive: i64) -> i64 {
    let start = start.max(0) as usize;
    let end = (end_inclusive + 1).max(0) as usize;
    if start >= values.len() || start >= end {
        return 0;
    }
    values[start..end.min(values.len())]
        .iter()
        .copied()
        .sum::<f64>() as i64
}

fn snp_region_fields(data: &SnpChromData, bin1: i64, bin2: i64) -> (i64, i64, f64, f64) {
    if data.likelihood.is_empty() {
        return (0, 0, 0., 1.);
    }
    let homs = sum_slice(&data.homs, bin1, bin2);
    let hets = sum_slice(&data.hets, bin1, bin2);
    let end = (bin2 + 1).min(data.likelihood.nrows() as i64);
    let width = data.likelihood.ncols();
    let mut log_lh = vec![0.; width];
    for ix in bin1..end {
        let ix = if ix < 0 {
            ix + data.likelihood.nrows() as i64
        } else {
            ix
        };
        if ix < 0 {
            continue;
        }
        let row = data.likelihood.row(ix as usize);
        let row_sum: f64 = row.iter().sum();
        if !row_sum.is_finite() {
            continue;
        }
        for (acc, &value) in log_lh.iter_mut().zip(row.iter()) {
            let mut tmp = (value + 1e-100).ln();
            if !tmp.is_finite() {
                tmp = -100.;
            }
            *acc += tmp;
        }
    }
    let max_log = log_lh.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut lh: Vec<f64> = log_lh
        .iter()
        .map(|&x| crate::numpy_exp::exp(x - max_log))
        .collect();
    let norm: f64 = lh.iter().sum();
    if norm > 0. {
        for value in &mut lh {
            *value /= norm;
        }
    }
    let (baf, baf_p) = crate::store::baf::baf_pval(&lh);
    (homs, hets, baf, baf_p)
}

fn snp_placeholders() -> (i64, i64, f64, f64) {
    (0, 0, 0., 1.)
}

fn copy_number_simple(rc: f64, mean: f64, span: i64, bs: i64) -> f64 {
    2.0 * rc / (mean * span as f64 / bs as f64)
}

fn copy_number_all(rc: f64, mean: f64, nansize: i64, bs: i64) -> f64 {
    if nansize == 0 {
        f64::NAN
    } else {
        2.0 * rc / (mean * nansize as f64 / bs as f64)
    }
}

fn genotype_line_simple(
    session: &mut Session<'_>,
    bins: &[i64],
    mask: bool,
    region: &str,
    out: &mut dyn Write,
) -> Result<()> {
    for (chrom, pos1, mut pos2) in decode_region(region, MAX_REGION_SIZE)? {
        pos2 = resolve_pos2(session.file, &chrom, pos2)?;
        write!(out, "{chrom}:{pos1}-{pos2}").map_err(Error::Io)?;
        for &bs in bins {
            let (his_p, single) = read_rd_histogram(session.file, &chrom, bs, mask)?;
            let (mean, _) = super::analysis::rd_normal_level(session.file, bs, true)?;
            let rc = rc_simple(&his_p, bs, pos1, pos2, single);
            if mean == 0. && his_p.is_empty() {
                return Err(Error::Genotype(Failure::MissingNormalLevel));
            }
            let warning = usize::from(rc == 0.);
            if mean == 0. && rc.is_finite() && !session.warned_zero[warning] {
                session.warned_zero[warning] = true;
                let message = if rc == 0. {
                    "invalid value"
                } else {
                    "divide by zero"
                };
                eprintln!(
                    r#"cnvpytor/viewer.py:4202: RuntimeWarning: {message} encountered in scalar divide
  print("\t%f" % (2. * rc / (mean * (pos2 - pos1 + 1) / bs)), end="")
cnvpytor/viewer.py:4206: RuntimeWarning: {message} encountered in scalar divide
  ret[-1].append(2. * rc / (mean * (pos2 - pos1 + 1) / bs))"#
                );
            }
            let cn = copy_number_simple(rc, mean, pos2 - pos1 + 1, bs);
            write!(out, "\t{}", format!("{cn:.6}").to_ascii_lowercase()).map_err(Error::Io)?;
        }
        writeln!(out).map_err(Error::Io)?;
    }
    Ok(())
}

fn genotype_line_all(
    session: &mut Session<'_>,
    bins: &[i64],
    mask: bool,
    use_snp: bool,
    selection: Selection,
    region: &str,
    out: &mut dyn Write,
) -> Result<()> {
    if bins.is_empty() {
        return Ok(());
    }
    let regs = decode_region(region, MAX_REGION_SIZE)?;
    let Some((chrom, pos1, mut pos2)) = regs.first().cloned() else {
        return Ok(());
    };
    pos2 = resolve_pos2(session.file, &chrom, pos2)?;
    let mut per_bin = Vec::with_capacity(bins.len());
    for &bs in bins {
        if session.all_cache.chrom != chrom
            || session.all_cache.mask != mask
            || session.all_cache.selection != selection
        {
            session.all_cache = AllChromCache {
                chrom: chrom.clone(),
                mask,
                selection,
                ..Default::default()
            };
        }
        if !session.all_cache.states.contains_key(&bs) {
            let state = session.load_chrom(&chrom, bs, mask)?;
            session.all_cache.states.insert(bs, state);
        }
        let state = &session.all_cache.states[&bs];
        let win = rd_window(state, bs, pos1, pos2);
        let cn = copy_number_all(win.rc, state.mean, win.nansize, bs);
        let bin1 = (pos1 - 1).div_euclid(bs);
        let bin2 = (pos2 - 1).div_euclid(bs);
        let first = slice_bound(bin1, state.his_p.len());
        let window = state
            .his_p
            .get(first..slice_bound(bin2 + 1, state.his_p.len()))
            .unwrap_or_default();
        if !session.warned_nan && window.iter().all(|v| v.is_nan()) {
            session.warned_nan = true;
            eprintln!(
                "cnvpytor/utils.py:619: RuntimeWarning: Mean of empty slice
  aver = np.nanmean(rd[start:end])
numpy/lib/_nanfunctions_impl.py:1998: RuntimeWarning: Degrees of freedom <= 0 for slice.
  var = nanvar(a, axis=axis, dtype=dtype, out=out, ddof=ddof,
cnvpytor/utils.py:627: RuntimeWarning: Mean of empty slice
  aver = np.nanmean(rd[start:end])"
            );
            if !window.is_empty() {
                eprintln!(
                    "cnvpytor/utils.py:628: RuntimeWarning: All-NaN slice encountered
  max = np.nanmax(rd[start:end])
cnvpytor/utils.py:629: RuntimeWarning: All-NaN slice encountered
  min = np.nanmin(rd[start:end])"
                );
            }
        }
        if window.is_empty() {
            return Err(Error::Genotype(if state.his_p.is_empty() {
                Failure::EmptyDepth
            } else {
                Failure::OutOfRange
            }));
        }
        let (e1_raw, e2_raw) = calling::e_values(
            state.mean,
            state.stdev,
            &state.his_p,
            first,
            first + (bin2 - bin1 + 1) as usize,
            state.single,
        );
        let e1 = e1_raw * GENOME_SIZE / bs as f64;
        let e2 = e2_raw * GENOME_SIZE;
        let q0 = if win.sp == 0. {
            0.
        } else {
            calling::q0(win.sp, win.su, state.parity_single && state.unique_single)
        };
        let (p_n, d_g) = if let Some(ref gaps) = state.gaps {
            let sbin1 = (pos1 - 1).div_euclid(100);
            let sbin2 = (pos2 - 1).div_euclid(100);
            let raw = gc_p_n(&gaps.counts, pos1, pos2, sbin1, sbin2, bin1 == bin2);
            (
                1.0 - raw / (pos2 - pos1 + 1) as f64,
                gap_distance_min(gaps, sbin1, sbin2)?,
            )
        } else {
            (-1., -1)
        };
        let frac = win.nansize as f64 / (pos2 - pos1 + 1) as f64;
        let snp_fields = if use_snp && session.snp_chroms.contains(&chrom) {
            let data = match session.all_cache.snp.entry(bs) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(load_snp_chrom_data(session.file, &chrom, bs, selection)?)
                }
                std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
            };
            snp_region_fields(data, bin1, bin2)
        } else {
            snp_placeholders()
        };
        per_bin.push((cn, e1, e2, q0, p_n, d_g, frac, snp_fields));
    }
    write!(out, "{chrom}:{pos1}-{pos2}").map_err(Error::Io)?;
    for (cn, e1, e2, q0, p_n, d_g, frac, (homs, hets, baf, baf_p)) in per_bin {
        write!(
            out,
            "\t{}\t{}\t{}\t{q0:.4}\t{p_n:.4}\t{d_g}\t{frac:.4}\t{homs}\t{hets}\t{baf:.4}\t{}",
            format!("{cn:.4}").to_ascii_lowercase(),
            calling::scientific(e1),
            calling::scientific(e2),
            calling::scientific(baf_p),
        )
        .map_err(Error::Io)?;
    }
    writeln!(out).map_err(Error::Io)?;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn run_genotype(
    root: &Path,
    data: &Path,
    bins: &[i64],
    mask: bool,
    all: bool,
    use_snp: bool,
    selection: Selection,
    input: impl BufRead,
    mut out: impl Write,
) -> Result<()> {
    if bins.iter().any(|&bs| bs <= 0 || bs % 100 != 0) {
        return Err(Error::InvalidInput("invalid genotype bin size".into()));
    }
    let file = File::open(root).map_err(map_h5)?;
    let resources = Resources::open(root, data)?;
    let mut session = Session::new(&file, &resources)?;
    for line in input.lines() {
        let line = line.map_err(Error::Io)?;
        if line.is_empty() {
            break;
        }
        if all {
            genotype_line_all(
                &mut session,
                bins,
                mask,
                use_snp,
                selection,
                &line,
                &mut out,
            )?;
        } else {
            genotype_line_simple(&mut session, bins, mask, &line, &mut out)?;
        }
    }
    Ok(())
}

/// Read region lines from `input` and print genotypes to `out` (pinned `genotype_prompt`).
pub fn genotype(
    root: &Path,
    data: &Path,
    bins: &[i64],
    mask: bool,
    all: bool,
    input: impl BufRead,
    out: impl Write,
) -> Result<()> {
    run_genotype(
        root,
        data,
        bins,
        mask,
        all,
        false,
        Selection {
            mask: false,
            id: false,
            phase: false,
        },
        input,
        out,
    )
}

/// Same as [`genotype`] with SNP columns in `-a` mode (`viewer.py` `genotype_all`).
#[allow(clippy::too_many_arguments)]
pub fn genotype_with_snps(
    root: &Path,
    data: &Path,
    bins: &[i64],
    mask: bool,
    all: bool,
    selection: Selection,
    input: impl BufRead,
    out: impl Write,
) -> Result<()> {
    run_genotype(root, data, bins, mask, all, true, selection, input, out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decode_position_k_m() {
        assert_eq!(decode_position("2K").unwrap(), 2000);
        assert_eq!(decode_position("3M").unwrap(), 3_000_000);
        assert_eq!(decode_position("101").unwrap(), 101);
    }

    #[test]
    fn decode_region_comma_and_full_chrom() {
        let regs = decode_region("chr1:95-105,chr2:101-401", MAX_REGION_SIZE).unwrap();
        assert_eq!(
            regs,
            vec![("chr1".into(), 95, 105), ("chr2".into(), 101, 401),]
        );
        let full = decode_region("chr1", MAX_REGION_SIZE).unwrap();
        assert_eq!(full, vec![("chr1".into(), 1, MAX_REGION_SIZE)]);
    }

    #[test]
    fn rc_simple_matches_partial_bins() {
        let mut his = vec![0.; 10];
        his[0] = 2.0;
        his[1] = 4.0;
        let rc = rc_simple(&his, 100, 95, 205, false);
        // Six bases in bin 0, all of bin 1 and five bases in the zero bin.
        assert_eq!(rc, 6. * 2. / 100. + 4.);
    }

    #[test]
    fn likelihood_baf_pval_center_gives_p_one() {
        let lh = vec![0.0, 0.0, 1.0, 0.0, 0.0];
        let (_, p) = crate::store::baf::baf_pval(&lh);
        assert_eq!(p, 1.0);
    }

    #[test]
    fn expand_half_likelihood_width() {
        let half = Array2::from_shape_vec((1, 3), vec![0.1_f32, 0.8, 0.1]).unwrap();
        let rows = crate::store::baf::expand_likelihood_half(half).unwrap();
        assert_eq!(rows.ncols(), 5);
        assert!((rows[(0, 3)] - 0.8).abs() < 1e-6);
    }

    #[test]
    fn snp_region_sums_bins() {
        let data = SnpChromData {
            likelihood: Array2::from_elem((2, 2), 0.5),
            hets: vec![10., 20.],
            homs: vec![1., 2.],
        };
        let (homs, hets, _, _) = snp_region_fields(&data, 0, 1);
        assert_eq!(homs, 3);
        assert_eq!(hets, 30);
    }

    #[test]
    fn rd_window_skips_nan() {
        let his = vec![f64::NAN, 3.0];
        let q = vec![1.0, 3.0];
        let u = vec![0.5, 1.0];
        let state = ChromState {
            his_p: his,
            qrd_p: q,
            qrd_u: u,
            ..Default::default()
        };
        let win = rd_window(&state, 100, 101, 200);
        assert_eq!(win.nansize, 100);
        assert_eq!(win.rc, 3.0);
    }
}
