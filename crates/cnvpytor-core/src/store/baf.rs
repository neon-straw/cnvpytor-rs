//! BAF histograms, per-bin likelihood, and supporting statistics (P0 `-baf`).

use super::sites;
use super::snp::{Context, Selection, Site};
use super::{map_h5, publish_staging_update, unlink_if_dataset};
use crate::{Error, Result};
use hdf5::File;
use ndarray::{Array2, Axis};

/// Parameters for [`calculate`], matching P0 `Root.calculate_baf`.
pub struct Options {
    pub selection: Selection,
    pub resolution: usize,
    pub reduce_noise: bool,
    pub width: f64,
    pub use_hom: bool,
    pub alt_correct: bool,
    pub save_likelihood: bool,
}

pub fn calculate(ctx: &Context<'_>, bins: &[i64], opts: &Options) -> Result<()> {
    if bins.is_empty() {
        return Ok(());
    }
    let res = opts.resolution;
    let sel = opts.selection;
    publish_staging_update(ctx.root, |file, _| {
        calculate_in_file(ctx, file, bins, opts, res, sel)
    })?;
    Ok(())
}

// Python's default warning filter emits each warning once per source location.
#[derive(Default)]
struct BafWarnings {
    allocation: bool,
    heterozygous_indexing: bool,
    homozygous_indexing: bool,
    heterozygous_division: bool,
    homozygous_division: bool,
}

struct BinWorkspace {
    bs: i64,
    max_bin: usize,
    count00: Vec<u64>,
    count01: Vec<u64>,
    count10: Vec<u64>,
    count11: Vec<u64>,
    reads00: Vec<f64>,
    reads01: Vec<f64>,
    reads10: Vec<f64>,
    reads11: Vec<f64>,
    baf: Vec<f64>,
    maf: Vec<f64>,
    likelihood: Vec<Vec<f64>>,
    i1: Vec<f64>,
    i2: Vec<f64>,
}

fn calculate_in_file(
    ctx: &Context<'_>,
    file: &File,
    bins: &[i64],
    opts: &Options,
    res: usize,
    sel: Selection,
) -> Result<()> {
    let mut warnings = BafWarnings::default();
    let snp_chroms = sites::chromosomes(file)?;
    let targets: Vec<String> = if ctx.chroms.is_empty() {
        snp_chroms
    } else {
        ctx.chroms
            .iter()
            .filter(|c| snp_chroms.iter().any(|s| s == *c))
            .cloned()
            .collect()
    };
    if targets.is_empty() {
        return Ok(());
    }
    let alt_factor = if opts.alt_correct {
        let ratio = alt_ref_bias(file, &targets, sel)?;
        if ratio <= 0.0 {
            return Err(Error::Format(
                "alt/reference bias ratio is non-positive".into(),
            ));
        }
        1.0 / ratio
    } else {
        1.0
    };
    for chrom in &targets {
        (ctx.log)(
            "root",
            "INFO",
            &format!("Calculating BAF histograms for chromosome '{chrom}'."),
        );
        let sites = sites::read(file, chrom, None)?;
        if sites.is_empty() {
            return Err(Error::Format(format!(
                "SNP sites for chromosome '{chrom}' are empty"
            )));
        }
        validate_baf_resolution(res)?;
        let max_pos = sites.last().expect("non-empty").pos;
        let mut workspaces = Vec::with_capacity(bins.len());
        // P0 keys arrays by width but iterates every request, including repeats.
        let mut order = Vec::with_capacity(bins.len());
        for &bs in bins {
            if bs <= 0 {
                return Err(Error::InvalidInput(format!("invalid BAF bin size {bs}")));
            }
            if let Some(index) = workspaces.iter().position(|w: &BinWorkspace| w.bs == bs) {
                order.push(index);
            } else {
                order.push(workspaces.len());
                workspaces.push(allocate_bin_workspace(bs, max_pos, res, &mut warnings)?);
            }
        }
        let lh_x = linspace_unit(res - 1);
        accumulate_sites_into_bins(
            &sites,
            &mut workspaces,
            &order,
            opts,
            alt_factor,
            &lh_x,
            &mut warnings,
        )?;
        for index in order {
            let ws = &mut workspaces[index];
            finalize_bin_workspace(ws, opts, res, sel, &mut warnings)?;
            (ctx.log)(
                "root",
                "INFO",
                &format!(
                    "Saving BAF histograms with bin size {} for chromosome '{chrom}'.",
                    ws.bs
                ),
            );
            write_bin_workspace(file, chrom, ws, opts, res, sel)?;
        }
    }
    Ok(())
}

fn allocate_bin_workspace(
    bs: i64,
    max_pos: u32,
    res: usize,
    warnings: &mut BafWarnings,
) -> Result<BinWorkspace> {
    let max_bin = max_bin_count(max_pos, bs, &mut warnings.allocation)?;
    let grid = res - 1;
    let mut likelihood = vec![vec![0f64; grid]; max_bin];
    let uniform = 1.0 / grid as f64;
    for row in &mut likelihood {
        row.fill(uniform);
    }
    Ok(BinWorkspace {
        bs,
        max_bin,
        count00: vec![0u64; max_bin],
        count01: vec![0u64; max_bin],
        count10: vec![0u64; max_bin],
        count11: vec![0u64; max_bin],
        reads00: vec![0f64; max_bin],
        reads01: vec![0f64; max_bin],
        reads10: vec![0f64; max_bin],
        reads11: vec![0f64; max_bin],
        baf: vec![0f64; max_bin],
        maf: vec![0f64; max_bin],
        likelihood,
        i1: vec![f64::NAN; max_bin],
        i2: vec![0f64; max_bin],
    })
}

fn accumulate_sites_into_bins(
    sites: &[Site],
    workspaces: &mut [BinWorkspace],
    order: &[usize],
    opts: &Options,
    alt_factor: f64,
    lh_x: &[f64],
    warnings: &mut BafWarnings,
) -> Result<()> {
    let sel = opts.selection;

    for site in sites {
        if !site_passes(*site, sel.mask, sel.id) {
            continue;
        }
        let mut nalt = site.nalt as f64;
        if alt_factor != 1.0 {
            nalt *= alt_factor;
        }
        let nref = site.nref as f64;
        let het = is_het(site.gt);
        let guard = if het {
            &mut warnings.heterozygous_indexing
        } else {
            &mut warnings.homozygous_indexing
        };
        for &index in order {
            let ws = &mut workspaces[index];
            let b = super::snp::histogram_bin_once(site.pos, ws.bs, ws.max_bin, guard)?;
            if het {
                accumulate_het_site_into_bin(ws, site.gt, b, nalt, nref, opts, lh_x);
            } else {
                accumulate_hom_site_into_bin(ws, site.gt, b, nalt, nref, sel.phase);
            }
        }
    }
    Ok(())
}

fn accumulate_het_site_into_bin(
    ws: &mut BinWorkspace,
    gt: u8,
    b: usize,
    nalt: f64,
    nref: f64,
    opts: &Options,
    lh_x: &[f64],
) {
    if opts.selection.phase {
        if gt == 5 {
            ws.reads01[b] += nref;
            ws.reads10[b] += nalt;
            ws.count10[b] += 1;
            update_likelihood_row(
                &mut ws.likelihood[b],
                nalt,
                nref,
                lh_x,
                opts.reduce_noise,
                opts.width,
                true,
            );
        }
        if gt == 6 {
            ws.reads01[b] += nalt;
            ws.reads10[b] += nref;
            ws.count01[b] += 1;
            update_likelihood_row(
                &mut ws.likelihood[b],
                nref,
                nalt,
                lh_x,
                opts.reduce_noise,
                opts.width,
                true,
            );
        }
    } else {
        let snp_baf = nalt / (nalt + nref);
        ws.reads01[b] += nalt;
        ws.reads10[b] += nref;
        ws.count01[b] += 1;
        let (k, m) = if opts.reduce_noise {
            noise_adjusted(nalt, nref)
        } else {
            (nalt * opts.width, nref * opts.width)
        };
        update_likelihood_row(&mut ws.likelihood[b], k, m, lh_x, false, opts.width, false);
        ws.baf[b] += snp_baf;
        ws.maf[b] += minor_allele_freq(snp_baf);
    }
}

fn accumulate_hom_site_into_bin(
    ws: &mut BinWorkspace,
    gt: u8,
    b: usize,
    nalt: f64,
    nref: f64,
    use_phase: bool,
) {
    if use_phase {
        if gt == 7 {
            ws.count11[b] += 1;
            ws.reads11[b] += nalt;
            ws.reads00[b] += nref;
        }
        if gt == 4 {
            ws.count00[b] += 1;
        }
    } else {
        ws.count11[b] += 1;
        ws.reads11[b] += nalt;
        ws.reads00[b] += nref;
    }
}

fn finalize_bin_workspace(
    ws: &mut BinWorkspace,
    opts: &Options,
    res: usize,
    sel: Selection,
    warnings: &mut BafWarnings,
) -> Result<()> {
    let grid = res - 1;
    let use_phase = sel.phase;
    for i in 0..ws.max_bin {
        let count = ws.count01[i] + ws.count10[i];
        if count > 0 {
            if grid == 0 {
                return Err(Error::SnpInput("ValueError: zero-size array to reduction operation maximum which has no identity".into()));
            }
            if use_phase {
                let denom = ws.reads01[i] + ws.reads10[i];
                if denom > 0.0 {
                    ws.baf[i] = ws.reads01[i] / denom;
                    ws.maf[i] = minor_allele_freq(ws.baf[i]);
                }
            } else {
                ws.baf[i] /= count as f64;
                ws.maf[i] /= count as f64;
            }
            let (one, two) = i1_i2(&ws.likelihood[i], res);
            maybe_warn_baf_i1_divide(res, one, &mut warnings.heterozygous_division);
            ws.i1[i] = one;
            ws.i2[i] = two;
        } else if opts.use_hom {
            apply_hom_likelihood(&mut ws.likelihood[i], res, ws.count00[i], ws.count11[i]);
            if ws.likelihood[i].iter().all(|&x| x == 0.) {
                if grid > 0 {
                    eprintln!("RuntimeWarning: invalid value encountered in divide");
                }
                return Err(Error::SnpInput(
                    "IndexError: index 0 is out of bounds for axis 0 with size 0".into(),
                ));
            }
            let (one, two) = i1_i2(&ws.likelihood[i], res);
            maybe_warn_baf_i1_divide(res, one, &mut warnings.homozygous_division);
            ws.i1[i] = one;
            ws.i2[i] = two;
        }
    }
    Ok(())
}

fn write_bin_workspace(
    file: &File,
    chrom: &str,
    ws: &BinWorkspace,
    opts: &Options,
    res: usize,
    sel: Selection,
) -> Result<()> {
    let bs = ws.bs;
    let half = res / 2;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin count 0|0",
        u64_slice(&ws.count00),
    )?;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin count 0|1",
        u64_slice(&ws.count01),
    )?;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin count 1|0",
        u64_slice(&ws.count10),
    )?;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin count 1|1",
        u64_slice(&ws.count11),
    )?;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin reads 0|0",
        u64_slice(&f64_reads_to_u64(&ws.reads00)),
    )?;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin reads 0|1",
        u64_slice(&f64_reads_to_u64(&ws.reads01)),
    )?;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin reads 1|0",
        u64_slice(&f64_reads_to_u64(&ws.reads10)),
    )?;
    write_signal(
        file,
        chrom,
        bs,
        sel,
        "SNP bin reads 1|1",
        u64_slice(&f64_reads_to_u64(&ws.reads11)),
    )?;
    write_signal_f32(file, chrom, bs, sel, "SNP baf", &ws.baf)?;
    write_signal_f32(file, chrom, bs, sel, "SNP maf", &ws.maf)?;
    if opts.save_likelihood {
        write_likelihood_half(file, chrom, bs, sel, &ws.likelihood, half)?;
    }
    write_signal_f32(file, chrom, bs, sel, "SNP i1", &ws.i1)?;
    write_signal_f32(file, chrom, bs, sel, "SNP i2", &ws.i2)?;
    Ok(())
}

/// SNP suffix for HDF5 names (`_mask`, `_id`, `_hap` fragments).
pub(crate) fn suffix(sel: Selection) -> String {
    let mut s = String::new();
    if sel.mask {
        s.push_str("_mask");
    }
    if sel.id {
        s.push_str("_id");
    }
    if sel.phase {
        s.push_str("_hap");
    }
    s
}

/// P0 `utils.likelihood_baf_pval`.
pub(crate) fn baf_pval(lh: &[f64]) -> (f64, f64) {
    let res = lh.len();
    if res == 0 {
        return (0.0, 1.0);
    }
    let (_max_lh, ix_raw) = argmax(lh);
    let mut ix = ix_raw;
    if ix > res / 2 {
        ix = res - 1 - ix;
    }
    let b = (res / 2 - ix) as f64 / (res - 1) as f64;
    if ix == res / 2 {
        return (b, 1.0);
    }
    let ix1 = (res / 2 + ix) / 2;
    let ix2 = res - 1 - ix1;
    let total = sum(lh);
    let p = if total == 0.0 {
        1.0
    } else {
        sum(&lh[ix1..ix2]) / total
    };
    (b, p)
}

/// Load saved full or half likelihood for one bin row (all bins when `bin` indexes dataset dim 0).
pub(crate) fn likelihood(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
) -> Result<Option<Array2<f64>>> {
    if let Some(name) = signal_name(chrom, bin, "SNP likelihood half", sel)
        && file.link_exists(&name)
    {
        let half = read_f32_matrix(file, &name)?;
        return Ok(Some(expand_likelihood_half(half)?));
    }
    if let Some(name) = signal_name(chrom, bin, "SNP likelihood", sel)
        && file.link_exists(&name)
    {
        let full = read_f32_matrix(file, &name)?;
        return Ok(Some(f32_matrix_to_f64(full)));
    }
    Ok(None)
}

/// P0 `utils.calculate_likelihood` when no likelihood dataset is stored.
pub(crate) fn recompute(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    use_hom: bool,
    resolution: usize,
) -> Result<Array2<f64>> {
    let sites = sites::read(file, chrom, None)?;
    recompute_from_sites(&sites, bin, sel, use_hom, resolution)
}

pub(super) fn recompute_from_sites(
    sites: &[Site],
    bin_size: i64,
    sel: Selection,
    use_hom: bool,
    res: usize,
) -> Result<Array2<f64>> {
    let reduce_noise = false;
    let width = 0.8;
    if bin_size <= 0 {
        return Err(Error::InvalidInput("invalid likelihood dimensions".into()));
    }
    validate_baf_resolution(res)?;
    if sites.is_empty() {
        return Ok(Array2::zeros((0, res - 1)));
    }
    let max_pos = sites.last().expect("non-empty").pos;
    let max_bin = max_bin_count(max_pos, bin_size, &mut false)?;
    let grid = res - 1;
    let lh_x = linspace_unit(grid);
    let mut likelihood = vec![vec![1.0 / grid as f64; grid]; max_bin];
    let mut count00 = vec![0u64; max_bin];
    let mut count01 = vec![0u64; max_bin];
    let mut count10 = vec![0u64; max_bin];
    let mut count11 = vec![0u64; max_bin];
    let use_phase = sel.phase;
    let use_mask = sel.mask;
    let use_id = sel.id;

    for site in sites {
        if !site_passes(*site, use_mask, use_id) {
            continue;
        }
        let nalt = site.nalt as f64;
        let nref = site.nref as f64;
        let b = super::snp::histogram_bin(site.pos, bin_size, max_bin)?;
        if is_het(site.gt) {
            if use_phase {
                if site.gt == 5 {
                    count10[b] += 1;
                    update_likelihood_row(
                        &mut likelihood[b],
                        nalt,
                        nref,
                        &lh_x,
                        reduce_noise,
                        width,
                        true,
                    );
                }
                if site.gt == 6 {
                    count01[b] += 1;
                    update_likelihood_row(
                        &mut likelihood[b],
                        nref,
                        nalt,
                        &lh_x,
                        reduce_noise,
                        width,
                        true,
                    );
                }
            } else {
                count01[b] += 1;
                let (k, m) = if reduce_noise {
                    noise_adjusted(nalt, nref)
                } else {
                    (nalt * width, nref * width)
                };
                update_likelihood_row(&mut likelihood[b], k, m, &lh_x, false, width, false);
            }
        } else if use_phase {
            if site.gt == 7 {
                count11[b] += 1;
            }
            if site.gt == 4 {
                count00[b] += 1;
            }
        } else {
            count11[b] += 1;
        }
    }

    for i in 0..max_bin {
        if count01[i] + count10[i] == 0 && use_hom {
            apply_hom_likelihood(&mut likelihood[i], res, count00[i], count11[i]);
        }
    }
    Ok(rows_to_array2(likelihood))
}

fn alt_ref_bias(file: &File, chroms: &[String], sel: Selection) -> Result<f64> {
    let use_mask = sel.mask;
    let use_id = sel.id;
    let mut talt = 0f64;
    let mut tref = 0f64;
    let snp_chroms = sites::chromosomes(file)?;
    for chrom in &snp_chroms {
        if !chroms.is_empty() && !chroms.iter().any(|c| c == chrom) {
            continue;
        }
        let sites = sites::read(file, chrom, None)?;
        for site in &sites {
            if !site_passes(*site, use_mask, use_id) {
                continue;
            }
            if is_het_class(site.gt) {
                talt += site.nalt as f64;
                tref += site.nref as f64;
            }
        }
    }
    if tref == 0.0 {
        return Err(Error::Format(
            "cannot compute alt/reference bias without reference read counts".into(),
        ));
    }
    Ok(talt / tref)
}

fn site_passes(site: Site, use_mask: bool, use_id: bool) -> bool {
    (site.nalt + site.nref) > 0
        && (!use_id || site.flag & 1 != 0)
        && (!use_mask || site.flag & 2 != 0)
}

fn is_het(gt: u8) -> bool {
    gt == 1 || gt == 5 || gt == 6
}

fn is_het_class(gt: u8) -> bool {
    matches!(gt % 4, 1 | 2)
}

fn minor_allele_freq(snp_baf: f64) -> f64 {
    if snp_baf > 0.5 {
        1.0 - snp_baf
    } else {
        snp_baf
    }
}

fn noise_adjusted(nalt: f64, nref: f64) -> (f64, f64) {
    if nalt < nref {
        (nalt + 1.0, nref)
    } else if nref < nalt {
        (nalt, nref + 1.0)
    } else {
        (nalt, nref)
    }
}

fn linspace_unit(n: usize) -> Vec<f64> {
    if n <= 1 {
        return vec![0.0];
    }
    let step = 1.0 / (n as f64 - 1.0);
    let mut grid: Vec<_> = (0..n).map(|i| i as f64 * step).collect();
    // np.linspace assigns the requested endpoint after multiplying by the step.
    grid[n - 1] = 1.0;
    grid
}

fn beta_factor(k: f64, m: f64, p: f64, phased: bool) -> f64 {
    use crate::numpy_power::power;
    let forward = power(p, k) * power(1.0 - p, m);
    if k == m || phased {
        forward
    } else {
        forward + power(p, m) * power(1.0 - p, k)
    }
}

fn update_likelihood_row(
    row: &mut [f64],
    k: f64,
    m: f64,
    lh_x: &[f64],
    _reduce_noise: bool,
    _width: f64,
    phased: bool,
) {
    for (val, &p) in row.iter_mut().zip(lh_x) {
        *val *= beta_factor(k, m, p, phased);
    }
    normalize_row(row);
}

fn normalize_row(row: &mut [f64]) {
    let s = sum(row);
    if s != 0.0 {
        for v in row.iter_mut() {
            *v /= s;
        }
    }
}

fn apply_hom_likelihood(row: &mut [f64], res: usize, count00: u64, count11: u64) {
    let grid = row.len();
    let base = 1.0 / res as f64;
    let peak = 0.5 * (count00 + count11) as f64;
    for v in row.iter_mut() {
        *v = base;
    }
    if !row.is_empty() {
        row[0] = peak;
        row[grid - 1] = peak;
    }
    normalize_row(row);
}

fn i1_i2(row: &[f64], res: usize) -> (f64, f64) {
    let (max_lh, ix) = argmax(row);
    let half = res / 2;
    let pivot = half.saturating_sub(1);
    let denom = res.saturating_sub(2);
    // At resolution two NumPy performs 0/0. Preserve the target's invalid
    // division result, including the NaN sign stored in the float32 signal.
    let i1 = if denom == 0 && ix == pivot {
        super::snp::ZERO_OVER_ZERO
    } else {
        ix.abs_diff(pivot) as f64 / denom as f64
    };
    let i2 = if max_lh != 0.0 {
        row[pivot] / max_lh
    } else {
        0.0
    };
    (i1, i2)
}

fn argmax(values: &[f64]) -> (f64, usize) {
    let mut max_lh = f64::NEG_INFINITY;
    let mut ix = 0usize;
    for (i, &v) in values.iter().enumerate() {
        if v > max_lh || (v == max_lh && i < ix) {
            max_lh = v;
            ix = i;
        }
    }
    (max_lh, ix)
}

fn validate_baf_resolution(res: usize) -> Result<()> {
    match res {
        0 => Err(Error::SnpInput(
            "ValueError: Number of samples, -1, must be non-negative.".into(),
        )),
        _ => Ok(()),
    }
}

/// P0 `(pos[-1] - 1) // bin_size + 1`.
fn max_bin_count(max_pos: u32, bin_size: i64, warned: &mut bool) -> Result<usize> {
    if bin_size <= 0 {
        return Err(Error::InvalidInput("invalid SNP histogram bin size".into()));
    }
    super::snp::histogram_bin_once(max_pos, bin_size, usize::MAX, warned)?
        .checked_add(1)
        .ok_or(Error::Overflow)
}

fn f64_reads_to_u64(values: &[f64]) -> Vec<u64> {
    values.iter().map(|&v| v as u64).collect()
}

fn maybe_warn_baf_i1_divide(res: usize, i1: f64, warned: &mut bool) {
    if res == 2 && !i1.is_finite() && !*warned {
        *warned = true;
        eprintln!(
            "cnvpytor/root.py:2283: RuntimeWarning: invalid value encountered in scalar divide"
        );
        eprintln!(
            "  i1[bs][i] = 1.0 * (res // 2 - 1 - ix) / (res - 2) if ix <= (res // 2 - 1) else 1.0 * ("
        );
    }
}

pub(crate) fn expand_likelihood_half(half: Array2<f32>) -> Result<Array2<f64>> {
    let (_bins, w) = half.dim();
    if w == 0 {
        return Ok(f32_matrix_to_f64(half));
    }
    let mut out = Vec::with_capacity(half.len() + half.len() / w * (w - 1));
    for row in half.axis_iter(Axis(0)) {
        let r: Vec<f64> = row.iter().map(|&x| f64::from(x)).collect();
        let mut full = r.clone();
        for i in (0..w - 1).rev() {
            full.push(r[i]);
        }
        out.extend(full);
    }
    let cols = w + w - 1;
    let rows = half.nrows();
    Array2::from_shape_vec((rows, cols), out).map_err(|_| Error::Format("likelihood expand".into()))
}

fn f32_matrix_to_f64(m: Array2<f32>) -> Array2<f64> {
    m.mapv(f64::from)
}

fn rows_to_array2(rows: Vec<Vec<f64>>) -> Array2<f64> {
    let nrows = rows.len();
    let ncols = rows.first().map_or(0, |r| r.len());
    let flat: Vec<f64> = rows.into_iter().flatten().collect();
    Array2::from_shape_vec((nrows, ncols), flat).expect("rectangular likelihood")
}

fn signal_name(chrom: &str, bin: i64, signal: &str, sel: Selection) -> Option<String> {
    let suffix = suffix(sel);
    let name = match signal {
        "SNP bin count 0|0" => format!("snp_bafc_00_{chrom}_{bin}{suffix}"),
        "SNP bin count 0|1" => format!("snp_bafc_01_{chrom}_{bin}{suffix}"),
        "SNP bin count 1|0" => format!("snp_bafc_10_{chrom}_{bin}{suffix}"),
        "SNP bin count 1|1" => format!("snp_bafc_11_{chrom}_{bin}{suffix}"),
        "SNP bin reads 0|0" => format!("snp_readc_00_{chrom}_{bin}{suffix}"),
        "SNP bin reads 0|1" => format!("snp_readc_01_{chrom}_{bin}{suffix}"),
        "SNP bin reads 1|0" => format!("snp_readc_10_{chrom}_{bin}{suffix}"),
        "SNP bin reads 1|1" => format!("snp_readc_11_{chrom}_{bin}{suffix}"),
        "SNP baf" => format!("snp_baf_{chrom}_{bin}{suffix}"),
        "SNP maf" => format!("snp_maf_{chrom}_{bin}{suffix}"),
        "SNP likelihood" => format!("snp_likelihood_{chrom}_{bin}{suffix}"),
        "SNP likelihood half" => format!("snp_likelihood_half_{chrom}_{bin}{suffix}"),
        "SNP i1" => format!("snp_i1_{chrom}_{bin}{suffix}"),
        "SNP i2" => format!("snp_i2_{chrom}_{bin}{suffix}"),
        _ => return None,
    };
    Some(name)
}

fn u64_slice(v: &[u64]) -> &[u64] {
    v
}

fn write_signal(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    signal: &str,
    data: &[u64],
) -> Result<()> {
    let name = signal_name(chrom, bin, signal, sel)
        .ok_or_else(|| Error::Format(format!("unknown SNP signal label '{signal}'")))?;
    write_dataset(file, &name, data)
}

fn write_signal_f32(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    signal: &str,
    data: &[f64],
) -> Result<()> {
    let name = signal_name(chrom, bin, signal, sel)
        .ok_or_else(|| Error::Format(format!("unknown SNP signal label '{signal}'")))?;
    let stored: Vec<f32> = f64_to_f32_storage(data);
    write_dataset(file, &name, &stored)
}

/// NumPy `astype(float32)` on C-contiguous values (index order preserved).
fn f64_to_f32_storage(values: &[f64]) -> Vec<f32> {
    values
        .iter()
        .map(|&x| {
            if x.is_nan() {
                // Preserve the sign even if a narrowing cast canonicalizes NaNs.
                let sign = (x.to_bits() >> 32) as u32 & 0x8000_0000;
                f32::from_bits(sign | 0x7fc0_0000)
            } else {
                x as f32
            }
        })
        .collect()
}

fn write_likelihood_half(
    file: &File,
    chrom: &str,
    bin: i64,
    sel: Selection,
    likelihood: &[Vec<f64>],
    half_cols: usize,
) -> Result<()> {
    let name = signal_name(chrom, bin, "SNP likelihood half", sel)
        .ok_or_else(|| Error::Format("SNP likelihood half name missing".into()))?;
    let rows = likelihood.len();
    let mut buf = Vec::with_capacity(rows * half_cols);
    for row in likelihood {
        for j in 0..half_cols {
            let v = row.get(j).copied().unwrap_or(0.0);
            buf.push(v as f32);
        }
    }
    write_dataset_2d(file, &name, rows, half_cols, &buf)
}

fn write_dataset<T: hdf5::H5Type>(file: &File, name: &str, data: &[T]) -> Result<()> {
    unlink_if_dataset(file, name)?;
    file.new_dataset::<T>()
        .shape(data.len())
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write_raw(data)
        .map_err(map_h5)?;
    Ok(())
}

fn write_dataset_2d<T: hdf5::H5Type>(
    file: &File,
    name: &str,
    rows: usize,
    cols: usize,
    data: &[T],
) -> Result<()> {
    unlink_if_dataset(file, name)?;
    let dataset = file
        .new_dataset::<T>()
        .shape((rows, cols))
        .chunk(super::snp::matrix_chunk::<T>(rows, cols))
        .deflate(9)
        .create(name)
        .map_err(map_h5)?;
    if !data.is_empty() {
        dataset.write_raw(data).map_err(map_h5)?;
    }
    Ok(())
}

fn read_f32_matrix(file: &File, name: &str) -> Result<Array2<f32>> {
    let ds = file.dataset(name).map_err(map_h5)?;
    if ds.ndim() == 1 {
        let v: Vec<f32> = ds.read_raw().map_err(map_h5)?;
        Ok(Array2::from_shape_vec((1, v.len()), v)
            .map_err(|_| Error::Format(format!("{name}: invalid 1d likelihood shape")))?)
    } else {
        ds.read_2d().map_err(map_h5)
    }
}

// NumPy pairwise summation for contiguous f64 arrays.
pub(super) fn sum(values: &[f64]) -> f64 {
    if values.len() > 128 {
        let mid = values.len() / 16 * 8;
        return sum(&values[..mid]) + sum(&values[mid..]);
    }
    let (chunks, tail) = values.as_chunks::<8>();
    let mut lanes = [0.; 8];
    for chunk in chunks {
        for (v, x) in lanes.iter_mut().zip(chunk) {
            *v += x;
        }
    }
    let [a, b, c, d, e, f, g, h] = lanes;
    tail.iter()
        .fold(((a + b) + (c + d)) + ((e + f) + (g + h)), |v, x| v + x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn likelihood_grid_includes_exact_endpoint() {
        for n in [50, 99, 197, 199] {
            let grid = linspace_unit(n);
            assert_eq!(grid[n - 1], 1.0);
        }
    }

    #[test]
    fn position_zero_overflows_like_numpy_uint32() {
        assert_eq!(max_bin_count(0, 1_000_000_000, &mut false).unwrap(), 5);
        let max_bin = max_bin_count(10_000, 100, &mut false).unwrap();
        assert!(super::super::snp::histogram_bin(0, 100, max_bin).is_err());
        assert_eq!(
            super::super::snp::histogram_bin(1, 100, max_bin).unwrap(),
            0
        );
    }

    #[test]
    fn baf_resolution_zero_matches_numpy_linspace_error() {
        let err = validate_baf_resolution(0).unwrap_err();
        assert!(matches!(err, Error::SnpInput(_)));
        assert_eq!(
            err.to_string(),
            "ValueError: Number of samples, -1, must be non-negative."
        );
    }

    #[test]
    fn resolution_one_can_store_empty_likelihoods_for_homozygotes() {
        assert!(validate_baf_resolution(1).is_ok());
    }

    #[test]
    fn baf_resolution_two_allows_i1_nan_with_runtime_warning() {
        let (i1, _) = i1_i2(&[1.0], 2);
        assert!(i1.is_nan());
        let stored = f64_to_f32_storage(&[i1, f64::from_bits(0x7ff8_0000_0000_0000)]);
        assert_eq!(stored[1].to_bits(), 0x7fc0_0000);
        #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
        assert_eq!(stored[0].to_bits(), 0xffc0_0000);
        #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
        assert_eq!(stored[0].to_bits(), 0x7fc0_0000);
        let mut warned = false;
        maybe_warn_baf_i1_divide(2, i1, &mut warned);
        assert!(warned);
    }

    #[test]
    fn alt_corrected_reads_truncate_like_numpy_uint64() {
        assert_eq!(f64_reads_to_u64(&[10.0, 30.2]), vec![10, 30]);
    }

    #[test]
    fn suffix_orders_mask_id_hap() {
        assert_eq!(
            suffix(Selection {
                mask: true,
                id: true,
                phase: true
            }),
            "_mask_id_hap"
        );
        assert_eq!(
            suffix(Selection {
                mask: false,
                id: false,
                phase: false
            }),
            ""
        );
    }

    #[test]
    fn baf_pval_symmetric_peak() {
        let mut lh = vec![0.01; 199];
        lh[99] = 0.5;
        let norm: f64 = lh.iter().sum();
        for v in &mut lh {
            *v /= norm;
        }
        let (b, p) = baf_pval(&lh);
        assert!((b - 0.0).abs() < 1e-12);
        assert!((p - 1.0).abs() < 1e-12);
    }

    #[test]
    fn expand_half_matches_numpy_flip() {
        let half = Array2::from_shape_vec((2, 3), vec![0.1f32, 0.2, 0.3, 0.4, 0.5, 0.6]).unwrap();
        let full = expand_likelihood_half(half).unwrap();
        assert_eq!(full.dim(), (2, 5));
        assert!((full[(0, 0)] - 0.1).abs() < 1e-6);
        assert!((full[(0, 3)] - 0.2).abs() < 1e-6);
        assert!((full[(0, 4)] - 0.1).abs() < 1e-6);
    }

    #[test]
    fn beta_symmetry_when_counts_differ() {
        let p = 0.5;
        let v1 = beta_factor(3.0, 5.0, p, false);
        let v2 = beta_factor(5.0, 3.0, p, false);
        assert!((v1 - v2).abs() < 1e-15);
    }

    #[test]
    fn f32_storage_uses_element_order() {
        let v = vec![0.1 + 1e-10, 1.0, f64::from(f32::MAX) * 2.0];
        let f = f64_to_f32_storage(&v);
        assert_eq!(f.len(), 3);
        assert_eq!(f[0], v[0] as f32);
    }

    #[test]
    fn i1_nan_by_default_not_written_in_compute() {
        assert!(i1_i2(&[1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 5).0.is_finite());
    }

    #[test]
    fn hom_likelihood_peaks_at_ends() {
        let mut row = vec![0.0; 199];
        apply_hom_likelihood(&mut row, 200, 2, 3);
        assert!(row[0] >= row[50]);
        assert!(row[198] >= row[50]);
        let s: f64 = row.iter().sum();
        assert!((s - 1.0).abs() < 1e-9);
    }
}
