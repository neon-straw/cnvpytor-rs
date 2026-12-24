//! RD from VCF depth tags, RD synthesized from SNP counts, and `-snp2his` histograms.

use std::path::Path;

use hdf5::File;
use hdf5::types::VarLenUnicode;
use noodles_vcf as vcf;
use noodles_vcf::variant::record::samples::series::Value;
use std::str::FromStr;

use crate::genome::{self, ChromosomeKind};
use crate::{Error, Result};

use super::analysis::{self, SnpDepth};
use super::reference::Resources;
use super::sites;
use super::snp::{Context, Selection, Site, VcfOptions};
use super::{
    map_h5, publish_staging_update, read_fixed_ascii_column, unlink_if_dataset, write_rd_array_u16,
    write_rd_array_u32,
};

/// Import binned RD from a VCF (P0 `Root.rd_from_vcf`).
pub fn from_vcf(ctx: &Context<'_>, path: &Path, opts: &VcfOptions<'_>) -> Result<()> {
    let mut vcf_reader = vcf::io::reader::Builder::default()
        .build_from_path(path)
        .map_err(vcf_io_err)?;
    let header = vcf_reader.read_header().map_err(vcf_io_err)?;
    let sample = resolve_sample(&header, opts.sample)?;
    let ad_tag = opts.ad;
    let dp_tag = opts.dp;
    (ctx.log)(
        "vcf",
        "INFO",
        &format!("File: {} successfully open", path.display()),
    );
    let warned = std::cell::Cell::new(false);

    let lengths = contig_lengths(&header);
    let vcf_display = path.display().to_string();
    publish_staging_update(ctx.root, |file, _| {
        let mut last_chrom: Option<String> = None;
        let mut pos: Vec<u32> = Vec::new();
        let mut rd_ad: Vec<i64> = Vec::new();
        let mut rd_dp: Vec<i64> = Vec::new();

        let flush = |chrom: &str,
                     pos: &mut Vec<u32>,
                     rd_ad: &mut Vec<i64>,
                     rd_dp: &mut Vec<i64>|
         -> Result<()> {
            if pos.is_empty() {
                return Ok(());
            }
            let chrom_len = lengths.get(chrom).copied();
            let (rd_p, rd_u) = finalize_vcf_rd(pos, rd_dp, rd_ad, chrom_len);
            if !rd_p.is_empty() && rd_p.iter().any(|v| v.is_finite()) {
                save_rd(file, chrom, &rd_p, &rd_u, chrom_len, ctx)?;
                if rd_p.iter().chain(&rd_u).any(|v| !v.is_finite()) && !warned.replace(true) {
                    eprintln!("RuntimeWarning: invalid value encountered in cast");
                }
            }
            pos.clear();
            rd_ad.clear();
            rd_dp.clear();
            Ok(())
        };

        for result in vcf_reader.records() {
            let record = result.map_err(vcf_io_err)?;
            let chrom = record.reference_sequence_name().to_string();
            if !ctx.chroms.is_empty() && !ctx.chroms.iter().any(|c| c == &chrom) {
                continue;
            }
            if let Some(prev) = last_chrom.as_ref()
                && prev != &chrom
            {
                flush(prev, &mut pos, &mut rd_ad, &mut rd_dp)?;
            }
            if let Some(sample_record) = record.samples().get(&header, sample)
                && let Some((ad_sum, dp)) = read_ad_dp(sample_record, &header, ad_tag, dp_tag)?
            {
                let start = record
                    .variant_start()
                    .transpose()
                    .map_err(vcf_io_err)?
                    .ok_or_else(|| Error::Format("VCF record missing position".into()))?;
                pos.push(u32::try_from(usize::from(start)).map_err(|_| Error::Overflow)?);
                rd_ad.push(ad_sum);
                rd_dp.push(dp);
            }
            last_chrom = Some(chrom);
        }
        if let Some(chrom) = last_chrom {
            flush(&chrom, &mut pos, &mut rd_ad, &mut rd_dp)?;
        }
        set_root_attr(file, "RD from VCF", &vcf_display)?;

        Ok(())
    })
}

/// Build 100 bp RD from SNP AD counts (P0 `Root.rd_from_snp`).
pub fn from_snp(ctx: &Context<'_>, sel: Selection, sbin: usize) -> Result<()> {
    if sbin == 0 {
        return Err(Error::Format("invalid super-bin size".into()));
    }
    publish_staging_update(ctx.root, |file, _| {
        let snp_chroms = sites::chromosomes(file)?;
        for chrom in &snp_chroms {
            if !ctx.chroms.is_empty() && !ctx.chroms.iter().any(|c| c == chrom) {
                continue;
            }
            (ctx.log)(
                "root",
                "INFO",
                &format!("Calculating RD signal for chromosome '{chrom}' using SNP counts."),
            );
            let sites = sites::read(file, chrom, None)?;
            let chrom_len = sites::lengths(file)?
                .into_iter()
                .find(|(name, _)| name == chrom)
                .map(|(_, len)| len)
                .ok_or_else(|| Error::Format(format!("missing chromosome length for {chrom}")))?;
            let rd = rd_from_snp_signal(&sites, chrom_len, sbin, sel)?;
            save_rd(file, chrom, &rd, &rd, Some(chrom_len), ctx)?;
        }
        Ok(())
    })
}

/// Histograms from SNP AD/DP-style counts (P0 `Root.calculate_histograms_from_snp_counts`).
pub fn histograms(
    ctx: &Context<'_>,
    bins: &[i64],
    sel: Selection,
    callset: Option<&str>,
    min_count: Option<usize>,
    auto: bool,
    trim: bool,
) -> Result<()> {
    let min_count = min_count.unwrap_or(0);
    super::snp::update_input(ctx.root, |file, staging| {
        let resources = Resources::open(staging, ctx.data)?;
        let snp_chroms = sites::chromosomes(file)?;
        let gc_map = map_resource_chroms(&resources, "_gc", &snp_chroms, ctx.chroms)?;
        let mask_map = map_resource_chroms(&resources, "_mask", &snp_chroms, ctx.chroms)?;

        for &bin in bins {
            if bin <= 0 || bin % 100 != 0 {
                return Err(Error::Format("invalid bin size".into()));
            }
            let mut depths = Vec::new();
            for chrom in &snp_chroms {
                let Some(gc_label) = gc_map.get(chrom) else {
                    continue;
                };
                let sites = sites::read(file, chrom, callset)?;
                let chrom_len = sites::lengths(file)?
                    .into_iter()
                    .find(|(name, _)| name == chrom)
                    .map(|(_, len)| len)
                    .ok_or_else(|| {
                        Error::Format(format!("missing chromosome length for {chrom}"))
                    })?;
                let signal = snp_bin_means(&sites, chrom_len, bin, min_count, sel)?;
                depths.push(SnpDepth {
                    name: chrom.clone(),
                    kind: genome::classify(resources.build, chrom),
                    gc_label: gc_label.clone(),
                    mask_label: mask_map.get(chrom).cloned(),
                    parity: signal.clone(),
                    unique: signal,
                });
            }
            let mut log = ctx.log;
            analysis::snp_histogram_bin(file, &resources, bin, &depths, auto, trim, &mut log)?;
            for depth in &depths {
                if let Some(mask_label) = &depth.mask_label {
                    (ctx.log)(
                        "root",
                        "INFO",
                        &format!(
                            "Calculating P-mask histograms using bin size {bin} for chromosome '{}'.",
                            depth.name
                        ),
                    );
                    analysis::snp_mask_histograms(
                        file, &resources, bin, depth, mask_label, auto, &mut log,
                    )?;
                }
            }
        }
        Ok(())
    })
}

fn map_resource_chroms(
    resources: &Resources,
    suffix: &str,
    snp_chroms: &[String],
    filter: &[String],
) -> Result<std::collections::HashMap<String, String>> {
    use std::collections::HashMap;
    let mut out = HashMap::new();
    let members = analysis::list_suffix_members(
        if suffix == "_gc" {
            &resources.gc
        } else {
            &resources.mask
        },
        suffix,
    )?;
    for label in members {
        let Some(rd) = genome::rd_chromosome_name(snp_chroms, &label) else {
            continue;
        };
        if !filter.is_empty() && !filter.iter().any(|c| c == rd || c == &label) {
            continue;
        }
        out.insert(rd.to_string(), label);
    }
    Ok(out)
}

pub(super) fn site_selected(site: &Site, sel: Selection) -> bool {
    site.nref + site.nalt > 0
        && (!sel.id || site.flag & 1 != 0)
        && (!sel.mask || site.flag & 2 != 0)
}

pub(super) fn snp_bin_means(
    sites: &[Site],
    chrom_len: u64,
    bin_size: i64,
    min_count: usize,
    sel: Selection,
) -> Result<Vec<f64>> {
    let bin_ratio = (bin_size / 100) as u64;
    let ncg = (chrom_len / 100 + 1) / bin_ratio + 1;
    let mut rdcg = vec![0.0; ncg as usize];
    let mut rdc = vec![0.0; ncg as usize];
    for site in sites {
        if !site_selected(site, sel) {
            continue;
        }
        let total = f64::from(site.nref + site.nalt);
        let bin = super::snp::histogram_bin(site.pos, bin_size, rdcg.len())?;
        rdcg[bin] += total;
        rdc[bin] += 1.0;
    }
    let scale = bin_size as f64 / 150.0;
    // NumPy divides first and only then assigns np.nan to filtered bins.
    // On x86_64 a zero count produces a different NaN sign from np.nan.
    for (depth, count) in rdcg.iter_mut().zip(rdc) {
        *depth = if count < min_count as f64 {
            f64::from_bits(0x7ff8_0000_0000_0000)
        } else if count == 0.0 {
            super::snp::ZERO_OVER_ZERO
        } else {
            scale * *depth / count
        };
    }
    Ok(rdcg)
}

pub(super) fn rd_from_snp_signal(
    sites: &[Site],
    chrom_len: u64,
    sbin: usize,
    sel: Selection,
) -> Result<Vec<f64>> {
    let n = (chrom_len / 100 + 1) as usize;
    let ncg = chrom_len as usize / sbin + 1;
    let mut rdcg = vec![0.0; ncg];
    let mut rdc = vec![0.0; ncg];
    for site in sites {
        if !site_selected(site, sel) {
            continue;
        }
        let total = f64::from(site.nref + site.nalt);
        let bin = super::snp::histogram_bin(site.pos, sbin as i64, ncg)?;
        rdcg[bin] += total;
        rdc[bin] += 1.0;
    }
    for (depth, count) in rdcg.iter_mut().zip(rdc) {
        *depth = if count == 0.0 {
            super::snp::ZERO_OVER_ZERO
        } else {
            *depth / count
        };
    }
    let mut rd = vec![f64::NAN; n];
    for (i, slot) in rd.iter_mut().enumerate() {
        let super_bin = i * 100 / sbin;
        if super_bin < rdcg.len() {
            *slot = rdcg[super_bin];
        }
    }
    Ok(rd)
}

fn finalize_vcf_rd(
    pos: &[u32],
    rd_dp: &[i64],
    rd_ad: &[i64],
    chrom_len: Option<u64>,
) -> (Vec<f64>, Vec<f64>) {
    if pos.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let mut n = u64::from(*pos.last().unwrap()) + 1;
    if let Some(len) = chrom_len {
        n = len;
    }
    let bins = (n / 100 + 1) as usize;
    let mut rd_p = vec![0.0; bins];
    let mut rd_u = vec![0.0; bins];
    let mut count = vec![0.0; bins];
    for (&p, (&dp, &ad)) in pos.iter().zip(rd_dp.iter().zip(rd_ad)) {
        let cgb = ((u64::from(p) - 1) / 10_000 * 100) as usize;
        if cgb < bins {
            rd_p[cgb] += dp as f64;
            rd_u[cgb] += ad as f64;
            count[cgb] += 1.0;
        }
    }
    expand_vcf_superbins(&mut rd_p, &mut rd_u, &count);
    (rd_p, rd_u)
}

fn expand_vcf_superbins(rd_p: &mut [f64], rd_u: &mut [f64], count: &[f64]) {
    let n = rd_p.len();
    for i in 0..=n / 100 {
        let base = 100 * i;
        if base >= n {
            break;
        }
        let end = ((i + 1) * 100).min(n);
        if count.get(base).copied().unwrap_or(0.0) != 0.0 {
            let p_mean = rd_p[base] / count[base];
            let u_mean = rd_u[base] / count[base];
            for slot in &mut rd_p[base..end] {
                *slot = p_mean;
            }
            for slot in &mut rd_u[base..end] {
                *slot = u_mean;
            }
        } else {
            for slot in &mut rd_p[base..end] {
                *slot = f64::NAN;
            }
            for slot in &mut rd_u[base..end] {
                *slot = f64::NAN;
            }
        }
    }
}

fn save_rd(
    file: &File,
    chrom: &str,
    rd_p: &[f64],
    rd_u: &[f64],
    chrom_len: Option<u64>,
    ctx: &Context<'_>,
) -> Result<()> {
    (ctx.log)(
        "io",
        "INFO",
        &format!("Saving chromosome RD data for chromosome '{chrom}'."),
    );
    let mut storage = chrom.to_string();
    if let Some(alias) = sites::resolve(file, chrom)? {
        if alias == chrom {
            (ctx.log)(
                "io",
                "INFO",
                &format!(
                    "Detecting SNP data in file '{}' for the same chromosome.",
                    ctx.original.display()
                ),
            );
        } else {
            (ctx.log)(
                "root",
                "INFO",
                &format!(
                    "Detecting RD data in file '{}' for the same chromosome with different name '{alias}'. SNP name will be used.",
                    ctx.original.display()
                ),
            );
        }
        storage = alias;
    }
    if let Some(len) = chrom_len {
        sites::set_length(file, &storage, len)?;
    }

    write_depth_rd(file, &storage, rd_p, rd_u)?;
    append_rd_chromosome(file, &storage)?;
    Ok(())
}

fn decompress_unique_from_stored_u16(parity: u16, stored_diff: u16) -> f64 {
    f64::from(parity.wrapping_sub(stored_diff))
}

fn decompress_unique_from_stored_u32(parity: u32, stored_diff: u32) -> f64 {
    f64::from(parity.wrapping_sub(stored_diff))
}

fn write_depth_rd(file: &File, chrom: &str, rd_p: &[f64], rd_u: &[f64]) -> Result<()> {
    let unsigned = genome::classify(None, chrom) == ChromosomeKind::Mitochondrial
        || (!rd_p.iter().any(|v| v.is_nan()) && rd_p.iter().any(|&v| v > 65535.));
    let p_name = format!("{chrom}_rd_p");
    let u_name = format!("{chrom}_rd_u");
    if file.link_exists(&p_name) {
        file.unlink(&p_name).map_err(map_h5)?;
    }
    if file.link_exists(&u_name) {
        file.unlink(&u_name).map_err(map_h5)?;
    }
    let to_stored = |v: f64| -> u32 {
        if v.is_finite() {
            v.trunc() as i64 as u32
        } else {
            0
        }
    };
    let parity: Vec<u32> = rd_p.iter().map(|&v| to_stored(v)).collect();
    let stored_u: Vec<u32> = rd_p
        .iter()
        .zip(rd_u.iter())
        .map(|(&p, &u)| to_stored(p - u))
        .collect();
    if unsigned {
        write_rd_array_u32(file, &p_name, &parity)?;
        write_rd_array_u32(file, &u_name, &stored_u)?;
    } else {
        let p16: Vec<u16> = parity.iter().map(|&v| v as u16).collect();
        let u16s: Vec<u16> = stored_u.iter().map(|&v| v as u16).collect();
        write_rd_array_u16(file, &p_name, &p16)?;
        write_rd_array_u16(file, &u_name, &u16s)?;
    }
    Ok(())
}

fn append_rd_chromosome(file: &File, chrom: &str) -> Result<()> {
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

fn contig_lengths(header: &vcf::Header) -> std::collections::HashMap<String, u64> {
    header
        .contigs()
        .iter()
        .filter_map(|(name, map)| {
            map.length()
                .map(|len| (name.clone(), u64::try_from(len).unwrap_or(u64::MAX)))
        })
        .collect()
}

fn resolve_sample<'a>(header: &'a vcf::Header, sample: &'a str) -> Result<&'a str> {
    if sample.is_empty() {
        header
            .sample_names()
            .first()
            .map(String::as_str)
            .ok_or_else(|| Error::Format("VCF header has no samples".into()))
    } else if header.sample_names().iter().any(|s| s == sample) {
        Ok(sample)
    } else {
        Err(Error::Format(format!(
            "VCF sample '{sample}' not in header"
        )))
    }
}

fn read_ad_dp<'a>(
    sample: impl vcf::variant::record::samples::Sample + 'a,
    header: &'a vcf::Header,
    ad_tag: &str,
    dp_tag: &str,
) -> Result<Option<(i64, i64)>> {
    let Some(ad_field) = sample.get(header, ad_tag) else {
        return Ok(None);
    };
    let Some(dp_field) = sample.get(header, dp_tag) else {
        return Ok(None);
    };
    let ad_val = ad_field.map_err(vcf_io_err)?;
    let dp_val = dp_field.map_err(vcf_io_err)?;
    let Some(ad_val) = ad_val else {
        return Ok(None);
    };
    let Some(dp_val) = dp_val else {
        return Ok(None);
    };
    let ad_sum = sum_format_ints(&ad_val)?;
    if ad_sum.is_none() {
        return Ok(None);
    }
    let dp = single_format_int(&dp_val)?;
    Ok(dp.map(|d| (ad_sum.unwrap(), d)))
}

fn sum_format_ints(value: &Value<'_>) -> Result<Option<i64>> {
    match value {
        Value::Array(vcf::variant::record::samples::series::value::Array::Integer(values)) => {
            let mut nums = Vec::new();
            for result in values.iter() {
                let Some(n) = result.map_err(vcf_io_err)? else {
                    return Ok(None);
                };
                nums.push(n);
            }
            if nums.len() <= 1 {
                return Ok(None);
            }
            Ok(Some(nums.iter().copied().map(i64::from).sum()))
        }
        _ => Ok(None),
    }
}

fn single_format_int(value: &Value<'_>) -> Result<Option<i64>> {
    match value {
        Value::Integer(n) => Ok(Some(i64::from(*n))),
        Value::String(s) => s
            .parse::<i64>()
            .map(Some)
            .map_err(|_| Error::Format("invalid integer in VCF format field".into())),
        _ => Ok(None),
    }
}

fn set_root_attr(file: &File, key: &str, value: &str) -> Result<()> {
    let text = VarLenUnicode::from_str(value).map_err(|_| Error::Format("attribute".into()))?;
    let names = file.attr_names().map_err(map_h5)?;
    if names.iter().any(|name| name == key) {
        file.attr(key)
            .map_err(map_h5)?
            .write_scalar(&text)
            .map_err(map_h5)?;
    } else {
        file.new_attr::<VarLenUnicode>()
            .create(key)
            .map_err(map_h5)?
            .write_scalar(&text)
            .map_err(map_h5)?;
    }
    Ok(())
}

fn vcf_io_err(err: std::io::Error) -> Error {
    Error::Io(err)
}

pub(super) fn read_stored_depth(file: &File, chrom: &str) -> Result<(Vec<f64>, Vec<f64>)> {
    let p_name = format!("{chrom}_rd_p");
    let u_name = format!("{chrom}_rd_u");
    if !file.link_exists(&p_name) || !file.link_exists(&u_name) {
        return Err(Error::Format(format!("missing RD datasets for {chrom}")));
    }
    let ds_p = file.dataset(&p_name).map_err(map_h5)?;
    let ds_u = file.dataset(&u_name).map_err(map_h5)?;
    let p_ty = ds_p.dtype().map_err(map_h5)?;
    let u_ty = ds_u.dtype().map_err(map_h5)?;
    if p_ty.is::<u32>() {
        if !u_ty.is::<u32>() {
            return Err(Error::Format(format!(
                "RD dataset type mismatch for {chrom}"
            )));
        }
        let parity = ds_p.read_raw::<u32>().map_err(map_h5)?;
        let stored = ds_u.read_raw::<u32>().map_err(map_h5)?;
        if parity.len() != stored.len() {
            return Err(Error::Format(format!(
                "RD dataset length mismatch for {chrom}"
            )));
        }
        let read_p: Vec<f64> = parity.iter().map(|&v| f64::from(v)).collect();
        let unique = parity
            .iter()
            .zip(stored.iter())
            .map(|(&p, &diff)| decompress_unique_from_stored_u32(p, diff))
            .collect();
        return Ok((read_p, unique));
    }
    if !p_ty.is::<u16>() || !u_ty.is::<u16>() {
        return Err(Error::Format(format!(
            "unsupported RD dataset types for {chrom}"
        )));
    }
    let parity = ds_p.read_raw::<u16>().map_err(map_h5)?;
    let stored = ds_u.read_raw::<u16>().map_err(map_h5)?;
    if parity.len() != stored.len() {
        return Err(Error::Format(format!(
            "RD dataset length mismatch for {chrom}"
        )));
    }
    let read_p: Vec<f64> = parity.iter().map(|&v| f64::from(v)).collect();
    let unique = parity
        .iter()
        .zip(stored.iter())
        .map(|(&p, &diff)| decompress_unique_from_stored_u16(p, diff))
        .collect();
    Ok((read_p, unique))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::store::snp::Site;

    #[test]
    fn site_selected_respects_mask_and_id_bits() {
        let site = Site {
            pos: 1,
            reference: b'A',
            alternate: b'T',
            nref: 5,
            nalt: 0,
            gt: 0,
            flag: 2,
            qual: 0,
        };
        assert!(site_selected(
            &site,
            Selection {
                mask: true,
                id: false,
                phase: false
            }
        ));
        assert!(!site_selected(
            &site,
            Selection {
                mask: true,
                id: true,
                phase: false
            }
        ));
    }

    #[test]
    fn snp_bin_means_scales_and_honors_min_count() {
        let sites = vec![
            Site {
                pos: 50,
                reference: b'A',
                alternate: b'T',
                nref: 10,
                nalt: 0,
                gt: 0,
                flag: 3,
                qual: 0,
            },
            Site {
                pos: 150,
                reference: b'C',
                alternate: b'G',
                nref: 0,
                nalt: 20,
                gt: 0,
                flag: 3,
                qual: 0,
            },
        ];
        let values = snp_bin_means(
            &sites,
            500,
            100,
            1,
            Selection {
                mask: true,
                id: false,
                phase: false,
            },
        )
        .unwrap();
        assert_eq!(values.len(), 7);
        assert!((values[0] - 6.666666666666667).abs() < 1e-9);
        assert!((values[1] - 13.333333333333334).abs() < 1e-9);
        assert!(values[2..].iter().all(|v| v.is_nan()));
        assert!(
            snp_bin_means(&sites, 500, 100, 2, Selection::default())
                .unwrap()
                .iter()
                .all(|v| v.is_nan())
        );
    }

    #[test]
    fn empty_snp_bins_preserve_invalid_division_until_explicitly_masked() {
        let empty = snp_bin_means(&[], 100, 100, 0, Selection::default()).unwrap();
        let masked = snp_bin_means(&[], 100, 100, 1, Selection::default()).unwrap();
        let rd = rd_from_snp_signal(&[], 100, 100, Selection::default()).unwrap();
        assert_eq!(masked[0].to_bits(), f64::NAN.to_bits());
        assert!(empty[0].is_nan());
        assert_eq!(rd[0].to_bits(), empty[0].to_bits());
        #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
        assert_eq!(empty[0].to_bits(), 0xfff8_0000_0000_0000);
        #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
        assert_eq!(empty[0].to_bits(), 0x7ff8_0000_0000_0000);
    }

    #[test]
    fn rd_from_snp_signal_replicates_superbins() {
        let sites = vec![Site {
            pos: 150,
            reference: b'A',
            alternate: b'T',
            nref: 4,
            nalt: 6,
            gt: 1,
            flag: 3,
            qual: 0,
        }];
        let rd = rd_from_snp_signal(
            &sites,
            500,
            10_000,
            Selection {
                mask: true,
                id: false,
                phase: false,
            },
        )
        .unwrap();
        assert_eq!(rd.len(), 6);
        assert!(rd.iter().all(|&v| (v - 10.0).abs() < 1e-9));
    }

    #[test]
    fn vcf_superbin_expansion_matches_p0_layout() {
        let mut rd_p = vec![0.0; 300];
        let mut rd_u = vec![0.0; 300];
        let mut count = vec![0.0; 300];
        rd_p[0] = 200.0;
        rd_u[0] = 180.0;
        count[0] = 2.0;
        expand_vcf_superbins(&mut rd_p, &mut rd_u, &count);
        assert!((rd_p[50] - 100.0).abs() < 1e-9);
        assert!(rd_p[100].is_nan());
    }

    #[test]
    fn zero_position_wraps_before_division() {
        let sites = [Site {
            pos: 0,
            nref: 3,
            nalt: 4,
            flag: 2,
            ..Site::default()
        }];
        let e = snp_bin_means(&sites, 500, 100, 1, Selection::default()).unwrap_err();
        assert_eq!(
            e.to_string(),
            "IndexError: index 42949672 is out of bounds for axis 0 with size 7"
        );
        let e = rd_from_snp_signal(&sites, 500, 10_000, Selection::default()).unwrap_err();
        assert_eq!(
            e.to_string(),
            "IndexError: index 429496 is out of bounds for axis 0 with size 1"
        );
    }

    #[test]
    fn rd_decompress_uses_unsigned_difference() {
        assert_eq!(
            decompress_unique_from_stored_u16(7, 7_u16.wrapping_sub(10)),
            10.0
        );
        assert_eq!(
            decompress_unique_from_stored_u32(7, 7_u32.wrapping_sub(10)),
            10.0
        );
    }

    #[test]
    fn masked_100bp_histogram_lengths_match_stored_rd() {
        use crate::mask::masked_windows;
        let len = 21;
        let parity: Vec<f64> = (0..len).map(|i| (i + 1) as f64).collect();
        let unique: Vec<f64> = parity.clone();
        let mask = vec![200_u32, 500];
        let (masked_p, masked_u) = masked_windows(&parity, &unique, &mask, 1).unwrap();
        assert_eq!(masked_p.len(), len);
        assert_eq!(masked_u.len(), len);
        assert_eq!(masked_p.len(), masked_u.len());
    }
}
