//! P0 VCF SNP import, stdin merge, ID flags, and strict-mask application.

mod decode;
mod genotype;
mod log;
mod mask;
mod reader;
mod stdin;

use std::path::{Path, PathBuf};

use hdf5::File;
use hdf5::types::VarLenUnicode;

use super::analysis::list_suffix_members;
use super::reference::Resources;
use super::sites;
use super::snp::{Context, Site, VcfOptions};
use super::{map_h5, publish_staging_update};
use crate::{Error, Result};

use reader::OpenedVcf;

/// Import SNP/SNV rows from one or more VCF paths (`Root.vcf` / `_read_vcf`).
pub fn import(
    ctx: &Context<'_>,
    files: &[PathBuf],
    opts: &VcfOptions<'_>,
    callset: Option<&str>,
) -> Result<()> {
    super::snp::update_input(ctx.root, |file, _| {
        for path in files {
            if let Err(e) = std::fs::metadata(path)
                && e.kind() == std::io::ErrorKind::NotFound
            {
                eprintln!(
                    "[E::hts_open_format] Failed to open file \"{}\" : No such file or directory",
                    path.display()
                );
                (ctx.log)(
                    "vcf",
                    "ERROR",
                    &format!("Problem opening file '{}'!", path.display()),
                );
                return Err(Error::SnpMissingFile);
            }
            import_one_vcf(ctx, file, path, opts, callset)?;
            write_meta_vcf(file, path)?;
        }
        Ok(())
    })
}

/// Read stdin SNP rows and merge into existing chromosome records (`Root.stdin2snp`).
pub fn stdin(ctx: &Context<'_>, input: impl std::io::BufRead) -> Result<()> {
    stdin::ingest(ctx, input)
}

/// Flag stored SNPs that appear in a database VCF (`Root.variant_id`).
pub fn identify(ctx: &Context<'_>, vcf: &Path) -> Result<()> {
    identify_with_callset(ctx, vcf, None)
}

/// Apply strict P-mask bits to stored SNP/SNV flags (`Root.mask_snps`).
pub fn apply_mask(ctx: &Context<'_>, callset: Option<&str>) -> Result<()> {
    publish_staging_update(ctx.root, |file, _| {
        let resources = Resources::open(ctx.root, ctx.data)?;
        let snp_mask = mask_chromosome_map(file, &resources)?;
        for chrom in sites::chromosomes(file)? {
            let Some(mask_chrom) = snp_mask.get(&chrom) else {
                continue;
            };
            (ctx.log)(
                "root",
                "INFO",
                &format!("Masking SNP data for chromosome '{chrom}'."),
            );
            let compressed = resources.read_mask(mask_chrom)?;
            let intervals = mask::decompress_intervals(&compressed);
            let mut stored = sites::read(file, &chrom, callset)?;
            mask::apply_p_mask(&mut stored, &intervals);
            if !stored.is_empty() {
                log::saving(ctx.log, callset, &chrom, stored.len(), true);
                sites::write(file, &chrom, &stored, callset, None, None)?;
            }
        }
        Ok(())
    })
}

fn identify_with_callset(ctx: &Context<'_>, vcf: &Path, callset: Option<&str>) -> Result<()> {
    let opened = OpenedVcf::open(vcf, &default_id_opts())?;
    (ctx.log)(
        "vcf",
        "INFO",
        &format!("File: {} successfully open", opened.path.display()),
    );
    publish_staging_update(ctx.root, |file, _| {
        opened.stream_positions(|chrom, id_sites| {
            apply_id_flags(ctx, file, vcf, chrom, &id_sites, callset)
        })?;
        Ok(())
    })
}

fn default_id_opts<'a>() -> VcfOptions<'a> {
    VcfOptions {
        sample: "",
        ad: "AD",
        gt: "GT",
        dp: "DP",
        no_counts: false,
        filter: true,
    }
}

fn import_one_vcf(
    ctx: &Context<'_>,
    file: &File,
    path: &Path,
    opts: &VcfOptions<'_>,
    callset: Option<&str>,
) -> Result<()> {
    if path.extension().is_some_and(|v| v == "gz") && path.exists() && !OpenedVcf::use_index(path) {
        eprintln!(
            "[E::idx_find_and_load] Could not retrieve index file for '{}'",
            path.display()
        );
    }
    let opened = OpenedVcf::open(path, opts)?;
    (ctx.log)(
        "vcf",
        "INFO",
        &format!("File: {} successfully open", opened.path.display()),
    );
    let chroms: std::collections::HashSet<_> = ctx.chroms.iter().cloned().collect();
    let chrom_filter = |name: &str| chroms.is_empty() || chroms.contains(name);

    if OpenedVcf::use_index(path) {
        for chrom in opened.chromosomes() {
            if !chrom_filter(&chrom) {
                continue;
            }
            (ctx.log)(
                "root",
                "INFO",
                &format!("Reading variant data for chromosome {chrom}"),
            );
            let rows = opened.read_chromosome(&chrom, opts, opts.no_counts)?;
            if rows.is_empty() {
                continue;
            }
            let length = opened.chromosome_length(&chrom);
            log::saving(ctx.log, callset, &chrom, rows.len(), false);
            sites::write(file, &chrom, &rows, callset, length, Some(ctx))?;
        }
        return Ok(());
    }

    opened.stream_all(opts, opts.no_counts, |chrom, rows, final_batch| {
        if !final_batch && !opts.no_counts {
            (ctx.log)(
                "vcf",
                "INFO",
                &format!(
                    "Chromosome '{chrom}' read. Number of variants to store: {}.",
                    rows.len()
                ),
            );
        }
        if !chrom_filter(chrom) || rows.is_empty() {
            return Ok(());
        }
        let length = opened.chromosome_length(chrom);
        log::saving(ctx.log, callset, chrom, rows.len(), false);
        sites::write(file, chrom, &rows, callset, length, Some(ctx))
    })?;
    Ok(())
}

fn apply_id_flags(
    ctx: &Context<'_>,
    file: &File,
    vcf: &Path,
    chrom: &str,
    id_sites: &[Site],
    callset: Option<&str>,
) -> Result<()> {
    let snp_chrom = match sites::resolve(file, chrom)? {
        Some(name) => name,
        None => return Ok(()),
    };
    if !ctx.chroms.is_empty() && !ctx.chroms.iter().any(|c| c == &snp_chrom || c == chrom) {
        return Ok(());
    }
    let mut stored = sites::read(file, &snp_chrom, callset)?;
    if stored.is_empty() {
        return Ok(());
    }
    let mut id_ix = 0usize;
    let mut f0 = 0usize;
    let mut f1 = 0usize;
    for site in stored.iter_mut() {
        while id_ix < id_sites.len() && id_sites[id_ix].pos < site.pos {
            id_ix += 1;
        }
        if id_ix < id_sites.len() {
            let id = &id_sites[id_ix];
            if id.pos == site.pos
                && id.reference == site.reference
                && id.alternate == site.alternate
            {
                site.flag |= 1;
                f1 += 1;
            } else {
                site.flag &= 2;
                f0 += 1;
            }
        }
    }
    (ctx.log)(
        "root",
        "INFO",
        &format!(
            "{} of {} variants found in '{}'.",
            f1,
            f0 + f1,
            vcf.display()
        ),
    );
    log::saving(ctx.log, callset, &snp_chrom, stored.len(), true);
    sites::write(file, &snp_chrom, &stored, callset, None, None)
}

fn mask_chromosome_map(
    file: &File,
    resources: &Resources,
) -> Result<std::collections::HashMap<String, String>> {
    let mut out = std::collections::HashMap::new();
    for label in list_suffix_members(&resources.mask, "_mask")? {
        if let Some(snp_name) = sites::resolve(file, &label)? {
            out.insert(snp_name, label);
        }
    }
    Ok(out)
}

fn write_meta_vcf(file: &File, path: &Path) -> Result<()> {
    let value = <VarLenUnicode as std::str::FromStr>::from_str(&path.display().to_string())
        .map_err(|_| Error::Format("VCF".into()))?;
    let names = file.attr_names().map_err(map_h5)?;
    if names.iter().any(|name| name == "VCF") {
        file.attr("VCF")
            .map_err(map_h5)?
            .write_scalar(&value)
            .map_err(map_h5)?;
    } else {
        file.new_attr::<VarLenUnicode>()
            .create("VCF")
            .map_err(map_h5)?
            .write_scalar(&value)
            .map_err(map_h5)?;
    }
    Ok(())
}

/// Read the strict mask as delta-coded spans of contiguous P bases.
pub fn import_mask(ctx: &Context<'_>, path: &Path) -> Result<()> {
    use std::io::{BufRead, BufReader};
    let input = BufReader::new(std::fs::File::open(path).map_err(Error::Io)?);
    (ctx.log)(
        "fasta",
        "INFO",
        &format!("File: {} successfully open", path.display()),
    );
    publish_staging_update(ctx.root, |file, _| {
        let names = super::read_fixed_ascii_column(file, "rd_chromosomes")?.unwrap_or_default();
        let mut name = String::new();
        let mut intervals = Vec::new();
        let (mut pos, mut last, mut inside) = (0u32, 0u32, false);
        let save = |name: &str, pos: u32, intervals: &[u32]| -> Result<()> {
            if name.is_empty() {
                return Ok(());
            }
            let snp = sites::resolve(file, name)?;
            let rd = crate::genome::rd_chromosome_name(&names, name);
            let Some(target) = rd.or(snp.as_deref()) else {
                return Ok(());
            };
            if !ctx.chroms.is_empty()
                && !ctx
                    .chroms
                    .iter()
                    .any(|c| c == target || c == name || Some(c.as_str()) == snp.as_deref())
            {
                return Ok(());
            }
            (ctx.log)(
                "root",
                "INFO",
                &format!("Reading data for chromosome '{name}' with length {pos}"),
            );
            sites::write_u32_dataset(file, &format!("{target}_mask"), intervals)?;
            (ctx.log)(
                "root",
                "INFO",
                &format!(
                    "Strict mask data for chromosome '{target}' saved in file '{}'.",
                    ctx.original.display()
                ),
            );
            Ok(())
        };
        for line in input.lines() {
            let line = line.map_err(Error::Io)?;
            if let Some(header) = line.strip_prefix('>') {
                if inside {
                    intervals.push(pos - last);
                }
                save(&name, pos, &intervals)?;
                intervals.clear();
                name = header
                    .split_whitespace()
                    .next()
                    .unwrap_or_default()
                    .to_owned();
                (pos, last, inside) = (0, 0, false);
            } else {
                for b in line.trim().bytes() {
                    let pass = b.eq_ignore_ascii_case(&b'P');
                    if pass != inside {
                        intervals.push(pos - last);
                        last = pos;
                        inside = pass;
                    }
                    pos = pos.checked_add(1).ok_or(Error::Overflow)?;
                }
            }
        }
        if inside {
            intervals.push(pos - last);
        }
        save(&name, pos, &intervals)
    })
}
