//! Pinned `Root._read_snp_stdin` / `stdin2snp`.

use std::io::BufRead;

use super::super::sites;
use super::super::snp::{Context, Site};
use crate::genome::{self, ReferenceGenome};
use crate::{Error, Result};

use super::log;

/// Pinned stdin rows: `chr:pos<TAB>ref<TAB>alt<TAB>nref<TAB>nalt<TAB>gt`.
pub fn ingest(ctx: &Context<'_>, input: impl BufRead) -> Result<()> {
    super::super::snp::update_input(ctx.root, |file, _| {
        let mut batch = Vec::new();
        let mut previous: Option<String> = None;
        for line in input.lines() {
            let line = line.map_err(Error::Io)?;
            // P0 parses the entire row before flushing the previous chromosome.
            let (chrom, site) = parse_row(&line)?;
            if let Some(prev) = previous.as_deref()
                && prev != chrom
            {
                (ctx.log)(
                    "root",
                    "INFO",
                    &format!(
                        "Chromosome '{prev}' read. Number of variants to store: {}.",
                        batch.len()
                    ),
                );
                save(ctx, file, prev, &batch)?;
                batch.clear();
            }
            if batch.is_empty() {
                previous = Some(chrom.to_owned());
            }
            batch.push(site);
        }
        if let Some(prev) = previous {
            save(ctx, file, &prev, &batch)?;
        }
        Ok(())
    })
}

struct Row {
    pos: i64,
    bases: std::result::Result<(u8, u8), String>,
    gt: u8,
    counts: i128,
}

fn integer(raw: &str) -> Result<i64> {
    raw.trim().parse().map_err(|_| {
        Error::SnpInput(format!(
            "ValueError: invalid literal for int() with base 10: '{raw}'"
        ))
    })
}

fn pair(raw: &str, sep: char) -> Result<(&str, &str)> {
    let Some((left, right)) = raw.split_once(sep) else {
        return Err(Error::SnpInput(
            "ValueError: not enough values to unpack (expected 2, got 1)".into(),
        ));
    };
    if right.contains(sep) {
        return Err(Error::SnpInput(
            "ValueError: too many values to unpack (expected 2)".into(),
        ));
    }
    Ok((left, right))
}

fn parse_row(line: &str) -> Result<(&str, Row)> {
    let mut cols = line.split('\t');
    let (chrom, raw) = pair(cols.next().unwrap_or_default(), ':')?;
    let pos = integer(raw)?;
    let mut next = || {
        cols.next()
            .ok_or_else(|| Error::SnpInput("IndexError: list index out of range".into()))
    };
    let base = |raw: &str| match raw.as_bytes() {
        [b @ (b'A' | b'T' | b'G' | b'C' | b'.')] => Ok(*b),
        _ => Err(raw.to_owned()),
    };
    let reference = next()?;
    let alternate = next()?;
    let bases = base(reference).and_then(|r| base(alternate).map(|a| (r, a)));
    let nref = integer(next()?)?;
    let nalt = integer(next()?)?;
    let gt = next()?;
    let mut alleles = gt.split('/').map(integer);
    let a = alleles.next().transpose()?;
    let b = alleles.next().transpose()?;
    pair(gt, '/')?;
    Ok((
        chrom,
        Row {
            pos,
            bases,
            gt: if a == b { 3 } else { 1 },
            counts: (i128::from(nref) << 16) + i128::from(nalt),
        },
    ))
}

fn save(ctx: &Context<'_>, file: &hdf5::File, chrom: &str, rows: &[Row]) -> Result<()> {
    let length = pinned_stdin_length(chrom)?;
    let mut merged = sites::read(file, chrom, None)?;
    log::saving(ctx.log, None, chrom, merged.len() + rows.len(), false);
    for (i, row) in rows.iter().enumerate() {
        // P0 validates the packed chromosome only after preceding batches are saved.
        let &(reference, alternate) = row
            .bases
            .as_ref()
            .map_err(|raw| Error::SnpInput(format!("KeyError: '{raw}'")))?;
        let prev = merged.last().map_or(0, |site| site.pos);
        let delta = i128::from(row.pos) - i128::from(prev);
        let pos = u32::try_from(row.pos)
            .ok()
            // A previously stored position is uint32. Differences within the
            // new batch are signed Python integers until compression.
            .filter(|&p| i == 0 || p >= prev)
            .ok_or_else(|| {
                Error::SnpInput(format!(
                    "OverflowError: Python integer {delta} out of bounds for uint32"
                ))
            })?;
        // snp_compress converts the combined count to uint32, not each input.
        let counts = u32::try_from(row.counts).map_err(|_| {
            Error::SnpInput(format!(
                "OverflowError: Python integer {} out of bounds for uint32",
                row.counts
            ))
        })?;
        merged.push(Site {
            nref: counts >> 16,
            nalt: counts & 0xffff,
            pos,
            reference,
            alternate,
            gt: row.gt,
            flag: 2,
            qual: 0,
        });
    }
    sites::write(file, chrom, &merged, None, Some(length), Some(ctx))
}

/// Pinned `Genome.reference_genomes["hg38"]` lookup in `stdin2snp`.
fn pinned_stdin_length(chrom: &str) -> Result<u64> {
    let extended = genome::extended_chrom_name(chrom);
    hg38_length(&extended)
        .or_else(|| hg38_length(chrom))
        .ok_or_else(|| Error::Format(format!("no hg38 length for chromosome '{chrom}'")))
}

fn hg38_length(name: &str) -> Option<u64> {
    let _ = ReferenceGenome::Hg38;
    const TABLE: &[(&str, u64)] = &[
        ("chr1", 248_956_422),
        ("chr2", 242_193_529),
        ("chr3", 198_295_559),
        ("chr4", 190_214_555),
        ("chr5", 181_538_259),
        ("chr6", 170_805_979),
        ("chr7", 159_345_973),
        ("chr8", 145_138_636),
        ("chr9", 138_394_717),
        ("chr10", 133_797_422),
        ("chr11", 135_086_622),
        ("chr12", 133_275_309),
        ("chr13", 114_364_328),
        ("chr14", 107_043_718),
        ("chr15", 101_991_189),
        ("chr16", 90_338_345),
        ("chr17", 83_257_441),
        ("chr18", 80_373_285),
        ("chr19", 58_617_616),
        ("chr20", 64_444_167),
        ("chr21", 46_709_983),
        ("chr22", 50_818_468),
        ("chrX", 156_040_895),
        ("chrY", 57_227_415),
        ("chrM", 16_569),
    ];
    TABLE.iter().find(|(k, _)| *k == name).map(|(_, v)| *v)
}
