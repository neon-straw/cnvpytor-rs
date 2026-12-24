//! VCF open, indexed fetch, and streaming (`vcf.Vcf`).

use std::path::{Path, PathBuf};

use super::super::snp::{Site, VcfOptions};
use super::decode;
use crate::Error;
use noodles_core::Region;
use noodles_vcf::Header;
use noodles_vcf::Record;
use noodles_vcf::io::indexed_reader::Builder as IndexedBuilder;
use noodles_vcf::io::reader::Builder;
use noodles_vcf::variant::Record as VariantRecord;

pub struct OpenedVcf {
    pub path: PathBuf,
    pub header: Header,
    chrom_lengths: std::collections::HashMap<String, u64>,
    sample_index: Option<usize>,
}

impl OpenedVcf {
    pub fn open(path: &Path, opts: &VcfOptions<'_>) -> Result<Self, Error> {
        let mut reader = Builder::default()
            .build_from_path(path)
            .map_err(decode::map_io)?;
        let header = reader.read_header().map_err(decode::map_io)?;
        let sample_index = resolve_sample_index(&header, opts.sample).ok();
        let mut chrom_lengths = std::collections::HashMap::new();
        for (name, contig) in header.contigs() {
            if let Some(len) = contig.length() {
                chrom_lengths.insert(name.to_string(), len as u64);
            }
        }
        Ok(Self {
            path: path.to_path_buf(),
            header,
            chrom_lengths,
            sample_index,
        })
    }

    pub fn chromosomes(&self) -> Vec<String> {
        self.header.contigs().keys().cloned().collect()
    }

    pub fn chromosome_length(&self, chrom: &str) -> Option<u64> {
        self.chrom_lengths.get(chrom).copied()
    }

    pub fn tbi_path(path: &Path) -> PathBuf {
        let mut buf = path.as_os_str().to_os_string();
        buf.push(".tbi");
        PathBuf::from(buf)
    }

    pub fn use_index(path: &Path) -> bool {
        Self::tbi_path(path).is_file()
    }

    pub fn read_chromosome(
        &self,
        chrom: &str,
        opts: &VcfOptions<'_>,
        no_counts: bool,
    ) -> Result<Vec<Site>, Error> {
        let mut reader = IndexedBuilder::default()
            .build_from_path(&self.path)
            .map_err(decode::map_io)?;
        let header = reader.read_header().map_err(decode::map_io)?;
        let region = Region::new(chrom.to_string(), ..);
        // VCF headers can declare contigs that have no records in Tabix.
        if let Some(index) = reader.index().header()
            && !index.reference_sequence_names().contains(region.name())
        {
            return Ok(Vec::new());
        }
        let query = reader.query(&header, &region).map_err(decode::map_io)?;
        let mut out = Vec::new();
        for result in query.records() {
            let record = result.map_err(decode::map_io)?;
            push_record(
                &mut out,
                &record,
                &header,
                self.sample_index.ok_or_else(|| {
                    Error::SnpInput(format!("KeyError: 'Invalid sample name: {}'", opts.sample))
                })?,
                opts,
                no_counts,
                false,
            )?;
        }
        Ok(out)
    }

    pub fn stream_all<F>(
        &self,
        opts: &VcfOptions<'_>,
        no_counts: bool,
        mut on_chrom: F,
    ) -> Result<usize, Error>
    where
        F: FnMut(&str, Vec<Site>, bool) -> Result<(), Error>,
    {
        let mut reader = Builder::default()
            .build_from_path(&self.path)
            .map_err(decode::map_io)?;
        let header = reader.read_header().map_err(decode::map_io)?;
        let mut batch = Vec::new();
        let mut last: Option<String> = None;
        let mut count = 0usize;
        for result in reader.records() {
            let record = result.map_err(decode::map_io)?;
            let chrom = record.reference_sequence_name().to_string();
            if let Some(prev) = last.as_ref()
                && prev != &chrom
            {
                emit_chrom(
                    prev,
                    std::mem::take(&mut batch),
                    &mut |c, r| on_chrom(c, r, false),
                    &mut count,
                )?;
            }
            push_record(
                &mut batch,
                &record,
                &header,
                self.sample_index.ok_or_else(|| {
                    Error::SnpInput(format!("KeyError: 'Invalid sample name: {}'", opts.sample))
                })?,
                opts,
                no_counts,
                true,
            )?;
            last = Some(chrom);
        }
        if let Some(prev) = last {
            emit_chrom(&prev, batch, &mut |c, r| on_chrom(c, r, true), &mut count)?;
        }
        Ok(count)
    }

    pub fn stream_positions<F>(&self, mut on_chrom: F) -> Result<usize, Error>
    where
        F: FnMut(&str, Vec<Site>) -> Result<(), Error>,
    {
        let mut reader = Builder::default()
            .build_from_path(&self.path)
            .map_err(decode::map_io)?;
        let header = reader.read_header().map_err(decode::map_io)?;
        let mut batch = Vec::new();
        let mut last: Option<String> = None;
        let mut count = 0usize;
        for result in reader.records() {
            let record = result.map_err(decode::map_io)?;
            let chrom = record.reference_sequence_name().to_string();
            if let Some(prev) = last.as_ref()
                && prev != &chrom
            {
                emit_chrom(prev, std::mem::take(&mut batch), &mut on_chrom, &mut count)?;
            }
            if let Some(site) =
                decode::site_position_only(&record, &header, true).map_err(decode::map_io)?
            {
                batch.push(site);
            }
            last = Some(chrom);
        }
        if let Some(prev) = last
            && !batch.is_empty()
        {
            emit_chrom(&prev, batch, &mut on_chrom, &mut count)?;
        }
        Ok(count)
    }
}

fn emit_chrom<F>(
    chrom: &str,
    sites: Vec<Site>,
    on_chrom: &mut F,
    count: &mut usize,
) -> Result<(), Error>
where
    F: FnMut(&str, Vec<Site>) -> Result<(), Error>,
{
    if !sites.is_empty() {
        on_chrom(chrom, sites)?;
        *count += 1;
    }
    Ok(())
}

fn push_record(
    out: &mut Vec<Site>,
    record: &Record,
    header: &Header,
    sample_index: usize,
    opts: &VcfOptions<'_>,
    no_counts: bool,
    strict_gt_nulls: bool,
) -> Result<(), Error> {
    let record: &dyn VariantRecord = record;
    let site = if no_counts {
        decode::site_no_counts(
            record,
            header,
            sample_index,
            opts.gt,
            opts.filter,
            strict_gt_nulls,
        )
    } else {
        decode::site_with_counts(
            record,
            header,
            sample_index,
            opts.ad,
            opts.gt,
            opts.filter,
            strict_gt_nulls,
        )
    }
    .map_err(decode::map_io)?;
    if let Some(site) = site {
        out.push(site);
    }
    Ok(())
}

fn resolve_sample_index(header: &Header, sample: &str) -> Result<usize, Error> {
    let names = header.sample_names();
    if names.is_empty() {
        return Err(Error::Format("VCF has no samples".into()));
    }
    let pick = if sample.is_empty() {
        names.iter().next().expect("non-empty").as_str()
    } else {
        sample
    };
    names
        .get_index_of(pick)
        .ok_or_else(|| Error::Format(format!("VCF sample '{pick}' not found")))
}
