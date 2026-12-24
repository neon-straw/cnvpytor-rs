//! Turn VCF records into [`Site`] rows (pinned `vcf.py` filters and FORMAT rules).

use std::io;

use noodles_vcf::Header;
use noodles_vcf::variant::Record;
use noodles_vcf::variant::record::samples::series::Value as SampleValue;
use noodles_vcf::variant::record::samples::series::value::Array;
use noodles_vcf::variant::record::samples::series::value::genotype::Phasing;

use super::super::snp::Site;
use super::genotype;
use crate::Error;

const ALPHABET: [u8; 5] = *b"ATGC.";

fn base_allowed(byte: u8) -> bool {
    ALPHABET.contains(&byte)
}

/// `PASS` present in FILTER, matching pysam `rec.filter.keys()`.
pub fn passes_filter(
    record: &dyn Record,
    header: &Header,
    require_pass: bool,
) -> Result<bool, io::Error> {
    if !require_pass {
        return Ok(true);
    }
    let filters = record.filters();
    if filters.is_empty() {
        return Ok(false);
    }
    for item in filters.iter(header) {
        if item? == "PASS" {
            return Ok(true);
        }
    }
    Ok(false)
}

fn qual_byte(record: &dyn Record) -> Result<u8, io::Error> {
    let Some(score) = record.quality_score() else {
        return Ok(0);
    };
    let score = score?;
    let scaled = (score / 10.).trunc() as u16;
    Ok(scaled.min(255) as u8)
}

fn first_base(record: &dyn Record) -> Result<Option<u8>, io::Error> {
    let bases = record.reference_bases();
    let mut iter = bases.iter();
    let Some(byte) = iter.next() else {
        return Ok(None);
    };
    let byte = byte?;
    if iter.next().is_some() {
        return Ok(None);
    }
    Ok(base_allowed(byte).then_some(byte))
}

fn first_alt(record: &dyn Record) -> Result<Option<u8>, io::Error> {
    let alternates = record.alternate_bases();
    let mut alts = alternates.iter();
    let Some(alt) = alts.next() else {
        return Ok(None);
    };
    let Some(alt) = alt? else {
        return Ok(None);
    };
    let bytes = alt.as_bytes();
    if bytes.len() != 1 || !base_allowed(bytes[0]) {
        return Ok(None);
    }
    Ok(Some(bytes[0]))
}

fn gt_from_sample_value(value: &SampleValue<'_>) -> Result<Option<u8>, io::Error> {
    match value {
        SampleValue::String(s) => Ok(Some(genotype::from_str(s))),
        SampleValue::Genotype(gt) => {
            let mut haps = Vec::new();
            let mut phased = false;
            for item in gt.iter() {
                let (allele, phasing) = item?;
                phased |= phasing == Phasing::Phased;
                let index = allele.map(|a| a as i32).unwrap_or(0);
                haps.push(if index == 1 { 1 } else { 0 });
            }
            if haps.len() < 2 {
                return Ok(None);
            }
            Ok(Some(genotype::from_haps(&haps, phased)))
        }
        _ => Ok(None),
    }
}

const NULL_INTEGER: &str = "TypeError: int() argument must be a string, a bytes-like object or a real number, not 'NoneType'";
fn null_integer() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, NULL_INTEGER)
}

fn ad_counts(value: &SampleValue<'_>) -> Option<(u32, u32)> {
    let array = match value {
        SampleValue::Array(array) => array,
        _ => return None,
    };
    let mut values = Vec::new();
    match array {
        Array::Integer(items) => {
            for item in items.iter().take(2) {
                values.push(item.ok()??);
            }
        }
        Array::String(items) => {
            for item in items.iter().take(2) {
                let s = item.ok()??;
                values.push(s.parse::<i32>().ok()?);
            }
        }
        _ => return None,
    }
    if values.len() < 2 {
        return None;
    }
    let nref = values[0].max(0) as u32;
    let nalt = values[1].max(0) as u32;
    Some((nref, nalt))
}

/// Decode one SNP/indel row when counts are required (pinned `read_chromosome_snp` rules).
pub fn site_with_counts(
    record: &dyn Record,
    header: &Header,
    sample_index: usize,
    ad_tag: &str,
    gt_tag: &str,
    require_pass: bool,
    strict_gt_nulls: bool,
) -> Result<Option<Site>, io::Error> {
    if !passes_filter(record, header, require_pass)? {
        return Ok(None);
    }
    if record.alternate_bases().is_empty() {
        return Ok(None);
    }
    let reference = match first_base(record)? {
        Some(b) => b,
        None => return Ok(None),
    };
    let alternate = match first_alt(record)? {
        Some(b) => b,
        None => return Ok(None),
    };
    let samples = record.samples()?;
    if sample_index >= samples.len() {
        return Ok(None);
    }
    let gt_value_series = samples.select(header, gt_tag).transpose()?;
    let gt_value = gt_value_series
        .as_ref()
        .and_then(|series| series.get(header, sample_index))
        .flatten()
        .transpose()?;
    let ad_value_series = samples.select(header, ad_tag).transpose()?;
    let ad_value = ad_value_series
        .as_ref()
        .and_then(|series| series.get(header, sample_index))
        .flatten()
        .transpose()?;
    let Some(gt_value) = gt_value else {
        return Ok(None);
    };
    let Some(ad_value) = ad_value else {
        return Ok(None);
    };
    if let SampleValue::String(s) = &gt_value {
        if s.len() <= 1 {
            return Ok(None);
        }
    } else if let SampleValue::Genotype(gt) = &gt_value {
        let mut missing = false;
        let mut seen = 0usize;
        for item in gt.iter() {
            let (allele, _) = item?;
            seen += 1;
            if seen <= 2 && allele.is_none() {
                missing = true;
            }
        }
        if seen > 1 && missing && !strict_gt_nulls {
            return Err(null_integer());
        }
        if seen <= 1 || missing {
            return Ok(None);
        }
    } else {
        return Ok(None);
    }
    if let SampleValue::Array(Array::Integer(items)) = &ad_value {
        let values = items.iter().take(2).collect::<io::Result<Vec<_>>>()?;
        if values.len() < 2 {
            return Ok(None);
        }
        if values.contains(&None) {
            return Err(null_integer());
        }
    }
    let Some((nref, nalt)) = ad_counts(&ad_value) else {
        return Ok(None);
    };
    let gt = match gt_from_sample_value(&gt_value)? {
        Some(g) => g,
        None => return Ok(None),
    };
    let pos = record
        .variant_start()
        .transpose()?
        .map(|p| {
            u32::try_from(usize::from(p))
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "position exceeds u32"))
        })
        .transpose()?
        .unwrap_or(0);
    Ok(Some(Site {
        pos,
        reference,
        alternate,
        nref,
        nalt,
        gt,
        flag: 2,
        qual: qual_byte(record)?,
    }))
}

/// Decode without AD (`read_chromosome_snp_no_counts`).
pub fn site_no_counts(
    record: &dyn Record,
    header: &Header,
    sample_index: usize,
    gt_tag: &str,
    require_pass: bool,
    strict_gt_nulls: bool,
) -> Result<Option<Site>, io::Error> {
    if !passes_filter(record, header, require_pass)? {
        return Ok(None);
    }
    if record.alternate_bases().is_empty() {
        return Ok(None);
    }
    let reference = match first_base(record)? {
        Some(b) => b,
        None => return Ok(None),
    };
    let alternate = match first_alt(record)? {
        Some(b) => b,
        None => return Ok(None),
    };
    let samples = record.samples()?;
    if sample_index >= samples.len() {
        return Ok(None);
    }
    let gt_value_series = samples.select(header, gt_tag).transpose()?;
    let gt_value = gt_value_series
        .as_ref()
        .and_then(|series| series.get(header, sample_index))
        .flatten()
        .transpose()?;
    let Some(gt_value) = gt_value else {
        return Ok(None);
    };
    if let SampleValue::Genotype(gt) = &gt_value {
        let mut haps = Vec::new();
        for item in gt.iter() {
            let (allele, _) = item?;
            haps.push(allele);
        }
        if haps.len() < 2 {
            return Ok(None);
        }
        if haps[..2].contains(&None) {
            if !strict_gt_nulls {
                return Err(null_integer());
            }
            return Ok(None);
        }
    } else if let SampleValue::String(s) = &gt_value {
        if s.len() < 3 {
            return Ok(None);
        }
    } else {
        return Ok(None);
    }
    let gt = match gt_from_sample_value(&gt_value)? {
        Some(g) => g,
        None => return Ok(None),
    };
    let pos = record
        .variant_start()
        .transpose()?
        .map(|p| {
            u32::try_from(usize::from(p))
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "position exceeds u32"))
        })
        .transpose()?
        .unwrap_or(0);
    Ok(Some(Site {
        pos,
        reference,
        alternate,
        nref: 0,
        nalt: 0,
        gt,
        flag: 2,
        qual: qual_byte(record)?,
    }))
}

/// Positions only (`read_all_snp_positions`).
pub fn site_position_only(
    record: &dyn Record,
    header: &Header,
    require_pass: bool,
) -> Result<Option<Site>, io::Error> {
    if !passes_filter(record, header, require_pass)? {
        return Ok(None);
    }
    if record.alternate_bases().is_empty() {
        return Ok(None);
    }
    let reference = match first_base(record)? {
        Some(b) => b,
        None => return Ok(None),
    };
    let alternate = match first_alt(record)? {
        Some(b) => b,
        None => return Ok(None),
    };
    let pos = record
        .variant_start()
        .transpose()?
        .map(|p| {
            u32::try_from(usize::from(p))
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "position exceeds u32"))
        })
        .transpose()?
        .unwrap_or(0);
    Ok(Some(Site {
        pos,
        reference,
        alternate,
        nref: 0,
        nalt: 0,
        gt: 0,
        flag: 0,
        qual: 0,
    }))
}

/// Map I/O failures from noodles into crate errors at the store boundary.
pub fn map_io(err: io::Error) -> Error {
    if err.kind() == io::ErrorKind::InvalidData && err.to_string() == NULL_INTEGER {
        return Error::SnpInput(NULL_INTEGER.into());
    }
    Error::Io(err)
}

#[cfg(test)]
mod tests {
    use noodles_vcf::io::reader::Builder;
    use noodles_vcf::variant::Record as VariantRecord;

    use super::*;

    const MINI: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
chr1\t100\t.\tA\tG\t95\tPASS\t.\tGT:AD\t0/1:10,12
chr1\t200\t.\tA\tG\t.\tLowQual\t.\tGT:AD\t0/1:10,12
chr1\t300\t.\tA\tG\t95\tPASS\t.\tGT:AD\t./.:10,12
";

    fn header_and_records() -> (Header, Vec<noodles_vcf::Record>) {
        let mut reader = Builder::default()
            .build_from_reader(MINI.as_bytes())
            .expect("vcf");
        let header = reader.read_header().expect("header");
        let records: Vec<_> = reader.records().collect::<Result<_, _>>().expect("recs");
        (header, records)
    }

    #[test]
    fn pass_filter_and_qual_scaling() {
        let (header, records) = header_and_records();
        let first: &dyn VariantRecord = &records[0];
        let site = site_with_counts(first, &header, 0, "AD", "GT", true, true)
            .expect("decode")
            .expect("site");
        assert_eq!(site.pos, 100);
        assert_eq!(site.reference, b'A');
        assert_eq!(site.alternate, b'G');
        assert_eq!(site.nref, 10);
        assert_eq!(site.nalt, 12);
        assert_eq!(site.gt, 1);
        assert_eq!(site.qual, 9);
        assert_eq!(site.flag, 2);

        let second: &dyn VariantRecord = &records[1];
        let low = site_with_counts(second, &header, 0, "AD", "GT", true, true)
            .expect("decode")
            .is_none();
        assert!(low);
    }
}
