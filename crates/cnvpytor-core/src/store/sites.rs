//! Packed SNP site storage in HDF5 (P0 `save_snp` / `read_snp`, `utils.snp_*`).

use hdf5::File;
use ndarray::Array1;

use crate::genome;
use crate::{Error, Result};

use super::map_h5;
use super::snp::Site;
use super::{
    fixed_ascii_width, read_fixed_ascii_column, unlink_if_dataset, write_chr_len,
    write_fixed_ascii_1d,
};

const SNP_CHROMOSOMES: &str = "snp_chromosomes";
const CHR_LEN: &str = "chr_len";
const RD_CHROMOSOMES: &str = "rd_chromosomes";

/// Pinned `IO.read_snp` / `utils.snp_decompress`.
pub(crate) fn read(file: &File, chrom: &str, callset: Option<&str>) -> Result<Vec<Site>> {
    let (pos_name, desc_name, counts_name, qual_name) = dataset_names(chrom, callset)?;
    if !file.link_exists(&pos_name) {
        return Ok(Vec::new());
    }
    for name in [&desc_name, &counts_name, &qual_name] {
        if !file.link_exists(name) {
            return Err(Error::Format(format!(
                "incomplete SNP datasets for chromosome {chrom}"
            )));
        }
    }
    let pos: Array1<u32> = file
        .dataset(&pos_name)
        .map_err(map_h5)?
        .read()
        .map_err(map_h5)?;
    let desc: Array1<u16> = file
        .dataset(&desc_name)
        .map_err(map_h5)?
        .read()
        .map_err(map_h5)?;
    let counts: Array1<u32> = file
        .dataset(&counts_name)
        .map_err(map_h5)?
        .read()
        .map_err(map_h5)?;
    let qual: Array1<u8> = file
        .dataset(&qual_name)
        .map_err(map_h5)?
        .read()
        .map_err(map_h5)?;
    if pos.len() != desc.len() || pos.len() != counts.len() || pos.len() != qual.len() {
        return Err(Error::Format(format!(
            "SNP dataset length mismatch for chromosome {chrom}"
        )));
    }
    decompress(&pos, &desc, &counts, &qual)
}

/// Pinned `IO.save_snp` (no logging).
pub(crate) fn write(
    file: &File,
    chrom: &str,
    sites: &[Site],
    callset: Option<&str>,
    length: Option<u64>,
    save: Option<&super::snp::Context<'_>>,
) -> Result<()> {
    let mut storage_chrom = chrom.to_string();
    if let Some(ctx) = save
        && let Some(rd_names) = read_fixed_ascii_column(file, RD_CHROMOSOMES)?
        && let Some(rd_name) = genome::rd_chromosome_name(&rd_names, chrom)
    {
        let suffix = if rd_name == chrom {
            ".".to_owned()
        } else {
            format!(" with different name '{rd_name}'. RD name will be used.")
        };
        (ctx.log)(
            "io",
            "INFO",
            &format!(
                "Detecting RD data in file '{}' for the same chromosome{suffix}",
                ctx.original.display()
            ),
        );
        storage_chrom = rd_name.to_string();
    }

    if !chromosome_length_set(file, &storage_chrom)? {
        let len = match length {
            Some(l) => l,
            None => sites
                .last()
                .map(|s| u64::from(s.pos).saturating_add(1))
                .ok_or_else(|| {
                    Error::InvalidInput("cannot infer chromosome length from empty SNP list".into())
                })?,
        };
        set_length(file, &storage_chrom, len)?;
    }

    let (pos, desc, counts, qual) = compress(sites)?;
    let (pos_name, desc_name, counts_name, qual_name) = dataset_names(&storage_chrom, callset)?;
    write_u32_dataset(file, &pos_name, &pos)?;
    write_u16_dataset(file, &desc_name, &desc)?;
    write_u32_dataset(file, &counts_name, &counts)?;
    write_u8_dataset(file, &qual_name, &qual)?;

    let mut snp_chroms = read_fixed_ascii_column(file, SNP_CHROMOSOMES)?.unwrap_or_default();
    if !snp_chroms.iter().any(|c| c == &storage_chrom) {
        snp_chroms.push(storage_chrom.clone());
        write_snp_chromosomes(file, &snp_chroms)?;
    }
    Ok(())
}

/// Pinned `IO.snp_chromosomes`.
pub(crate) fn chromosomes(file: &File) -> Result<Vec<String>> {
    Ok(read_fixed_ascii_column(file, SNP_CHROMOSOMES)?.unwrap_or_default())
}

/// Pinned `IO.snp_chromosome_name`.
pub(crate) fn resolve(file: &File, chrom: &str) -> Result<Option<String>> {
    let names = chromosomes(file)?;
    Ok(alias_chromosome_name(&names, chrom).map(str::to_string))
}

/// Pinned `IO.get_chromosome_lengths`.
pub(crate) fn lengths(file: &File) -> Result<Vec<(String, u64)>> {
    read_chr_len_pairs(file)
}

/// Pinned `IO.set_chromosome_length`.
pub(crate) fn set_length(file: &File, chrom: &str, length: u64) -> Result<()> {
    let mut pairs = read_chr_len_pairs(file)?;
    if let Some(entry) = pairs.iter_mut().find(|(n, _)| n == chrom) {
        entry.1 = length;
    } else {
        pairs.push((chrom.to_string(), length));
    }
    write_chr_len_pairs(file, &pairs)
}

fn dataset_names(chrom: &str, callset: Option<&str>) -> Result<(String, String, String, String)> {
    match callset {
        None => Ok((
            format!("{chrom}_snp_pos"),
            format!("{chrom}_snp_desc"),
            format!("{chrom}_snp_counts"),
            format!("{chrom}_snp_qual"),
        )),
        Some(name) => Ok((
            format!("somatic_{name}_{chrom}_snp_pos"),
            format!("somatic_{name}_{chrom}_snp_desc"),
            format!("somatic_{name}_{chrom}_snp_counts"),
            format!("somatic_{name}_{chrom}_snp_qual"),
        )),
    }
}

/// Same alias rules as P0 `rd_chromosome_name` / `snp_chromosome_name`.
fn alias_chromosome_name<'a>(names: &'a [String], name: &str) -> Option<&'a str> {
    genome::rd_chromosome_name(names, name)
}

fn bp_to_binary(byte: u8) -> Result<u8> {
    match byte {
        b'A' => Ok(0),
        b'T' => Ok(3),
        b'G' => Ok(1),
        b'C' => Ok(2),
        b'.' => Ok(4),
        _ => Err(Error::Format(format!("invalid SNP base byte 0x{byte:02x}"))),
    }
}

fn binary_to_bp(code: u8) -> Result<u8> {
    let base = match code {
        0 => b'A',
        3 => b'T',
        1 => b'G',
        2 => b'C',
        4 => b'.',
        _ => {
            return Err(Error::Format(format!("invalid SNP base code {code}")));
        }
    };
    Ok(base)
}

type PackedSites = (Vec<u32>, Vec<u16>, Vec<u32>, Vec<u8>);

fn compress(sites: &[Site]) -> Result<PackedSites> {
    let mut pos_deltas = Vec::with_capacity(sites.len());
    let mut desc = Vec::with_capacity(sites.len());
    let mut counts = Vec::with_capacity(sites.len());
    let mut qual = Vec::with_capacity(sites.len());
    let mut prev: u32 = 0;
    for site in sites {
        if site.nref > u32::from(u16::MAX) || site.nalt > u32::from(u16::MAX) {
            return Err(Error::Overflow);
        }
        if site.gt > 7 {
            return Err(Error::Format(format!(
                "SNP genotype out of range: {}",
                site.gt
            )));
        }
        if site.flag > 3 {
            return Err(Error::Format(format!(
                "SNP flag out of range: {}",
                site.flag
            )));
        }
        let (delta, overflow) = site.pos.overflowing_sub(prev);
        if overflow {
            eprintln!("RuntimeWarning: overflow encountered in scalar subtract");
        }
        prev = site.pos;
        pos_deltas.push(delta);
        let r = bp_to_binary(site.reference)?;
        let a = bp_to_binary(site.alternate)?;
        let packed_desc = (u16::from(r) << 8)
            | (u16::from(a) << 5)
            | (u16::from(site.gt) << 2)
            | u16::from(site.flag);
        desc.push(packed_desc);
        counts.push((site.nref << 16) | (site.nalt & u32::from(u16::MAX)));
        qual.push(site.qual);
    }
    Ok((pos_deltas, desc, counts, qual))
}

fn decompress(
    pos_deltas: &Array1<u32>,
    desc: &Array1<u16>,
    counts: &Array1<u32>,
    qual: &Array1<u8>,
) -> Result<Vec<Site>> {
    let n = pos_deltas.len();
    let mut sites = Vec::with_capacity(n);
    let mut position: u32 = 0;
    for i in 0..n {
        let (next, overflow) = position.overflowing_add(pos_deltas[i]);
        if overflow {
            eprintln!("RuntimeWarning: overflow encountered in scalar add");
        }
        position = next;
        let d = desc[i];
        let reference = binary_to_bp((d >> 8) as u8)?;
        let alternate = binary_to_bp(((d >> 5) & 0b111) as u8)?;
        let gt = ((d >> 2) & 0b111) as u8;
        let flag = (d & 0b11) as u8;
        let packed = counts[i];
        let nref = packed >> 16;
        let nalt = packed & u32::from(u16::MAX);
        sites.push(Site {
            pos: position,
            reference,
            alternate,
            nref,
            nalt,
            gt,
            flag,
            qual: qual[i],
        });
    }
    Ok(sites)
}

fn read_chr_len_pairs(file: &File) -> Result<Vec<(String, u64)>> {
    let Some(flat) = read_fixed_ascii_column(file, CHR_LEN)? else {
        return Ok(Vec::new());
    };
    if !flat.len().is_multiple_of(2) {
        return Err(Error::Format("chr_len length is not even".into()));
    }
    flat.as_chunks::<2>()
        .0
        .iter()
        .map(|chunk| {
            let length: u64 = chunk[1].parse().map_err(|_| {
                Error::Format(format!("chr_len length not numeric for {}", chunk[0]))
            })?;
            Ok((chunk[0].clone(), length))
        })
        .collect()
}

fn write_chr_len_pairs(file: &File, pairs: &[(String, u64)]) -> Result<()> {
    let existing_width = if file.link_exists(CHR_LEN) {
        let ds = file.dataset(CHR_LEN).map_err(map_h5)?;
        Some(fixed_ascii_width(&ds)?)
    } else {
        None
    };
    let mut width = existing_width.unwrap_or(1);
    for (name, len) in pairs {
        width = width.max(name.len());
        width = width.max(len.to_string().len());
    }
    let mut flat = Vec::with_capacity(pairs.len() * 2);
    for (name, len) in pairs {
        flat.push(name.clone());
        flat.push(len.to_string());
    }
    write_chr_len(file, &flat, width)
}

fn chromosome_length_set(file: &File, chrom: &str) -> Result<bool> {
    let pairs = read_chr_len_pairs(file)?;
    Ok(pairs.iter().any(|(name, _)| name == chrom))
}

fn write_snp_chromosomes(file: &File, names: &[String]) -> Result<()> {
    let existing_width = if file.link_exists(SNP_CHROMOSOMES) {
        let ds = file.dataset(SNP_CHROMOSOMES).map_err(map_h5)?;
        Some(fixed_ascii_width(&ds)?)
    } else {
        None
    };
    let mut width = existing_width.unwrap_or(1);
    for name in names {
        width = width.max(name.len());
    }
    if file.link_exists(SNP_CHROMOSOMES) {
        unlink_if_dataset(file, SNP_CHROMOSOMES)?;
    }
    write_fixed_ascii_1d(file, SNP_CHROMOSOMES, names, width)
}

pub(super) fn write_u32_dataset(file: &File, name: &str, data: &[u32]) -> Result<()> {
    unlink_if_dataset(file, name)?;
    let chunk = data.len().max(1);
    file.new_dataset::<u32>()
        .shape((data.len(),))
        .chunk((chunk,))
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write(&Array1::from_vec(data.to_vec()))
        .map_err(map_h5)?;
    Ok(())
}

fn write_u16_dataset(file: &File, name: &str, data: &[u16]) -> Result<()> {
    unlink_if_dataset(file, name)?;
    let chunk = data.len().max(1);
    file.new_dataset::<u16>()
        .shape((data.len(),))
        .chunk((chunk,))
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write(&Array1::from_vec(data.to_vec()))
        .map_err(map_h5)?;
    Ok(())
}

fn write_u8_dataset(file: &File, name: &str, data: &[u8]) -> Result<()> {
    unlink_if_dataset(file, name)?;
    let chunk = data.len().max(1);
    file.new_dataset::<u8>()
        .shape((data.len(),))
        .chunk((chunk,))
        .deflate(9)
        .create(name)
        .map_err(map_h5)?
        .write(&Array1::from_vec(data.to_vec()))
        .map_err(map_h5)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use hdf5::File;
    use hdf5::types::{FixedAscii, TypeDescriptor};
    use ndarray::Array1;

    use super::*;
    use crate::store::snp::Site;

    fn context() -> super::super::snp::Context<'static> {
        let path = std::path::Path::new("test");
        super::super::snp::Context {
            root: path,
            original: path,
            data: path,
            chroms: &[],
            log: |_, _, _| {},
        }
    }

    fn scratch_path(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join("cnvpytor-sites-tests");
        let _ = std::fs::create_dir_all(&dir);
        dir.join(format!("{tag}-{}.pytor", std::process::id()))
    }

    fn sample_sites() -> Vec<Site> {
        vec![
            Site {
                pos: 1,
                reference: b'A',
                alternate: b'C',
                nref: 0,
                nalt: 65535,
                gt: 0,
                flag: 3,
                qual: 0,
            },
            Site {
                pos: 100,
                reference: b'T',
                alternate: b'G',
                nref: 65535,
                nalt: 0,
                gt: 7,
                flag: 2,
                qual: 255,
            },
            Site {
                pos: 65_536,
                reference: b'G',
                alternate: b'.',
                nref: 1,
                nalt: 2,
                gt: 4,
                flag: 1,
                qual: 128,
            },
        ]
    }

    #[test]
    fn compress_decompress_round_trip_boundaries() {
        let sites = sample_sites();
        let (pos, desc, counts, qual) = compress(&sites).expect("compress");
        let pos_a = Array1::from_vec(pos);
        let desc_a = Array1::from_vec(desc);
        let counts_a = Array1::from_vec(counts);
        let qual_a = Array1::from_vec(qual);
        let back = decompress(&pos_a, &desc_a, &counts_a, &qual_a).expect("decompress");
        assert_eq!(back, sites);
    }

    #[test]
    fn hdf5_germline_round_trip_and_order() {
        let path = scratch_path("germline");
        let _ = std::fs::remove_file(&path);
        let sites = sample_sites();
        {
            let file = File::create(&path).expect("create");
            write(&file, "chr1", &sites, None, Some(100_000), Some(&context())).expect("write");
        }
        {
            let file = File::open(&path).expect("open");
            let back = read(&file, "chr1", None).expect("read");
            assert_eq!(back, sites);
            let chrs = chromosomes(&file).expect("chromosomes");
            assert_eq!(chrs, vec!["chr1".to_string()]);
            let lens = lengths(&file).expect("lengths");
            assert_eq!(lens, vec![("chr1".to_string(), 100_000)]);
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn somatic_callset_dataset_names() {
        let path = scratch_path("somatic");
        let _ = std::fs::remove_file(&path);
        let sites = vec![Site {
            pos: 42,
            reference: b'C',
            alternate: b'A',
            nref: 10,
            nalt: 20,
            gt: 1,
            flag: 0,
            qual: 50,
        }];
        {
            let file = File::create(&path).expect("create");
            write(
                &file,
                "chr2",
                &sites,
                Some("tumor"),
                Some(5000),
                Some(&context()),
            )
            .expect("write");
        }
        {
            let file = File::open(&path).expect("open");
            assert!(file.link_exists("somatic_tumor_chr2_snp_pos"));
            assert!(!file.link_exists("chr2_snp_pos"));
            let back = read(&file, "chr2", Some("tumor")).expect("read");
            assert_eq!(back, sites);
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn rd_alias_maps_storage_name_on_initial_write() {
        let path = scratch_path("rd-alias");
        let _ = std::fs::remove_file(&path);
        {
            let file = File::create(&path).expect("create");
            let rd = Array1::from(vec![FixedAscii::<6>::from_ascii(b"chrToy").unwrap()]);
            file.new_dataset::<FixedAscii<6>>()
                .shape((1,))
                .chunk((1,))
                .deflate(9)
                .create(RD_CHROMOSOMES)
                .expect("rd chroms")
                .write(&rd)
                .expect("write rd");
            let sites = vec![Site {
                pos: 10,
                reference: b'A',
                alternate: b'T',
                nref: 3,
                nalt: 4,
                gt: 5,
                flag: 1,
                qual: 99,
            }];
            write(&file, "toy", &sites, None, Some(1000), Some(&context())).expect("write alias");
            assert!(file.link_exists("chrToy_snp_pos"));
            assert!(!file.link_exists("toy_snp_pos"));
            let back = read(&file, "chrToy", None).expect("read stored name");
            assert_eq!(back, sites);
            let resolved = resolve(&file, "toy").expect("resolve");
            assert_eq!(resolved.as_deref(), Some("chrToy"));
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn resolve_and_set_length_preserve_chr_len_order() {
        let path = scratch_path("chr-len");
        let _ = std::fs::remove_file(&path);
        {
            let file = File::create(&path).expect("create");
            set_length(&file, "chrA", 100).expect("set A");
            set_length(&file, "chrB", 200).expect("set B");
            set_length(&file, "chrA", 150).expect("update A");
        }
        {
            let file = File::open(&path).expect("open");
            let lens = lengths(&file).expect("lengths");
            assert_eq!(
                lens,
                vec![("chrA".to_string(), 150), ("chrB".to_string(), 200)]
            );
            let ds = file.dataset(CHR_LEN).expect("chr_len ds");
            assert!(matches!(
                ds.dtype().expect("dtype").to_descriptor().expect("desc"),
                TypeDescriptor::FixedAscii(_)
            ));
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn overflow_on_count_above_u16() {
        let sites = vec![Site {
            pos: 1,
            reference: b'A',
            alternate: b'C',
            nref: 65536,
            nalt: 0,
            gt: 0,
            flag: 0,
            qual: 0,
        }];
        assert!(matches!(compress(&sites), Err(Error::Overflow)));
    }

    #[test]
    fn read_missing_returns_empty() {
        let path = scratch_path("missing");
        let _ = std::fs::remove_file(&path);
        let file = File::create(&path).expect("create");
        let sites = read(&file, "chrX", None).expect("read empty");
        assert!(sites.is_empty());
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn update_write_skips_rd_alias() {
        let path = scratch_path("update-alias");
        let _ = std::fs::remove_file(&path);
        {
            let file = File::create(&path).expect("create");
            let rd = Array1::from(vec![FixedAscii::<4>::from_ascii(b"toy").unwrap()]);
            file.new_dataset::<FixedAscii<4>>()
                .shape((1,))
                .chunk((1,))
                .deflate(9)
                .create(RD_CHROMOSOMES)
                .expect("rd")
                .write(&rd)
                .expect("rd write");
            let sites = vec![Site {
                pos: 1,
                reference: b'G',
                alternate: b'C',
                nref: 1,
                nalt: 1,
                gt: 3,
                flag: 0,
                qual: 1,
            }];
            write(&file, "toy", &sites, None, Some(500), None).expect("update write");
            assert!(file.link_exists("toy_snp_pos"));
        }
        let _ = std::fs::remove_file(&path);
    }
}
