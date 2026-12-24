//! Reference-genome resource selection (`Root` GC/mask reopen, `set_reference_genome`).

use std::path::{Path, PathBuf};

use hdf5::File;
use hdf5::types::TypeDescriptor;
use ndarray::Array1;

use crate::genome::ReferenceGenome;
use crate::{Error, Result};

use super::{
    fixed_ascii_width, map_h5, publish_staging_update, read_fixed_ascii_at, unlink_if_dataset,
    write_fixed_ascii_1d,
};

/// Resolved GC/mask HDF5 paths for a CNVpytor root (pinned `Root.__init__`).
pub struct Resources {
    pub build: Option<ReferenceGenome>,
    pub gc: PathBuf,
    pub mask: PathBuf,
}

impl Resources {
    /// Open `root`, resolve bundled resource paths under `data`, and probe external files.
    pub fn open(root: &Path, data: &Path) -> Result<Self> {
        let file = File::open(root).map_err(map_h5)?;
        let (build, flags) = read_reference_selection(&file)?;
        Self::resolve(root, data, build, flags)
    }

    /// Root.rd reopens the bundled resources for its automatic statistics,
    /// independently of the flags retained for subsequent explicit commands.
    pub(super) fn for_import(root: &Path, data: &Path, build: ReferenceGenome) -> Result<Self> {
        Self::resolve(root, data, Some(build), [1, 1])
    }

    fn resolve(
        root: &Path,
        data: &Path,
        build: Option<ReferenceGenome>,
        flags: [u8; 2],
    ) -> Result<Self> {
        let gc = resolve_resource_path(
            root,
            data,
            build.filter(|_| flags[0] == 1).map(gc_resource_name),
        )?;
        let mask = resolve_resource_path(
            root,
            data,
            build.filter(|_| flags[1] == 1).and_then(mask_resource_name),
        )?;
        Ok(Self { build, gc, mask })
    }

    /// Read `{chrom}_gc` from the selected GC file (1-D `uint8`).
    pub fn read_gc(&self, chrom: &str) -> Result<Vec<u8>> {
        validate_chrom_name(chrom)?;
        read_signal_1d(&self.gc, &format!("{chrom}_gc"))
    }

    /// Read `{chrom}_mask` from the selected mask file (1-D `uint32`).
    pub fn read_mask(&self, chrom: &str) -> Result<Vec<u32>> {
        validate_chrom_name(chrom)?;
        read_signal_1d(&self.mask, &format!("{chrom}_mask"))
    }
}

/// Write pinned reference metadata or report an unknown build without touching `root`.
pub fn set_reference_genome(root: &Path, id: &str) -> Result<bool> {
    let Some(_build) = ReferenceGenome::from_id(id) else {
        return Ok(false);
    };
    publish_staging_update(root, |file, _| write_reference_selection(file, id))?;
    Ok(true)
}

pub fn resources_present(data: &Path) -> bool {
    use ReferenceGenome::*;
    [Hg19, Hg38, Chm13, Chm13V11, Kn99]
        .into_iter()
        .all(|build| {
            data.join(gc_resource_name(build)).exists()
                && mask_resource_name(build).is_none_or(|path| data.join(path).exists())
        })
}

fn resolve_resource_path(root: &Path, data: &Path, filename: Option<&str>) -> Result<PathBuf> {
    let Some(filename) = filename else {
        return Ok(root.to_owned());
    };
    let path = data.join(filename);
    let _probe = File::open(&path).map_err(map_h5)?;
    Ok(path)
}

fn gc_resource_name(build: ReferenceGenome) -> &'static str {
    match build {
        ReferenceGenome::Hg19 => "gc_hg19.pytor",
        ReferenceGenome::Hg38 => "gc_hg38.pytor",
        ReferenceGenome::Chm13 => "gc_chm13v2.0.pytor",
        ReferenceGenome::Chm13V11 => "gc_chm13v1.1.pytor",
        ReferenceGenome::Kn99 => "gc_kn99.pytor",
    }
}

pub fn mask_resource_name(build: ReferenceGenome) -> Option<&'static str> {
    match build {
        ReferenceGenome::Hg19 => Some("mask_hg19.pytor"),
        ReferenceGenome::Hg38 => Some("mask_hg38.pytor"),
        ReferenceGenome::Chm13 | ReferenceGenome::Chm13V11 | ReferenceGenome::Kn99 => None,
    }
}

pub fn read_reference_selection(file: &File) -> Result<(Option<ReferenceGenome>, [u8; 2])> {
    if !file.link_exists("reference_genome") || !file.link_exists("use_reference") {
        return Ok((None, [0, 0]));
    }
    let genome_ds = file.dataset("reference_genome").map_err(map_h5)?;
    let genome_id = read_single_fixed_ascii(&genome_ds)?;
    let Some(build) = ReferenceGenome::from_id(&genome_id) else {
        return Ok((None, [0, 0]));
    };
    let flags_ds = file.dataset("use_reference").map_err(map_h5)?;
    let flags = read_use_reference(&flags_ds, mask_resource_name(build).is_some())?;
    Ok((Some(build), flags))
}

fn read_single_fixed_ascii(ds: &hdf5::Dataset) -> Result<String> {
    let shape = ds.shape();
    if shape.len() != 1 || shape[0] != 1 {
        return Err(Error::Format(
            "reference_genome must be a length-1 fixed-ascii vector".into(),
        ));
    }
    let width = fixed_ascii_width(ds)?;
    let strings = read_fixed_ascii_at(width, ds)?;
    strings
        .into_iter()
        .next()
        .ok_or_else(|| Error::Format("reference_genome is empty".into()))
}

fn read_use_reference(ds: &hdf5::Dataset, has_mask: bool) -> Result<[u8; 2]> {
    let required = if has_mask { 2 } else { 1 };
    if ds.ndim() != 1 || ds.size() < required {
        return Err(Error::Format(
            "use_reference is missing a required resource flag".into(),
        ));
    }
    let dtype = ds
        .dtype()
        .map_err(map_h5)?
        .to_descriptor()
        .map_err(map_h5)?;
    if !matches!(
        dtype,
        TypeDescriptor::Integer(_) | TypeDescriptor::Unsigned(_) | TypeDescriptor::Float(_)
    ) {
        return Err(Error::Format("use_reference must be numeric".into()));
    }
    // P0 tests equality to 1 before conversion. Avoid truncating fractional flags.
    let values: Array1<f64> = ds.read_slice_1d(0..required).map_err(map_h5)?;
    Ok([
        u8::from(values[0] == 1.0),
        u8::from(has_mask && values[1] == 1.0),
    ])
}

fn write_reference_selection(file: &File, id: &str) -> Result<()> {
    unlink_if_dataset(file, "reference_genome")?;
    unlink_if_dataset(file, "use_reference")?;
    write_fixed_ascii_1d(file, "reference_genome", &[id.to_string()], id.len())?;
    let flags = Array1::from_vec(vec![1_u8, 1]);
    file.new_dataset::<u8>()
        .shape((2,))
        .chunk((2,))
        .deflate(9)
        .create("use_reference")
        .map_err(map_h5)?
        .write(&flags)
        .map_err(map_h5)?;
    Ok(())
}

fn validate_chrom_name(chrom: &str) -> Result<()> {
    if chrom.is_empty() || chrom.contains(['/', '\0']) {
        return Err(Error::InvalidInput("invalid chromosome name".into()));
    }
    Ok(())
}

fn read_signal_1d<T>(path: &Path, name: &str) -> Result<Vec<T>>
where
    T: hdf5::types::H5Type,
{
    let file = File::open(path).map_err(map_h5)?;
    if !file.link_exists(name) {
        return Err(Error::Format(format!("missing dataset {name}")));
    }
    let ds = file.dataset(name).map_err(map_h5)?;
    if ds.ndim() != 1 {
        return Err(Error::Format(format!("{name} must be 1-D")));
    }
    if !ds.dtype().map_err(map_h5)?.is::<T>() {
        return Err(Error::Format(format!("wrong dtype for {name}")));
    }
    ds.read_raw().map_err(map_h5)
}
