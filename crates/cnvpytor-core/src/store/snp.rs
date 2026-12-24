//! Shared inputs for operations on the private staging file of an analysis run.
use std::path::Path;

// P0's zero-over-zero result differs from an explicit np.nan on x86.
// Rust does not guarantee the sign of an arithmetic NaN.
pub(super) const ZERO_OVER_ZERO: f64 = if cfg!(target_arch = "x86_64") {
    f64::from_bits(0xfff8_0000_0000_0000)
} else {
    f64::from_bits(0x7ff8_0000_0000_0000)
};

pub struct Context<'a> {
    pub root: &'a Path,
    pub original: &'a Path,
    pub data: &'a Path,
    pub chroms: &'a [String],
    pub log: fn(&str, &str, &str),
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub struct Selection {
    pub mask: bool,
    pub id: bool,
    pub phase: bool,
}

pub struct VcfOptions<'a> {
    pub sample: &'a str,
    pub ad: &'a str,
    pub gt: &'a str,
    pub dp: &'a str,
    pub no_counts: bool,
    pub filter: bool,
}

/// One decoded site, in the order in which P0 stores chromosome records.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Site {
    pub pos: u32,
    pub reference: u8,
    pub alternate: u8,
    pub nref: u32,
    pub nalt: u32,
    pub gt: u8,
    pub flag: u8,
    pub qual: u8,
}

/// Render the metadata of a single P0 file in stored chromosome order.
pub fn listing(path: &Path) -> crate::Result<String> {
    use super::{map_h5, read_fixed_ascii_column, reference, sites};
    use std::collections::BTreeSet;
    let file = hdf5::File::open(path).map_err(map_h5)?;
    let attr = |name: &str| {
        file.attr(name)
            .and_then(|a| a.read_scalar::<hdf5::types::VarLenUnicode>())
            .map_err(map_h5)
    };
    let filename = path.display().to_string();
    let mut out = format!(
        "\nFilename '{filename}'\n{}\n",
        "-".repeat(11 + filename.chars().count())
    );
    if !file.attr_names().map_err(map_h5)?.is_empty() {
        out.push_str(&format!(
            "File created: {} using CNVpytor ver {}\n\n",
            attr("Date")?,
            attr("Version")?
        ));
    }
    let rd = read_fixed_ascii_column(&file, "rd_chromosomes")?.unwrap_or_default();
    let snps = sites::chromosomes(&file)?;
    out.push_str(&format!(
        "Chromosomes with RD signal: {}\n\nChromosomes with SNP signal: {}\n\n",
        rd.join(", "),
        snps.join(", ")
    ));
    if file.link_exists("reference_genome") && file.link_exists("use_reference") {
        let (build, flags) = reference::read_reference_selection(&file)?;
        if let Some(build) = build {
            let yes = |active| if active { "yes" } else { "no" };
            out.push_str(&format!(
                "Using reference genome: {} [ GC: {}, mask: {} ]\n\n",
                build.id(),
                yes(flags[0] == 1),
                yes(flags[1] == 1 && reference::mask_resource_name(build).is_some())
            ));
        }
    } else {
        out.push_str("Reference genome is not set.\n\n");
    }
    let members = file.member_names().map_err(map_h5)?;
    for (label, prefix, suffix) in [("RD", "his_rd_p_", ""), ("SNP", "snp_likelihood_", "_mask")] {
        let mut names = Vec::new();
        let mut bins = BTreeSet::new();
        for member in &members {
            if let Some((name, bin)) = member
                .strip_prefix(prefix)
                .and_then(|s| s.strip_suffix(suffix))
                .and_then(|s| s.rsplit_once('_'))
                && let Ok(bin) = bin.parse::<u64>()
            {
                let name = if label == "SNP" {
                    name.replace("half_", "")
                } else {
                    name.to_owned()
                };
                if !names.contains(&name) {
                    names.push(name);
                }
                bins.insert(bin);
            }
        }
        out.push_str(&format!(
            "Chromosomes with {label} histograms [bin sizes]: {} {:?}\n\n",
            names.join(", "),
            bins.into_iter().collect::<Vec<_>>()
        ));
    }
    let lengths = sites::lengths(&file)?
        .into_iter()
        .map(|(name, len)| format!("{name}: {len}"))
        .collect::<Vec<_>>();
    out.push_str(&format!("Chromosome lengths: {}\n", lengths.join(", ")));
    Ok(out)
}

/// P0 keeps completed batches when a later input conversion stops the command.
/// Filesystem and HDF5 failures still roll back the entire staging update.
pub(super) fn update_input(
    root: &Path,
    update: impl FnOnce(&hdf5::File, &Path) -> crate::Result<()>,
) -> crate::Result<()> {
    super::publish_staging_update(root, |file, stage| match update(file, stage) {
        Err(error @ (crate::Error::SnpInput(_) | crate::Error::SnpMissingFile)) => Ok(Err(error)),
        other => other.map(Ok),
    })?
}

/// P0 reads packed positions as NumPy uint32. Subtraction wraps before division.
pub(super) fn histogram_bin(pos: u32, width: i64, count: usize) -> crate::Result<usize> {
    histogram_bin_once(pos, width, count, &mut false)
}

pub(super) fn histogram_bin_once(
    pos: u32,
    width: i64,
    count: usize,
    warned: &mut bool,
) -> crate::Result<usize> {
    if width <= 0 {
        return Err(crate::Error::InvalidInput("invalid SNP bin size".into()));
    }
    if pos == 0 && !*warned {
        *warned = true;
        eprintln!("RuntimeWarning: overflow encountered in scalar subtract");
    }
    let index = (i64::from(pos.wrapping_sub(1)) / width) as usize;
    if index >= count {
        return Err(crate::Error::SnpInput(format!(
            "IndexError: index {index} is out of bounds for axis 0 with size {count}"
        )));
    }
    Ok(index)
}

/// The extra five columns of Viewer.qc, computed only for heterozygous sites.
pub fn quality(
    file: &hdf5::File,
    chroms: &[String],
    selection: Selection,
) -> crate::Result<[f64; 5]> {
    use super::{baf::sum, sites};
    let mut depths = Vec::new();
    let mut fractions = Vec::new();
    let mut alt = 0u32;
    let mut reference = 0u32;
    for chrom in sites::chromosomes(file)? {
        if !chroms.is_empty() && !chroms.contains(&chrom) {
            continue;
        }
        for site in sites::read(file, &chrom, None)? {
            let depth = site.nref + site.nalt;
            if depth == 0
                || !matches!(site.gt % 4, 1 | 2)
                || (selection.id && site.flag & 1 == 0)
                || (selection.mask && site.flag & 2 == 0)
            {
                continue;
            }
            depths.push(f64::from(depth));
            fractions.push(f64::from(site.nalt) / f64::from(depth));
            reference = reference.wrapping_add(site.nref);
            alt = alt.wrapping_add(site.nalt);
        }
    }
    if depths.is_empty() {
        return Ok([0.; 5]);
    }
    let mean = sum(&depths) / depths.len() as f64;
    let scaled: Vec<_> = depths
        .iter()
        .zip(fractions)
        .filter(|&(&d, _)| d > mean / 2. && d < 3. * mean / 2.)
        .map(|(&d, f)| 2. * (f - 0.5) * d.sqrt())
        .collect();
    let stddev = |values: &[f64]| {
        let avg = sum(values) / values.len() as f64;
        (sum(&values.iter().map(|v| (v - avg).powi(2)).collect::<Vec<_>>()) / values.len() as f64)
            .sqrt()
    };
    let sd = stddev(&depths);
    let ratio = if reference == 0 {
        0.
    } else {
        f64::from(alt) / f64::from(reference)
    };
    Ok([mean, sd, sd / mean.sqrt(), stddev(&scaled), ratio])
}

/// Match the chunk layout selected by the pinned h5py for compressed matrices.
/// Empty axes have a nominal length of 1024 when estimating the block size.
pub(super) fn matrix_chunk<T>(rows: usize, cols: usize) -> (usize, usize) {
    let mut shape = [rows, cols].map(|n| if n == 0 { 1024 } else { n });
    let bytes = |[r, c]: [usize; 2]| r as f64 * c as f64 * size_of::<T>() as f64;
    let limit = 1024.0 * 1024.0;
    let target = (16384.0 * (bytes(shape) / limit).log10().exp2()).clamp(8192.0, limit);
    let mut axis = 0;
    while bytes(shape) >= (1.5 * target).min(limit) {
        shape[axis] = shape[axis].div_ceil(2);
        axis ^= 1;
    }
    (shape[0], shape[1])
}

#[cfg(test)]
mod tests {
    use super::matrix_chunk;
    #[test]
    fn h5py_compressed_matrices() {
        assert_eq!(matrix_chunk::<f64>(125, 101), (32, 26));
        assert_eq!(matrix_chunk::<f32>(200, 100), (50, 50));
        assert_eq!(matrix_chunk::<f32>(200, 31), (100, 16));
        assert_eq!(matrix_chunk::<f32>(2, 0), (2, 1024));
        assert_eq!(matrix_chunk::<f64>(1000, 101), (125, 13));
    }
}
