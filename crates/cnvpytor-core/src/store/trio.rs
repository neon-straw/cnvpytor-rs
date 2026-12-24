//! Trio SNP phasing (`cnvpytor.trio.Trio.trio_phase`).
//!
//! Each committed chromosome uses a staging publish so earlier chromosomes stay
//! on disk if a later read or write fails.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use hdf5::File;

use crate::{Error, Result};

use super::sites;
use super::snp::Site;

type SiteKey = (u32, u8, u8);

/// Pinned `Exception("Trio object requires 3 filenames")` and IO exits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhaseStop {
    BadArity,
    IoLogged,
    Failed,
}

fn site_key(site: &Site) -> SiteKey {
    (site.pos, site.reference, site.alternate)
}

fn original_gt_mod4(sites: &[Site]) -> HashMap<SiteKey, u8> {
    let mut map = HashMap::new();
    for site in sites {
        map.insert(site_key(site), site.gt % 4);
    }
    map
}

fn phase_child(
    resgt: u8,
    father: &HashMap<SiteKey, u8>,
    mother: &HashMap<SiteKey, u8>,
    key: SiteKey,
) -> u8 {
    if resgt == 0 || resgt == 3 {
        return resgt + 4;
    }
    let fa = father.get(&key).copied();
    let mo = mother.get(&key).copied();
    if let (Some(f), Some(m)) = (fa, mo)
        && f != 0
        && m != 0
    {
        if f == 3 && (m == 1 || m == 2) {
            return 5;
        }
        if m == 3 && (f == 1 || f == 2) {
            return 6;
        }
        return resgt;
    }
    if fa.is_some_and(|f| f != 0) {
        return 5;
    }
    if mo.is_some_and(|m| m != 0) {
        return 6;
    }
    resgt
}

fn phase_parent1(
    resgt: u8,
    child: &HashMap<SiteKey, u8>,
    mother: &HashMap<SiteKey, u8>,
    key: SiteKey,
) -> u8 {
    if resgt == 0 || resgt == 3 {
        return resgt + 4;
    }
    let ch = child.get(&key).copied();
    let mo = mother.get(&key).copied();
    if ch.is_some_and(|c| c != 0) && mo.is_none_or(|m| m == 0) {
        return 5;
    }
    if ch == Some(3) {
        return 5;
    }
    if ch.is_none_or(|c| c == 0) {
        return 6;
    }
    resgt
}

fn phase_parent2(
    resgt: u8,
    child: &HashMap<SiteKey, u8>,
    father: &HashMap<SiteKey, u8>,
    key: SiteKey,
) -> u8 {
    if resgt == 0 || resgt == 3 {
        return resgt + 4;
    }
    let ch = child.get(&key).copied();
    let fa = father.get(&key).copied();
    if ch.is_some_and(|c| c != 0) && fa.is_none_or(|f| f == 0) {
        return 6;
    }
    if ch == Some(3) {
        return 6;
    }
    if ch.is_none_or(|c| c == 0) {
        return 5;
    }
    resgt
}

fn phase_sites(child: &mut [Site], first: &mut [Site], second: &mut [Site], parents: bool) {
    let child_map = original_gt_mod4(child);
    let father_map = original_gt_mod4(first);
    let mother_map = original_gt_mod4(second);

    for site in child.iter_mut() {
        let key = site_key(site);
        let ch = child_map[&key];
        site.gt = phase_child(ch, &father_map, &mother_map, key);
    }

    if !parents {
        return;
    }

    for site in first.iter_mut() {
        let key = site_key(site);
        let fa = father_map[&key];
        site.gt = phase_parent1(fa, &child_map, &mother_map, key);
    }

    for site in second.iter_mut() {
        let key = site_key(site);
        let mo = mother_map[&key];
        site.gt = phase_parent2(mo, &child_map, &father_map, key);
    }
}

fn log_io_open(log: fn(&str, &str, &str), path: &Path) {
    log(
        "io",
        "ERROR",
        &format!("Unable to open file {}!", path.display()),
    );
}

fn log_io_create(log: fn(&str, &str, &str), path: &Path) {
    log(
        "io",
        "ERROR",
        &format!("Unable to create file {}!", path.display()),
    );
}

fn parent_dir_missing(path: &Path) -> bool {
    path.parent()
        .is_some_and(|parent| !parent.as_os_str().is_empty() && !parent.exists())
}

fn create_trio_file(log: fn(&str, &str, &str), path: &Path) -> Result<bool> {
    if parent_dir_missing(path) {
        log_io_create(log, path);
        return Ok(false);
    }
    if super::write_creation_meta_new(path).is_err() {
        log_io_create(log, path);
        return Ok(false);
    }
    Ok(true)
}

/// P0 `IO(..., ro=False)` opens existing files `r+` and creates missing roots when allowed.
fn open_writable(log: fn(&str, &str, &str), path: &Path) -> Result<bool> {
    if path.is_file() {
        return match File::open_rw(path).map_err(super::map_h5) {
            Ok(file) => {
                file.close().map_err(super::map_h5)?;
                Ok(true)
            }
            Err(_) => {
                log_io_open(log, path);
                Ok(false)
            }
        };
    }
    if path.exists() {
        log_io_open(log, path);
        return Ok(false);
    }
    create_trio_file(log, path)
}

fn snp_chromosomes(path: &Path) -> Result<Vec<String>> {
    let file = File::open(path).map_err(super::map_h5)?;
    sites::chromosomes(&file)
}

fn read_sites(path: &Path, chrom: &str, callset: Option<&str>) -> Result<Vec<Site>> {
    let file = File::open(path).map_err(super::map_h5)?;
    sites::read(&file, chrom, callset)
}

fn log_saving(log_fn: fn(&str, &str, &str), callset: Option<&str>, chrom: &str, count: usize) {
    match callset {
        None => log_fn(
            "io",
            "INFO",
            &format!("Updating SNP data for chromosome '{chrom}'. Number of variants: {count}."),
        ),
        Some(name) => log_fn(
            "io",
            "INFO",
            &format!(
                "Updating somatic '{name}' SNV data for chromosome '{chrom}'. Number of variants: {count}."
            ),
        ),
    }
}

fn write_phased(
    path: &Path,
    chrom: &str,
    sites: &[Site],
    callset: Option<&str>,
    log_fn: fn(&str, &str, &str),
) -> Result<()> {
    super::publish_staging_update(path, |file, _| {
        log_saving(log_fn, callset, chrom, sites.len());
        sites::write(file, chrom, sites, callset, None, None)?;
        Ok(())
    })
}

fn map_read_error(err: Error) -> Error {
    match err {
        Error::Format(_) => Error::SnpInput("IndexError: list index out of range".into()),
        other => other,
    }
}

/// Phase SNP genotypes in child, parent1, and parent2 files.
///
/// Pinned `Trio.trio_phase`; `callset` and chromosome filters are accepted for
/// API symmetry but `__main__.py` passes only `parents`.
pub fn trio_phase(
    paths: &[PathBuf],
    parents: bool,
    callset: Option<&str>,
    log: fn(&str, &str, &str),
) -> std::result::Result<(), PhaseStop> {
    if paths.len() != 3 {
        return Err(PhaseStop::BadArity);
    }
    for path in paths {
        match open_writable(log, path) {
            Ok(true) => {}
            Ok(false) => return Err(PhaseStop::IoLogged),
            Err(err) => {
                emit_failure(err);
                return Err(PhaseStop::Failed);
            }
        }
    }
    let [child, father, mother] = [paths[0].as_path(), paths[1].as_path(), paths[2].as_path()];
    let child_chroms = match snp_chromosomes(child) {
        Ok(v) => v,
        Err(e) => {
            emit_failure(e);
            return Err(PhaseStop::Failed);
        }
    };
    let father_set: std::collections::HashSet<_> = match snp_chromosomes(father) {
        Ok(v) => v.into_iter().collect(),
        Err(e) => {
            emit_failure(e);
            return Err(PhaseStop::Failed);
        }
    };
    let mother_set: std::collections::HashSet<_> = match snp_chromosomes(mother) {
        Ok(v) => v.into_iter().collect(),
        Err(e) => {
            emit_failure(e);
            return Err(PhaseStop::Failed);
        }
    };

    for chrom in child_chroms {
        if !father_set.contains(&chrom) || !mother_set.contains(&chrom) {
            log(
                "trio",
                "INFO",
                &format!("Chromosome '{chrom}' not present in parents data."),
            );
            continue;
        }
        log(
            "trio",
            "INFO",
            &format!("Phasing SNP data for chromosome '{chrom}'."),
        );
        let (mut child_sites, mut father_sites, mut mother_sites) = match (
            read_sites(child, &chrom, callset),
            read_sites(father, &chrom, callset),
            read_sites(mother, &chrom, callset),
        ) {
            (Ok(c), Ok(f), Ok(m)) => (c, f, m),
            (Err(e), _, _) | (_, Err(e), _) | (_, _, Err(e)) => {
                emit_failure(map_read_error(e));
                return Err(PhaseStop::Failed);
            }
        };

        log(
            "trio",
            "INFO",
            &format!("Phasing SNP data for child '{chrom}'."),
        );
        phase_sites(
            &mut child_sites,
            &mut father_sites,
            &mut mother_sites,
            parents,
        );
        log(
            "trio",
            "INFO",
            &format!("Writing phased SNP data for child '{chrom}'."),
        );
        if let Err(e) = write_phased(child, &chrom, &child_sites, callset, log) {
            emit_failure(e);
            return Err(PhaseStop::Failed);
        }

        if parents {
            log(
                "trio",
                "INFO",
                &format!("Phasing SNP data for parent 1 '{chrom}'."),
            );
            log(
                "trio",
                "INFO",
                &format!("Writing phased SNP data for parent 1 '{chrom}'."),
            );
            if let Err(e) = write_phased(father, &chrom, &father_sites, callset, log) {
                emit_failure(e);
                return Err(PhaseStop::Failed);
            }
            log(
                "trio",
                "INFO",
                &format!("Phasing SNP data for parent 2 '{chrom}'."),
            );
            log(
                "trio",
                "INFO",
                &format!("Writing phased SNP data for parent 2 '{chrom}'."),
            );
            if let Err(e) = write_phased(mother, &chrom, &mother_sites, callset, log) {
                emit_failure(e);
                return Err(PhaseStop::Failed);
            }
        }
    }
    Ok(())
}

fn emit_failure(err: Error) {
    eprintln!("{err}");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::store::sites;
    use hdf5::File;
    use std::path::PathBuf;

    fn test_tmp() -> PathBuf {
        std::env::temp_dir()
    }

    fn scratch(tag: &str) -> PathBuf {
        test_tmp().join(format!("cnvpytor-trio-{tag}-{}.pytor", std::process::id()))
    }

    fn remove_scratch(paths: &[PathBuf]) {
        for path in paths {
            let _ = std::fs::remove_file(path);
        }
    }

    fn site(pos: u32, reference: u8, alternate: u8, gt: u8) -> Site {
        Site {
            pos,
            reference,
            alternate,
            nref: 10,
            nalt: 5,
            gt,
            flag: 0,
            qual: 50,
        }
    }

    fn write_chr(path: &Path, chrom: &str, sites_list: &[Site]) {
        let _ = std::fs::remove_file(path);
        super::super::write_creation_meta_new(path).expect("create");
        let file = File::open_rw(path).expect("rw");
        sites::write(&file, chrom, sites_list, None, Some(5000), None).expect("write");
        file.close().expect("close");
    }

    #[test]
    fn homozygous_and_duplicate_keys_match_p0_maps() {
        let mut child = vec![
            site(100, b'A', b'G', 1),
            site(100, b'A', b'G', 2),
            site(200, b'C', b'T', 0),
        ];
        let mut father = vec![site(100, b'A', b'G', 3), site(200, b'C', b'T', 0)];
        let mut mother = vec![site(100, b'A', b'G', 0), site(200, b'C', b'T', 3)];
        phase_sites(&mut child, &mut father, &mut mother, true);
        assert_eq!(child[0].gt, child[1].gt);
        // P0 assigns 5 when only parent 1 carries the alternate allele.
        assert_eq!(child[0].gt, 5);
        assert_eq!(child[2].gt, 4);
        assert_eq!(father[0].gt, 7);
        assert_eq!(mother[1].gt, 7);
    }

    #[test]
    fn bad_arity() {
        assert!(matches!(
            trio_phase(&[], false, None, |_, _, _| {}),
            Err(PhaseStop::BadArity)
        ));
    }

    #[test]
    fn missing_parent_chromosome_left_untouched() {
        let child_path = scratch("child");
        let p1_path = scratch("p1");
        let p2_path = scratch("p2");
        let paths = [child_path.clone(), p1_path.clone(), p2_path.clone()];
        write_chr(&child_path, "chrOnlyChild", &[site(1, b'A', b'G', 1)]);
        write_chr(&p1_path, "chr2", &[site(1, b'A', b'G', 1)]);
        write_chr(&p2_path, "chr2", &[site(1, b'A', b'G', 1)]);
        trio_phase(&paths, false, None, |_, _, _| {}).expect("arity");
        let file = File::open(&child_path).expect("open");
        let back = sites::read(&file, "chrOnlyChild", None).expect("read");
        assert_eq!(back[0].gt, 1);
        remove_scratch(&paths);
    }

    #[test]
    fn end_to_end_chr2_phase_child_only() {
        let child_path = scratch("child2");
        let p1_path = scratch("p1b");
        let p2_path = scratch("p2b");
        let paths = [child_path.clone(), p1_path.clone(), p2_path.clone()];
        write_chr(
            &child_path,
            "chr2",
            &[site(2, b'T', b'G', 1), site(101, b'A', b'C', 2)],
        );
        write_chr(
            &p1_path,
            "chr2",
            &[site(2, b'T', b'G', 0), site(101, b'A', b'C', 3)],
        );
        write_chr(
            &p2_path,
            "chr2",
            &[site(2, b'T', b'G', 3), site(101, b'A', b'C', 0)],
        );
        trio_phase(&paths, false, None, |_, _, _| {}).expect("run");
        let file = File::open(&child_path).expect("open");
        let back = sites::read(&file, "chr2", None).expect("read");
        assert_eq!(back[0].gt, 6);
        assert_eq!(back[1].gt, 5);
        remove_scratch(&paths);
    }
}
