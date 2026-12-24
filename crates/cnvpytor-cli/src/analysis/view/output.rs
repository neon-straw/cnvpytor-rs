//! Staged, atomic viewer exports (TSV / VCF / XLSX).

use std::{
    fs::{self, OpenOptions},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    time::{SystemTime, UNIX_EPOCH},
};

use cnvpytor_core::{Error, Result};

use std::os::unix::fs::{DirBuilderExt, MetadataExt};

fn path_aliases_root(dest: &Path, root: &Path) -> io::Result<bool> {
    let target = match fs::metadata(dest) {
        Ok(meta) => meta,
        Err(err) if err.kind() == io::ErrorKind::NotFound => return Ok(false),
        Err(err) => return Err(err),
    };
    let source = fs::metadata(root)?;
    Ok(target.dev() == source.dev() && target.ino() == source.ino())
}

/// Reject symlink outputs and destinations that alias an input `.pytor` root.
pub(super) fn ensure_safe_output(dest: &Path, input_roots: &[PathBuf]) -> Result<()> {
    if dest.as_os_str().is_empty() {
        return Err(open_error(dest));
    }
    if dest.is_symlink() {
        return Err(open_error(dest));
    }
    for root in input_roots {
        if path_aliases_root(dest, root).map_err(Error::Io)? {
            return Err(open_error(dest));
        }
    }
    Ok(())
}

fn open_error(path: &Path) -> Error {
    Error::SnpInput(format!("Problem opening file '{}'!", path.display()))
}

struct StageDir {
    path: PathBuf,
}

impl StageDir {
    fn beside(destination: &Path) -> Result<Self> {
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_err(|_| Error::Io(io::Error::other("system clock before UNIX epoch")))?
            .as_nanos();
        let pid = std::process::id();
        let path = parent.join(format!(".cnvpytor-view-{pid}-{nanos}"));
        fs::DirBuilder::new()
            .mode(0o700)
            .create(&path)
            .map_err(Error::Io)?;
        Ok(Self { path })
    }
}

impl Drop for StageDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir(&self.path);
    }
}

/// Private staging directory beside `dest` with a `create_new` output file inside.
pub(super) struct StagedOutput {
    _stage: StageDir,
    staged_path: PathBuf,
    dest: PathBuf,
}

impl StagedOutput {
    pub(super) fn begin(dest: &Path, input_roots: &[PathBuf]) -> Result<Self> {
        ensure_safe_output(dest, input_roots)?;
        let stage = StageDir::beside(dest)?;
        let file_name = dest
            .file_name()
            .filter(|n| !n.is_empty())
            .ok_or_else(|| open_error(dest))?;
        let staged_path = stage.path.join(file_name);
        Ok(Self {
            _stage: stage,
            staged_path,
            dest: dest.to_path_buf(),
        })
    }

    pub(super) fn staged_path(&self) -> &Path {
        &self.staged_path
    }

    pub(super) fn commit(self) -> Result<()> {
        fs::rename(&self.staged_path, &self.dest).map_err(|_| open_error(&self.dest))?;
        Ok(())
    }
}

impl Drop for StagedOutput {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.staged_path);
    }
}

/// Write UTF-8 lines to `dest` without truncating the previous file until the write succeeds.
pub(super) fn write_lines(
    dest: &Path,
    input_roots: &[PathBuf],
    lines: impl Iterator<Item = String>,
) -> Result<()> {
    let staged = StagedOutput::begin(dest, input_roots)?;
    let path = staged.staged_path().to_path_buf();
    {
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
            .map_err(|_| open_error(dest))?;
        let mut out = BufWriter::new(file);
        for line in lines {
            writeln!(out, "{line}").map_err(Error::Io)?;
        }
        out.flush().map_err(Error::Io)?;
    }
    staged.commit()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fresh_dir(name: &str) -> PathBuf {
        let id = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("view-{name}-{}-{id}", std::process::id()));
        fs::create_dir(&dir).expect("test dir");
        dir
    }

    #[test]
    fn failed_staged_write_preserves_existing_bytes() {
        let dir = fresh_dir("preserve-tsv");
        let dest = dir.join("calls.tsv");
        fs::write(&dest, b"ORIGINAL\nLINE\n").expect("seed");
        let input = dir.join("sample.pytor");
        fs::write(&input, b"stub").expect("input");

        let err = StagedOutput::begin(&dest, std::slice::from_ref(&input))
            .and_then(|staged| {
                fs::write(staged.staged_path(), b"PARTIAL").map_err(Error::Io)?;
                Err::<(), _>(Error::SnpInput("inject failure".into()))
            })
            .expect_err("write should fail");

        assert!(err.to_string().contains("inject failure"));
        let kept = fs::read(&dest).expect("dest still readable");
        assert_eq!(kept, b"ORIGINAL\nLINE\n");
    }

    #[test]
    fn successful_write_replaces_content() {
        let dir = fresh_dir("replace-tsv");
        let dest = dir.join("out.tsv");
        fs::write(&dest, b"OLD\n").expect("seed");
        let input = dir.join("a.pytor");
        fs::write(&input, b"x").expect("input");

        write_lines(&dest, &[input], ["NEW".to_string()].into_iter()).expect("write");
        let got = fs::read(&dest).expect("read");
        assert_eq!(got, b"NEW\n");
    }

    #[test]
    fn rejects_hardlink_to_input_root() {
        let dir = fresh_dir("hardlink");
        let input = dir.join("sample.pytor");
        fs::write(&input, b"data").expect("input");
        let dest = dir.join("out.tsv");
        fs::hard_link(&input, &dest).expect("hardlink");

        let err = ensure_safe_output(&dest, &[input]).expect_err("alias");
        assert!(err.to_string().contains("Problem opening file"));
        assert_eq!(fs::read(&dest).unwrap(), b"data");
    }

    #[test]
    fn rejects_symlink_output_path() {
        let dir = fresh_dir("symlink-out");
        let input = dir.join("sample.pytor");
        fs::write(&input, b"data").expect("input");
        let dest = dir.join("out.tsv");
        #[cfg(unix)]
        {
            use std::os::unix::fs::symlink;
            symlink(&input, &dest).expect("symlink");
        }
        #[cfg(not(unix))]
        return;

        ensure_safe_output(&dest, &[input]).expect_err("symlink dest");
    }

    #[test]
    fn never_publishes_on_create_new_collision_in_stage() {
        let dir = fresh_dir("stage-collision");
        let dest = dir.join("out.tsv");
        let input = dir.join("in.pytor");
        fs::write(&input, b"i").expect("input");
        fs::write(&dest, b"KEEP\n").expect("seed");

        let first = StagedOutput::begin(&dest, std::slice::from_ref(&input)).expect("stage");
        fs::write(first.staged_path(), b"STAGED").expect("partial");
        drop(first);

        write_lines(&dest, &[input], ["OK".to_string()].into_iter()).expect("retry");
        assert_eq!(fs::read(&dest).unwrap(), b"OK\n");
    }
}
