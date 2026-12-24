//! Decode only the requested contigs of a local, indexed CRAM.
mod convert;
mod session;
mod validate;

use crate::{Error, Result, bam};
use noodles_bam::Record;
use noodles_core::Region;
use noodles_sam as sam;
use session::Session;
use std::path::Path;

pub(crate) fn inspect(path: &Path, reference: Option<&Path>) -> Result<bam::Header> {
    let session = Session::open(path, reference)?;
    bam::header_from_sam(&session.header)
}

pub(crate) fn visit(
    path: &Path,
    reference: Option<&Path>,
    contig: &str,
    mut consume: impl FnMut(&sam::Header, &Record) -> Result<()>,
) -> Result<()> {
    let mut session = Session::open(path, reference)?;
    let region = Region::new(contig, ..);
    let mut query = session
        .reader
        .query(&session.header, &session.index, &region)
        .map_err(Error::Io)?;
    let mut buf = sam::alignment::RecordBuf::default();
    let mut scratch = Record::default();
    let mut last = None;
    // A damaged slice can disagree with a valid CRAI. Contain unwinding
    // inside the third-party decoder and discard its state on any failure.
    loop {
        let n = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            query.read_record_buf(&mut buf)
        }))
        .map_err(|_| Error::Format("invalid CRAM slice".into()))?
        .map_err(Error::Io)?;
        if n == 0 {
            break;
        }
        if buf.flags().is_unmapped() {
            continue;
        }
        let start = buf
            .alignment_start()
            .ok_or_else(|| Error::Format("CRAM record without position".into()))?;
        if last.is_some_and(|prev| start < prev) {
            return Err(Error::Format("CRAM records are out of order".into()));
        }
        last = Some(start);
        convert::encode_bam_record(&session.header, &buf, &mut scratch)?;
        consume(&session.header, &scratch)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/cram")
            .join(name)
    }

    #[test]
    fn indexed_cram_modes_preserve_depth_records() {
        let reference = fixture("ref.fa");
        for version in ["3.0", "3.1"] {
            for mode in ["external", "embed_ref", "no_ref"] {
                let file = fixture(&format!("{mode}-{version}.cram"));
                let fasta = (mode == "external").then_some(reference.as_path());
                assert_eq!(
                    inspect(&file, fasta).unwrap(),
                    [("1".into(), 30050), ("2".into(), 15050)]
                );
                let mut count = 0;
                visit(&file, fasta, "1", |_, _| {
                    count += 1;
                    Ok(())
                })
                .unwrap();
                assert_eq!(count, 16);
            }
        }
    }

    #[test]
    fn external_requires_matching_reference() {
        let file = fixture("external-3.0.cram");
        for fasta in [None, Some(fixture("wrong.fa")), Some(fixture("short.fa"))] {
            assert!(visit(&file, fasta.as_deref(), "1", |_, _| Ok(())).is_err());
        }
    }

    #[test]
    fn multiple_slices_per_container_are_not_double_counted() {
        let reference = fixture("ref.fa");
        for (name, fasta) in [("multi", Some(reference.as_path())), ("singleref", None)] {
            let path = fixture(&format!("{name}.cram"));
            let rows = noodles_cram::crai::fs::read(fixture(&format!("{name}.cram.crai"))).unwrap();
            assert_eq!(rows.len(), 5);
            assert_eq!(rows[0].offset(), rows[3].offset());
            for (contig, expected) in [("1", 16), ("2", 1)] {
                let mut count = 0;
                visit(&path, fasta, contig, |_, _| {
                    count += 1;
                    Ok(())
                })
                .unwrap();
                assert_eq!(count, expected);
            }
        }
    }

    #[test]
    fn invalid_input_fails_before_decode() {
        for (file, diagnostic) in [
            ("missing.cram", "CRAI"),
            ("invalid.cram", "CRAI"),
            ("truncated.cram", "truncated CRAM"),
            ("unsupported.cram", "unsupported CRAM version"),
            ("unsorted.cram", "not sorted"),
        ] {
            let err = inspect(&fixture(file), None).unwrap_err();
            assert!(err.to_string().contains(diagnostic), "{file}: {err}");
        }
    }
}
