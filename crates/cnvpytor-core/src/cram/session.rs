//! Local references only. Never follow UR tags, network or cache settings.
use super::validate;
use crate::{Error, Result};
use noodles_cram::{self as cram, crai};
use noodles_fasta::{self as fasta, repository::Adapter};
use noodles_sam as sam;
use std::{fs::File, io, path::Path};

pub(super) struct Session {
    pub header: sam::Header,
    pub index: crai::Index,
    pub reader: cram::io::Reader<File>,
}

impl Session {
    pub fn open(path: &Path, reference: Option<&Path>) -> Result<Self> {
        validate::require_cram_eof(path)?;
        let mut reader = cram::io::Reader::new(File::open(path).map_err(Error::Io)?);
        let version = reader.read_file_definition().map_err(Error::Io)?.version();
        if version.major() != 3 || version.minor() > 1 {
            return Err(Error::Format(format!(
                "unsupported CRAM version {}.{}",
                version.major(),
                version.minor()
            )));
        }
        let header = reader.read_file_header().map_err(Error::Io)?;
        crate::bam::ensure_coordinate_sorted(&header)
            .map_err(|_| Error::Format("CRAM is not sorted by coordinate".into()))?;
        let mut index = cram::fs::read_associated_index(path)
            .or_else(|err| {
                if err.kind() == io::ErrorKind::NotFound {
                    crai::fs::read(path.with_extension("crai"))
                } else {
                    Err(err)
                }
            })
            .map_err(|err| {
                Error::Format(format!("cannot read CRAI for {}: {err}", path.display()))
            })?;
        let first = reader.position().map_err(Error::Io)?;
        let end = reader
            .get_ref()
            .metadata()
            .map_err(Error::Io)?
            .len()
            .checked_sub(validate::EOF_LEN)
            .filter(|&end| first <= end)
            .ok_or_else(|| Error::Format("invalid CRAM data bounds".into()))?;
        let mut seen = std::collections::HashSet::new();
        if index.is_empty() && first < end {
            return Err(Error::Format("empty CRAI for nonempty CRAM".into()));
        }
        for row in &index {
            if let Some(id) = row.reference_sequence_id() {
                let (_, sq) = header
                    .reference_sequences()
                    .get_index(id)
                    .ok_or_else(|| Error::Format("unknown CRAI reference".into()))?;
                if let Some(start) = row.alignment_start()
                    && (start.get() - 1)
                        .checked_add(row.alignment_span())
                        .is_none_or(|end| end > sq.length().get())
                {
                    return Err(Error::Format("CRAI interval exceeds contig length".into()));
                }
            }
            if row.offset() < first
                || row.slice_length() == 0
                || row
                    .offset()
                    .checked_add(row.landmark())
                    .and_then(|p| p.checked_add(row.slice_length()))
                    .is_none_or(|p| p > end)
            {
                return Err(Error::Format("CRAI does not match CRAM".into()));
            }
        }
        // Only whole-contig queries may use this reduced index. Each query
        // decodes all slices in a container, even if it overlaps multiple rows.
        index.retain(|row| seen.insert((row.reference_sequence_id(), row.offset())));
        let lengths = header
            .reference_sequences()
            .iter()
            .map(|(name, sq)| (name.to_vec(), sq.length().get()))
            .collect();
        let adapter = LocalReference {
            path: reference.map(Path::to_owned),
            lengths,
        };
        // Retain the first data offset. Indexed reads seek to each container.
        let reader = cram::io::reader::Builder::default()
            .set_reference_sequence_repository(fasta::Repository::new(adapter))
            .build_from_reader(reader.into_inner());
        Ok(Self {
            header,
            index,
            reader,
        })
    }
}

// Returning None for an absent reference would panic inside the slice decoder.
struct LocalReference {
    path: Option<std::path::PathBuf>,
    lengths: std::collections::HashMap<Vec<u8>, usize>,
}

impl Adapter for LocalReference {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        Some(self.read(name))
    }
}

impl LocalReference {
    fn read(&self, name: &[u8]) -> io::Result<fasta::Record> {
        let path = self.path.as_ref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "CRAM requires a local reference FASTA (-T)",
            )
        })?;
        let mut reader = fasta::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .or_else(|err| {
                if err.kind() == io::ErrorKind::NotFound {
                    fasta::io::indexed_reader::Builder::default()
                        .set_index(fasta::fs::index(path)?)
                        .build_from_path(path)
                } else {
                    Err(err)
                }
            })?;
        let record = reader.query(&noodles_core::Region::new(name, ..))?;
        let bases = record.sequence().as_ref();
        // The decoder slices by alignment coordinates before verifying checksums.
        if self.lengths.get(name) != Some(&bases.len()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTA length mismatch for {}",
                    String::from_utf8_lossy(name)
                ),
            ));
        }
        if bases.iter().any(u8::is_ascii_lowercase) {
            Ok(fasta::Record::new(
                record.definition().clone(),
                bases.to_ascii_uppercase().into(),
            ))
        } else {
            Ok(record)
        }
    }
}
