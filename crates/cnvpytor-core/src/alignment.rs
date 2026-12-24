//! Local indexed alignment inputs. Only CRAM needs a reference for decoding.
use crate::{Result, bam, cram};
use std::path::Path;

#[derive(Clone, Copy, Debug)]
pub enum Input<'a> {
    Bam(&'a Path),
    Cram {
        path: &'a Path,
        reference: Option<&'a Path>,
    },
}

impl<'a> Input<'a> {
    pub fn new(path: &'a Path, reference: Option<&'a Path>) -> Self {
        if path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("cram"))
        {
            Self::Cram { path, reference }
        } else {
            Self::Bam(path)
        }
    }

    pub fn path(self) -> &'a Path {
        match self {
            Self::Bam(path) | Self::Cram { path, .. } => path,
        }
    }

    pub fn inspect(self) -> Result<bam::Header> {
        match self {
            Self::Bam(path) => bam::inspect(path),
            Self::Cram { path, reference } => cram::inspect(path, reference),
        }
    }

    /// Preserve BAM's delayed index lookup for updates and SNP queries.
    pub(crate) fn inspect_header(self) -> Result<bam::Header> {
        match self {
            Self::Bam(path) => bam::inspect_header(path),
            Self::Cram { .. } => self.inspect(),
        }
    }
}
