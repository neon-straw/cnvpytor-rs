//! RD counting, alignment import, raw window aggregation, and HDF5 exchange.

pub mod alignment;
pub mod bam;
mod calling;
mod cram;
pub mod gc;
pub mod genome;
pub mod mask;
mod mosaic;
mod numpy_exp;
mod numpy_power;
mod partition;
pub mod qc;
pub mod rd;
mod special;
pub mod stats;
pub mod store;
pub mod windows;

use std::fmt;

/// Errors for invalid input, format violations, numeric overflow, and I/O.
#[derive(Debug)]
pub enum Error {
    /// Caller-supplied alignment or contig parameters are not usable.
    InvalidInput(String),
    /// A P0 input stop after zero or more complete SNP batches.
    SnpInput(String),
    /// P0 reports a missing VCF and returns status zero.
    SnpMissingFile,
    /// On-disk or protocol shape does not match the pinned Python reference.
    Format(String),
    /// Viewer.qc expects exactly two entries in the stored RD level vector.
    LevelLength(usize),
    /// Empty reductions and absent normal levels in the region viewer.
    Genotype(store::genotype::Failure),
    /// RD counter would exceed `u32::MAX`, midpoint arithmetic overflows, or allocation fails.
    Overflow,
    /// BAM sidecar index (`.bai`) is absent next to the alignment file.
    MissingIndex,
    /// BGZF stream ends before the EOF marker (truncated BAM).
    TruncatedBam,
    /// Alignments are not sorted by coordinate as required for indexed import.
    UnsortedBam,
    /// Underlying filesystem or HDF5 I/O failure.
    Io(std::io::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SnpInput(message) => f.write_str(message),
            Self::SnpMissingFile => f.write_str("Missing VCF"),
            Self::InvalidInput(msg) => write!(f, "invalid input: {msg}"),
            Self::Format(msg) => write!(f, "format error: {msg}"),
            Self::LevelLength(n) if *n < 2 => write!(
                f,
                "ValueError: not enough values to unpack (expected 2, got {n})"
            ),
            Self::LevelLength(_) => {
                f.write_str("ValueError: too many values to unpack (expected 2)")
            }
            Self::Genotype(reason) => write!(f, "genotype error: {reason:?}"),
            Self::Overflow => f.write_str("numeric overflow"),
            Self::MissingIndex => f.write_str("bam index is missing"),
            Self::TruncatedBam => f.write_str("truncated bam"),
            Self::UnsortedBam => f.write_str("bam not sorted by coordinate"),
            Self::Io(err) => write!(f, "io error: {err}"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(err) => Some(err),
            _ => None,
        }
    }
}

pub type Result<T> = std::result::Result<T, Error>;

#[cfg(test)]
#[path = "../../../tests/support.rs"]
mod test_support;
