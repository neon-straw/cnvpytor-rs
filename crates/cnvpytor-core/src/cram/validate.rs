//! CRAM container-level checks before indexed decode.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use crate::{Error, Result};

/// Spec §9 EOF container bytes (same as `noodles-cram` writer).
const EOF_CONTAINER: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

pub(super) const EOF_LEN: u64 = EOF_CONTAINER.len() as u64;

fn truncated() -> Error {
    Error::Format("truncated CRAM or invalid EOF container".into())
}

/// Require the CRAM EOF container at the tail of the file (truncation guard).
pub(crate) fn require_cram_eof(path: &Path) -> Result<()> {
    let mut file = File::open(path).map_err(Error::Io)?;
    let len = file.metadata().map_err(Error::Io)?.len();
    if len < EOF_CONTAINER.len() as u64 {
        return Err(truncated());
    }
    file.seek(SeekFrom::End(-(EOF_CONTAINER.len() as i64)))
        .map_err(Error::Io)?;
    let mut tail = [0u8; 38];
    file.read_exact(&mut tail).map_err(|err| {
        if err.kind() == std::io::ErrorKind::UnexpectedEof {
            truncated()
        } else {
            Error::Io(err)
        }
    })?;
    if tail != EOF_CONTAINER {
        return Err(truncated());
    }
    Ok(())
}
