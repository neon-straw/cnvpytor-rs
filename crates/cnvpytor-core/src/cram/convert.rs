//! Convert decoded SAM records into `noodles_bam::Record` without persisting BAM.

use noodles_bam::{self as bam, Record};
use noodles_sam::{self as sam, alignment::RecordBuf, alignment::io::Write as SamWrite};

use crate::{Error, Result};

/// Encode one alignment buffer as a BAM record in memory for RD / pileup callers.
pub(crate) fn encode_bam_record(
    header: &sam::Header,
    record_buf: &RecordBuf,
    out: &mut Record,
) -> Result<()> {
    let mut block = Vec::new();
    {
        let mut writer = bam::io::Writer::from(&mut block);
        writer
            .write_alignment_record(header, record_buf)
            .map_err(Error::Io)?;
    }
    let mut reader = bam::io::Reader::from(block.as_slice());
    let nbytes = reader.read_record(out).map_err(Error::Io)?;
    if nbytes == 0 {
        return Err(Error::Format("failed to materialize BAM record".into()));
    }
    Ok(())
}
