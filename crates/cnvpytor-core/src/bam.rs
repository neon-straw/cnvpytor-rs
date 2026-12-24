//! Indexed BAM import: header inspection, coordinate validation, per-contig RD.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::Path;
use std::str::FromStr;
use std::sync::mpsc;
use std::thread;

use noodles_bam::{self as bam, Record};
use noodles_core::Region;
use noodles_sam::{
    self as sam,
    alignment::{io::Write as SamAlignmentWrite, record::Cigar},
    header::record::value::map::header::{sort_order::COORDINATE, tag::SORT_ORDER},
};

use crate::alignment::Input;
use crate::rd::{Alignment, Counts, HIST_REF_LEN_MAX, HIST_TLEN_MAX, Histogram};
use crate::{Error, Result};

const EOF_MARKER: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

/// Pinned stderr line after each out-of-bound SAM record warning.
const OUT_OF_BOUND_IGNORE: &str = "Out of bound! Ignoring...";

/// Limit queued SAM strings per contig, independent of the number of warnings.
const OOB_CHANNEL_CAPACITY: usize = 2;

/// Reference-sequence names and lengths from a BAM header (`SQ` records).
pub type Header = Vec<(String, u64)>;

/// RD vectors and histogram for one reference sequence.
#[derive(Clone, Debug)]
pub struct ChromosomeRd {
    pub counts: Counts,
    pub hist: Histogram,
}

/// Prepared BAM header and BAI index (coordinate sort validated when `@HD` carries `SO`).
struct Session {
    header: sam::Header,
    index: bam::Index,
}

/// Emit reference warnings in pinned order (stderr).
pub fn warn(message: &str) {
    eprintln!("{message}");
}

/// Events raised while reading alignment records (stderr ordering contract).
pub enum ReadEvent<'a> {
    ContigBegin { name: &'a str, length: u64 },
    Warning { message: &'a str },
    ContigCounts { name: &'a str, counts: Counts },
}

/// Read `SQ` rows after BGZF integrity checks, without requiring a BAI sidecar.
pub(crate) fn inspect_header(bam_path: &Path) -> Result<Header> {
    header_from_sam(&read_header(bam_path)?)
}

/// Read `SQ` rows without scanning alignment records.
pub fn inspect(bam_path: &Path) -> Result<Header> {
    let session = open_session(bam_path)?;
    header_from_sam(&session.header)
}

/// Validate alignment keys `(reference_id, pos)` are coordinate-sorted.
pub fn validate_coordinate_sort(keys: &[(u32, i32)]) -> Result<()> {
    for pair in keys.windows(2) {
        if pair[0] > pair[1] {
            return Err(Error::UnsortedBam);
        }
    }
    Ok(())
}

/// Read one reference sequence by name (pinned `Bam.read_chromosome`).
pub fn read_contig(bam_path: &Path, contig: &str, _workers: usize) -> Result<Option<ChromosomeRd>> {
    let session = open_session(bam_path)?;
    let header = header_from_sam(&session.header)?;
    if !header.iter().any(|(name, _)| name == contig) {
        warn(&format!(
            "Can not find chromosome '{contig}' in file '{}'.",
            bam_path.display()
        ));
        return Ok(None);
    }
    let mut combined = fresh_histogram();
    let counts = process_contig_bam(
        bam_path,
        contig,
        header_contig_len(&header, contig)?,
        &session,
        &mut combined,
        |sam| {
            warn(&format!("Record: {sam}"));
            warn(OUT_OF_BOUND_IGNORE);
            Ok(())
        },
    )?;
    Ok(Some(ChromosomeRd {
        counts,
        hist: combined,
    }))
}

/// Import all reference sequences; `emit` is invoked in header order for each contig.
pub fn read<F>(bam_path: &Path, workers: usize, mut emit: F) -> Result<Histogram>
where
    F: FnMut(&str, Counts) -> Result<()>,
{
    read_with_observer(bam_path, workers, &mut |event| match event {
        ReadEvent::ContigCounts { name, counts } => emit(name, counts),
        ReadEvent::Warning { message } => {
            warn(message);
            Ok(())
        }
        ReadEvent::ContigBegin { .. } => Ok(()),
    })
}

/// Same as [`read`] with one observer for begin / warning / contig order.
pub fn read_with_observer(
    bam_path: &Path,
    workers: usize,
    on_event: &mut dyn FnMut(ReadEvent<'_>) -> Result<()>,
) -> Result<Histogram> {
    read_selected(Input::Bam(bam_path), workers, &[], on_event)
}

pub(crate) fn read_selected(
    input: Input<'_>,
    workers: usize,
    chroms: &[String],
    on_event: &mut dyn FnMut(ReadEvent<'_>) -> Result<()>,
) -> Result<Histogram> {
    match input {
        Input::Bam(path) => read_selected_bam(path, workers, chroms, on_event),
        Input::Cram { path, reference } => {
            read_selected_cram(path, reference, workers, chroms, on_event)
        }
    }
}

/// Indexed alignment session: BAM keeps a parsed header + BAI for fast queries.
#[derive(Clone, Copy)]
enum RdSession<'a> {
    Bam {
        path: &'a Path,
        session: &'a Session,
    },
    Cram {
        path: &'a Path,
        reference: Option<&'a Path>,
    },
}

fn read_selected_bam(
    bam_path: &Path,
    workers: usize,
    chroms: &[String],
    on_event: &mut dyn FnMut(ReadEvent<'_>) -> Result<()>,
) -> Result<Histogram> {
    let session = open_session(bam_path)?;
    let mut sq = header_from_sam(&session.header)?;
    sq.retain(|(name, _)| chroms.is_empty() || chroms.contains(name));
    read_selected_contigs(
        &sq,
        workers,
        on_event,
        RdSession::Bam {
            path: bam_path,
            session: &session,
        },
    )
}

fn read_selected_cram(
    cram_path: &Path,
    reference: Option<&Path>,
    workers: usize,
    chroms: &[String],
    on_event: &mut dyn FnMut(ReadEvent<'_>) -> Result<()>,
) -> Result<Histogram> {
    let mut sq = crate::cram::inspect(cram_path, reference)?;
    sq.retain(|(name, _)| chroms.is_empty() || chroms.contains(name));
    read_selected_contigs(
        &sq,
        workers,
        on_event,
        RdSession::Cram {
            path: cram_path,
            reference,
        },
    )
}

fn read_selected_contigs(
    sq: &Header,
    workers: usize,
    on_event: &mut dyn FnMut(ReadEvent<'_>) -> Result<()>,
    rd: RdSession<'_>,
) -> Result<Histogram> {
    let workers = workers.clamp(1, 8);
    let mut combined = fresh_histogram();

    if workers == 1 {
        for (name, length) in sq {
            on_event(ReadEvent::ContigBegin {
                name,
                length: *length,
            })?;
            let counts = process_contig_rd(rd, name, *length, &mut combined, |sam| {
                emit_oob_record(&sam, on_event)
            })?;
            on_event(ReadEvent::ContigCounts { name, counts })?;
        }
    } else {
        for batch in sq.chunks(workers) {
            thread::scope(|scope| -> Result<()> {
                let mut batch_workers = Vec::with_capacity(batch.len());
                for (name, length) in batch {
                    let (tx, rx) = mpsc::sync_channel(OOB_CHANNEL_CAPACITY);
                    let handle = scope.spawn(move || {
                        let mut local_hist = fresh_histogram();
                        let counts =
                            process_contig_rd(rd, name, *length, &mut local_hist, |sam| {
                                tx.send(sam).map_err(|_| {
                                    Error::InvalidInput("warning receiver closed".into())
                                })
                            })?;
                        Ok::<_, Error>((counts, local_hist))
                    });
                    batch_workers.push((name, rx, handle));
                }

                for (name, rx, handle) in batch_workers {
                    for sam in rx {
                        emit_oob_record(&sam, on_event)?;
                    }
                    let (counts, local_hist) = handle
                        .join()
                        .map_err(|_| Error::InvalidInput("worker panicked".into()))??;
                    merge_histogram(&mut combined, &local_hist);
                    on_event(ReadEvent::ContigCounts { name, counts })?;
                }
                Ok(())
            })?;
        }
    }
    Ok(combined)
}

fn process_contig_rd(
    rd: RdSession<'_>,
    contig: &str,
    length: u64,
    hist: &mut Histogram,
    on_oob_record: impl FnMut(String) -> Result<()>,
) -> Result<Counts> {
    match rd {
        RdSession::Bam { path, session } => {
            process_contig_bam(path, contig, length, session, hist, on_oob_record)
        }
        RdSession::Cram { path, reference } => {
            process_contig_cram(path, reference, contig, length, hist, on_oob_record)
        }
    }
}

fn fresh_histogram() -> Histogram {
    vec![0.0; HIST_REF_LEN_MAX * HIST_TLEN_MAX]
}

fn merge_histogram(dst: &mut Histogram, src: &Histogram) {
    for (d, s) in dst.iter_mut().zip(src.iter()) {
        *d += *s;
    }
}

fn emit_oob_record(sam: &str, on_event: &mut dyn FnMut(ReadEvent<'_>) -> Result<()>) -> Result<()> {
    let record = format!("Record: {sam}");
    on_event(ReadEvent::Warning { message: &record })?;
    on_event(ReadEvent::Warning {
        message: OUT_OF_BOUND_IGNORE,
    })
}

fn header_contig_len(header: &Header, contig: &str) -> Result<u64> {
    header
        .iter()
        .find(|(name, _)| name == contig)
        .map(|(_, len)| *len)
        .ok_or_else(|| Error::InvalidInput(format!("contig {contig} missing from header")))
}

pub(crate) fn header_from_sam(header: &sam::Header) -> Result<Header> {
    let mut out = Header::new();
    for (name, entry) in header.reference_sequences().iter() {
        let name = std::str::from_utf8(name).map_err(|e| Error::Format(e.to_string()))?;
        let length = u64::try_from(entry.length().get()).map_err(|_| Error::Overflow)?;
        out.push((name.to_string(), length));
    }
    Ok(out)
}

fn read_header(bam_path: &Path) -> Result<sam::Header> {
    require_bgzf_eof(bam_path)?;
    let mut reader = File::open(bam_path)
        .map(bam::io::Reader::new)
        .map_err(Error::Io)?;
    let header = reader.read_header().map_err(Error::Io)?;
    ensure_coordinate_sorted(&header)?;
    Ok(header)
}

fn open_session(bam_path: &Path) -> Result<Session> {
    let header = read_header(bam_path)?;
    let index = load_bai_index(bam_path)?;
    Ok(Session { header, index })
}

pub(crate) fn ensure_coordinate_sorted(header: &sam::Header) -> Result<()> {
    if let Some(sort_order) = header
        .header()
        .and_then(|h| h.other_fields().get(&SORT_ORDER))
        && sort_order != COORDINATE
    {
        return Err(Error::UnsortedBam);
    }
    Ok(())
}

fn require_bgzf_eof(bam: &Path) -> Result<()> {
    let mut file = File::open(bam).map_err(Error::Io)?;
    file.seek(SeekFrom::End(-28)).map_err(Error::Io)?;
    let mut tail = [0u8; 28];
    file.read_exact(&mut tail).map_err(Error::Io)?;
    if tail != EOF_MARKER {
        return Err(Error::TruncatedBam);
    }
    Ok(())
}

fn load_bai_index(bam_path: &Path) -> Result<bam::Index> {
    let index = bam::fs::read_associated_index(bam_path).map_err(map_index_error)?;
    match index {
        bam::Index::Bai(bai) => Ok(bam::Index::Bai(bai)),
        bam::Index::Csi(_) => Err(Error::Format(
            "only BAI indexes are supported for BAM import".into(),
        )),
    }
}

fn map_index_error(err: io::Error) -> Error {
    if err.kind() == io::ErrorKind::NotFound {
        Error::MissingIndex
    } else {
        Error::Io(err)
    }
}

fn process_contig_bam(
    bam_path: &Path,
    contig: &str,
    length: u64,
    session: &Session,
    hist: &mut Histogram,
    mut on_oob_record: impl FnMut(String) -> Result<()>,
) -> Result<Counts> {
    let mut counts = Counts::new(length)?;
    let len = u32::try_from(length).map_err(|_| Error::Overflow)?;
    let region =
        Region::from_str(&format!("{contig}:1-{len}")).map_err(|e| Error::Format(e.to_string()))?;
    let mut reader = File::open(bam_path)
        .map(bam::io::Reader::new)
        .map_err(Error::Io)?;
    reader.read_header().map_err(Error::Io)?;
    let query = reader
        .query(&session.header, &session.index, &region)
        .map_err(Error::Io)?;
    let mut last_key: Option<(u32, i32)> = None;

    for result in query.records() {
        let record = result.map_err(Error::Io)?;
        ingest_record(
            &session.header,
            &record,
            &mut counts,
            hist,
            &mut last_key,
            &mut on_oob_record,
        )?;
    }

    Ok(counts)
}

fn process_contig_cram(
    cram_path: &Path,
    reference: Option<&Path>,
    contig: &str,
    length: u64,
    hist: &mut Histogram,
    mut on_oob_record: impl FnMut(String) -> Result<()>,
) -> Result<Counts> {
    let mut counts = Counts::new(length)?;
    let mut last_key: Option<(u32, i32)> = None;
    crate::cram::visit(cram_path, reference, contig, |header, record| {
        ingest_record(
            header,
            record,
            &mut counts,
            hist,
            &mut last_key,
            &mut on_oob_record,
        )
    })?;
    Ok(counts)
}

fn ingest_record(
    header: &sam::Header,
    record: &Record,
    counts: &mut Counts,
    hist: &mut Histogram,
    last_key: &mut Option<(u32, i32)>,
    on_oob_record: &mut impl FnMut(String) -> Result<()>,
) -> Result<()> {
    if record.flags().is_unmapped() {
        return Ok(());
    }
    let ref_id = record
        .reference_sequence_id()
        .transpose()
        .map_err(|e| Error::Format(e.to_string()))?
        .ok_or_else(|| Error::Format("mapped record missing reference id".into()))?;
    let alignment = alignment_from_record(record)?;
    let pos = i32::try_from(alignment.start).map_err(|_| Error::Overflow)?;
    let key = (u32::try_from(ref_id).map_err(|_| Error::Overflow)?, pos);
    if let Some(prev) = *last_key {
        validate_coordinate_sort(&[prev, key])?;
    }
    *last_key = Some(key);
    if !counts.add(alignment, hist)? {
        let sam = format_record(header, record)?;
        on_oob_record(sam)?;
    }
    Ok(())
}

fn alignment_from_record(record: &Record) -> Result<Alignment> {
    let start = record
        .alignment_start()
        .transpose()
        .map_err(|e| Error::Format(e.to_string()))?
        .ok_or_else(|| Error::InvalidInput("alignment missing start".into()))?;
    let start = u64::try_from(start.get())
        .map_err(|_| Error::Overflow)?
        .saturating_sub(1);
    let ref_span = record
        .cigar()
        .alignment_span()
        .map_err(|e| Error::Format(e.to_string()))?;
    let end = start
        .checked_add(u64::try_from(ref_span).map_err(|_| Error::Overflow)?)
        .ok_or(Error::Overflow)?;
    let mapq = record.mapping_quality().map_or(255, u8::from);
    let flags = record.flags().bits();
    let tlen = record.template_length();
    Ok(Alignment {
        start,
        end,
        mapq,
        flags,
        tlen,
    })
}

fn format_record(header: &sam::Header, record: &Record) -> Result<String> {
    let mut writer = sam::io::Writer::new(Vec::new());
    writer
        .write_alignment_record(header, record)
        .map_err(Error::Io)?;
    let mut bytes = writer.into_inner();
    if bytes.last() == Some(&b'\n') {
        bytes.pop();
    }
    if bytes.last() == Some(&b'\r') {
        bytes.pop();
    }
    String::from_utf8(bytes).map_err(|e| Error::Format(e.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    const EDGE_PARITY: [u32; 18] = [1, 1, 1, 2, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1, 0];
    const EDGE_UNIQUE: [u32; 18] = [0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0];
    const EMPTY_PARITY: [u32; 3] = [0, 0, 0];
    const EMPTY_UNIQUE: [u32; 3] = [0, 0, 0];
    const EDGE_HIST_CELLS: [(usize, usize); 10] = [
        (20, 100),
        (24, 101),
        (24, 102),
        (16, 103),
        (16, 104),
        (20, 105),
        (20, 106),
        (20, 107),
        (20, 4999),
        (299, 108),
    ];

    use crate::test_support::cases_dir;

    fn edge_bam() -> PathBuf {
        cases_dir().join("edge.bam")
    }

    fn assert_edge_vectors(counts: &Counts) {
        assert_eq!(counts.parity.as_slice(), EDGE_PARITY);
        assert_eq!(counts.unique.as_slice(), EDGE_UNIQUE);
    }

    fn assert_hist_contract(hist: &Histogram) {
        let full_len = HIST_REF_LEN_MAX * HIST_TLEN_MAX;
        assert_eq!(hist.len(), full_len, "histogram must be {full_len} cells");

        for &(row, col) in &EDGE_HIST_CELLS {
            let idx = row * HIST_TLEN_MAX + col;
            assert_eq!(
                hist[idx], 1.0,
                "P0 hist cell [{row}, {col}] (flat index {idx})"
            );
        }

        for (idx, &value) in hist.iter().enumerate() {
            if value == 0.0 {
                continue;
            }
            let row = idx / HIST_TLEN_MAX;
            let col = idx % HIST_TLEN_MAX;
            let expected = EDGE_HIST_CELLS.iter().any(|&(r, c)| r == row && c == col);
            assert!(
                expected,
                "unexpected nonzero at hist[{row}, {col}] (flat {idx}) = {value}"
            );
        }

        let sum: f64 = hist.iter().sum();
        assert_eq!(sum, 10.0, "nonzero cell count via sum");
    }

    #[test]
    fn read_selected_alignment_input_matches_bam_path() {
        let bam = edge_bam();
        let via_path = read(&bam, 1, |_, _| Ok(())).expect("path read");
        let via_input =
            read_selected(Input::Bam(&bam), 1, &[], &mut |_| Ok(())).expect("Input::Bam read");
        assert_eq!(via_path, via_input);
    }

    #[test]
    fn indexed_edges_workers_1_matches_p0_vectors_and_histogram() {
        let bam = edge_bam();
        let header = inspect(&bam).expect("inspect edge.bam");
        assert_eq!(
            header,
            vec![("edge".to_string(), 1701), ("empty".to_string(), 200),]
        );
        let mut order = Vec::new();
        let mut edge_counts = None;
        let mut empty_counts = None;
        let hist = read(&bam, 1, |name, counts| {
            order.push(name.to_string());
            match name {
                "edge" => edge_counts = Some(counts),
                "empty" => empty_counts = Some(counts),
                other => panic!("unexpected contig {other}"),
            }
            Ok(())
        })
        .expect("read edge.bam j=1");
        assert_eq!(order, ["edge", "empty"]);
        assert_edge_vectors(&edge_counts.expect("edge counts"));
        let empty = empty_counts.expect("empty counts");
        assert_eq!(empty.parity.as_slice(), EMPTY_PARITY);
        assert_eq!(empty.unique.as_slice(), EMPTY_UNIQUE);
        assert_hist_contract(&hist);
    }

    #[test]
    fn indexed_edges_workers_8_matches_p0_vectors_and_histogram() {
        let bam = edge_bam();
        let mut order = Vec::new();
        let mut edge_counts = None;
        let mut empty_counts = None;
        let hist = read(&bam, 8, |name, counts| {
            order.push(name.to_string());
            match name {
                "edge" => edge_counts = Some(counts),
                "empty" => empty_counts = Some(counts),
                other => panic!("unexpected contig {other}"),
            }
            Ok(())
        })
        .expect("read edge.bam j=8");
        assert_eq!(order, ["edge", "empty"]);
        assert_edge_vectors(&edge_counts.expect("edge counts"));
        let empty = empty_counts.expect("empty counts");
        assert_eq!(empty.parity.as_slice(), EMPTY_PARITY);
        assert_eq!(empty.unique.as_slice(), EMPTY_UNIQUE);
        assert_hist_contract(&hist);
    }

    #[test]
    fn read_contig_absent_returns_none_without_error() {
        let got = read_contig(&edge_bam(), "absent", 1).expect("read_contig absent");
        assert!(got.is_none());
    }

    #[test]
    fn missing_bai_distinct_from_truncated() {
        let no_index = cases_dir().join("no_index.bam");
        let missing = inspect(&no_index).expect_err("no_index inspect");
        assert!(matches!(missing, Error::MissingIndex));

        let truncated = cases_dir().join("truncated.bam");
        let trunc = inspect(&truncated).expect_err("truncated inspect");
        assert!(matches!(trunc, Error::TruncatedBam));
        assert!(!matches!(missing, Error::TruncatedBam));
    }

    #[test]
    fn inspect_header_reads_sq_without_bai() {
        let no_index = cases_dir().join("no_index.bam");
        let header = inspect_header(&no_index).expect("header without index");
        assert!(!header.is_empty());
        assert!(matches!(inspect(&no_index), Err(Error::MissingIndex)));
    }

    #[test]
    fn unsorted_coordinate_keys_rejected() {
        let keys = [(0, 100), (0, 50)];
        let err = validate_coordinate_sort(&keys).expect_err("unsorted keys");
        assert!(matches!(err, Error::UnsortedBam));
    }

    #[test]
    fn sorted_coordinate_keys_accepted() {
        let keys = [(0, 50), (0, 100), (1, 0)];
        validate_coordinate_sort(&keys).expect("sorted keys");
    }

    #[test]
    fn read_propagates_emit_callback_error() {
        let err = read(&edge_bam(), 1, |_name, _counts| {
            Err(Error::InvalidInput("emit stopped import".into()))
        })
        .expect_err("emit error must abort read");
        assert!(matches!(err, Error::InvalidInput(_)));
    }

    #[test]
    fn out_of_bound_warnings_are_record_then_ignore_per_hit() {
        let bam = cases_dir().join("bound.bam");
        let mut captured: Vec<String> = Vec::new();
        let mut observe = |event: ReadEvent<'_>| {
            if let ReadEvent::Warning { message } = event {
                captured.push(message.to_string());
            }
            Ok(())
        };
        let _ = read_with_observer(&bam, 1, &mut observe).expect("bound.bam import read");
        assert_eq!(captured.len(), 2, "toy contig has one OOB alignment");
        assert!(captured[0].starts_with("Record: "));
        assert_eq!(captured[1], "Out of bound! Ignoring...");
    }

    #[test]
    fn observer_error_on_first_warning_stops_both_modes() {
        let bam = cases_dir().join("bound.bam");
        for workers in [1, 8] {
            let mut warnings_seen = 0;
            let err = read_with_observer(&bam, workers, &mut |event| match event {
                ReadEvent::Warning { message } => {
                    warnings_seen += 1;
                    assert!(message.starts_with("Record: "));
                    Err(Error::InvalidInput("observer stopped on warning".into()))
                }
                ReadEvent::ContigBegin { .. } => Ok(()),
                ReadEvent::ContigCounts { .. } => panic!("published counts after observer failure"),
            })
            .expect_err("observer must abort on first warning");
            assert!(matches!(err, Error::InvalidInput(s) if s == "observer stopped on warning"));
            assert_eq!(warnings_seen, 1);
        }
    }
}
