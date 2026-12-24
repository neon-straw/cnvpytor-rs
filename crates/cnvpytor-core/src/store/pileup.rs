//! Count observations at stored SNPs in indexed BAMs. P0 counts the printed
//! mpileup alphabet, including the MAPQ byte and inserted/deleted letters.
use super::{
    map_h5, sites,
    snp::{Context, Site},
};
use crate::{Error, Result};
use noodles_sam::alignment::record::cigar::op::Kind;
use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader},
    path::{Path, PathBuf},
};

mod baq;

pub fn count(ctx: &Context<'_>, bams: &[PathBuf], reference: Option<&Path>) -> Result<()> {
    let file = hdf5::File::open_rw(ctx.root).map_err(map_h5)?;
    let log = |msg: &str| (ctx.log)("root", "INFO", msg);
    let mut data = Vec::new();
    for chrom in sites::chromosomes(&file)? {
        if !ctx.chroms.is_empty() && !ctx.chroms.contains(&chrom) {
            continue;
        }
        log(&format!(
            "Decompressing and setting all SNP counts to zero for chromosome '{chrom}'."
        ));
        let mut entries = sites::read(&file, &chrom, None)?;
        for s in &mut entries {
            s.nref = 0;
            s.nalt = 0;
        }
        data.push((chrom, entries));
    }
    for path in bams {
        log(&format!(
            "Calculating pileup from bam file '{}'.",
            path.display()
        ));
        let contigs = crate::bam::inspect_header(path)?;
        (ctx.log)(
            "bam",
            "INFO",
            &format!("File: {} successfully open", path.display()),
        );
        if let Some(genome) = crate::genome::detect_genome(&contigs) {
            (ctx.log)(
                "bam",
                "INFO",
                &format!("Detected reference genome: {}", genome.id()),
            );
        }
        let mut reader = noodles_bam::io::Reader::new(File::open(path).map_err(Error::Io)?);
        let header = reader.read_header().map_err(Error::Io)?;
        let mut index = None;
        for (name, len) in contigs {
            let Some(alias) = sites::resolve(&file, &name)? else {
                continue;
            };
            let Some((_, entries)) = data.iter_mut().find(|(c, _)| *c == alias) else {
                continue;
            };
            log(&format!("Pileup chromosome {name} with length {len}"));
            if index.is_none() {
                index=Some(noodles_bam::fs::read_associated_index(path).map_err(|_|{
                    eprintln!("[E::idx_find_and_load] Could not retrieve index file for '{}'",path.display());
                    Error::SnpInput(format!("pysam.utils.SamtoolsError: 'samtools returned with error 1: stdout=, stderr=[mpileup] fail to load index for {}\\n'",path.display()))
                })?);
            }
            let sequence = reference
                .map(|p| fasta(p, &name))
                .transpose()?
                .unwrap_or_default();
            let region = noodles_core::Region::new(name, ..);
            let query = reader
                .query(&header, index.as_ref().ok_or(Error::MissingIndex)?, &region)
                .map_err(Error::Io)?;
            let mut pile = Pile::new(entries, &sequence);
            for result in query.records() {
                pile.read(&result.map_err(Error::Io)?)?;
            }
            pile.flush();
        }
    }
    for (chrom, entries) in data {
        log(&format!(
            "Saving SNP data for chromosome '{chrom}' in file '{}'.",
            ctx.original.display()
        ));
        (ctx.log)(
            "io",
            "INFO",
            &format!(
                "Saving SNP data for chromosome '{chrom}'. Number of variants: {}.",
                entries.len()
            ),
        );
        sites::write(&file, &chrom, &entries, None, None, Some(ctx))?;
    }
    Ok(())
}

fn fasta(path: &Path, name: &str) -> Result<Vec<u8>> {
    let mut seq = Vec::new();
    let mut inside = false;
    for line in BufReader::new(File::open(path).map_err(Error::Io)?).lines() {
        let line = line.map_err(Error::Io)?;
        if let Some(head) = line.strip_prefix('>') {
            if inside {
                break;
            }
            inside = head.split_whitespace().next() == Some(name);
        } else if inside {
            seq.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    Ok(seq)
}

#[derive(Default)]
struct Observation {
    base: u8,
    quality: u8,
    nref: u32,
    nalt: u32,
}
impl Observation {
    fn letter(&mut self, s: &Site, b: u8) {
        self.nref += u32::from(b == s.reference);
        self.nalt += u32::from(b == s.alternate);
    }
    fn apply(self, s: &mut Site) {
        if self.quality >= 13 {
            s.nref += self.nref;
            s.nalt += self.nalt;
        }
    }
    fn merge(mut self, other: Self) -> Self {
        if self.base == other.base {
            self.quality = self.quality.saturating_add(other.quality).min(200);
        } else {
            if other.quality > self.quality {
                self = other;
            }
            self.quality = (u16::from(self.quality) * 4 / 5) as u8;
        }
        self
    }
}

struct Pile<'a> {
    entries: &'a mut [Site],
    reference: &'a [u8],
    depth: Vec<u16>,
    mates: HashMap<(usize, Vec<u8>), Observation>,
}
impl<'a> Pile<'a> {
    fn new(entries: &'a mut [Site], reference: &'a [u8]) -> Self {
        let depth = vec![0; entries.len()];
        Self {
            entries,
            reference,
            depth,
            mates: HashMap::new(),
        }
    }
    fn flush(&mut self) {
        for ((i, _), obs) in self.mates.drain() {
            obs.apply(&mut self.entries[i]);
        }
    }
    fn read(&mut self, record: &noodles_bam::Record) -> Result<()> {
        let flags = record.flags().bits();
        if flags & (4 | 256 | 512 | 1024) != 0 || flags & 3 == 1 {
            return Ok(());
        }
        let Some(start) = record.alignment_start().transpose().map_err(Error::Io)? else {
            return Ok(());
        };
        let start = usize::from(start) - 1;
        let mut i = self.entries.partition_point(|s| s.pos as usize <= start);
        if i == self.entries.len() {
            return Ok(());
        }
        let ops = record
            .cigar()
            .iter()
            .collect::<std::io::Result<Vec<_>>>()
            .map_err(Error::Io)?;
        let bases: Vec<u8> = record.sequence().iter().collect();
        if bases.is_empty() {
            return Ok(());
        }
        let mut qualities: Vec<u8> = record.quality_scores().iter().collect();
        qualities.resize(bases.len(), 255);
        if !self.reference.is_empty() && qualities[0] != 255 {
            baq::adjust(self.reference, start, &ops, &bases, &mut qualities)?;
        }
        let mut x = start;
        let mut y = 0;
        for (k, op) in ops.iter().enumerate() {
            let kind = op.kind();
            let end = x + op.len();
            if kind.consumes_reference() {
                while i < self.entries.len() && self.entries[i].pos as usize <= end {
                    let idx = i;
                    i += 1;
                    if self.depth[idx] >= 8000 {
                        continue;
                    }
                    self.depth[idx] += 1;
                    if !kind.consumes_read() {
                        continue;
                    }
                    let site = &mut self.entries[idx];
                    let pos = site.pos as usize - 1;
                    let q = y + pos - x;
                    let Some(&base) = bases.get(q) else {
                        return Err(Error::Format("CIGAR exceeds sequence".into()));
                    };
                    let mut obs = Observation {
                        base,
                        quality: qualities[q],
                        ..Default::default()
                    };
                    if pos == start {
                        let mq = record.mapping_quality().map(u8::from).unwrap_or(255);
                        obs.letter(site, (33 + mq.min(93)).to_ascii_uppercase());
                    }
                    if self.reference.get(pos) == Some(&base) {
                        obs.nref += 1;
                    } else {
                        obs.letter(site, base);
                    }
                    if pos + 1 == end
                        && let Some(next) = ops.get(k + 1)
                    {
                        let payload = match next.kind() {
                            Kind::Insertion => bases.get(q + 1..q + 1 + next.len()),
                            Kind::Deletion => self.reference.get(end..end + next.len()),
                            _ => None,
                        };
                        for &b in payload.unwrap_or_default() {
                            obs.letter(site, b);
                        }
                    }
                    if flags & 3 == 3
                        && let Some(name) = record.name()
                    {
                        let key = (idx, name.to_vec());
                        if let Some(first) = self.mates.remove(&key) {
                            first.merge(obs).apply(site);
                        } else {
                            self.mates.insert(key, obs);
                        }
                    } else {
                        obs.apply(site);
                    }
                }
                x = end;
            }
            if kind.consumes_read() {
                y += op.len();
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn overlapping_mates_contribute_once_after_adjustment() {
        let obs = |base, quality| Observation {
            base,
            quality,
            nref: u32::from(base == b'A'),
            nalt: u32::from(base == b'G'),
        };
        let mut s = Site::default();
        obs(b'A', 8).merge(obs(b'A', 7)).apply(&mut s);
        obs(b'G', 30).merge(obs(b'A', 10)).apply(&mut s);
        obs(b'G', 15).merge(obs(b'A', 12)).apply(&mut s);
        assert_eq!((s.nref, s.nalt), (1, 1));
    }
}
