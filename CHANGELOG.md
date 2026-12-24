# Changelog

## [0.1.0-rc.2](https://github.com/neon-straw/cnvpytor-rs/releases/tag/v0.1.0-rc.2) (2026-12-24)

- Read indexed CRAM 3.0 and 3.1 for read depth and pileup using local reference data.
- Reject invalid CRAM inputs without publishing partial results.
- Correct allele counts when unrelated observations share a read name and the mate does not overlap.
- Match extended base alignment quality adjustment for pileup with an explicit FASTA.
- Match the reference summation order for long read-depth segments.
- Verify CRAM import and allele counting in the archive smoke test.

## [0.1.0-rc.1](https://github.com/neon-straw/cnvpytor-rs/releases/tag/v0.1.0-rc.1) (2026-12-24)

- Import indexed BAM and variant data into CNVpytor-compatible HDF5 files.
- Compute read depth, B-allele frequencies, CNV calls, regional genotypes and joint calls. Support subclone grouping and trio phasing.
- Generate TSV, VCF and XLSX reports and JBrowse tracks from the command line.
- Include a synthetic example, standalone Rust tests and performance measurements for Linux x86_64.
