# cnvpytor-rs

`cnvpytor` is a Rust command-line tool for detecting copy number variants (CNVs) from read depth and allele frequencies.

**Candidate 0.1.0-rc.1** targets Ubuntu 24.04 x86_64 and macOS on Apple silicon. The CLI reports `CNVpytor 1.3.2` for compatibility. Python is unnecessary for analysis, the demo and the Rust tests.

## Features

- **Detect deletions and duplications** at multiple bin sizes and identify mosaic events.
- **Analyze read depth** from BAM files or variant data, correct for GC bias, check coverage quality and segment the genome into regions of similar depth.
- **Measure B-allele frequencies (BAF)** using allele counts from a VCF or by counting reads at SNP sites in a BAM file.
- **Combine read depth and BAF** to call CNVs and detect copy-neutral loss of heterozygosity (cnLOH).
- **Genotype specific regions** to estimate copy number and report SNP metrics when available.
- **Phase SNPs in family trios** using genotypes from a child and both parents.
- **Group unphased joint calls into subclones** and estimate the fraction of cells carrying each event.
- **Reuse CNVpytor data** by reading and updating existing `.pytor` HDF5 files.
- **Filter and merge calls across samples**, generate TSV and Excel reports, and export read-depth calls to VCF.
- **Export genome browser tracks** as BigWig files with a JBrowse configuration.

See [Supported workflows](#supported-workflows) for command options and the [usage guide](docs/usage.md) for examples.

**Alignment input.** For read-depth import (`-rd`) and allele counting (`-pileup`), use coordinate-sorted BAM files with BAI indexes. This release cannot read CRAM directly. [CRAM support is on the roadmap](#roadmap).

## Try the offline example

[Download the release candidate](https://github.com/neon-straw/cnvpytor-rs/releases/tag/v0.1.0-rc.1) for your platform and its matching `.sha256` file. [Verify and extract the archive](docs/installation.md). From the extracted directory, run

```sh
./cnvpytor -version
bash examples/demo.sh
```

The example runs on a copy of a synthetic sample at 100 bp and 500 bp bin sizes. Across both bin sizes, `calls.tsv` contains four deletion calls, two duplication calls and two cnLOH calls. The 100 bp results also appear in `report.tsv` and `report.xlsx`.

From a source checkout, follow [Build from source](docs/installation.md#build-from-source), then run `bash examples/demo.sh ./target/release/cnvpytor`.

To run `scripts/smoke.sh` against the release archive or verify its source digest, use the [v0.1.0-rc.1 source tree](https://github.com/neon-straw/cnvpytor-rs/tree/v0.1.0-rc.1).

## Documentation

- [Installation, verification and packaging](docs/installation.md)
- [BAM, VCF, joint calling, family phasing and reports](docs/usage.md)
- [Compatibility and limitations](docs/compatibility.md)
- [Linux performance results](docs/benchmarks.md) and [all 52 measurements](docs/benchmarks.tsv)
- [Change history](CHANGELOG.md)

## Supported workflows

| Task | Command options |
| --- | --- |
| Import read depth from one local BAM and select a reference genome | `-rd`, `-rg` |
| Compute statistics, bin read depth and check coverage and SNP quality | `-stat`, `-his`, `-rdqc`, `-qc` |
| Segment binned read depth | `-partition` |
| Call deletions and duplications or detect mosaic events | `-call`, `-call mosaic` |
| Estimate copy number in specified regions and include SNP metrics when available | `-genotype`, `-genotype -a` |
| Import SNPs and count alleles from BAM | `-vcf`, `-pileup` |
| Derive read depth from variants | `-vcf2rd`, `-snp2rd`, `-snp2his` |
| Calculate B-allele frequencies and call events | `-baf`, `-usephase`, `-call baf` |
| Call CNVs from read depth and BAF together | `-call combined`, optionally with `-usephase` |
| Group unphased joint calls into subclones | `-call subclones` |
| Phase SNPs in a family trio | `-trio_phase`, optionally with `-parents` |
| Inspect file contents, sample metadata, depth statistics and reference genomes | `-ls`, `-meta`, `-info`, `-gc_info`, `-rg_info` |
| Generate TSV and XLSX reports from stored calls or export read-depth calls to VCF | `-view` with commands on stdin |
| Merge calls across samples | `-view` with `print merged_calls` on stdin |
| Export BigWig tracks and JBrowse configuration | `-export jbrowse` |

## Roadmap

We plan to support indexed CRAM files (`.cram` and `.crai`) for both `-rd` and `-pileup`, with a reference FASTA when required. No release date has been set.

## Data handling

Keep a backup of existing samples. Analysis can modify `.pytor` files in place. Reporting works offline by default. Enabling `set annotate` sends genomic coordinates to Ensembl.

## License

This product includes software developed by the University of Chicago, as Operator of Argonne National Laboratory.

See the [MIT license](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES) for attribution and component terms. This project builds on [CNVpytor by the Abyzov lab](https://github.com/abyzovlab/CNVpytor).
