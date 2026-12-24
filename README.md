# cnvpytor-rs

A Rust command-line tool for detecting copy number variation from read depth and allele frequencies. It reads and updates CNVpytor HDF5 files and exports calls, tables and genome browser tracks. The executable is named `cnvpytor`.

**Candidate 0.1.0-rc.1** targets Ubuntu 24.04 x86_64 and macOS on Apple silicon. The CLI reports `CNVpytor 1.3.2` for compatibility. Python is unnecessary for analysis, the demo and the Rust tests.

## Try the offline example

[Download the release candidate](https://github.com/neon-straw/cnvpytor-rs/releases/tag/v0.1.0-rc.1) for your platform and its matching `.sha256` file. [Verify and extract the archive](docs/installation.md). From the extracted directory, run

```sh
./cnvpytor -version
bash examples/demo.sh
```

The example copies a synthetic sample, computes B-allele frequencies and calls CNVs at 100 and 500 bp. The printed directory contains eight calls in `calls.tsv`, four 100 bp calls in `report.tsv` and an Excel workbook. The bundled input stays unchanged.

From a source checkout, follow [Build from source](docs/installation.md#build-from-source), then run `bash examples/demo.sh ./target/release/cnvpytor`.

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
| Compute statistics, bin read depth and check coverage quality | `-stat`, `-his`, `-rdqc` |
| Segment binned read depth | `-partition` |
| Call deletions and duplications or detect mosaic events | `-call`, `-call mosaic` |
| Estimate copy number in specified regions and include SNP metrics when available | `-genotype`, `-genotype -a` |
| Import SNPs and count alleles from BAM | `-vcf`, `-pileup` |
| Derive read depth from variants | `-vcf2rd`, `-snp2rd`, `-snp2his` |
| Calculate B-allele frequencies and call events | `-baf`, `-usephase`, `-call baf` |
| Call CNVs from read depth and BAF together | `-call combined`, optionally with `-usephase` |
| Group unphased joint calls into subclones | `-call subclones` |
| Phase SNPs in a family trio | `-trio_phase`, optionally with `-parents` |
| Inspect sample metadata, depth statistics and reference genomes | `-meta`, `-info`, `-gc_info`, `-rg_info` |
| Generate TSV, VCF and XLSX reports from stored calls | `-view` with commands on stdin |
| Export BigWig tracks and JBrowse configuration | `-export jbrowse` |

## Data handling

Keep a backup of existing samples. Analysis can modify `.pytor` files in place. Reporting works offline by default. Enabling `set annotate` sends genomic coordinates to Ensembl.

## License

This product includes software developed by the University of Chicago, as Operator of Argonne National Laboratory.

See the [MIT license](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES) for attribution and component terms. This project builds on [CNVpytor by the Abyzov lab](https://github.com/abyzovlab/CNVpytor).
