# Using cnvpytor

Set `cli` to the executable in the extracted directory. For a source build, use `cli="$PWD/target/release/cnvpytor"` instead. Use a separate working directory for each sample. Shell redirection overwrites existing output files.

```sh
cli="$PWD/cnvpytor"
"$cli" -h
"$cli" -rg_info
```

## Read a CRAM file

Keep `sample.cram.crai` or `sample.crai` next to a coordinate-sorted local CRAM 3.0 or 3.1 file. Use the same reference FASTA that was used to write the CRAM. An adjacent `.fai` speeds up access. The reference genome name in `-rg` cannot supply the bases needed by the decoder.

```sh
"$cli" -root sample.pytor -rd sample.cram -T reference.fa -j 1
"$cli" -root sample.pytor -vcf sample.vcf.gz -noAD \
  -pileup sample.cram -T reference.fa -j 1
```

For joint calls, use a matching VCF with genotypes. The commands above import depth and count alleles. Continue with the same bin size throughout.

```sh
"$cli" -root sample.pytor -his 1000 -partition 1000 -call 1000 > depth.tsv
"$cli" -root sample.pytor -baf 1000
"$cli" -root sample.pytor -call combined 1000 -j 1 > combined.tsv
```

Pass one file per `-rd` invocation. A single `-pileup` can combine BAM and CRAM inputs. Supply `-T` (or `--reference_filename`) for external references. Embedded and reference-free single-reference slices can decode without it. Multi-reference slices may require `-T` even in reference-free files. An explicit FASTA also enables base alignment quality adjustment for pileup. The decoder never fetches references from the network.

## Call CNVs from a BAM file

Start with a coordinate-sorted `sample.bam` from a supported reference
genome such as GRCh38 and its BAI index, `sample.bam.bai`. Use a fresh
output path for your first run. The CLI can update an existing `.pytor` file.

```sh
"$cli" -root sample.pytor -rd sample.bam -j 1 \
  -his 100 1000 -partition 100 1000 -call 100 1000 > calls.tsv
```

This command imports read depth once, then bins, segments and calls CNVs
at **100 bp and 1,000 bp**. It writes the signals and calls to
`sample.pytor` and prints tab-separated calls to `calls.tsv`. An empty
table can mean that no events were called. Check stderr for input errors.

The mosaic caller reuses the 1,000 bp histogram and prints space-separated
rows.

```sh
"$cli" -root sample.pytor -call mosaic 1000 > mosaic.txt
```

## Query a region

Use a contig name from your alignment header. Coordinates are one-based and
inclusive. The following command prints copy number estimates for both
bin sizes and leaves the file unchanged.

```sh
printf 'chr1:1-10000\n' | "$cli" -root sample.pytor -genotype 100 1000
```

## Analyze SNPs and B-allele frequencies

Use a VCF from the same sample and genome build as the BAM or CRAM. The example
uses a bgzip-compressed VCF with a Tabix index and the first sample's
`GT` and `AD` fields. Start with the read-depth file created above.

```sh
"$cli" -root sample.pytor -vcf sample.vcf.gz -baf 1000
"$cli" -root sample.pytor -call baf 1000 > baf.tsv
printf 'chr1:1-10000\n' | "$cli" -root sample.pytor -genotype 1000 -a
```

Use `-qc 1000` to include SNP metrics in the quality report. To count
alleles from an indexed BAM, replace the first command with

```sh
"$cli" -root sample.pytor -vcf sample.vcf.gz -noAD \
  -pileup sample.bam -baf 1000
```

## Call CNVs jointly and group them into subclones

After computing read-depth histograms and unphased BAF at the same bin size,
run the two callers separately. The first saves the joint calls in
`sample.pytor`. The second reads those calls and prints cluster IDs, regions,
allele copy numbers and estimated cell fractions.

```sh
"$cli" -root sample.pytor -call combined 1000 -j 1 > combined.tsv
"$cli" -root sample.pytor -call subclones 1000 -j 1 > subclones.tsv
```

For phased joint calls, use `-usephase` with both `-baf` and `-call combined`.
Subclone grouping requires unphased results. The grouping limit is 1,000 events.

## Phase SNPs in a trio

Use three files with imported SNPs. The child must come first. Run this
on copies if you need the original genotypes. The command updates the
child in place. Add `-parents` to update both parents too. All three files
must be writable.

```sh
"$cli" -root child.pytor parent1.pytor parent2.pytor -trio_phase
"$cli" -root child.pytor -baf 1000 -usephase
```

## Export calls and tracks

Use the same bin size you used to call events. The viewer reads text
commands from stdin and needs no display. Without `set print_filename`,
`print calls` writes to stdout.

```sh
"$cli" -root sample.pytor -view 1000 <<'EOF'
set print_filename report.tsv
print calls
set print_filename calls.vcf
print calls
set print_filename calls.xlsx
print calls
quit
EOF

printf 'set print_filename merged.tsv\nprint merged_calls\nquit\n' | \
  "$cli" -root first.pytor second.pytor -view 1000

"$cli" -root sample.pytor -export jbrowse tracks
```

VCF export supports read-depth calls. To list combined calls, use
`set callers combined_mosaic` before `print calls` with TSV or XLSX.
The export directory contains BigWig tracks and JBrowse configuration.
A two-dimensional call dataset cannot represent a fixed-step signal.
The exporter rejects it before creating output.

**Privacy.** Reports run offline by default. The optional `set annotate`
command sends chromosome and region coordinates to Ensembl for supported
human assemblies. Use it only when you can share those coordinates.
Use `unset annotate` to disable lookups.



Read [compatibility notes](compatibility.md) before applying these commands to a new dataset.
