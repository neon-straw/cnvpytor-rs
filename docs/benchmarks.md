# Performance

## RC.2 on Apple M2 Max

The input was a [100 kb fragment of NA12878 on chr20](https://storage.googleapis.com/deepvariant/quickstart-testdata/NA12878_S1.chr20.10_10p1mb.bam?generation=1511805231938070) with 52,035 records. BAM and CRAM were generated from the same reads. The CRAM used reference-free encoding. Both formats were tested with an explicit local FASTA and one worker.

| Task | Python time | Rust time | Python peak RSS | Rust peak RSS |
| --- | ---: | ---: | ---: | ---: |
| BAM import | 8.160 s | 0.348 s | 214.8 MiB | 67.9 MiB |
| CRAM import | 4.523 s | 0.538 s | 226.0 MiB | 81.3 MiB |
| BAM pileup | 4.150 s | 2.382 s | 263.4 MiB | 74.0 MiB |
| CRAM pileup | 5.439 s | 3.154 s | 278.5 MiB | 108.2 MiB |
| BAM through read-depth calls | 9.496 s | 1.195 s | 301.0 MiB | 71.6 MiB |
| CRAM through read-depth calls | 11.608 s | 1.418 s | 309.1 MiB | 84.6 MiB |

Each value is the median of five runs after warm-up on macOS ARM64. Runs alternated the order of Rust and Python CNVpytor 1.3.2. Times include startup. A Linux build under emulation overlapped part of the session, so treat these small-sample results as indicative.

Pileup used 100 sites. The read-depth workflow includes import, histograms, partitioning and calling at 1,000 bp. [BAF and joint calling were verified separately](compatibility.md#rc2-regression-checks) and are outside these timings. Whole-genome runs and native Linux CRAM timings remain open.

## RC.1 on Linux x86_64

These historical RC.1 results cover BAM workflows. Native Linux CRAM and whole-genome timings are pending.

The [52 measurements](benchmarks.tsv) come from native Ubuntu 24.04 x86_64 runs of the candidate analysis implementation. Each row compares Python CNVpytor 1.3.2 and Rust on the same machine. These results predate the distribution packaging checks. They include CLI startup.

| Input and operation | Python wall time | Rust wall time | Python peak RSS | Rust peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Synthetic KN99 medium, BAM through CNV calls | 43.929 s | 9.439 s | 217.6 MB | 27.9 MB |
| Synthetic KN99 large, BAM through CNV calls | 58.325 s | 10.099 s | 217.9 MB | 28.0 MB |
| NA12878 chr20, single-worker BAM import only | 2.865 s | 0.137 s | 223.1 MB | 44.3 MB |

The two synthetic rows cover read-depth import, histogram construction, segmentation and calling. The [public chr20 fragment](https://storage.googleapis.com/deepvariant/quickstart-testdata/NA12878_S1.chr20.10_10p1mb.bam?generation=1511805231938070) contains 52,035 records. Its time covers import alone. A full whole-genome run remains to be measured on the deployment hardware.

### Reading the Linux table

Each entry is the median of five paired measurements after warm-up. Wall and CPU time are in seconds, peak RSS is in bytes and I/O counts are operating system blocks. The summary uses decimal MB. Rust-to-Python ratios below one indicate a smaller Rust value. Comments record run-to-run variation. Jobs may use different CPU models. Compare implementations within each row.

For multiprocess workloads the recorded per-process peak can underestimate total memory. Storage also matters. On the chr20 fragment Rust wrote 440 blocks and Python wrote 152. The HDF5 files occupied 77,571 and 70,253 bytes respectively.

For deployment checks use copies of the same inputs, reference resources, bin sizes and worker count. Record CPU, storage, dependency versions, elapsed time, CPU time, peak memory and I/O. Verify results before interpreting speed differences.
