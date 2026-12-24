# Linux x86_64 performance

The [52 measurements](benchmarks.tsv) come from native Ubuntu 24.04 x86_64 runs of the candidate analysis implementation. Each row compares Python CNVpytor 1.3.2 and Rust on the same machine. These results predate the distribution packaging checks. They include CLI startup.

| Input and operation | Python wall time | Rust wall time | Python peak RSS | Rust peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Synthetic KN99 medium, BAM through CNV calls | 43.929 s | 9.439 s | 217.6 MB | 27.9 MB |
| Synthetic KN99 large, BAM through CNV calls | 58.325 s | 10.099 s | 217.9 MB | 28.0 MB |
| NA12878 chr20, single-worker BAM import only | 2.865 s | 0.137 s | 223.1 MB | 44.3 MB |

The two synthetic rows cover read-depth import, histogram construction, segmentation and calling. The [public chr20 fragment](https://storage.googleapis.com/deepvariant/quickstart-testdata/NA12878_S1.chr20.10_10p1mb.bam?generation=1511805231938070) contains 52,035 records. Its time covers import alone. A full whole-genome run remains to be measured on the deployment hardware.

## Reading the table

Each entry is the median of five paired measurements after warm-up. Wall and CPU time are in seconds, peak RSS is in bytes and I/O counts are operating system blocks. The summary uses decimal MB. Rust-to-Python ratios below one indicate a smaller Rust value. Comments record run-to-run variation. Jobs may use different CPU models. Compare implementations within each row.

For multiprocess workloads the recorded per-process peak can underestimate total memory. Storage also matters. On the chr20 fragment Rust wrote 440 blocks and Python wrote 152. The HDF5 files occupied 77,571 and 70,253 bytes respectively.

For deployment checks use copies of the same inputs, reference resources, bin sizes and worker count. Record CPU, storage, dependency versions, elapsed time, CPU time, peak memory and I/O. Verify results before interpreting speed differences.
