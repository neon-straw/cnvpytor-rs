# Compatibility

The reference (called P0 in source comments) is [CNVpytor 1.3.2](https://github.com/abyzovlab/CNVpytor/tree/909cfae1c8b4d3fae4e9f7442b9f19f485104ad6). Use `cnvpytor -h` for the supported command set. The Rust package version is separate from the version printed by `-version`.

## Input and output

- Read depth and pileup accept local coordinate-sorted BAM with BAI or [CRAM 3.0/3.1 with CRAI](usage.md#read-a-cram-file). CSI is unsupported. A missing CRAI or a CRAM decode failure returns a nonzero status without publishing partial results. Python can exit successfully for some invalid inputs.
- Use the same reference build for reads, variants and coordinates. Keep the resource directory beside the executable.
- Preserve original samples before running update commands. Trio phasing changes the child and can update both parents.
- Use text commands on stdin for reports. VCF export covers read-depth calls. Interactive plots are outside this CLI. JBrowse export rejects two-dimensional tables where a signal vector is required.
- Subclone grouping uses unphased joint calls and has a 1,000-event limit.
- Gene annotation is opt-in. `set annotate` sends coordinates to Ensembl. Use `unset annotate` to disable it. Validation used local responses.

## RC.2 regression checks

On macOS ARM64, the [NA12878 fragment](benchmarks.md) was processed as both BAM and CRAM. The comparison covered depth import, histograms, partitioning, read-depth calls, VCF import, pileup, BAF and combined calling. Rust matched the Python reference at each step with zero numerical tolerance.

| Run | Candidate sites | Bins with nonzero BAF | Joint segments | Joint CNV calls |
| --- | ---: | ---: | ---: | ---: |
| GC correction | 123 | 52 | 1 | 0 |
| Without GC correction | 105 | 51 | 1 | 0 |

The two runs used different site filters. Candidate sites came from the same reads. The results establish agreement on this fragment. Both implementations returned zero joint calls, so positive calls were checked separately on synthetic data. Whole-genome performance and sensitivity on independent samples remain to be assessed.

## Interpreting comparisons

The histogram fixtures preserve the exact NaN sign bit from Python on each target. The Student distribution test uses the native platform result by default. Under Ubuntu 24.04 x86_64 emulated by QEMU on Apple silicon, SciPy 1.18.1 produced `0.09723629665516853` for `1 - stats.t.cdf(1.299254544677459, 486)`. Native Ubuntu produced `0.09723629665516842`. On that emulated configuration, run `CNVPYTOR_P0_BGRAT=0.09723629665516853 cargo test --locked --workspace` to select the measured reference. Use the default on native Linux. This variable affects the test only.

`examples/expected.tsv` is the eight-line output of Python CNVpytor 1.3.2 on the supplied synthetic file after `-j 1 -baf 100 500` followed by `-j 1 -call combined 100 500` on macOS ARM64. The demo compares these calls byte for byte. For the separate 100 bp report, it checks event identities and worksheet dimensions. Full-precision output should be compared on the same platform.

Reference checks use exact numeric comparison for tested cases, including unrounded HDF5 values. Compare datasets, types, shapes and stable attributes. HDF5 layout and creation time may differ. Spreadsheet comparisons use cell values and types. For multithreaded BAM imports, informational chromosome messages can arrive in a different order within a contiguous block. Warnings and errors remain ordered.

On Linux x86_64 the numerical reference used CPython 3.12 and NumPy 2.5.5 with automatic X86_V3 or X86_V4 selection. Other library builds, hardware and parameter ranges can produce different low-order digits. Validate new configurations on representative samples. The included tests and synthetic demo run independently of Python.

The Rust CLI uses concise diagnostics for invalid CRAM inputs and unsupported indexes. Some genotype and QC errors reproduce Python traceback text with relative paths for compatibility. This text does not indicate that the CLI invoked Python. See the [benchmark scope](benchmarks.md) for measurement limits.
