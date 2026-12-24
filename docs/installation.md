# Installation and verification

## Use an archive

Open the [RC.2 release](https://github.com/neon-straw/cnvpytor-rs/releases/tag/v0.1.0-rc.2). Choose the archive that matches your host. Keep the accompanying `.sha256` file in the same directory. Obtain the expected checksum through a trusted channel.

| Host | Archive suffix | Runtime |
| --- | --- | --- |
| Ubuntu 24.04 x86_64 | `linux-x86_64.tar.gz` | Install `libhdf5-103-1t64` for `libhdf5_serial.so.103` |
| macOS Apple silicon | `macos-arm64.tar.gz` | The executable includes HDF5 |

The example uses `unzip` to verify the workbook. On Ubuntu, run

```sh
sudo apt-get install libhdf5-103-1t64 unzip
archive=cnvpytor-rs-0.1.0-rc.2-linux-x86_64.tar.gz
sha256sum -c "$archive.sha256"
```

On macOS, run

```sh
archive=cnvpytor-rs-0.1.0-rc.2-macos-arm64.tar.gz
shasum -a 256 -c "$archive.sha256"
```

After verification succeeds, extract in a fresh directory and run the example.

```sh
tar -xzf "$archive"
cd "${archive%.tar.gz}"
./cnvpytor -version
./cnvpytor -rg_info
bash examples/demo.sh
```

Keep `data/` next to the executable. The seven files supply GC content and masks. The sample analysis uses only local files. The demo writes a new folder in the current directory. For a read-only installation, run the script by absolute path from a writable directory.

To repeat the archive checks, run `bash scripts/smoke.sh "/absolute/path/to/archive.tar.gz"` from the extracted directory. The script verifies the archive and its embedded resources in a fresh temporary directory. See [usage](usage.md) for your own data.

## Build from source

Download the [source archive](https://github.com/neon-straw/cnvpytor-rs/releases/download/v0.1.0-rc.2/cnvpytor-rs-0.1.0-rc.2-source.tar.gz) and [its checksum](https://github.com/neon-straw/cnvpytor-rs/releases/download/v0.1.0-rc.2/cnvpytor-rs-0.1.0-rc.2-source.tar.gz.sha256) into the same directory. The source archive includes the Rust workspace, lockfile and test fixtures. The seven analysis resources are separate.

```sh
archive=cnvpytor-rs-0.1.0-rc.2-source.tar.gz
if command -v sha256sum >/dev/null; then
  sha256sum -c "$archive.sha256"
else
  shasum -a 256 -c "$archive.sha256"
fi
```

After the checksum passes, extract into a new directory.

```sh
tar -xzf "$archive"
cd "${archive%.tar.gz}"
```

Use Rust 1.100.0 with Cargo, rustfmt and Clippy. On Ubuntu 24.04 install `build-essential`, `pkg-config`, `libhdf5-dev` and `file`. On macOS use Xcode Command Line Tools and CMake. The initial build needs access to the locked dependencies or a populated Cargo cache.

Run from the repository root with the default Cargo target directory.

```sh
cargo fmt --check
cargo clippy --locked --workspace --all-targets -- -D warnings
cargo test --locked --workspace
cargo build --release --locked --bin cnvpytor
./target/release/cnvpytor -version
```

The tests use small fixtures from `tests/fixtures/` and `crates/cnvpytor-core/tests/cram/`. CI runs only on manual dispatch.

For analysis, copy the seven resources from a verified archive into `target/release/data/`. Alternatively, use curl and tar to fetch the pinned upstream files with the following commands.

```sh
rev=909cfae1c8b4d3fae4e9f7442b9f19f485104ad6
curl -fL "https://codeload.github.com/abyzovlab/CNVpytor/tar.gz/$rev" -o target/cnvpytor.tar.gz
tar -xzf target/cnvpytor.tar.gz -C target/release --strip-components=2 \
  "CNVpytor-$rev/cnvpytor/data"
```

Check the resource digests and run the example.

```sh
(cd target/release/data && if command -v sha256sum >/dev/null; then
  sha256sum -c ../../../scripts/resources.sha256
else
  shasum -a 256 -c ../../../scripts/resources.sha256
fi)
bash examples/demo.sh ./target/release/cnvpytor
```

## Package and check a build

From the source root, with a freshly built native executable and matching resources, use an empty output directory. For redistribution, check the executable for build-machine paths first. Rust can embed source paths, and static HDF5 may record compiler flags, installation and plugin directories.

```sh
mkdir -p dist
bash scripts/package.sh target/release/cnvpytor target/release/data dist
bash scripts/smoke.sh dist/cnvpytor-rs-*.tar.gz
bash scripts/source-hash.sh
```

To verify a supplied archive, pass its absolute path to `bash scripts/smoke.sh` from the matching source tree. The smoke test uses a temporary home directory. The `source` field in `BUILD.txt` records the SHA-256 of a sorted list of file digests and relative paths. The `binary` field covers the executable. Rebuild after any source changes before packaging.
