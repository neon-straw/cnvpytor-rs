#!/usr/bin/env bash
# Build a release tarball for linux-x86_64 or macos-arm64.
#
# Usage (repository root):
#   bash scripts/package.sh BINARY DATA_DIR OUTPUT_DIR [PLATFORM]
#
# BINARY     — release cnvpytor executable for the target platform
# DATA_DIR   — directory containing the seven resources from scripts/resources.sha256
# OUTPUT_DIR — writable directory; writes cnvpytor-rs-<version>-<platform>.tar.gz and .sha256
# PLATFORM   — optional: linux-x86_64 or macos-arm64 (default: native host)
#
# Archive root: cnvpytor, data/, README.md, docs/, examples/, LICENSE, THIRD_PARTY_NOTICES, licenses/.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

workspace_version=$(awk -F'"' '/^version = "/ {print $2; exit}' "$ROOT/Cargo.toml")
test -n "$workspace_version"
VERSION="$workspace_version-rc.2"
export COPYFILE_DISABLE=1
MANIFEST="$ROOT/scripts/resources.sha256"
SOURCE_HASH="$ROOT/scripts/source-hash.sh"

binary="${1:-}"
data_dir="${2:-}"
output_dir="${3:-}"
platform_arg="${4:-}"

if test -z "$binary" || test -z "$data_dir" || test -z "$output_dir"; then
    echo "usage: bash scripts/package.sh BINARY DATA_DIR OUTPUT_DIR [PLATFORM]" >&2
    exit 2
fi

abspath() {
    local target="$1"
    if [[ "$target" != /* ]]; then
        target="$PWD/$target"
    fi
    if ! target="$(cd "$(dirname "$target")" 2>/dev/null && pwd)/$(basename "$target")"; then
        echo "package.sh: not found: $1" >&2
        exit 2
    fi
    printf '%s' "$target"
}

binary="$(abspath "$binary")"
data_dir="$(abspath "$data_dir")"
output_dir="$(abspath "$output_dir")"

host_platform_tag() {
    case "$(uname -s)/$(uname -m)" in
        Linux/x86_64) printf '%s' linux-x86_64 ;;
        Darwin/arm64) printf '%s' macos-arm64 ;;
        *)
            echo "package.sh: unsupported host $(uname -s)/$(uname -m)" >&2
            exit 2
            ;;
    esac
}

resolve_platform() {
    if test -z "$platform_arg"; then
        host_platform_tag
        return
    fi
    case "$platform_arg" in
        linux-x86_64 | macos-arm64) printf '%s' "$platform_arg" ;;
        *)
            echo "package.sh: invalid PLATFORM (use linux-x86_64 or macos-arm64): $platform_arg" >&2
            exit 2
            ;;
    esac
}

validate_binary_platform() {
    local bin="$1" want="$2"
    local desc
    desc="$(file -b "$bin")"
    case "$want" in
        linux-x86_64)
            if [[ "$desc" == *"ELF 64-bit LSB"* ]] && [[ "$desc" == *x86-64* ]]; then
                return 0
            fi
            echo "package.sh: binary is not linux-x86_64: $desc" >&2
            exit 2
            ;;
        macos-arm64)
            if [[ "$desc" == *"Mach-O 64-bit"* ]] && [[ "$desc" == *arm64* ]]; then
                return 0
            fi
            echo "package.sh: binary is not macos-arm64: $desc" >&2
            exit 2
            ;;
    esac
}

checksum_verify() {
    local dir="$1" manifest="$2"
    if command -v shasum >/dev/null 2>&1; then
        (cd "$dir" && shasum -a 256 -c "$manifest")
    else
        (cd "$dir" && sha256sum -c "$manifest")
    fi
}

checksum_file() {
    local file="$1"
    if command -v shasum >/dev/null 2>&1; then
        shasum -a 256 "$file" | awk '{print $1}'
    else
        sha256sum "$file" | awk '{print $1}'
    fi
}

checksum_write_sidecar() {
    local dir="$1" file="$2"
    local base
    base="$(basename "$file")"
    if command -v shasum >/dev/null 2>&1; then
        (cd "$dir" && shasum -a 256 "$base" >"${base}.sha256")
    else
        (cd "$dir" && sha256sum "$base" >"${base}.sha256")
    fi
}

test -f "$MANIFEST"
test -f "$SOURCE_HASH"
test -x "$binary"
test -d "$data_dir"
test -d "$output_dir"
test -f "$ROOT/README.md"
test -f "$ROOT/CHANGELOG.md"
test -f "$ROOT/LICENSE"
test -d "$ROOT/docs"
test -d "$ROOT/examples"
test -f "$ROOT/THIRD_PARTY_NOTICES"
test -f "$ROOT/crates/cnvpytor-core/LICENSE-XSF"
test -f "$ROOT/crates/cnvpytor-core/src/store/baf_call/LICENSE_1_0.txt"
test -f "$ROOT/crates/cnvpytor-core/src/stats/LICENSE.scipy"
test -f "$ROOT/crates/cnvpytor-core/LICENSE.numpy-svml"

checksum_verify "$data_dir" "$MANIFEST"

platform="$(resolve_platform)"
validate_binary_platform "$binary" "$platform"

bundle="cnvpytor-rs-${VERSION}-${platform}"
staging="$(mktemp -d "${TMPDIR:-/tmp}/cnvpytor-pack.XXXXXXXX")"
trap 'rm -rf "$staging"' EXIT

mkdir -p "$staging/$bundle/data" "$staging/$bundle/licenses"

cp "$binary" "$staging/$bundle/cnvpytor"
chmod 755 "$staging/$bundle/cnvpytor"
binary_digest="$(checksum_file "$staging/$bundle/cnvpytor")"

while read -r _digest name; do
    test -n "$name"
    cp "$data_dir/$name" "$staging/$bundle/data/$name"
done <"$MANIFEST"

cp "$ROOT/README.md" "$staging/$bundle/README.md"
cp "$ROOT/CHANGELOG.md" "$staging/$bundle/"
mkdir "$staging/$bundle/docs" "$staging/$bundle/examples"
cp "$ROOT"/docs/{installation.md,usage.md,compatibility.md,benchmarks.md,benchmarks.tsv} "$staging/$bundle/docs/"
cp "$ROOT"/examples/{demo.sh,synthetic.pytor,expected.tsv} "$staging/$bundle/examples/"

mkdir "$staging/$bundle/examples/cram"
cp "$ROOT"/crates/cnvpytor-core/tests/cram/{external-3.0.cram,external-3.0.cram.crai,sites.vcf,ref.fa,ref.fa.fai} "$staging/$bundle/examples/cram/"

source_digest="$(bash "$SOURCE_HASH" | tr -d '[:space:]')"
if [[ ! "$source_digest" =~ ^[0-9a-f]{64}$ ]]; then
    echo "package.sh: source-hash.sh did not print a SHA-256 hex digest" >&2
    exit 2
fi

{
    printf 'candidate %s\n' "$VERSION"
    printf 'platform %s\n' "$platform"
    printf 'source %s\n' "$source_digest"
    printf 'binary %s\n' "$binary_digest"
} >"$staging/$bundle/BUILD.txt"

cp "$ROOT/LICENSE" "$staging/$bundle/LICENSE"
cp "$ROOT/THIRD_PARTY_NOTICES" "$staging/$bundle/THIRD_PARTY_NOTICES"
cp "$ROOT/crates/cnvpytor-core/LICENSE-XSF" "$staging/$bundle/licenses/LICENSE-XSF"
cp "$ROOT/crates/cnvpytor-core/src/store/baf_call/LICENSE_1_0.txt" \
    "$staging/$bundle/licenses/LICENSE_1_0.txt"
cp "$ROOT/crates/cnvpytor-core/src/stats/LICENSE.scipy" "$staging/$bundle/licenses/LICENSE.scipy"
cp "$ROOT/crates/cnvpytor-core/src/stats/LICENSE.minpack" "$staging/$bundle/licenses/LICENSE.minpack"
mkdir "$staging/$bundle/scripts"
cp "$MANIFEST" "$ROOT/scripts/smoke.sh" "$staging/$bundle/scripts/"
cp "$ROOT/crates/cnvpytor-core/LICENSE.numpy-svml" "$staging/$bundle/licenses/LICENSE.numpy-svml"

checksum_verify "$staging/$bundle/data" "$MANIFEST"

archive="$output_dir/${bundle}.tar.gz"
if [[ $(uname -s) == Darwin ]]; then
    options=(--no-xattrs --no-mac-metadata --uid 0 --gid 0 --uname root --gname root)
else
    options=(--numeric-owner --owner=0 --group=0 --sort=name)
fi
tar "${options[@]}" --format ustar -C "$staging" -cf - "$bundle" | gzip -n >"$archive"
checksum_write_sidecar "$output_dir" "$archive"

printf '%s\n' "$archive"
printf '%s\n' "${archive}.sha256"
