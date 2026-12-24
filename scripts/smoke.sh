#!/usr/bin/env bash
# Verify a release archive: checksum, layout, offline -h/-version, -rg_info, data digests.
#
# Usage (repository root): bash scripts/smoke.sh ARCHIVE.tar.gz
#
# TMPDIR — optional writable directory (default: /tmp).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

archive="${1:-}"
MANIFEST="$ROOT/scripts/resources.sha256"
EXPECTED_VERSION="CNVpytor 1.3.2"
tmpdir="${TMPDIR:-/tmp}"

if test -z "$archive"; then
    echo "usage: bash scripts/smoke.sh ARCHIVE.tar.gz" >&2
    exit 2
fi

if [[ "$archive" != /* ]]; then
    archive="$PWD/$archive"
fi

test -d "$tmpdir"
test -f "$archive"
test -f "$MANIFEST"
test -f "${archive}.sha256"

checksum_verify() {
    local dir="$1" manifest="$2"
    if command -v shasum >/dev/null 2>&1; then
        (cd "$dir" && shasum -a 256 -c "$manifest")
    else
        (cd "$dir" && sha256sum -c "$manifest")
    fi
}

archive_sidecar_verify() {
    local dir base sidecar
    dir="$(cd "$(dirname "$archive")" && pwd)"
    base="$(basename "$archive")"
    sidecar="$(basename "${archive}.sha256")"
    awk -v name="$base" 'NR != 1 || length($1) != 64 || $2 != name || NF != 2 {exit 1} END {if (NR != 1) exit 1}' "$dir/$sidecar"
    if command -v shasum >/dev/null 2>&1; then
        (cd "$dir" && shasum -a 256 -c "$sidecar")
    else
        (cd "$dir" && sha256sum -c "$sidecar")
    fi
}

archive_sidecar_verify
base="$(basename "$archive" .tar.gz)"
case "$(uname -s)/$(uname -m)" in
    Linux/x86_64) platform=linux-x86_64 ;;
    Darwin/arm64) platform=macos-arm64 ;;
    *) echo "Unsupported platform" >&2; exit 1 ;;
esac
[[ "$base" == cnvpytor-rs-*-"$platform" ]]
tar -tzf "$archive" | awk -v root="$base" -F/ '
    $1 != root { exit 1 }
    { for (i = 2; i <= NF; i++) if ($i == "..") exit 1 }
'
tar -tvzf "$archive" | awk '
    !/^[-d]/ { exit 1 }
    $2 != "0/0" && $2 != "root/root" && !($3 ~ /^(0|root)$/ && $4 ~ /^(0|root)$/) { exit 1 }
'

work="$(mktemp -d "$tmpdir/smoke.XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
mkdir -p "$work/home" "$work/tmp" "$work/empty"

tar -xzf "$archive" -C "$work"

bundle="$work/$(basename "$archive" .tar.gz)"
test -n "$bundle"
test -x "$bundle/cnvpytor"
test -d "$bundle/data"
test -f "$bundle/README.md"
test -s "$bundle/BUILD.txt"
test -f "$bundle/LICENSE"
test -s "$bundle/THIRD_PARTY_NOTICES"
test -f "$bundle/licenses/LICENSE-XSF"
test -f "$bundle/licenses/LICENSE_1_0.txt"
test -f "$bundle/licenses/LICENSE.scipy"
test -f "$bundle/licenses/LICENSE.numpy-svml"
test -f "$bundle/licenses/LICENSE.minpack"
for item in CHANGELOG.md docs/{installation,usage,compatibility,benchmarks}.md docs/benchmarks.tsv examples/{demo.sh,expected.tsv,synthetic.pytor}; do
    test -s "$bundle/$item"
done
cmp "$bundle/scripts/resources.sha256" "$MANIFEST"
grep -Fx "platform $platform" "$bundle/BUILD.txt"
version=${base#cnvpytor-rs-}
grep -Fx "candidate ${version%-$platform}" "$bundle/BUILD.txt"
grep -Eq '^source [a-f0-9]{64}$' "$bundle/BUILD.txt"
if test -f "$ROOT/scripts/source-hash.sh"; then
    digest=$(bash "$ROOT/scripts/source-hash.sh")
    grep -Fx "source $digest" "$bundle/BUILD.txt"
fi
awk '$1 == "binary" { print $2 "  cnvpytor" }' "$bundle/BUILD.txt" > "$work/binary.sha256"
checksum_verify "$bundle" "$work/binary.sha256"

checksum_verify "$bundle/data" "$MANIFEST"

offline=(
    env -i
    "HOME=$work/home"
    "PATH=$work/empty"
    "LC_ALL=C"
    "TMPDIR=$work/tmp"
)

run_offline() {
    (cd "$work" && "${offline[@]}" "$bundle/cnvpytor" "$@")
}

version_out="$(run_offline -version)"
test "$version_out" = "$EXPECTED_VERSION"

help_out="$(run_offline -h)"
case "$help_out" in
    usage:\ cnvpytor\ *) ;;
    *)
        echo "smoke.sh: unexpected -h stdout" >&2
        exit 1
        ;;
esac

rg_out="$(run_offline -rg_info)"
if ! printf '%s' "$rg_out" | grep -q 'Available reference genomes:'; then
    echo "smoke.sh: unexpected -rg_info stdout" >&2
    exit 1
fi
if ! printf '%s' "$rg_out" | grep -Fqx '* hg19'; then
    echo "smoke.sh: -rg_info missing hg19" >&2
    exit 1
fi
if ! printf '%s' "$rg_out" | grep -Fqx '* hg38'; then
    echo "smoke.sh: -rg_info missing hg38" >&2
    exit 1
fi

# Synthetic coordinate-sorted BAM and BAI generated with pysam 0.24.1.
# One contig probe (1000 bp), one read probe at 101, 4M, MAPQ 60, ACGT, IIII.
decode=-d
if [[ $(uname -s) == Darwin ]]; then decode=-D; fi
printf '%s' 'H4sIBAAAAAAA/wYAQkMCAFwAc3L0ZdRjYGBw8HDhDPOzMtQz4wz2t0rOzy9KycxLLEnlcggO5Az2syooyk9K5fQBqjAwMOBiBOpgA2KwKMMLZgYGACGtIhBIAAAAH4sIBAAAAAAA/wYAQkMCADwAM2CAgBQgZrPxFGIE0ixA/B8KQHIFRflJqQwOQJaQhwYQAABqMDMkNAAAAB+LCAQAAAAAAP8GAEJDAgAbAAMAAAAAAAAAAAA=' | base64 "$decode" > "$work/probe.bam"
printf '%s' 'QkFJAQEAAAACAAAASRIAAAEAAAAAAF0AAAAAAAAAmgAAAAAASpIAAAIAAAAAAF0AAAAAAAAAmgAAAAAAAQAAAAAAAAAAAAAAAAAAAAEAAAAAAF0AAAAAAAAAAAAAAAAA' | base64 "$decode" > "$work/probe.bam.bai"
fixture="$bundle/examples/cram"
run_offline -root cram.pytor -rd "$fixture/external-3.0.cram" -T "$fixture/ref.fa" -j 1 \
    -vcf "$fixture/sites.vcf" -noAD -pileup "$fixture/external-3.0.cram" -baf 100 -nomask -nogc
run_offline -root cram.pytor -ls > "$work/cram-contents"
grep -Fx 'Chromosomes with RD signal: 1, 2' "$work/cram-contents"
grep -Fx 'Chromosomes with SNP signal: 1, 2' "$work/cram-contents"
run_offline -root probe.pytor -rd probe.bam -j 1
test -s "$work/probe.pytor"
run_offline -root probe.pytor -ls > "$work/contents"
grep -Fx 'Chromosomes with RD signal: probe' "$work/contents"
grep -Fx 'Chromosome lengths: probe: 1000' "$work/contents"
(cd "$work" && env -i HOME="$work/home" PATH=/usr/bin:/bin LC_ALL=C TMPDIR="$work/tmp" bash "$bundle/examples/demo.sh")
printf 'smoke: OK %s\n' "$archive"
