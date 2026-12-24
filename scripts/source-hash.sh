#!/usr/bin/env bash
# Hash relative file names and contents in a stable order, including uncommitted sources.
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
if command -v sha256sum >/dev/null 2>&1; then
    hash=(sha256sum)
else
    hash=(shasum -a 256)
fi
find .github .gitattributes .gitignore Cargo.toml Cargo.lock README.md CHANGELOG.md LICENSE THIRD_PARTY_NOTICES \
    crates docs examples scripts tests -type f ! -name '.DS_Store' -print |
    sort | while IFS= read -r file; do
        "${hash[@]}" "$file"
    done | "${hash[@]}" | awk '{print $1}'
