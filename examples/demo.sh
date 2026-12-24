#!/usr/bin/env bash
# Run on a private copy. The original input is never opened for writing.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
cli="${1:-$here/../cnvpytor}"
if [[ "$cli" != /* ]]; then cli="$PWD/$cli"; fi
test -x "$cli" || { echo "Pass the path to the cnvpytor executable." >&2; exit 2; }
test -d "$(dirname "$cli")/data" || { echo "Install data/ beside cnvpytor as described in docs/installation.md." >&2; exit 2; }
command -v unzip >/dev/null || { echo "Install unzip to verify the workbook." >&2; exit 2; }
work="$(mktemp -d "$PWD/cnvpytor-demo.XXXXXXXX")"
cp "$here/synthetic.pytor" "$work/sample.pytor"
cd "$work"
"$cli" -root sample.pytor -j 1 -baf 100 500
"$cli" -root sample.pytor -j 1 -call combined 100 500 > calls.tsv
"$cli" -root sample.pytor -view 100 <<'EOF'
set callers combined_mosaic
set print_filename report.tsv
print calls
set print_filename report.xlsx
print calls
quit
EOF
cmp "$here/expected.tsv" calls.tsv
awk -F '\t' '
    NR == FNR { if ($13 == 100) event[++n] = $1 FS $2 FS $3; next }
    NF != 33 || $1 != "sample" || $2 != "combined_mosaic" || $17 != 100 { exit 1 }
    { key = $3 FS $4 ":" ($5 + 0) "-" ($6 + 0) FS ($7 + 0); if (key != event[FNR]) exit 1 }
    END { if (n != 4 || FNR != n) exit 1 }
' calls.tsv report.tsv
unzip -tq report.xlsx >/dev/null
unzip -p report.xlsx xl/worksheets/sheet1.xml | grep 'dimension ref="A1:AE4"' >/dev/null
printf 'Results in %s\n' "$work"
