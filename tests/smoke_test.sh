#!/bin/sh
set -eu

build_dir="${1:-build}"
work_dir="$(mktemp -d "${TMPDIR:-/tmp}/orcost-smoke.XXXXXX")"
trap 'rm -rf "$work_dir"' EXIT HUP INT TERM

"$build_dir/bin/eoc_preprocess" tests/data.graph "$work_dir/data.eoc" >/dev/null
"$build_dir/bin/orcost" tests/data.graph tests/query.graph \
  --data-edge-orbit "$work_dir/data.eoc" \
  --output-limit 1000 --timeout 30 --output-dir "$work_dir/results" >/dev/null

result="$work_dir/results/data_query.csv"
matches="$(awk -F, 'NR == 2 {print $8}' "$result")"
if [ "$matches" != "60" ]; then
  echo "smoke test failed: expected 60 matches, got $matches" >&2
  exit 1
fi
printf 'ORCOST smoke test passed (60 matches).\n'
