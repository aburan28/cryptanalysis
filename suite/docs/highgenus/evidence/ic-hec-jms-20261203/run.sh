#!/usr/bin/env bash
# Index calculus on the JMS genus-31 curves with `ca-ic hec run`, from suite/:
#   docs/highgenus/evidence/ic-hec-jms-20261203/run.sh [C62|C93|C124] [outdir]
# Seed 1 plants D2 = k*D1 in the order-r subgroup (run seed = curve seed = 1);
# the relation file makes an interrupted run resumable with the same command.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
name="${1:-C62}"
out="${2:-.}"
bin="${CA_IC:-target/release/ca-ic}"
eval "$(python3 "$here/jms_curves.py" --shell "$name")"
case "$name" in
  C62)  extra=(--max-trials 100000000) ;;
  C93)  extra=(--max-trials 2000000000) ;;
  C124) extra=(--bound 5 --force --max-trials 9000000000) ;;
  *) echo "usage: $0 C62|C93|C124 [outdir]" >&2; exit 2 ;;
esac
lower="$(echo "$name" | tr 'A-Z' 'a-z')"
mkdir -p "$out"
"$bin" hec run --source custom --field "$FLD" --f "$F" --h "$H" --order "$ORD" \
  "${extra[@]}" --progress 120 --relations-file "$out/$lower.rel" \
  --json --out "$out/$lower-run.json"
