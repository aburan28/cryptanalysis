#!/usr/bin/env bash
# Rebuild every ZS-2 record from the tested Rust instrument. Run from this directory.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
suite="$here/../../../suite"

cd "$suite"
cargo build --release --example zhang_scale_groups_run
./target/release/examples/zhang_scale_groups_run > "$here/tables.raw"
./target/release/examples/zhang_scale_groups_run --jsonl > "$here/results.jsonl"

cd "$here"
# The fitted exponents the runner printed, for the figures (layout only, no refit).
{
  printf 'family\td\tcontrol\tgamma\tr2\n'
  awk '
    /^# P2 - gamma/        { fam = "s=d"; next }
    /^# ZS-2b - gamma/     { fam = "s=2"; next }
    /^#/                   { if ($0 !~ /gamma/) fam = "" ; next }
    fam != "" && $2 == "2^-20" && ($3 == "telescope" || $3 == "equal-mass") {
      printf "%s\t%s\t%s\t%s\t%s\n", fam, $1, ($3 == "equal-mass" ? "control" : "telescope"), $5, $6
    }
  ' tables.raw
} > gammas.tsv

python3 figures/make_figures.py results.jsonl gammas.tsv
mv -f zs2-concentration.svg zs2-concentration.png figures/ 2>/dev/null || true
./build_pdf.sh
