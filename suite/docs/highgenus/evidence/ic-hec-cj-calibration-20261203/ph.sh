#!/usr/bin/env bash
# Pohlig-Hellman group-operation accounting (workspace goal item 25): runs
# whose large digits are solved by index-calculus and rho sub-runs. Before
# the fix the sub-runs' group operations were missing from group_ops_here,
# the method totals and group_ops_total (compare out-after/hec-g3-full-ph,
# the same command one commit earlier). [pcc:unverified]
# Usage: ph.sh <ca-ic binary> <output directory>
set -u
B=${1:?binary}; OUT=${2:?out dir}
mkdir -p "$OUT"
: > "$OUT/summary.tsv"
p() {
  local name=$1; shift
  "$B" hec "$@" --json > "$OUT/$name.json" 2> "$OUT/$name.stderr"
  printf '%s\t%s\t%s\n' "$name" "$?" "$*" >> "$OUT/summary.tsv"
}
p hec-g3-full-ph run --genus 3 --n-bits 30,40 --subgroup full --rho
p hec-g4-full-ph run --genus 4 --n-bits 30,40 --subgroup full --rho
