#!/usr/bin/env bash
# Field operations in Pohlig-Hellman reports (workspace goal item 28): the
# rho reference on five of run.sh's curves, appended to the same output
# directory (run.sh first). Not benchmark records: no isolation, single
# runs. [pcc:unverified]
# Usage: fieldops.sh <ca-ic binary> <output directory>
set -u
B=${1:?binary}; OUT=${2:?out dir}
mkdir -p "$OUT"
run() {
  local name=$1; shift
  local t0=$(date +%s.%N)
  "$B" hec "$@" --json > "$OUT/$name.json" 2> "$OUT/$name.stderr"
  local code=$?
  local t1=$(date +%s.%N)
  printf '%s\t%s\t%.2f\t%s\n' "$name" "$code" "$(echo "$t1 - $t0" | bc)" "$*" >> "$OUT/summary.tsv"
}
run g12-f5-rho     run --genus 12 --p 5 --source random --seed 1 --subgroup full --rho
run g4-f211-b4-rho run --genus 4 --p 211 --order-from lattice --subgroup full --bsgs-below-bits 4 --rho
run g3-j1-b7-rho   run --genus 3 --seed 1 --subgroup full --bsgs-below-bits 7 --rho
run g4-j6-b7-rho   run --genus 4 --seed 6 --subgroup full --bsgs-below-bits 7 --rho
run g5-j2-b9-rho   run --genus 5 --seed 2 --subgroup full --bsgs-below-bits 9 --rho
