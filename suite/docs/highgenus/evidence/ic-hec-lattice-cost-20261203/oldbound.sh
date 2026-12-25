#!/usr/bin/env bash
# The after binary at the before arm's bounds, on the four rows whose
# bound changed (workspace goal item 29): the same relations, h and
# instance as the before arm, now with the order phase's multiplications
# modulo its CRT primes counted, which the before binary did not report.
# Not benchmark records: no isolation, single runs. [pcc:unverified]
# Usage: oldbound.sh <ca-ic binary> <output directory>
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
: > "$OUT/summary.tsv"
run g10-f11-b3 run --genus 10 --p 11 --source random --seed 1 --bound 3
run g24-f3-b7  run --genus 24 --p 3 --source random --seed 1 --bound 7
run g20-f7-b3  run --genus 20 --p 7 --source random --seed 1 --bound 3
run g24-f5-b4  run --genus 24 --p 5 --source random --seed 1 --bound 4
