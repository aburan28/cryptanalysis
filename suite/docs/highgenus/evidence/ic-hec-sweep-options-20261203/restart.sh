#!/usr/bin/env bash
# The restarted Jacobi-sum search (workspace goal item 30): families whose
# new part is smaller than the genus (Picard y^3 = x^4 + a, y^4 = x^3 + a,
# genus-4 y^2 = x^9 + a) at 24..32 bits, and the same families at their
# default sizes, whose instances must not change. Run on a binary without
# the restart (72729a89f) and one with it. Not benchmark records: no
# isolation, single runs. [pcc:unverified]
# Usage: restart.sh <ca-ic binary> <output directory>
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
run picard-24-32 run --model picard --n-bits 24,32
run quartic-y4-24-32 run --model quartic-y4 --n-bits 24,32
run x9-g4-24-32 run --genus 4 --n-bits 24,32
run picard-default run --model picard
run quartic-y4-default run --model quartic-y4
run x9-g4-default run --genus 4
run picard-full-24-32 run --model picard --n-bits 24,32 --subgroup full
