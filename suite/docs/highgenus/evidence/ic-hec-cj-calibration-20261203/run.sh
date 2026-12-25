#!/usr/bin/env bash
# Matched before/after panel for the c_J calibration (workspace goal item
# 25). The same commands and seeds run on two binaries: the calibration
# drawing 65 random classes (before) and two random classes plus a chain
# of additions (after). Everything but field_ops.c_j and the counters it
# leaked into must agree. Not benchmark records: no isolation, single
# runs. [pcc:unverified]
# Usage: run.sh <ca-ic binary> <output directory>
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
run hec-g2-jacobi        run --genus 2
run hec-g3-random        run --genus 3 --n-bits 30,40
run hec-g6-jacobi        run --genus 6
run hec-g12-random       run --genus 12 --n-bits 16,24
run hec-g2-char2         run --genus 2 --field 2^7 --rho
run picard-jacobi        run --model picard
run quartic-y4-jacobi    run --model quartic-y4
run trigonal-g4          run --model trigonal --genus 4
run c34-f307             run --model c34 --field 307
run pq-f103-custom       run --model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27
run pq-f31-random        run --model plane-quartic --field 31
run hec-g3-full-ph       run --genus 3 --n-bits 30,40 --subgroup full --rho
run pq-subfield-5e29     rho --model plane-quartic --source subfield --field 5^29 --n-bits 16,24
run hec-g2-ss-p128       rho --source supersingular --genus 2 --p-bits 128 --n-bits 20,28
run hec-g5-ss-p256       rho --source supersingular --genus 5 --p-bits 256 --n-bits 20,22
run picard-ss-p256       rho --model picard --source supersingular --p-bits 256 --n-bits 16,20
run c34-ss-p256          rho --model c34 --source supersingular --p-bits 256 --n-bits 16,20
run pq-ss-p256           rho --model plane-quartic --source supersingular --p-bits 256 --n-bits 16,20
