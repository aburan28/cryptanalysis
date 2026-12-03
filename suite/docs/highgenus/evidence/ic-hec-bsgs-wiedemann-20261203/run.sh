#!/usr/bin/env bash
# Local development checks of `ca-ic hec` exact orders by baby-step
# giant-step, `--order-from`, and the Wiedemann finish (not benchmark
# records: no isolation, single runs). [pcc:unverified]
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
Q5=9,78,59,29,73,97,20,49,7,64,96,15,8,43,27
KLEIN=0,1,0,0,0,0,0,0,0,1,0,1,0,0,0
: > "$OUT/summary.tsv"
# BSGS against point counting (same curve: genus 2 and 3 over F_101).
run g2-f101-bsgs     run --source random --genus 2 --p 101 --n-bits 8,20 --order-from bsgs
run g2-f101-count    run --source random --genus 2 --p 101 --n-bits 8,20 --order-from count
run g3-f101-bsgs     run --source random --genus 3 --p 101 --n-bits 8,20 --order-from bsgs
run g3-f101-count    run --source random --genus 3 --p 101 --n-bits 8,20 --order-from count
# BSGS against the relation lattice (genus 5 over F_101; a plane quartic over F_103).
run g5-f101-bsgs     run --source random --genus 5 --p 101 --n-bits 8,20 --order-from bsgs
run g5-f101-lattice  run --source random --genus 5 --p 101 --n-bits 8,20 --order-from lattice
run pq-f103-auto     run --model plane-quartic --seed 5 --rho
run pq-f103-q5-bsgs  run --model plane-quartic --field 103 --quartic $Q5 --order-from bsgs
run pq-f103-q5-lattice run --model plane-quartic --field 103 --quartic $Q5 --order-from lattice
run pq-f307-auto     run --model plane-quartic --field 307 --n-bits 12,24
run klein-f23-bsgs   run --model plane-quartic --field 23 --quartic $KLEIN --subgroup full --order-from bsgs
# Beyond the counting cap, by default.
run g2-p1e6-rho      rho --source random --genus 2 --p 1000003 --n-bits 8,30
run g2-p1e7-instance instance --source random --genus 2 --p 10000019 --n-bits 8,30
run g2-p1e8-instance instance --source random --genus 2 --p 100000007 --n-bits 8,30
run c34-f307-rho     rho --model c34 --source random --p 307 --n-bits 8,30
run pq-f10007-instance instance --model plane-quartic --field 10007 --n-bits 8,20
run pq-f30011-instance instance --model plane-quartic --field 30011 --n-bits 8,20
run g3-p100003-instance instance --source random --genus 3 --p 100003 --n-bits 8,30
run g4-p1009-instance instance --source random --genus 4 --p 1009 --n-bits 8,40
run g4-p3001-instance instance --source random --genus 4 --p 3001 --n-bits 8,40
# Wiedemann on a 2016-column core (factor base above the default cap).
run g3-wiedemann     run --genus 3 --n-bits 40,48 --relations walk --fb-cap 20000
run g3-dense         run --genus 3 --n-bits 36,44 --relations walk
