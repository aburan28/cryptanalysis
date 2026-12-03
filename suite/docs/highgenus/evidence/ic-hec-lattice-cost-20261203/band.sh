#!/usr/bin/env bash
# Index calculus against Pollard rho on relation-lattice curves (workspace
# goal item 29): the prime-subgroup runs of run.sh whose subgroup has at
# most 30 bits, with --rho, on the after binary. The order phase's
# multiplications modulo its CRT primes are native work outside the
# additions; band_table.py prices them on the AGENTS.md §5a band.
# Not benchmark records: no isolation, single runs. [pcc:unverified]
# Usage: band.sh <ca-ic binary> <output directory>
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
Q103="--model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27 --order-from lattice"
for c in "g8-f17:--genus 8 --p 17 --source random --seed 1" \
         "g10-f11:--genus 10 --p 11 --source random --seed 1" \
         "g12-f5:--genus 12 --p 5 --source random --seed 1" \
         "g16-f5:--genus 16 --p 5 --source random --seed 1" \
         "g16-f7:--genus 16 --p 7 --source random --seed 2" \
         "g20-f5:--genus 20 --p 5 --source random --seed 1" \
         "g24-f3:--genus 24 --p 3 --source random --seed 1" \
         "g24-f5:--genus 24 --p 5 --source random --seed 1" \
         "g28-f3:--genus 28 --p 3 --source random --seed 1" \
         "g4-f211:--genus 4 --p 211 --order-from lattice" \
         "trigonal-g4:--model trigonal --genus 4 --source random --order-from lattice" \
         "picard:--model picard --source random --order-from lattice" \
         "c34:--model c34 --source random --order-from lattice" \
         "pq-f103:$Q103"; do
  name=${c%%:*}; args=${c#*:}
  run "$name-rho" run $args --rho
done
