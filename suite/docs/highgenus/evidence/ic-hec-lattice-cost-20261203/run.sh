#!/usr/bin/env bash
# The cost of the relation-lattice order phase (workspace goal item 29):
# the same commands, with the same seeds, on the binary before and after
# the change. Every curve's group order comes only from the relation
# lattice (random curves over small fields, or --order-from lattice): the
# run builds a factor base under the lattice cap, collects relations,
# takes h from sampled minors, and checks it against every place.
# - --subgroup full: D1 at its full order inside the factor base's
#   subgroup, solved by Pohlig-Hellman (index-calculus sub-runs start from
#   the order phase's relations, item 27);
# - prime subgroup (the default): the largest prime of h, solved directly.
# Not benchmark records: no isolation, single runs. [pcc:unverified]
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
Q103="--model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27 --order-from lattice"
for c in "g12-f5:--genus 12 --p 5 --source random --seed 1" \
         "g16-f5:--genus 16 --p 5 --source random --seed 1" \
         "g16-f7:--genus 16 --p 7 --source random --seed 2" \
         "g20-f7:--genus 20 --p 7 --source random --seed 1" \
         "g28-f3:--genus 28 --p 3 --source random --seed 1" \
         "g32-f3:--genus 32" \
         "g4-f211:--genus 4 --p 211 --order-from lattice" \
         "trigonal-g4:--model trigonal --genus 4 --source random --order-from lattice" \
         "picard:--model picard --source random --order-from lattice" \
         "c34:--model c34 --source random --order-from lattice" \
         "pq-f103:$Q103"; do
  name=${c%%:*}; args=${c#*:}
  run "$name-full" run $args --subgroup full
  run "$name" run $args
done
# Further lattice curves, prime subgroup only.
run g8-f17  run --genus 8 --p 17 --source random --seed 1
run g10-f11 run --genus 10 --p 11 --source random --seed 1
run g20-f5  run --genus 20 --p 5 --source random --seed 1
run g24-f3  run --genus 24 --p 3 --source random --seed 1
run g24-f5  run --genus 24 --p 5 --source random --seed 1
