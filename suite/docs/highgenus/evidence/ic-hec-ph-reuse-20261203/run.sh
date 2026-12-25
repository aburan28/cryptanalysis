#!/usr/bin/env bash
# Relation reuse in Pohlig-Hellman sub-runs (workspace goal item 27):
# the same commands, with the same seeds, on the binary before the change
# and after it. Every run plants D1 at its full order (--subgroup full)
# and solves it prime power by prime power; a prime above the
# baby-step giant-step threshold is solved by an index-calculus sub-run.
# - Relation-lattice curves: the order phase collects relations over a
#   factor base to find h; the sub-run starts from them (after) or
#   collects its own (before).
# - Known-order curves with a lower threshold (--bsgs-below-bits): several
#   sub-runs on one curve; the second starts from the first's relations.
# - Supplied targets: the printed targets of a lattice run back as
#   --d1/--d2 (the held-targets path of item 22).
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
pair() {  # pair <report json> d1|d2
  python3 -c 'import json,sys; m=json.load(open(sys.argv[1]))["instance"][sys.argv[2]]["mumford"]; print(",".join(map(str,m["u"]))+":"+",".join(map(str,m["v"])))' "$1" "$2"
}
: > "$OUT/summary.tsv"
# Relation-lattice curves (orders from the lattice: random curves over
# small fields, above the counting and BSGS caps).
run g12-f5     run --genus 12 --p 5 --source random --seed 1 --subgroup full
run g16-f5     run --genus 16 --p 5 --source random --seed 1 --subgroup full
run g16-f5-rho run --genus 16 --p 5 --source random --seed 1 --subgroup full --rho
run g16-f7     run --genus 16 --p 7 --source random --seed 2 --subgroup full
run g28-f3     run --genus 28 --p 3 --source random --seed 1 --subgroup full
run g32-f3     run --genus 32 --subgroup full
run g20-f7     run --genus 20 --p 7 --source random --seed 1 --subgroup full
# A lattice curve with three index-calculus sub-runs (67, 225601 and 23
# above 2^4).
run g4-f211-b4 run --genus 4 --p 211 --order-from lattice --subgroup full --bsgs-below-bits 4
# Known-order (Jacobi-sum) curves with two or more sub-runs.
run g3-j1-b7   run --genus 3 --seed 1 --subgroup full --bsgs-below-bits 7
run g4-j4-b6   run --genus 4 --seed 4 --subgroup full --bsgs-below-bits 6
run g4-j6-b7   run --genus 4 --seed 6 --subgroup full --bsgs-below-bits 7
run g5-j2-b9   run --genus 5 --seed 2 --subgroup full --bsgs-below-bits 9
# Supplied targets: a lattice run's printed pair back, without the
# logarithm, with another relation stream.
for c in "g16-f5:--genus 16 --p 5 --source random --seed 1" "g32-f3:--genus 32"; do
  name=${c%%:*}; args=${c#*:}
  i="$OUT/$name.json"
  d1=$(pair "$i" d1) && d2=$(pair "$i" d2) || { echo "$name: no target pair" >&2; continue; }
  run "$name-supplied" run $args --run-seed 7 --d1 "$d1" --d2 "$d2"
done
