#!/usr/bin/env bash
# Local development checks of --subgroup full on curves whose group order
# comes only from the relation lattice (workspace goal item 26), on the six
# curves of item 22's evidence (ic-hec-lattice-targets-20261203). A run
# draws D1 inside the subgroup the factor base generates at its full order
# N (from the lattice's multiple h) and solves it by Pohlig-Hellman; a
# second run takes the printed targets back as --d1/--d2 without the
# logarithm; verify checks the planted k and k + 1. Not benchmark records:
# no isolation, single runs. [pcc:unverified]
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
val() {  # val <report json> seed|k|k1
  python3 -c '
import json, sys
v = json.load(open(sys.argv[1]))
w = sys.argv[2]
print(v["seed"] if w == "seed" else int(v["instance"]["planted_k"]) + (w == "k1"))' "$1" "$2"
}
base() {  # base <report json>: the --base-point argument, or nothing
  python3 -c 'import json,sys; b=(json.load(open(sys.argv[1]))["shape"].get("base_point") or {}).get("arg"); print("--base-point " + b if b else "")' "$1"
}
: > "$OUT/summary.tsv"
G2="--p 211 --f 1,1,2,3,0,1 --order-from lattice"
Q103="--model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27 --order-from lattice"
for curve in "g2-f211:$G2" \
             "g32-f3-auto:--genus 32" \
             "trigonal-g4:--model trigonal --genus 4 --source random --order-from lattice" \
             "picard:--model picard --source random --order-from lattice" \
             "c34:--model c34 --source random --order-from lattice" \
             "pq-f103:$Q103" \
             "c34-p47-count:--model c34 --field 47 --c34 0:0:5,0,0,0,1 --order-from count"; do
  name=${curve%%:*}; args=${curve#*:}
  run "$name-full" run $args --subgroup full
  i="$OUT/$name-full.json"
  d1=$(pair "$i" d1) && d2=$(pair "$i" d2) || { echo "$name: no target pair" >&2; continue; }
  # Back at the full run's seed (a random curve is fixed by it) with
  # another relation stream, without the logarithm.
  s="--seed $(val "$i" seed)"
  run "$name-supplied" run $args $s --run-seed 7 $(base "$i") --d1 "$d1" --d2 "$d2"
  run "$name-verify" verify $args $s $(base "$i") --d1 "$d1" --d2 "$d2" --k "$(val "$i" k)"
  run "$name-verify-k+1" verify $args $s $(base "$i") --d1 "$d1" --d2 "$d2" --k "$(val "$i" k1)"
done
# Rho alone on the genus-2 curve, and the stopped instance.
run "g2-f211-full-rho" rho $G2 --subgroup full
run "g2-f211-full-instance" instance $G2 --subgroup full
