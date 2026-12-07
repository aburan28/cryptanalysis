#!/usr/bin/env bash
# Local development checks of supplied targets on curves whose group order
# comes only from the relation lattice in `ca-ic hec` (workspace goal item
# 22). A run plants its own target after the lattice and prints it; a second
# run (another relation stream, or for the plane quartic another working
# model) takes the pairs back as --d1/--d2 and never sees the logarithm.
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
seed() {  # seed <report json>: the curve's seed (a run may redraw a random curve)
  python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["seed"])' "$1"
}
base() {  # base <report json>: the --base-point argument, or nothing
  python3 -c 'import json,sys; b=(json.load(open(sys.argv[1]))["shape"].get("base_point") or {}).get("arg"); print("--base-point " + b if b else "")' "$1"
}
: > "$OUT/summary.tsv"
G2="--p 211 --f 1,1,2,3,0,1 --order-from lattice"
Q103="--model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27 --order-from lattice"
# name : arguments of both runs : arguments of the second run only.
for curve in "g2-f211:$G2:--run-seed 7" \
             "g32-f3-auto:--genus 32:--run-seed 7" \
             "trigonal-g4:--model trigonal --genus 4 --source random --order-from lattice:--run-seed 7" \
             "picard:--model picard --source random --order-from lattice:--run-seed 7" \
             "c34:--model c34 --source random --order-from lattice:--run-seed 7" \
             "pq-f103:$Q103:--seed 9"; do
  name=${curve%%:*}; rest=${curve#*:}; args=${rest%%:*}; second=${rest#*:}
  run "$name-planted" run $args
  i="$OUT/$name-planted.json"
  d1=$(pair "$i" d1) && d2=$(pair "$i" d2) || { echo "$name: no target pair" >&2; continue; }
  # Read back at the planted run's seed (a random curve may have been
  # redrawn) with another relation stream; the plane quartic (custom) at
  # seed 9, another working model.
  [ "$second" = "--run-seed 7" ] && second="--seed $(seed "$i") $second"
  run "$name-supplied" run $args $second $(base "$i") --d1 "$d1" --d2 "$d2"
done
# Genus 2: `instance` holds the targets (status stopped, n null), and rho
# alone solves them after the lattice.
i="$OUT/g2-f211-planted.json"
d1=$(pair "$i" d1); d2=$(pair "$i" d2)
run "g2-f211-held-instance" instance $G2 --d1 "$d1" --d2 "$d2"
run "g2-f211-rho-supplied" rho $G2 --run-seed 7 --d1 "$d1" --d2 "$d2"
# A D1 of composite order: planted at its full order against the counted
# #Jac, then solved with only the lattice's h (Pohlig-Hellman).
run "g2-f211-full-planted" instance --p 211 --f 1,1,2,3,0,1 --subgroup full
i="$OUT/g2-f211-full-planted.json"
run "g2-f211-full-supplied" run $G2 --d1 "$(pair "$i" d1)" --d2 "$(pair "$i" d2)"
# Control: the plane-quartic pairs read at another rational point (0:28),
# a different problem, so the planted logarithm is not expected back.
i="$OUT/pq-f103-planted.json"
run "pq-f103-other-base-control" run $Q103 --seed 9 --base-point 0:28 --d1 "$(pair "$i" d1)" --d2 "$(pair "$i" d2)"
