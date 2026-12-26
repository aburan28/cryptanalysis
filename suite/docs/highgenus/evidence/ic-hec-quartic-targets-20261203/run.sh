#!/usr/bin/env bash
# Local development checks of plane-quartic supplied targets in `ca-ic hec`
# (workspace goal item 21): `instance` prints the base point P0 and each
# target's (u, v), the class [D - deg u·P0] on the curve as given; `run`
# takes them back as --base-point/--d1/--d2 and never sees the logarithm.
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
pair() {  # pair <instance json> d1|d2
  python3 -c 'import json,sys; m=json.load(open(sys.argv[1]))["instance"][sys.argv[2]]["mumford"]; print(",".join(map(str,m["u"]))+":"+",".join(map(str,m["v"])))' "$1" "$2"
}
base() {  # base <instance json>
  python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["shape"]["base_point"]["arg"])' "$1"
}
: > "$OUT/summary.tsv"
Q103="--model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27"
KLEIN="--model plane-quartic --field 23 --quartic 0,1,0,0,0,0,0,0,0,1,0,1,0,0,0"
# name : instance-only arguments : arguments of both (--subgroup full plants
# its own target, so the run leaves it out and solves D1's exact order by
# Pohlig-Hellman).
for curve in "f103-custom::$Q103" \
             "f31-random::--model plane-quartic --field 31 --n-bits 8,20" \
             "f2e5-random::--model plane-quartic --field 2^5 --n-bits 8,20" \
             "f3e3-random::--model plane-quartic --field 3^3 --n-bits 8,20" \
             "klein-f23-full:--subgroup full:$KLEIN"; do
  name=${curve%%:*}; rest=${curve#*:}; only=${rest%%:*}; args=${rest#*:}
  run "$name-instance" instance $args $only
  i="$OUT/$name-instance.json"
  d1=$(pair "$i" d1) && d2=$(pair "$i" d2) && bp=$(base "$i") || { echo "$name: no target pair" >&2; continue; }
  run "$name-run" run $args --base-point "$bp" --d1 "$d1" --d2 "$d2"
done
# The custom curve again with other seeds (another working model, so another
# default P0): with the printed base point, and without it (control: the run
# then reads the same pairs at its own P0, a different problem).
i="$OUT/f103-custom-instance.json"
d1=$(pair "$i" d1); d2=$(pair "$i" d2); bp=$(base "$i")
for seed in 1 9; do
  run "f103-custom-seed$seed-run" run $Q103 --seed $seed --base-point "$bp" --d1 "$d1" --d2 "$d2"
  run "f103-custom-seed$seed-control" run $Q103 --seed $seed --d1 "$d1" --d2 "$d2"
done
# A base point chosen by the user: instance at seed 9 with P0 fixed, solved at
# seed 1 with the same P0.
run "f103-given-instance" instance $Q103 --seed 9 --base-point "$bp"
i="$OUT/f103-given-instance.json"
run "f103-given-run" run $Q103 --seed 1 --base-point "$bp" --d1 "$(pair "$i" d1)" --d2 "$(pair "$i" d2)"
# Control: the f103 pairs read at another rational point (the first by x
# other than the printed base point): a different problem, so the planted
# logarithm is not expected back.
other=$(python3 - "$Q103" "$bp" <<'PY'
import sys
args = sys.argv[1].split()
p = int(args[args.index("--field") + 1])
f = [int(c) for c in args[args.index("--quartic") + 1].split(",")]
mons = [(a, b, 4 - a - b) for a in range(4, -1, -1) for b in range(4 - a, -1, -1)]
skip = tuple(int(c) for c in sys.argv[2].split(":"))
for x in range(p):
    for y in range(p):
        if (x, y) != skip and sum(c * pow(x, a, p) * pow(y, b, p) for c, (a, b, _) in zip(f, mons)) % p == 0:
            print(f"{x}:{y}")
            sys.exit()
PY
)
run "f103-other-base-control" run $Q103 --base-point "$other" --d1 "$d1" --d2 "$d2"
