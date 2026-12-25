#!/usr/bin/env bash
# Local development checks of supplied targets on every instance source and
# of `ca-ic hec verify` (workspace goal item 23). For each curve, `instance`
# plants and prints its targets; a solve (index calculus, or rho where index
# calculus is refused for its cost) takes them back as --d1/--d2 without the
# logarithm; `verify` checks the planted k (expected to hold) and k + 1
# (expected to fail, exit 1). Not benchmark records: no isolation, single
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
field() {  # field <instance json> d1|d2|k|base
  python3 - "$1" "$2" <<'PY'
import json, sys
v = json.load(open(sys.argv[1]))
what = sys.argv[2]
if what == "k":
    print(v["instance"]["planted_k"])
elif what == "k1":
    print(int(v["instance"]["planted_k"]) + 1)
elif what == "base":
    b = (v["shape"].get("base_point") or {}).get("arg")
    print("--base-point " + b if b else "")
else:
    m = v["instance"][what]["mumford"]
    s = lambda a: ",".join(x if isinstance(x, str) else str(x) for x in a)
    print(s(m["u"]) + ":" + s(m["v"]))
PY
}
: > "$OUT/summary.tsv"
# Regression: the default Jacobi-sum source ignored --d1/--d2 and solved its
# own instance. A pair off the curve must now be a usage error (exit 2).
run "jacobi-g2-off-curve" run --genus 2 --d1 1,1:5 --d2 1,1:5
# name : solve command : curve arguments
for curve in "jacobi-hec-g2:run:--genus 2" \
             "jacobi-hec-g3:run:--genus 3" \
             "jacobi-hec-g6:run:--genus 6" \
             "jacobi-picard:run:--model picard" \
             "jacobi-three-point:rho:--model three-point --genus 3" \
             "jacobi-picard-p128:rho:--source jacobi --model picard --p-bits 128 --n-bits 20,24" \
             "supersingular-hec-g3-p128:rho:--source supersingular --genus 3 --p-bits 128 --n-bits 20,22" \
             "subfield-hec-f3e61:rho:--source subfield --field 3^61 --genus 2 --n-bits 20,24" \
             "subfield-pq-f5e29:rho:--model plane-quartic --source subfield --field 5^29 --n-bits 16,24" \
             "custom-pq-f103:run:--model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27"; do
  name=${curve%%:*}; rest=${curve#*:}; cmd=${rest%%:*}; args=${rest#*:}
  run "$name-instance" instance $args
  i="$OUT/$name-instance.json"
  d1=$(field "$i" d1) && d2=$(field "$i" d2) || { echo "$name: no target pair" >&2; continue; }
  bp=$(field "$i" base)
  run "$name-$cmd" $cmd $args $bp --d1 "$d1" --d2 "$d2"
  run "$name-verify" verify $args $bp --d1 "$d1" --d2 "$d2" --k "$(field "$i" k)"
  run "$name-verify-k+1" verify $args $bp --d1 "$d1" --d2 "$d2" --k "$(field "$i" k1)"
done
# A relation-lattice curve: no N before relations, the equation alone.
G2="--p 211 --f 1,1,2,3,0,1 --order-from lattice"
run "lattice-g2-planted" run $G2
i="$OUT/lattice-g2-planted.json"
run "lattice-g2-verify" verify $G2 --d1 "$(field "$i" d1)" --d2 "$(field "$i" d2)" --k "$(field "$i" k)"
run "lattice-g2-verify-k+1" verify $G2 --d1 "$(field "$i" d1)" --d2 "$(field "$i" d2)" --k "$(field "$i" k1)"
