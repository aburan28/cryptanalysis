#!/usr/bin/env bash
# Local development checks of the supersingular source on the plane-quartic
# (forms) and C3,4 engines (workspace goal item 24): the Picard curve
# y^3 = x^4 + a, p = 11 mod 12, #Jac = (p + 1)^3, as Y^3 Z = X^4 + a Z^4 and
# as y^3 + x^4 + a = 0. Not benchmark records: no isolation, single runs.
# [pcc:unverified]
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
field() {  # field <instance json> d1|d2|k|k1|base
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

# 1. The closed form against each engine's own point count of the same
#    curve (custom input, --subgroup full so the whole order is reported).
for pa in 11:1 23:2 47:5; do
  p=${pa%%:*}; a=${pa#*:}; na=$((p - a)); m1=$((p - 1))
  run "count-pq-p$p" instance --model plane-quartic --field $p \
    --quartic $m1,0,0,0,0,0,0,0,0,0,0,1,0,0,$na --order-from count --subgroup full
  # The C3,4 count is capped near q = 40 (calibrated cost): p = 47 is a
  # usage row below.
  [ $p -lt 40 ] && run "count-c34-p$p" instance --model c34 --field $p \
    --c34 0:0:$a,0,0,0,1 --order-from count --subgroup full
  run "count-picard-p$p" instance --model picard --field $p --f $a,0,0,0,1 \
    --order-from count --subgroup full
done

# 2. Index calculus on the same supersingular curve in three engines.
for p in 563 1031 2063; do
  for m in picard c34 plane-quartic; do
    run "ic-$m-p$p" run --model $m --source supersingular --p $p --n-bits 4,12
  done
done
# Pohlig-Hellman on the full (p + 1)^3-torsion-free part: N = p + 1.
run "ph-plane-quartic-p1031-full" run --model plane-quartic --source supersingular \
  --p 1031 --n-bits 4,12 --subgroup full

# 3. Large fields: instance at 64, 128 and 256 bits; rho at a 16-20 bit N.
for bits in 64 128 256; do
  for m in plane-quartic c34; do
    run "inst-$m-p$bits" instance --model $m --source supersingular --p-bits $bits --n-bits 16,20
    run "rho-$m-p$bits" rho --model $m --source supersingular --p-bits $bits --n-bits 16,20
  done
done
# A large N: the N-first construction (p = -1 mod 12N) at 128 bits.
run "inst-plane-quartic-p128-n100" instance --model plane-quartic --source supersingular \
  --p-bits 128 --n-bits 100,112

# 4. Target round trips: instance -> --base-point/--d1/--d2 -> solve, verify.
for t in "pq-p64:rho:--model plane-quartic --source supersingular --p-bits 64 --n-bits 16,20" \
         "c34-p563:run:--model c34 --source supersingular --p 563 --n-bits 4,12" \
         "pq-p563:run:--model plane-quartic --source supersingular --p 563 --n-bits 4,12"; do
  name=${t%%:*}; rest=${t#*:}; cmd=${rest%%:*}; args=${rest#*:}
  run "$name-instance" instance $args
  i="$OUT/$name-instance.json"
  d1=$(field "$i" d1) && d2=$(field "$i" d2) || { echo "$name: no target pair" >&2; continue; }
  bp=$(field "$i" base)
  run "$name-$cmd" $cmd $args $bp --d1 "$d1" --d2 "$d2"
  run "$name-verify" verify $args $bp --d1 "$d1" --d2 "$d2" --k "$(field "$i" k)"
  run "$name-verify-k+1" verify $args $bp --d1 "$d1" --d2 "$d2" --k "$(field "$i" k1)"
done

# 5. Usage errors (exit 2): an extension field (read as F_p before this
#    item), p = 1 mod 12, and a model the source does not cover.
run "usage-field-ext" instance --model plane-quartic --source supersingular --field 11^3
run "usage-picard-field-ext" instance --model picard --source supersingular --field 11^3
run "usage-p13" instance --model c34 --source supersingular --p 13
run "usage-trigonal" instance --model trigonal --genus 4 --source supersingular
# Over the C3,4 counting cap, `--order-from count` falls back to the lattice,
# which gives no order for --subgroup full before relations.
run "usage-c34-count-p47-full" instance --model c34 --field 47 --c34 0:0:5,0,0,0,1 \
  --order-from count --subgroup full
