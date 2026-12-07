#!/usr/bin/env bash
# Paired A/B: structured Gaussian elimination (dense core) vs iterative
# Wiedemann on identical genus-3 hyperelliptic index-calculus instances.
# Metric: la_seconds (wall of the linear-algebra phase) and the deterministic
# mulmods count from linear_algebra.stats. Fold is off on both arms (null for
# hyperelliptic). [pcc:unverified] — within-engine A/B on a shared container.
set -u
BIN=${BIN:-target/release/ca-ic}
OUT=${1:-/tmp/ab}
mkdir -p "$OUT"
NBS=${NBS:-"30 32 34 36"}
SEEDS=${SEEDS:-"1 2 3"}
echo "nb seed arm fb cols dense_rxc input_nnz mulmods la_s rel_s tot_s verified"
for nb in $NBS; do
  for s in $SEEDS; do
    for arm in dense wiedemann; do
      flag=""; [ "$arm" = wiedemann ] && flag="--wiedemann"
      f="$OUT/hec_${nb}_${s}_${arm}.json"
      $BIN hec run --model hyperelliptic --genus 3 --source jacobi \
        --n-bits ${nb},56 --seed $s --no-fold $flag --fb-cap 400000 --force \
        --max-seconds 3600 --json 2>/dev/null > "$f"
      python3 -I - "$f" "$nb" "$s" "$arm" <<'PY'
import json,sys
f,nb,s,arm=sys.argv[1:5]
d=json.load(open(f))
st=d['linear_algebra']['stats']; fb=d['factor_base']
la=d['linear_algebra']['seconds']; rel=d['relations']['seconds']; fbs=d['factor_base']['seconds']
tot=la+rel+fbs
print(f"{nb} {s} {arm} {fb['size']} {st['columns_in']} {st['dense_rows']}x{st['dense_columns']} {st.get('input_nonzeros')} {st['mulmods']} {la:.4f} {rel:.4f} {tot:.4f} {d['index_calculus']['verified']}")
PY
    done
  done
done
