#!/usr/bin/env bash
# Paired A/B: the Enge-Gaudry walk weight-cap on genus-3 hyperelliptic index
# calculus. Arm `cap=0` is the classic unbounded walk (baseline); `cap=W`
# restarts the walk before its accumulated support exceeds W, bounding each
# relation's row weight to ~W+g. Identical instances per (nb, seed).
# Metrics: mean row weight, dense-core size, relation-collection wall, LA wall,
# total wall, mulmods, verified. [pcc:unverified] within-engine A/B.
set -u
cd /home/user/cryptanalysis/suite
BIN=${BIN:-target/release/ca-ic}
OUT=${1:-/tmp/capab}
mkdir -p "$OUT"
NBS=${NBS:-"30 32 34"}
SEEDS=${SEEDS:-"1 2 3"}
CAPS=${CAPS:-"0 8 12 20"}
echo "nb seed cap fb cols meanwt dense_rxc rel_s la_s fb_s tot_s mulmods relations verified"
for nb in $NBS; do
  for s in $SEEDS; do
    for cap in $CAPS; do
      f="$OUT/hec_${nb}_${s}_cap${cap}.json"
      $BIN hec run --model hyperelliptic --genus 3 --source jacobi \
        --n-bits ${nb},56 --seed $s --no-fold --weight-cap $cap \
        --fb-cap 400000 --force --max-seconds 3600 --json 2>/dev/null > "$f"
      python3 -I - "$f" "$nb" "$s" "$cap" <<'PY'
import json,sys
f,nb,s,cap=sys.argv[1:5]
d=json.load(open(f))
st=d['linear_algebra']['stats']
rel=d['relations']['seconds']; la=d['linear_algebra']['seconds']; fbs=d['factor_base']['seconds']
tot=rel+la+fbs
nnz=st.get('input_nonzeros') or 0; rows=st.get('rows_in') or 1
mw=nnz/rows
nrel=st.get('rows_in')
print(f"{nb} {s} {cap} {d['factor_base']['size']} {st['columns_in']} {mw:.2f} {st['dense_rows']}x{st['dense_columns']} {rel:.4f} {la:.4f} {fbs:.4f} {tot:.4f} {st['mulmods']} {nrel} {d['index_calculus']['verified']}")
PY
    done
  done
done
