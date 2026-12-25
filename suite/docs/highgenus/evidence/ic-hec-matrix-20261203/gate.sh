#!/usr/bin/env bash
# Which BSGS order searches can end unique (workspace goal item 31): random
# curves, `hec inspect --order-from bsgs` (the search runs whatever its
# width) and `--order-from auto` (where the gate of 2*q^g applies), on the
# binary with the gate. Not benchmark records: no isolation, single runs.
# [pcc:unverified]
# Usage: gate.sh <ca-ic binary> <output directory> [done summary.tsv]
# A third argument skips the cells whose two arms that summary already has
# (the second part of the study ran on the binary with the product cap).
set -u
B=${1:?binary}; OUT=${2:?out dir}; DONE=${3:-/dev/null}
mkdir -p "$OUT"
cells() {
  for g in 2 3 4 5 6 7 8 9 10 11 12 13 14; do
    for p in 3 5 7 11 17 31 61 101 211 401 1009 3001 10007 30011 100003; do
      for s in 1 2; do echo "hyperelliptic $g $p $s --genus $g --p $p --source random --seed $s"; done
    done
  done
  for g in 3 4 5 6 7 8; do
    for p in 7 13 19 37 61 103 211 409; do
      for s in 1 2; do echo "trigonal $g $p $s --model trigonal --genus $g --field $p --seed $s"; done
    done
  done
  for m in 3 4; do
    for g in 3 4 6 7 9; do
      for p in 7 13 37 61 103 211 409; do
        echo "super-m$m $g $p 1 --model superelliptic --m $m --genus $g --field $p --seed 1"
      done
    done
  done
  for model in picard quartic-y4 plane-quartic c34; do
    for p in 13 37 103 307 1009 3001 10007; do
      echo "$model 3 $p 1 --model $model --field $p --seed 1"
    done
  done
}
one() {
  local name=$1 g=$2 p=$3 s=$4; shift 4
  local tag="$name-g$g-p$p-s$s"
  [ "$(grep -cP "\t$tag\t" "$DONE")" -ge 2 ] && return 0
  for of in bsgs auto; do
    local t0=$(date +%s.%N)
    timeout 300 "$B" hec inspect "$@" --order-from $of --json > "$OUT/$tag-$of.json" 2> "$OUT/$tag-$of.stderr"
    local code=$?
    local t1=$(date +%s.%N)
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.2f\n' "$name" "$g" "$p" "$s" "$of" "$tag" "$code" "$(echo "$t1 - $t0" | bc)" >> "$OUT/summary.tsv"
  done
}
export -f one; export B OUT DONE
: > "$OUT/summary.tsv"
cells | xargs -P 2 -L 1 bash -c 'one "$@"' _
echo GATE_DONE
