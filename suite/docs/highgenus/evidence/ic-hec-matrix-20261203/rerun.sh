#!/usr/bin/env bash
# The `auto` arm again, on the final binary, for the cells of the first part
# of gate.sh where `auto` ran a BSGS search (the product cap changes only
# those). Not benchmark records: no isolation, single runs. [pcc:unverified]
# Usage: rerun.sh <ca-ic binary> <cells file> <output directory>
set -u
B=${1:?binary}; CELLS=${2:?cells}; OUT=${3:?out dir}
mkdir -p "$OUT"; : > "$OUT/summary.tsv"
while read -r name g p s args; do
  tag="$name-g$g-p$p-s$s"
  t0=$(date +%s.%N)
  timeout 300 "$B" hec inspect $args --order-from auto --json > "$OUT/$tag-auto.json" 2> "$OUT/$tag-auto.stderr"
  code=$?
  printf '%s\t%s\t%s\t%s\tauto\t%s\t%s\t%.2f\n' "$name" "$g" "$p" "$s" "$tag" "$code" "$(echo "$(date +%s.%N) - $t0" | bc)" >> "$OUT/summary.tsv"
done < "$CELLS"
echo RERUN_DONE
