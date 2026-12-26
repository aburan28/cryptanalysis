#!/usr/bin/env bash
# The genera the final matrix had not reached when a container restart
# killed it (19:30 UTC): the killed sweeps' cells up to then are in their
# .stderr (trigonal 23-28, superelliptic m = 4 up to 29, superelliptic
# 2-10), and these sweeps run the rest, three side by side.
# [pcc:unverified]
# Usage: matrix_resume.sh <ca-ic binary> <output directory> [limit seconds]
set -u
B=${1:?binary}; OUT=${2:?out dir}; LIMIT=${3:-14400}
for k in trigonal-23-32 super-m4 super-default; do
  printf '%s\tkilled\t\t(container restart; cells up to then in the .stderr)\n' "$k" >> "$OUT/summary.tsv"
done
run() {
  local name=$1; shift
  local t0=$(date +%s.%N)
  timeout "$LIMIT" "$B" hec "$@" --json > "$OUT/$name.json" 2> "$OUT/$name.stderr"
  local code=$?
  local t1=$(date +%s.%N)
  printf '%s\t%s\t%.2f\t%s\n' "$name" "$code" "$(echo "$t1 - $t0" | bc)" "$*" >> "$OUT/summary.tsv"
}
run trigonal-29-32 sweep --models trigonal --genera 29..32 &
run super-m4-30-32 sweep --models superelliptic --m 4 --genera 30..32 &
( run super-default-11-12 sweep --models superelliptic --genera 11..12
  run three-point sweep --models three-point --genera 3,5 ) &
wait
