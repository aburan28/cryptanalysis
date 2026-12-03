#!/usr/bin/env bash
# The `ic hec` functional matrix (workspace goal item 31): every model
# across the genera it takes in 2..32, default options, seed 1. Each sweep
# has a 20-minute limit (exit 124 when it is reached; the cells finished by
# then are in its .stderr). Not benchmark records: no isolation, single
# runs. [pcc:unverified]
# Usage: matrix.sh <ca-ic binary> <output directory>
set -u
B=${1:?binary}; OUT=${2:?out dir}
mkdir -p "$OUT"
run() {
  local name=$1; shift
  local t0=$(date +%s.%N)
  timeout 1200 "$B" hec "$@" --json > "$OUT/$name.json" 2> "$OUT/$name.stderr"
  local code=$?
  local t1=$(date +%s.%N)
  printf '%s\t%s\t%.2f\t%s\n' "$name" "$code" "$(echo "$t1 - $t0" | bc)" "$*" >> "$OUT/summary.tsv"
}
: > "$OUT/summary.tsv"
run hyperelliptic sweep --models hyperelliptic --genera 2..32
run hyperelliptic-rho sweep --models hyperelliptic --genera 2..12 --rho
run quartics-rho sweep --models picard,quartic-y4,plane-quartic,c34 --genera 3 --rho
run trigonal-2-12 sweep --models trigonal --genera 2..12
run trigonal-13-22 sweep --models trigonal --genera 13..22
run trigonal-23-32 sweep --models trigonal --genera 23..32
run super-m3 sweep --models superelliptic --m 3 --genera 2..32
run super-m4 sweep --models superelliptic --m 4 --genera 2..32
run super-default sweep --models superelliptic --genera 2..12
run three-point sweep --models three-point --genera 3,5
