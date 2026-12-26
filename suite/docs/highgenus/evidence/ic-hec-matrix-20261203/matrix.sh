#!/usr/bin/env bash
# The `ic hec` functional matrix (workspace goal item 31): every model
# across the genera it takes in 2..32, default options, seed 1. Three lanes
# run side by side (the relation search runs on one thread; 4 cores). Each
# sweep has a time limit (default 4 h; exit 124 when it is reached; the
# cells finished by then are in its .stderr). A cell predicted above
# --max-seconds (3600 s by default) is refused by the run and skipped by
# the sweep with its reason. The first pass (out-pass1/) ran the same
# sweeps one after another with a 20-minute limit. Not benchmark records:
# no isolation, single runs. [pcc:unverified]
# SUPER_DEFAULT_GENERA (default 2..12) sets the default-shape superelliptic
# sweep: out-U/ ran 2..32, once the n = 2 shapes ran on the hyperelliptic
# engine. FINAL=1 (out-final/, on ca-ic-Z) splits the long sweeps by genus
# so that a container restart loses at most one of them, and resumes: a
# sweep with a line in summary.tsv is not run again (a killed one has none
# and runs again whole).
# Usage: matrix.sh <ca-ic binary> <output directory> [limit seconds]
set -u
B=${1:?binary}; OUT=${2:?out dir}; LIMIT=${3:-14400}
mkdir -p "$OUT"
run() {
  local name=$1; shift
  if [ "${FINAL:-0}" = 1 ] && cut -f1 "$OUT/summary.tsv" 2>/dev/null | grep -qx "$name"; then
    return
  fi
  local t0=$(date +%s.%N)
  timeout "$LIMIT" "$B" hec "$@" --json > "$OUT/$name.json" 2> "$OUT/$name.stderr"
  local code=$?
  local t1=$(date +%s.%N)
  printf '%s\t%s\t%.2f\t%s\n' "$name" "$code" "$(echo "$t1 - $t0" | bc)" "$*" >> "$OUT/summary.tsv"
}
if [ "${FINAL:-0}" = 1 ]; then
  touch "$OUT/summary.tsv"
  lane_a() {
    run hyperelliptic sweep --models hyperelliptic --genera 2..32
    run hyperelliptic-rho sweep --models hyperelliptic --genera 2..12 --rho
    run quartics-rho sweep --models picard,quartic-y4,plane-quartic,c34 --genera 3 --rho
    run trigonal-2-12 sweep --models trigonal --genera 2..12
    run trigonal-13-22 sweep --models trigonal --genera 13..22
    run trigonal-23-27 sweep --models trigonal --genera 23..27
    run trigonal-28-32 sweep --models trigonal --genera 28..32
  }
  lane_b() {
    run super-m3-2-20 sweep --models superelliptic --m 3 --genera 2..20
    run super-m3-21-32 sweep --models superelliptic --m 3 --genera 21..32
    run three-point sweep --models three-point --genera 3,5
    run super-default-29-32 sweep --models superelliptic --genera 29..32
  }
  lane_c() {
    run super-m4-2-29 sweep --models superelliptic --m 4 --genera 2..29
    run super-m4-30-32 sweep --models superelliptic --m 4 --genera 30..32
    run super-default-2-20 sweep --models superelliptic --genera 2..20
    run super-default-21-28 sweep --models superelliptic --genera 21..28
  }
  lane_a & lane_b & lane_c &
  wait
  exit 0
fi
: > "$OUT/summary.tsv"
lane_a() {
  run hyperelliptic sweep --models hyperelliptic --genera 2..32
  run hyperelliptic-rho sweep --models hyperelliptic --genera 2..12 --rho
  run quartics-rho sweep --models picard,quartic-y4,plane-quartic,c34 --genera 3 --rho
  run trigonal-2-12 sweep --models trigonal --genera 2..12
  run trigonal-13-22 sweep --models trigonal --genera 13..22
  run trigonal-23-32 sweep --models trigonal --genera 23..32
}
lane_b() {
  run super-m3 sweep --models superelliptic --m 3 --genera 2..32
  run super-default sweep --models superelliptic --genera "${SUPER_DEFAULT_GENERA:-2..12}"
  run three-point sweep --models three-point --genera 3,5
}
lane_c() {
  run super-m4 sweep --models superelliptic --m 4 --genera 2..32
}
lane_a & lane_b & lane_c &
wait
