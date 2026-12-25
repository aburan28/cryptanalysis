#!/usr/bin/env bash
# Diagnostic for the c_J sample (workspace goal item 25): rho on curves
# where c_J moved, to compare c_J with the products per group operation
# that the walk itself spends (rho.field_ops.mul / rho.group_ops). The walk
# is the same on both binaries; only c_J differs. Run on the before and
# after binaries (identified by software.binary_blake3: both observe the
# same checkout HEAD). [pcc:unverified]
# Usage: walk.sh <ca-ic binary> <output directory>
set -u
B=${1:?binary}; OUT=${2:?out dir}
mkdir -p "$OUT"
: > "$OUT/summary.tsv"
w() {
  local name=$1; shift
  "$B" hec rho "$@" --json > "$OUT/$name.json" 2> "$OUT/$name.stderr"
  printf '%s\t%s\t%s\n' "$name" "$?" "$*" >> "$OUT/summary.tsv"
}
w hec-g12-random --genus 12 --n-bits 16,24
w hec-g6-jacobi --genus 6
w hec-g3-random --genus 3 --n-bits 30,40
w pq-f103-custom --model plane-quartic --field 103 --quartic 9,78,59,29,73,97,20,49,7,64,96,15,8,43,27
w pq-f31-random --model plane-quartic --field 31
w trigonal-g4 --model trigonal --genus 4
