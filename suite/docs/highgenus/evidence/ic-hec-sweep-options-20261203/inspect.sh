#!/usr/bin/env bash
# `inspect` against `run` on the bound they plan (workspace goal item 30):
# seven curves whose order comes from the relation lattice and one with a
# known order. Run on the binary before the inspect fix (290322e66) and the
# one after. Not benchmark records: no isolation, single runs.
# [pcc:unverified]
# Usage: inspect.sh <ca-ic binary> <output directory>
set -u
B=${1:?binary}; OUT=${2:?out dir}
mkdir -p "$OUT"
pair() {
  local name=$1; shift
  for op in inspect run; do
    local t0=$(date +%s.%N)
    "$B" hec $op "$@" --json > "$OUT/$name-$op.json" 2> "$OUT/$name-$op.stderr"
    local code=$?
    local t1=$(date +%s.%N)
    printf '%s\t%s\t%.2f\t%s\n' "$name-$op" "$code" "$(echo "$t1 - $t0" | bc)" "$op $*" >> "$OUT/summary.tsv"
  done
}
: > "$OUT/summary.tsv"
pair g5-f13-s5 --genus 5 --p 13 --order-from lattice --n-bits 8,16 --seed 5
pair g4-f31 --genus 4 --p 31 --order-from lattice
pair g6-f31 --genus 6 --p 31 --order-from lattice
pair picard-f103 --model picard --field 103 --order-from lattice
pair trigonal-g4-f103 --model trigonal --genus 4 --field 103 --order-from lattice
pair g12-f5 --genus 12 --p 5 --source random
pair g8-f17 --genus 8 --p 17 --source random --seed 1
pair g4-f31-known --genus 4 --p 31
