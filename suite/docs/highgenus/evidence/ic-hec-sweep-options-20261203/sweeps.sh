#!/usr/bin/env bash
# `ic hec sweep` with the run options (workspace goal item 30): one sweep
# per option, plus the default sweep for the before/after comparison and
# the lattice fallback on genus 5 over F_13. Not benchmark records: no
# isolation, single runs. [pcc:unverified]
# Usage: sweeps.sh <ca-ic binary> <output directory> [default-only]
set -u
B=${1:?binary}; OUT=${2:?out dir}; ONLY=${3:-}
mkdir -p "$OUT"
run() {
  local name=$1; shift
  local t0=$(date +%s.%N)
  "$B" hec "$@" --json > "$OUT/$name.json" 2> "$OUT/$name.stderr"
  local code=$?
  local t1=$(date +%s.%N)
  printf '%s\t%s\t%.2f\t%s\n' "$name" "$code" "$(echo "$t1 - $t0" | bc)" "$*" >> "$OUT/summary.tsv"
}
: > "$OUT/summary.tsv"
# The default options on five models, genus 2 to 5, with rho: run on both
# binaries, the shared row fields must agree.
run default sweep --models hyperelliptic,picard,c34,plane-quartic,trigonal --genera 2..5 --n-bits 14,22 --rho
[ -n "$ONLY" ] && exit 0
# --subgroup full on random hyperelliptic curves whose order comes from the
# relation lattice: Pohlig-Hellman rows priced on the §5a band.
run full-f5 sweep --genera 8,12,16 --p 5 --subgroup full --rho
run full-f3 sweep --genera 20,24 --p 3 --subgroup full --rho
# --subgroup full on known orders (Jacobi-sum cells). Picard and y^4 = x^3 + a
# at 24..32 bits need the restarted Jacobi-sum search.
run full-known sweep --models hyperelliptic,picard,quartic-y4 --genera 3..5 --n-bits 24,32 --subgroup full --rho
# --order-from lattice on fields where point counting would also work.
run lattice-hec sweep --genera 3..6 --p 31 --order-from lattice --rho
run lattice-quartics sweep --models picard,c34,plane-quartic,trigonal --genera 3,4 --p 103 --order-from lattice --rho
# --order-from bsgs and count on the same cells.
run bsgs-hec sweep --genera 3..6 --p 31 --order-from bsgs --rho
run count-hec sweep --genera 3..6 --p 31 --order-from count --rho
# --m on superelliptic cells (y^3 = f and y^4 = f) and --min-p.
run m3 sweep --models superelliptic --genera 3..8 --m 3 --n-bits 14,24
run m4 sweep --models superelliptic --genera 3..6 --m 4 --n-bits 14,24
run min-p sweep --genera 3,4 --min-p 200 --n-bits 14,24
# The lattice fallback: the automatic bound 1 fails on genus 5 over F_13,
# seed 5, and the run retries at bound 2.
run fallback-run run --genus 5 --p 13 --order-from lattice --n-bits 8,16 --seed 5
run fallback-given run --genus 5 --p 13 --order-from lattice --n-bits 8,16 --seed 5 --bound 1
run fallback-sweep sweep --genera 5 --p 13 --order-from lattice --n-bits 8,16 --seed 5
