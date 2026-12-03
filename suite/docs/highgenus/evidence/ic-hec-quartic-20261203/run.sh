#!/usr/bin/env bash
# Local development checks of `ca-ic hec --model plane-quartic` (not
# benchmark records: no isolation, single runs). [pcc:unverified]
# Usage: run.sh <ca-ic binary> <output directory>
set -u
B=${1:?binary}; OUT=${2:?out dir}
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
run fp31-auto-rho      run --model plane-quartic --field 31 --n-bits 8,20 --rho
run fp13-walk           run --model plane-quartic --field 13 --relations walk --n-bits 8,20
run fp47-auto-rho      run --model plane-quartic --field 47 --n-bits 12,20 --rho
run fp103-lattice       run --model plane-quartic --seed 5
run fp307-lattice       run --model plane-quartic --field 307 --lattice-fb-cap 800
run f2e5-auto-rho          run --model plane-quartic --field 2^5 --n-bits 8,20 --rho
run f3e3-walk           run --model plane-quartic --field 3^3 --n-bits 8,20
run klein-f23-full      run --model plane-quartic --field 23 --quartic 0,1,0,0,0,0,0,0,0,1,0,1,0,0,0 --subgroup full --rho
run subfield-2e61-rho   rho --model plane-quartic --source subfield --field 2^61 --n-bits 16,24
run subfield-5e29-rho   rho --model plane-quartic --source subfield --field 5^29 --n-bits 16,24
run subfield-7e31-rho   rho --model plane-quartic --source subfield --field 7^31 --n-bits 16,24
run subfield-3e8-refuse instance --model plane-quartic --source subfield --field 3^8
