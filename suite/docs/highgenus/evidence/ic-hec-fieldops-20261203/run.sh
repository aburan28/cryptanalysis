#!/usr/bin/env bash
# Local development checks of `ca-ic hec` field-operation accounting
# (report.field_ops, workspace goal item 19) and supplied targets on the
# ideal engines (item 20). Not benchmark records: no isolation, single runs.
# [pcc:unverified]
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
run hec-g2-rho        run --genus 2 --n-bits 20,28 --rho
run hec-g3-rho        run --genus 3 --n-bits 30,40 --rho
run hec-g3-lines-rho  run --genus 3 --n-bits 30,40 --relations lines --rho
run hec-g5-rho        run --genus 5 --n-bits 20,28 --rho
run hec-g8-rho        run --genus 8 --n-bits 20,28 --rho
run picard-rho        run --model picard --n-bits 20,28 --rho
run quartic-y4-rho    run --model quartic-y4 --n-bits 20,28 --rho
run c34-f101-rho      run --model c34 --p 101 --n-bits 12,24 --rho
run pq-f31-lines-rho  run --model plane-quartic --field 31 --n-bits 8,20 --rho --relations lines
run pq-f103-rho       run --model plane-quartic --seed 5 --rho
run hec-f2e7-g2-rho   run --field 2^7 --genus 2 --n-bits 8,20 --rho
run hec-f3e5-g2-rho   run --field 3^5 --genus 2 --n-bits 8,20 --rho
run pq-sub-2e61-rho   rho --model plane-quartic --source subfield --field 2^61 --n-bits 16,24
run three-point-g3-rho rho --model three-point --genus 3 --n-bits 12,20
run sweep-hec-g2-6-rho sweep --models hyperelliptic --genera 2..6 --n-bits 16,24 --rho
# Item 20: targets printed by `instance`, fed back as --d1/--d2 (the run never
# sees the logarithm); recovered must equal the instance's planted_k.
for curve in "picard:--model picard --p 103 --f 5,2,0,0,1" \
             "trigonal-g4:--model trigonal --genus 4 --p 61 --seed 3" \
             "c34-f31:--model c34 --p 31 --c34 1,2:3,0,1:5,1,0,2,1" \
             "superelliptic-m3n5:--model superelliptic --m 3 --deg-f 5 --p 1009"; do
  name=${curve%%:*}; args=${curve#*:}
  run "target-$name-instance" instance --n-bits 8,20 $args
  d1=$(python3 -c 'import json,sys; m=json.load(open(sys.argv[1]))["instance"]["d1"]["mumford"]; print(",".join(map(str,m["u"]))+":"+",".join(map(str,m["v"])))' "$OUT/target-$name-instance.json")
  d2=$(python3 -c 'import json,sys; m=json.load(open(sys.argv[1]))["instance"]["d2"]["mumford"]; print(",".join(map(str,m["u"]))+":"+",".join(map(str,m["v"])))' "$OUT/target-$name-instance.json")
  run "target-$name-run" run --n-bits 8,20 $args --d1 "$d1" --d2 "$d2"
done
