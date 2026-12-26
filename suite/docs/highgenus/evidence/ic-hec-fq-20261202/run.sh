#!/bin/bash
# Evidence for ic hec over characteristic 2 and extension fields. Runs the
# release binary from suite/; one JSON report and one timing line per case.
set -u
B=./target/release/ca-ic
D="$1"
run() {
  local name="$1"; shift
  local s=$(date +%s.%N)
  "$B" hec "$@" --json > "$D/$name.json" 2> "$D/$name.stderr"
  local code=$?
  local e=$(date +%s.%N)
  printf '%s\t%s\t%s\t%s\n' "$name" "$code" "$(python3 -c "print(round($e-$s,2))")" "ca-ic hec $*" >> "$D/runs.tsv"
}
printf 'case\texit\twall_s\tcommand\n' > "$D/runs.tsv"
run ic-random-g2-f2e7     run --rho --source random --genus 2 --field 2^7
run ic-random-g3-f2e5     run --rho --source random --genus 3 --field 2^5
run ic-random-g8-f2e4     run --rho --source random --genus 8 --field 2^4
run ic-random-picard-f2e6 run --rho --source random --model picard --field 2^6
run ic-random-g2-f3e4     run --rho --source random --genus 2 --field 3^4
run ic-custom-g2-f2e7-h   run --rho --field 2^7 --f 1,0,0,1,0,1 --h 0,1,1
run rho-subfield-g2-f2e127 rho --source subfield --genus 2 --field 2^127 --n-bits 20,32
run rho-subfield-g3-f2e89  rho --source subfield --genus 3 --field 2^89 --n-bits 16,28
run rho-subfield-picard-f2e61 rho --source subfield --model picard --field 2^61 --n-bits 16,24
run rho-subfield-y4-f3e40  rho --source subfield --model quartic-y4 --field 3^40 --n-bits 16,24
run rho-subfield-g2-f3e101 rho --source subfield --genus 2 --field 3^101 --n-bits 16,28
run inspect-subfield-g2-f2e127-n237 inspect --source subfield --genus 2 --field 2^127 --n-bits 200,256
run inspect-random-g2-f2e256 inspect --source random --genus 2 --field 2^256
run refuse-ic-subfield-f2e127 run --source subfield --genus 2 --field 2^127 --n-bits 20,32
run refuse-h-missing-f2e7 run --field 2^7 --f 1,0,0,1,0,1
