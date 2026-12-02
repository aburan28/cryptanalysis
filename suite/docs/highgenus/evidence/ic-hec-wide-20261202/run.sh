#!/bin/bash
# Size-matrix evidence for ic hec at wide p and N. Runs the release binary
# from the suite directory; writes one JSON report and one timing line per case.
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
run rho-g2-p64-n28   rho --source supersingular --genus 2 --p-bits 64 --n-bits 24,28
run rho-g2-p128-n28  rho --source supersingular --genus 2 --p-bits 128 --n-bits 24,28
run rho-g5-p256-n22  rho --source supersingular --genus 5 --p-bits 256 --n-bits 20,22
run rho-picard-p256-n20 rho --source supersingular --model picard --p-bits 256 --n-bits 18,20
run rho-y4-p96-n20   rho --source supersingular --model quartic-y4 --p-bits 96 --n-bits 18,20
run inspect-g8-p256-n240 inspect --source supersingular --genus 8 --p-bits 256 --n-bits 200,240
run inspect-picard-p128-n112 inspect --source supersingular --model picard --p-bits 128 --n-bits 100,112
run inspect-g30-p256-n240 inspect --source supersingular --genus 30 --p-bits 256 --n-bits 200,240
run ic-jacobi-g6-n65 run --genus 6 --n-bits 64,160
run ic-ss-g2-p13     run --source supersingular --genus 2 --p-bits 13 --n-bits 12,25 --rho
run ic-ss-picard-p12 run --source supersingular --model picard --p-bits 12 --n-bits 8,13 --rho
run refuse-ic-g2-p128 run --source supersingular --genus 2 --p-bits 128 --n-bits 24,28
run refuse-rho-g3-n100 rho --source supersingular --genus 3 --p-bits 128 --n-bits 90,100
run refuse-bound-p64 run --source supersingular --genus 2 --p-bits 64 --n-bits 30,40 --bound 1
