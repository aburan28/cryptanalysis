#!/usr/bin/env bash
# Design runs for the item-29 bound model, on the before binary: the bounds
# the model would pick, forced with --bound and --lattice-fb-cap 2000.
# Usage: design.sh <ca-ic binary> (writes into the current directory).
# Not benchmark records. [pcc:unverified]
B=$1
for c in "g10-f11-B2:--genus 10 --p 11 --source random --seed 1 --bound 2" \
         "g12-f5-B3:--genus 12 --p 5 --source random --seed 1 --bound 3" \
         "g24-f3-B6:--genus 24 --p 3 --source random --seed 1 --bound 6" \
         "g28-f3-B6:--genus 28 --p 3 --source random --seed 1 --bound 6" \
         "g20-f7-B4:--genus 20 --p 7 --source random --seed 1 --bound 4" \
         "g24-f5-B5:--genus 24 --p 5 --source random --seed 1 --bound 5"; do
  name=${c%%:*}; args=${c#*:}
  t0=$(date +%s.%N)
  timeout 900 $B hec run $args --lattice-fb-cap 2000 --json > $name.json 2> $name.stderr
  code=$?
  printf '%s\t%s\t%.2f\n' $name $code $(echo "$(date +%s.%N) - $t0" | bc) >> summary.tsv
done
echo FORCED_DONE >> summary.tsv
