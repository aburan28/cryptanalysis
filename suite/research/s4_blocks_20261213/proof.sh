#!/usr/bin/env bash
set -euo pipefail
t=$1
python3 -B bound.py >"$t/lower.cnf"
status=0
exp compute -- cadical -q "$t/lower.cnf" "$t/lower.drat" >"$t/log" || status=$?
test "$status" = 20
exp compute -- drat-trim "$t/lower.cnf" "$t/lower.drat" -L "$t/lower.lrat" >"$t/drat.log"
grep -o 's VERIFIED' "$t/drat.log"
ls -lh "$t/lower."*
exp compute -- python3 lrat.py "$t/lower.cnf" "$t/lower.lrat"
