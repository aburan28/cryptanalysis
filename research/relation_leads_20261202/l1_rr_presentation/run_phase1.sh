#!/usr/bin/env bash
# Phase-1 lead sweeps for the rr presentations and the sym reference, run in
# the order frozen in PROTOCOL.md (rr, then rrsub per amendment A1, then sym).
# Each sweep runs under its own bench.record/v1 record.
set -u
CA=/home/user/cryptanalysis
WS=/home/user/workspace
D=$CA/research/relation_leads_20261202/l1_rr_presentation
OUT=$D/runs
mkdir -p "$OUT"
for spec in lead-rr-presentation lead-rrsub-presentation lead-sym-reference; do
  rec=$(cd "$CA" && python3 tools/benchrec.py init --slug "pkm-${spec#lead-}-phase1" \
        --problem pkm-tower-presentation-max-cols 2>/dev/null | head -1)
  rec="$CA/$rec"
  echo "$(date -u +%FT%TZ) start $spec record=$rec"
  (cd "$WS" && python3 "$CA/tools/benchrec.py" --root "$CA" run "$rec" -- \
      python3 tools/lead_sweep.py run "$D/$spec.json" --phase 1 --jobs 2 \
      --cryptanalysis "$CA" --out-root "$OUT")
  echo "$(date -u +%FT%TZ) done $spec exit=$?"
done
