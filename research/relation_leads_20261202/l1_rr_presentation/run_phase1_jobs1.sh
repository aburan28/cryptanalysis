#!/usr/bin/env bash
# Amendment A2 (PROTOCOL.md): phase-1 reruns of rr then rrsub at --jobs 1,
# one after the other, from the pinned instrument:
#   pilot  : worktree $CA_INSTR at 0323b22c7 (pilot blob 7607c13c),
#            binary sha256 755926f1... (the one all 2026-12-02 runs used)
#   runner : workspace tools/lead_sweep.py blob 1ad9d794 (worktree $RUNNER)
# Each sweep runs under its own bench.record/v1 record. --phase 1 runs
# phase 1 only; phase 2 for a lead that passes is launched separately, after
# the phase-1 verdicts are read.
set -u
CA=/home/user/cryptanalysis
CA_INSTR=/home/user/ca-l1-0323b22c7
RUNNER=/home/user/ws-runner-1ad9d794
D=$CA/research/relation_leads_20261202/l1_rr_presentation
OUT=$D/runs
want=755926f1943b8c8638c5221a380e61517ca13f4ba81c63f2e00a958cd1cbf378
got=$(sha256sum "$CA_INSTR/suite/target/release/examples/pkm_tower_pilot" | cut -d' ' -f1)
[ "$got" = "$want" ] || { echo "pilot binary sha256 $got != $want"; exit 2; }
[ "$(git -C "$RUNNER" rev-parse HEAD:tools/lead_sweep.py)" = 1ad9d7941666ce392ae162b83d709e3a24c1e7e5 ] \
  || { echo "runner blob mismatch"; exit 2; }
for spec in ${SPECS:-lead-rr-presentation lead-rrsub-presentation}; do
  rec=$(cd "$CA" && python3 tools/benchrec.py init --slug "pkm-${spec#lead-}-phase1-jobs1" \
        --problem pkm-tower-presentation-max-cols 2>/dev/null | head -1)
  rec="$CA/$rec"
  echo "$(date -u +%FT%TZ) start $spec record=$rec"
  (cd "$RUNNER" && python3 "$CA/tools/benchrec.py" --root "$CA" run "$rec" -- \
      python3 tools/lead_sweep.py run "$D/$spec.json" --phase 1 --jobs 1 \
      --cryptanalysis "$CA_INSTR" --out-root "$OUT")
  echo "$(date -u +%FT%TZ) done $spec exit=$?"
done
