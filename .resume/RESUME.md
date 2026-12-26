# Resume: cryptanalysis @ claude/blissful-johnson-qqryxs

## Goal
Round 6 of the lab's 40-step SHA-2 collision goal (workspace `docs/notes/sha256-collision-40-20261127/`):
test whether pinning a concrete modular schedule-kernel element lets a SAT solver find an R = 19
step-reduced SHA-256 collision (standard IV, both messages free). Draft PR
https://github.com/isogeny-labs/cryptanalysis/pull/3257 (the Rust port of the Python instrument, landed
at e67cae4b1); workspace tracking PR #878 (round-6 ACTIVE line).

## Lead / hypothesis
Rounds 4-5 (workspace notes 05, 06): state-window guidance gives ~900x at R = 18 but the fast route has no
placement in the expansion-invisible words at R >= 19; a free message schedule solves to R = 64 in < 0.5 s
while the real schedule leaves R = 19 unsolved past 1500 s; `--zero-expanded` 0/3. Hypothesis: the solver
fails on the *joint* search; pin the schedule difference (stage 1 finds it) and search only the state.
Prediction / falsification: `research/sha256_trail_r6_20261222/PROTOCOL.md`.

## Spec
`research/sha256_trail_r6_20261222/PROTOCOL.md` and `seed_manifest.json` (frozen before the first run).

## Commands
Build: `cd suite && cargo build --release --features cadical --bin ca-icx`
Stage 1: `suite/target/release/ca-icx sha2-trail 19 --expansion-only [--diff-words 0,9] --manifest-master <hex> --study-id sha256-r6-kernel-pin-20261222 --case-id S1-E2-rep1 --timeout 120 --out research/sha256_trail_r6_20261222/data/stage1.jsonl`
Stage 2: `... sha2-trail 19 --dead-from 10 --pin-diff "<pin_string from stage 1>" --case-id S2-E2-df10-rep1 --timeout 1500 --out .../data/stage2.jsonl`
Each launcher wrapped in `python3 tools/benchrec.py run benchmarks/records/<record>.json -- <command>`.

## State
Rust port landed (PR #3257, e67cae4b1): 14 suite tests pass with `--features cadical`, round-4 R=18 result
reproduced (0.10 s, word set [3,4,5,6,7,8,11]); round-6 arms (`--expansion-only`, `--pin-diff`) implemented and
tested; `research/sha256_trail_r6_20261222/{PROTOCOL.md,seed_manifest.json}` frozen; benchmark record
`benchmarks/records/20261222T0554Z-sha256-trail-r6-kernel-pin.json` opened. No stage-1 or stage-2 cell has run yet.

## Evidence so far
Rust port tests (14 pass with `--features cadical`): R=18 dead-from-8 reproduces round 4 in 0.10 s with word
set [3,4,5,6,7,8,11]; a non-trivial R=19 schedule-kernel element is found in 0.05 s by the in-tree solver.

## Failed approaches (so far, in the Python rounds)
Message-support windows, fixed weight-25 trail, weight caps (round 3); state windows at R>=19, invisible
support, zero-expanded, SFS (rounds 4-5). All recorded in the workspace notes.

## Budget
4 vCPU shared container. Stage 1 ~ minutes. Stage 2 decisive 3 x 1500 s (parallel), exploratory 6 x 600 s.

## Runs in flight
None. Launchers to come run under `python3 tools/benchrec.py run $BENCHREC -- ...` and append to
`research/sha256_trail_r6_20261222/data/stage1.jsonl` / `stage2.jsonl`; a cell that dies with the container is
simply re-run from the manifest (seeds are derived, never stored elsewhere).

## Stop and success conditions
Success: a decisive cell (E2, dead-from 10) returns SAT with `verified_independent: true` on a majority of the
3 replicates within 1500 s — then record the R=19 collision as the result and try R=20 the same way.
Stop (falsified): 0 of 3 decisive and no exploratory solve — write REPORT.md with every cell, close the
benchmark record, note 07 in the workspace, tick the round-6 lines, mark PRs ready. Hard stop on any
authorization, S3/AWS or budget blocker: record it in REPORT.md and leave the ACTIVE lines unticked.

## Next steps
Run C1 plumbing control, then stage 1 (E1, E2, E3), record delta_mod, then stage 2 decisive + exploratory,
then REPORT.md, benchrec metrics/close, workspace note 07, tick ACTIVE lines, PR ready.
