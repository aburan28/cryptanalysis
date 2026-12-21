# Prime-field six-summand Plucker incidence screen

## Goal
Find an explicit cold classical cube-root single-target ECDLP algorithm on general ordinary prime-field curves. This cycle tests a distinct exterior-algebra incidence mechanism for six-summand decomposition; the global goal remains open until a full solver and proof exist.

## Lead / hypothesis
The seven-point L(7O) determinant is split into 35 Plucker coordinates of two triples and a target-dependent hyperplane contraction. Precomputing triple features might make natural six-summand incidence queries cheap enough to improve relation generation. Existing RR norm and raw determinant presentations were reviewed; this cycle tests a split feature index and exact cold cost, not their Gröbner encodings.

## Spec
Frozen PROTOCOL.md and SEEDS.json at research/prime_m6_plucker_incidence_20261221/, commit efa0ae2bc3. Four public toy p rungs 4099, 65519, 131071, 524287; first prime-order ordinary curve deterministically selected under HMAC seed; 128 paired uniform sources, one coordinate-only target per curve. Seed manifest SHA-256 40b9b982f01f408d46a586dc0b0b23c18763075d377f4df6557a630dafe4824e. Draft PR #3238, branch research/prime-m6-plucker-incidence-20261221, Conductor T-649. Worktree /Users/adamburan/.codex/worktrees/prime-m6-plucker-incidence/cryptanalysis. Run hash rh1-00234bd48cabeeef.

## State
Frozen protocol and public seeds committed at efa0ae2bc3; deterministic fresh panel committed at 2dc9ebf178 before benchmark. Selected `(p,a,b,r,N)` = `(4099,3368,1303,4073,9)`, `(65519,35217,65113,65831,14)`, `(131071,35095,108302,131009,15)`, `(524287,45093,323012,524497,19)`; FactorDB p/r status P checked twice on 2026-12-21 UTC. One Python urllib TLS failure before panel creation was retained; the system-curl rerun succeeded. Rust candidate/direct screen has 3 passing focused tests, 256 direct determinant checks, 8 cells and 1024 case rows. Three successful mathematical replays are bitwise identical; final phase ledger, analysis, rank-cost data, vector and inspected one-page PDF are in the study directory. At the largest rung Plucker query cost 274,532,474 Fp operations versus direct 5,414,087 on 128 identical sources, both 5 hits; common rank 5/20. The explicit scan has Omega(Nr) relation term; no cold log recovery or rho speed claim. Measured benchrec record `benchmarks/records/20261221T2336Z-prime-m6-plucker-incidence.json` is closed. Focused prose lint, Rust -D warnings, research gate and progress report check pass. Full global benchrec gate remains red on 3,183 historical missing-artifact problems across 171 old records, none new.

## Next steps
Stage only this task's files, commit and push; update draft PR body, mark ready and enable merge-commit auto-merge. Add #3238 to the scheduled PR heartbeat. No rerun is needed unless a defect is found. Report cost gate and negative ledger or verified positive evidence, then commit/push/update PR.

## Runs in flight
None. The final benchrec run exited 0; no process is live.

## Stop and success conditions
Do not build full solver plumbing before field-cost/yield gate. If explicit scan cannot beat r^1/2 cold, log exact scoped negative. No end-to-end performance claim without coordinate-only cold held-out log recovery and matched rho. Keep global cube-root goal active unless fully achieved and verified.
