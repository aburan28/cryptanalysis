# Prime-field six-summand Plucker incidence screen

## Goal
Find an explicit cold classical cube-root single-target ECDLP algorithm on general ordinary prime-field curves. This cycle tests a distinct exterior-algebra incidence mechanism for six-summand decomposition; the global goal remains open until a full solver and proof exist.

## Lead / hypothesis
The seven-point L(7O) determinant is split into 35 Plucker coordinates of two triples and a target-dependent hyperplane contraction. Precomputing triple features might make natural six-summand incidence queries cheap enough to improve relation generation. Existing RR norm and raw determinant presentations were reviewed; this cycle tests a split feature index and exact cold cost, not their Gröbner encodings.

## Spec
Frozen PROTOCOL.md and SEEDS.json at research/prime_m6_plucker_incidence_20261221/, commit efa0ae2bc3. Four public toy p rungs 4099, 65519, 131071, 524287; first prime-order ordinary curve deterministically selected under HMAC seed; 128 paired uniform sources, one coordinate-only target per curve. Seed manifest SHA-256 40b9b982f01f408d46a586dc0b0b23c18763075d377f4df6557a630dafe4824e. Draft PR #3238, branch research/prime-m6-plucker-incidence-20261221, Conductor T-649. Worktree /Users/adamburan/.codex/worktrees/prime-m6-plucker-incidence/cryptanalysis. Run hash rh1-00234bd48cabeeef.

## State
Protocol and seed committed and pushed before any panel selection or outcomes. Deterministic panel selected and committed at 2dc9ebf178 before relation benchmark: (p,a,b,r,N)=(4099,3368,1303,4073,9),(65519,35217,65113,65831,14),(131071,35095,108302,131009,15),(524287,45093,323012,524497,19). FactorDB status P for each p and r fetched 2026-12-21 UTC. Panel selection had 69 candidate records. Its first Python urllib attempt failed TLS verification before creating a panel; a system curl rerun succeeded without bypassing TLS checks. Rust exterior-algebra harness and direct 3+3 control implemented and compiled with -D warnings. First full benchrec run 20261221T2336Z completed with 8 curve/arm cells and 1024 source rows. At the largest rung Plucker query counted 274,532,474 Fp operations versus direct 5,414,087, both 5/128 hits. Original raw files retained as raw_preverify.csv, raw_rows_preverify.csv and raw_preverify.stderr. Before reporting, strengthen row-to-source case verification and rerun as final in the same benchrec record. Conductor claim T-649 epoch 1 expires 2026-12-21T23:35:56Z. `.conductor/WORKFLOW.md` was sought in this checkout and home but is absent; task card was read with `conductor task show T-649`.

## Next steps
Run the focused Rust algebra/exception tests, then launch the exact support and 128-source paired benchmark through benchrec. Save raw data, report, negative ledger, checks and PDF before ready PR. Report cost gate and negative ledger or verified positive evidence, then commit/push/update PR.

## Runs in flight
None.

## Stop and success conditions
Do not build full solver plumbing before field-cost/yield gate. If explicit scan cannot beat r^1/2 cold, log exact scoped negative. No end-to-end performance claim without coordinate-only cold held-out log recovery and matched rho. Keep global cube-root goal active unless fully achieved and verified.
