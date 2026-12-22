# Resume: collision-compressed six-summand screen

## Goal
Search for an explicit classical six-summand relation routine on general ordinary prime-field elliptic curves with cold single-target complexity below rho and ultimately O(r^(1/3+o(1))). This cycle tests whether duplicate-aware canonical full-point three-sum storage can remove the r^(1/2) table. The overall goal remains open.

## Lead / hypothesis
Mechanism: group signed canonical three-label sums into full-point collision buckets and share pair-prefix nodes. Hope: collision multiplicity or shared prefixes materially compress the direct 3+3 table and query. Falsifier: at N=Theta(r^(1/6)), distinct sums remain Theta(N^3) and the cold per-row screen stays above the near-linear N budget. Prior baseline: workspace PR #354 is conditional; cryptanalysis PR #3325 tested a different quadratic preimage-tree factor-base construction. Local lead atlas entry names are recorded in research/prime_m6_collision_tree_20261222/PROTOCOL.md; knowledge-base CLI was unavailable.

## Spec
Protocol: research/prime_m6_collision_tree_20261222/PROTOCOL.md, first committed as 82659b542e and pushed to https://github.com/isogeny-labs/cryptanalysis/pull/3326 before outcomes. Its pre-outcome amendment pins crate versions and exact integer base size. Public SHA-256 seed and streams, field panel p=1019,4007,16067,64007, full-prime-order curve selection, coordinate-only target law, eight source shifts, exact support endpoint and family-disjoint final holdout are specified there. FactorDB p status P and fid equal integer were fetched 2026-12-22T15:23:19Z. Selected curves and r statuses have not yet been frozen. Candidate Rust implementation is suite/src/cryptanalysis/m6_collision_tree.rs with CLI example suite/examples/m6_collision_tree.rs.

## State
Draft PR #3326 exists; Conductor T-14139 owns research/docs/Rust files and T-14140 owns this checkpoint and benchmark records. The first full worktree checkout hit local disk capacity and was automatically cleaned; a sparse checkout is now in use. Cargo's default registry symlink points to an unmounted SSD, so builds use CARGO_HOME=/Volumes/data/tmp/cargo-m6-collision-20261222 and CARGO_TARGET_DIR=/Users/adamburan/cryptanalysis/suite/target. The release example and ca-icx build passed, and the two focused release unit controls passed after correcting an invalid p=101 square-root test and a test-only label mask. Source and binary hashes were committed at d39a3b40ae. The frozen curve search produced the raw `curves-*.json` files and `selection.json` before any relation run. FactorDB checks through 2026-12-22T15:55:20Z selected `(p,index,r)=(1019,2,1009),(4007,54,4027),(16067,16,16057),(64007,68,63773)`, all selected order fids equal r with status P. The strict repository-wide clippy gate fails on 40 warnings outside the new module. Development candidate outputs `candidate-1019.json`, `candidate-4007.json`, and `candidate-16067.json` are now frozen in `development-freeze.json` at 2026-12-22T15:57:48Z before any support enumeration or scalar recovery. Their `(K,U,8-source hits)` are `(448,371,7)`, `(448,446,6)`, and `(1320,1278,6)`. The p=64007 candidate has not run. No rho or exact support audit has run. Current code and protocol are in the PR worktree /Users/adamburan/.codex/worktrees/prime-m6-collision-tree/cryptanalysis.

## Next steps
1. Format the source, commit and push the final pre-outcome code/protocol; run clippy and record any unrelated baseline warnings.
2. Push this checkpoint with `scripts/checkpoint.sh push` and confirm `scripts/checkpoint.sh gate` before launching input selection or candidate measurement.
3. Commit/push the raw curve-candidate files and `selection.json` before candidate relation runs.
4. Commit/push the development candidate outputs and `development-freeze.json`; then run `audit` on those frozen files. Freeze the code and development decision before the p=64007 holdout; run and record it separately.
5. Write REPORT.md, NEGATIVE_RESULTS.md, source-linked SVG/PDF, benchmark records/progress, local gates, update PR #3326, tick docs/ACTIVE.md when checked, enable auto-merge, and track PR checks.

## Runs in flight
No process is in flight. No curve-selection, relation, rho, or benchmark run has begun. No remote worker or pod is active.

## Stop and success conditions
This cycle ends only after the preregistered panel and holdout have exact candidate outputs, independent support and rho controls, full cost/memory ledger, and the result on a ready PR. Any candidate failure or censoring is retained. Do not claim an ECDLP exponent improvement from a toy or component result. The overall goal requires a proven explicit classical general-ordinary-curve O(r^(1/3+o(1))) cold routine with full preprocessing, rejected attempts, roots, sparse linear algebra, descent, and space; this cycle alone does not satisfy it. No fixed experiment timeout is registered; stop a run only on a concrete resource failure and record it.

## Open questions
Whether the collision buckets have substantial excess under independently selected curve bases; whether retaining disjoint-label witnesses removes any compression; whether a different algebraic representation can query the six-sum support without materializing Theta(N^3) triples. These are questions, not claims. If the compiler cannot run because of cache or disk state, use the NAS cache/target or a focused rustc compilation path and record the departure; do not replace the Rust candidate with new Python arithmetic.
