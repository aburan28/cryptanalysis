# Prime-field weighted six-list component screen

## Goal
Test whether powers-of-two scalar images of one coordinate-derived factor base provide an explicit cold cube-root six-summand routine for ordinary prime-field ECDLP. Current result: scoped negative for the explicit 3+3 matcher, not the global goal.

## Lead / hypothesis
Six lists [1,2,4,8,16,32]F keep N logarithm columns and make each ordered six-tuple's coefficient vector unique. This might increase full-point support and usable rank versus unweighted six lists. Origin: user-mandated decomposition mechanism iteration. Distinct from PR #3235 Boolean-hypercube atomic base and PR #3236 chord-slope sieve.

## Spec
Frozen protocol research/prime_m6_weighted_base_20261221/PROTOCOL.md and seeds SEEDS.json, initially committed at 08a3bd04f8 before implementation and outcomes. Public toy ordinary prime-order curves; 128 paired sources per curve, one coordinate-only target per curve. Draft PR #3237, branch research/prime-m6-weighted-base-20261221, Conductor T-648 epoch 2. Worktree /Users/adamburan/.codex/worktrees/prime-m6-weighted-base/cryptanalysis. Run hash rh1-626fdb080f8211ee.

## State
Rust harness and example completed. Two unit tests passed; 8 curve/arm cells passed independent scalar support replay; 1024 source records. Weighted arm increases toy support and rank but explicit matcher bound is Omega(N^3+r/N^2), optimum Omega(r^(3/5)). The initial failed independent replay command is retained as invalid benchrec; corrected final run is measured. PDF inspected visually. Benchrec global gate remains red on 3183 historical missing artifacts in sparse main checkout, no new-run failures. Work is currently uncommitted; finish PR.

## Next steps
Stage only this task's files, run local checks, commit and push, update draft PR body, mark ready and auto-merge if allowed. Update scheduled PR heartbeat to include #3237. No need to rerun the experiment unless a defect is found.

## Runs in flight
None. Final measured benchrec benchmarks/records/20261221T2316Z-prime-m6-weighted-base-final.json. Initial invalid record benchmarks/records/20261221T2313Z-prime-m6-weighted-base.json.

## Stop and success conditions
This cycle succeeds with a reviewable scoped negative PR, complete data and cost bound. It does not complete the persistent cube-root algorithm goal. Do not claim ECDLP speedup or security extrapolation. Stop this mechanism because its explicit matcher fails the pre-registered exponent gate; a future cycle must test a distinct mechanism.
