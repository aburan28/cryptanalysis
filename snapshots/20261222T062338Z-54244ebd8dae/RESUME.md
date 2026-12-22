# Resume: degree-elevated RR function sampler

## Goal
Find an explicit classical cold single-target six-summand ECDLP decomposition routine below square root work on general ordinary prime-field curves.

## Lead / hypothesis
Raise the RR pole degree d above seven, sample functions conditioned on -Q and k base points, and test whether extra residual zeros improve verified six-summand relation yield. Genus-one RR predicts dilution rather than gain.

## Spec
Frozen research/prime_m6_rr_degree_20261222/PROTOCOL.md in commit 54244ebd8d. Four reused ordinary prime-order toy curves; d=8,9; k=1..5; 1024 draws/cell. FactorDB P status checked 2026-12-22 UTC.

## State
Conductor T-14093 claimed; draft PR #3269 opened on research/prime-m6-rr-degree-20261222. Only task-tracking and frozen protocol commits exist. No harness run yet.

## Next steps
Build minimal counted Python harness and independent Sage replay in research/prime_m6_rr_degree_20261222/. Run only after checkpoint gate. Compare exact/upper-bound natural yield and optimistic N/p_rel to sqrt(r), then record negative or positive decision. Commit, run checks, push, ready PR.

## Runs in flight
None.

## Stop and success conditions
Close only this mechanism if the optimistic relation-yield lower bound exceeds square-root work; no solver plumbing in that case. The broader ECDLP goal stays open. Success for this component is a source-pinned exact bound, microbenchmark, independent replay, negative ledger and PR.
