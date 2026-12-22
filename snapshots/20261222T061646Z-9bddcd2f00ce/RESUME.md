# Resume: partial RR pinning screen

## Goal
Test explicit classical single-target six-summand decomposition mechanisms on ordinary prime-field curves against the r^(1/3) cold goal.

## Lead / hypothesis
Uniformly pin k=1..5 base points, sample a projective function in L(7O) through -Q and the pins, and test whether the smaller function space compensates for subset sampling. The genus-one incidence law predicts failure even for k=5.

## Spec
research/prime_m6_rr_pinned_20261222/PROTOCOL.md, frozen in commit 9bddcd2f00. Four toy ordinary prime-order curves and 1024 trials per k and curve. FactorDB P statuses verified 2026-12-22.

## State
Conductor T-14092 claimed; draft PR #3266 open on research/prime-m6-rr-pinned-20261222. Preliminary harness and results are uncommitted at research/prime_m6_rr_pinned_20261222/. The first Python run was executed before this checkpoint gate, a process lapse to disclose in the run report. No solver or performance claim.

## Next steps
Run scripts/checkpoint.sh push and gate. Inspect results, independently replay algebra and sample witness, prepare negative ledger, run report and benchmark record, then verify/push/ready PR. Exact command: python3 research/prime_m6_rr_pinned_20261222/harness.py > research/prime_m6_rr_pinned_20261222/results.jsonl.

## Runs in flight
None. First local Python run completed with exit 0; output is results.jsonl.

## Stop and success conditions
Close this mechanism if exact N/p_rel exceeds sqrt(r) asymptotically and the measured field work is nonzero. This does not complete the broader ECDLP goal. Stop only this component after source-pinned results and PR checks are in place.
