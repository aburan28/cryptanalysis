# Resume: P-224 rational translated-Jacobian chart

## Goal
Turn the unlabelled P-224 Tian two-lift set into the actual destination bridge: recover the level-2 Weil/theta marking, execute the signed divisor lift, and ultimately verify both compositions, especially `pi^dagger pi = [3]`, on generic, kernel, and exceptional points. This stage promotes the finite candidate-plus-anchor computation to an explicit rational translated-class chart. Standing remains producer-unverified and no DLP speedup is claimed.

## Lead / hypothesis
The v1 run derived and ordinary-backend checked a 14-entry schedule for each Tian orientation at `Q`, then failed at an internal fixed-order Gaussian pivot in the first replay worker. That does not imply that the already-selected square minor has zero determinant. V2 evaluates the same fixed rational inverse `adj(M)/det(M)` with row pivoting only inside the fixed minor, records evaluator swaps, and rejects exactly on zero determinant. If a determinant still vanishes on the panel, the next experiment must be a separately frozen multi-chart atlas.

## Spec
V1: `experiments/nist-333-transfer-20261120/P224_RATIONAL_TRANSLATED_CHART_PROTOCOL.md`, commit `51276a8ff`. V2: `experiments/nist-333-transfer-20261120/P224_RATIONAL_TRANSLATED_CHART_PROTOCOL_V2.md`, frozen after the disclosed v1 failure and before any v2 P-224 execution. Producer: `experiments/nist-333-transfer-20261120/src/p224_rational_translated_chart.py`. Control tests: `experiments/nist-333-transfer-20261120/tests/test_p224_rational_translated_chart.py` (3 tests pass in 0.002 s). Output target: `experiments/nist-333-transfer-20261120/artifacts/p224_rational_translated_chart.json`. Operational caches are under `experiments/nist-333-transfer-20261120/runs/rational-translated-chart/` and are not evidence.

## State
Done: finite translated-Kummer replay, generic unordered Tian fiber theorem, v1 protocol/source freeze, and the exact v1 attempt. V1 established both 14-entry reference schedules but stopped at `product_space_0: fixed minor pivot 23 vanished`; it wrote no worker receipt or artifact. V2 protocol and evaluator are implemented, bind both protocols and source, persist hash-bound reference schedules for restart, retain named worker failures, and always write a panel result before a failing exit. The evaluator-row-exchange control passes. Not done: v2 P-224 execution, result integration, research-ledger update, or PR body update.

## Next steps
1. Commit the v2 protocol/evaluator, push this checkpoint, and pass `scripts/checkpoint.sh gate`.
2. Run the same producer command; its default protocol is now v2.
3. Inspect all checks, input hashes, schedules, mutations, timings, and cache receipts; independently replay focused tests.
4. Integrate the passing artifact into README/report/requirements/attempts/ACTIVE, assessment and follow-on status; add artifact tests; run the pinned suite.
5. Commit, push, update draft PR #2519 and research ledger. Restore the pre-existing HEC `.resume/RESUME.md` after the run checkpoint is no longer needed.
6. Continue to the source-to-signed-divisor recovery formula, exception atlas, selected-kernel equality, polarized transpose, and `pi^dagger pi=[3]`.

## Runs in flight
none. The v1 run failed as recorded above; the v2 P-224 run has not started.

## Stop and success conditions
This stage passes only if both orientation schedules are explicit, all 24 candidate translations replay strictly, every fixed-minor result equals the ordinary backend, all twelve selected results equal their frozen neighbors, and the mandatory duplicate-column, anchor-sign, and coefficient mutations reject. A passing stage still does not complete the overall goal; continue toward signed source recovery and composition. Stop this run and report honestly on any bound-input drift, nonzero-minor failure, backend disagreement, or mutation survival.

## Open questions
The fixed-minor schedules may cover only a proper nonempty open subset and do not cover `disc(U)*v2*h0*G0=0`, group-law poles, or the identity. The schedule swap is diagnostic because distinct nonzero-minor schedules can encode the same rational map on their overlap. The same-field destination remains soft-O(p), worse than rho; no complexity reduction follows from this chart.
