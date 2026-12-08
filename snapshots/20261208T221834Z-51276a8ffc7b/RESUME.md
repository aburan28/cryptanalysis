# Resume: P-224 rational translated-Jacobian chart

## Goal
Turn the unlabelled P-224 Tian two-lift set into the actual destination bridge: recover the level-2 Weil/theta marking, execute the signed divisor lift, and ultimately verify both compositions, especially `pi^dagger pi = [3]`, on generic, kernel, and exceptional points. This stage promotes the finite candidate-plus-anchor computation to an explicit rational translated-class chart. Standing remains producer-unverified and no DLP speedup is claimed.

## Lead / hypothesis
The ordinary Khuri--Makdisi backend is already exact but chooses pivots from each input. Freezing nonzero square minors at the deterministic reference fixture `Q` separately for the selected and alternate Tian orientations turns the same group-law computation into an explicit rational straight-line program. Strict replay on both candidates of all twelve retained `+P` edges should certify a nonempty open translated chart while preserving the boundary: it consumes a Tian divisor candidate and therefore does not yet recover the signed divisor from source coordinates.

## Spec
`experiments/nist-333-transfer-20261120/P224_RATIONAL_TRANSLATED_CHART_PROTOCOL.md`, frozen in commit `51276a8ff` before any P-224 fixed-minor chart execution. Producer: `experiments/nist-333-transfer-20261120/src/p224_rational_translated_chart.py`. Control tests: `experiments/nist-333-transfer-20261120/tests/test_p224_rational_translated_chart.py` (2 tests pass in 0.001 s). Output target: `experiments/nist-333-transfer-20261120/artifacts/p224_rational_translated_chart.json`. Operational cache only: `experiments/nist-333-transfer-20261120/runs/rational-translated-chart/local-cache`.

## State
Done: finite translated-Kummer replay (23 edges, 46 additions, 92 comparisons), generic unordered Tian fiber theorem (`{D,-D}` generically, ordered-root cardinality 12), rational-chart protocol, fixed-minor producer, toy-field replay and duplicate-column tests. The producer now binds its own SHA-256, invalidates operational caches over all bound inputs, records nonzero-minor counts, and directly executes the anchor-sign and divisor-coefficient mutations rather than inheriting a prior result. Not done: any P-224 fixed-minor execution, result artifact, integration tests/docs/assessment updates, research-ledger update, or PR body update for this stage.

## Next steps
1. Push this checkpoint and pass `scripts/checkpoint.sh gate`.
2. Run the producer with `SYMPY_GROUND_TYPES=python python3 experiments/nist-333-transfer-20261120/src/p224_rational_translated_chart.py --jobs 6 --progress --local-cache-dir experiments/nist-333-transfer-20261120/runs/rational-translated-chart/local-cache --out experiments/nist-333-transfer-20261120/artifacts/p224_rational_translated_chart.json`.
3. Inspect all checks, input hashes, schedules, mutations, timings, and cache receipts; independently replay focused tests.
4. Integrate the passing artifact into README/report/requirements/attempts/ACTIVE, assessment and follow-on status; add artifact tests; run the pinned suite.
5. Commit, push, update draft PR #2519 and research ledger. Restore the pre-existing HEC `.resume/RESUME.md` after the run checkpoint is no longer needed.
6. Continue to the source-to-signed-divisor recovery formula, exception atlas, selected-kernel equality, polarized transpose, and `pi^dagger pi=[3]`.

## Runs in flight
none. The P-224 run has not started.

## Stop and success conditions
This stage passes only if both orientation schedules are explicit, all 24 candidate translations replay strictly, every fixed-minor result equals the ordinary backend, all twelve selected results equal their frozen neighbors, and the mandatory duplicate-column, anchor-sign, and coefficient mutations reject. A passing stage still does not complete the overall goal; continue toward signed source recovery and composition. Stop this run and report honestly on any bound-input drift, nonzero-minor failure, backend disagreement, or mutation survival.

## Open questions
The fixed-minor schedules may cover only a proper nonempty open subset and do not cover `disc(U)*v2*h0*G0=0`, group-law poles, or the identity. The schedule swap is diagnostic because distinct nonzero-minor schedules can encode the same rational map on their overlap. The same-field destination remains soft-O(p), worse than rho; no complexity reduction follows from this chart.
