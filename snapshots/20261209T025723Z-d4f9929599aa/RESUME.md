# Resume: P-224 rational translated-Jacobian chart

## Goal
Turn the unlabelled P-224 Tian two-lift set into the actual destination bridge: recover the level-2 Weil/theta marking, execute the signed divisor lift, and ultimately verify both compositions, especially `pi^dagger pi = [3]`, on generic, kernel, and exceptional points. This stage promotes the finite candidate-plus-anchor computation to an explicit rational translated-class chart. Standing remains producer-unverified and no DLP speedup is claimed.

## Lead / hypothesis
V2 corrected the internal-pivot defect and has exact durable receipts for both 14-entry reference schedules plus 21/24 panel translations, all passing. The only missing rows are `two_Q:alternate`, `two_R:selected`, and `two_R:alternate`. Two executor reclaims then repeatedly killed the uncached serial controls before v2 could reuse those rows. V3 wraps the unchanged v2 arithmetic, replays every legacy state/task digest, persists each serial control immediately, and corrects the schedule diagnostic to compare only formula structure. If a determinant still vanishes on a missing row, the next experiment must be a separately frozen multi-chart atlas.

## Spec
V1/V2 protocols are `P224_RATIONAL_TRANSLATED_CHART_PROTOCOL.md` and `P224_RATIONAL_TRANSLATED_CHART_PROTOCOL_V2.md`; unchanged arithmetic producer `src/p224_rational_translated_chart.py` has SHA-256 `cff42f57...cdc7`. V3 protocol is `P224_RATIONAL_TRANSLATED_CHART_PROTOCOL_V3.md`; wrapper is `src/p224_rational_translated_chart_v3.py`. Six focused tests pass in 0.002 s. Output target remains `artifacts/p224_rational_translated_chart.json`. Operational caches under `runs/rational-translated-chart/` are restart aids, not independent evidence.

## State
Done: v1 failure disclosure; v2 determinant-correct evaluator; both exact v2 reference receipts; 21 exact v2 worker receipts with no failures; independent proof that the selected/alternate schedules have identical fixed row/pivot choices; v3 protocol, restart wrapper, and tests. V3 replays the exact v2 source hash, reference state, input hashes, worker state, and every task digest before admission. Not done: execute v3 controls and three missing rows, final artifact, integration, research-ledger update, or PR body update.

## Next steps
1. Commit the v3 protocol/wrapper, push this checkpoint, and pass `scripts/checkpoint.sh gate`.
2. Run `SYMPY_GROUND_TYPES=python python3 experiments/nist-333-transfer-20261120/src/p224_rational_translated_chart_v3.py --jobs 6 --progress --out experiments/nist-333-transfer-20261120/artifacts/p224_rational_translated_chart.json`.
3. Inspect all checks, input hashes, schedules, mutations, timings, and cache receipts; independently replay focused tests.
4. Integrate the passing artifact into README/report/requirements/attempts/ACTIVE, assessment and follow-on status; add artifact tests; run the pinned suite.
5. Commit, push, update draft PR #2519 and research ledger. Restore the pre-existing HEC `.resume/RESUME.md` after the run checkpoint is no longer needed.
6. Continue to the source-to-signed-divisor recovery formula, exception atlas, selected-kernel equality, polarized transpose, and `pi^dagger pi=[3]`.

## Runs in flight
none. V2 was reclaimed after 21/24 durable passing rows; v3 has not started.

## Stop and success conditions
This stage passes only if both orientation schedules are explicit, all 24 candidate translations replay strictly, every fixed-minor result equals the ordinary backend, all twelve selected results equal their frozen neighbors, and the mandatory duplicate-column, anchor-sign, and coefficient mutations reject. A passing stage still does not complete the overall goal; continue toward signed source recovery and composition. Stop this run and report honestly on any bound-input drift, nonzero-minor failure, backend disagreement, or mutation survival.

## Open questions
The fixed-minor schedules may cover only a proper nonempty open subset and do not cover `disc(U)*v2*h0*G0=0`, group-law poles, or the identity. The schedule swap is diagnostic because distinct nonzero-minor schedules can encode the same rational map on their overlap. The same-field destination remains soft-O(p), worse than rho; no complexity reduction follows from this chart.
