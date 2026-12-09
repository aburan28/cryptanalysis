# Resume: P-224 rational translated-Jacobian chart

## Goal
Turn the unlabelled P-224 Tian two-lift set into the actual destination bridge: recover the level-2 Weil/theta marking, execute the signed divisor lift, and ultimately verify both compositions, especially `pi^dagger pi = [3]`, on generic, kernel, and exceptional points. This stage promotes the finite candidate-plus-anchor computation to an explicit rational translated-class chart. Standing remains producer-unverified and no DLP speedup is claimed.

## Lead / hypothesis
V3 completed all missing workers and retained the exact single-chart failure: the `Q` chart passes 22/24 rows, missing only `P:selected` and `P:alternate`. The latter is the identity boundary `-pi(P)+pi(P)=0`, which v1--v3 mistakenly demanded from a main chart while explicitly excluding the identity in their boundaries. The frozen atlas now keeps the 22 exact `Q` rows, derives a secondary chart at `P:selected` for `2P`, and adds an executable identity branch for `P:alternate`.

## Spec
V1--v3 protocols/producers remain frozen. The v3 failure artifact is `artifacts/p224_rational_translated_chart.json`, SHA-256 `cd014efe...ee6c`. Atlas protocol: `P224_RATIONAL_TRANSLATED_ATLAS_PROTOCOL.md`; producer: `src/p224_rational_translated_atlas.py`; output target: `artifacts/p224_rational_translated_atlas.json`. Focused source/result/atlas controls pass. Operational caches under `runs/rational-translated-chart/` are restart aids, not independent evidence.

## State
Done: v1 failure disclosure; v2 determinant-correct evaluator; v3 restart wrapper; all 24 worker executions; both mandatory serial mutations; and the committed v3 boundary artifact. Exactly 22 rows pass the `Q` chart, all three mandatory mutations reject, and the only two determinant failures are the `P` rows. Atlas protocol, producer, and focused tests are implemented. Not done: execute the secondary `P:selected` chart and identity branch, integrate the result, update the research ledger/PR.

## Next steps
1. Commit the boundary artifact and atlas protocol/producer, push this checkpoint, and pass `scripts/checkpoint.sh gate`.
2. Run `SYMPY_GROUND_TYPES=python python3 experiments/nist-333-transfer-20261120/src/p224_rational_translated_atlas.py --progress --out experiments/nist-333-transfer-20261120/artifacts/p224_rational_translated_atlas.json`.
3. Inspect all checks, input hashes, schedules, mutations, timings, and cache receipts; independently replay focused tests.
4. Integrate the passing artifact into README/report/requirements/attempts/ACTIVE, assessment and follow-on status; add artifact tests; run the pinned suite.
5. Commit, push, update draft PR #2519 and research ledger. Restore the pre-existing HEC `.resume/RESUME.md` after the run checkpoint is no longer needed.
6. Continue to the source-to-signed-divisor recovery formula, exception atlas, selected-kernel equality, polarized transpose, and `pi^dagger pi=[3]`.

## Runs in flight
none. V3 completed with the exact 22/24 single-chart boundary; atlas execution has not started.

## Stop and success conditions
This stage passes only if both orientation schedules are explicit, all 24 candidate translations replay strictly, every fixed-minor result equals the ordinary backend, all twelve selected results equal their frozen neighbors, and the mandatory duplicate-column, anchor-sign, and coefficient mutations reject. A passing stage still does not complete the overall goal; continue toward signed source recovery and composition. Stop this run and report honestly on any bound-input drift, nonzero-minor failure, backend disagreement, or mutation survival.

## Open questions
The fixed-minor schedules may cover only a proper nonempty open subset and do not cover `disc(U)*v2*h0*G0=0`, group-law poles, or the identity. The schedule swap is diagnostic because distinct nonzero-minor schedules can encode the same rational map on their overlap. The same-field destination remains soft-O(p), worse than rho; no complexity reduction follows from this chart.
