# Resume: P-224 rational translated-Jacobian chart

## Goal
Turn the unlabelled P-224 Tian two-lift set into the actual destination bridge: recover the level-2 Weil/theta marking, execute the signed divisor lift, and ultimately verify both compositions, especially `pi^dagger pi = [3]`, on generic, kernel, and exceptional points. This stage promotes the finite candidate-plus-anchor computation to an explicit rational translated-class chart. Standing remains producer-unverified and no DLP speedup is claimed.

## Lead / hypothesis
V3 completed all missing workers and retained the exact single-chart failure: the `Q` chart passes 22/24 rows, missing only `P:selected` and `P:alternate`. The latter is the identity boundary `-pi(P)+pi(P)=0`, which v1--v3 mistakenly demanded from a main chart while explicitly excluding the identity in their boundaries. The frozen atlas now keeps the 22 exact `Q` rows, derives a secondary chart at `P:selected` for `2P`, and adds an executable identity branch for `P:alternate`.

## Spec
V1--v3 protocols/producers remain frozen. The v3 failure artifact is `artifacts/p224_rational_translated_chart.json`, SHA-256 `cd014efe...ee6c`. Atlas protocol: `P224_RATIONAL_TRANSLATED_ATLAS_PROTOCOL.md`; producer: `src/p224_rational_translated_atlas.py`; output target: `artifacts/p224_rational_translated_atlas.json`. Focused source/result/atlas controls pass. Operational caches under `runs/rational-translated-chart/` are restart aids, not independent evidence.

## State
Done: v1 failure disclosure; v2 determinant-correct evaluator; v3 restart wrapper and committed 22/24 single-chart boundary; passing atlas artifact SHA-256 `3f948b5c...383ce`; 22 `Q` rows, a 14-minor secondary `P:selected` chart matching ordinary/frozen `2P`, and exact `P:alternate` identity `-P+P=0`; all 24 rows routed, all 12 selected neighbors match, and all controls reject. Integrated in commit `b2483d62a` with README/report/requirements/attempts/ACTIVE plus regenerated assessment/follow-on artifacts. Focused source/result/status tests pass. Not done: full pinned suite, PR/ledger update, source-only divisor/sign recovery, remaining exceptions, kernel equality, transpose/composition.

## Next steps
1. Push commit `b2483d62a`, publish a checkpoint, and pass `scripts/checkpoint.sh gate`.
2. Run the full pinned experiment test suite and record count/wall time.
3. Update draft PR #2519 and research ledger with both the retained 22/24 single-chart failure and passing routed atlas; keep the source-only/global boundaries explicit.
4. Restore the pre-existing HEC `.resume/RESUME.md` after the result is durable.
5. Continue to source-only Tian divisor/sign recovery, remaining exception charts, selected-kernel equality, polarized transpose, and `pi^dagger pi=[3]`.

## Runs in flight
none. Atlas execution and focused integration tests are complete.

## Stop and success conditions
This stage passes only if both orientation schedules are explicit, all 24 candidate translations replay strictly, every fixed-minor result equals the ordinary backend, all twelve selected results equal their frozen neighbors, and the mandatory duplicate-column, anchor-sign, and coefficient mutations reject. A passing stage still does not complete the overall goal; continue toward signed source recovery and composition. Stop this run and report honestly on any bound-input drift, nonzero-minor failure, backend disagreement, or mutation survival.

## Open questions
The fixed-minor schedules may cover only a proper nonempty open subset and do not cover `disc(U)*v2*h0*G0=0`, group-law poles, or the identity. The schedule swap is diagnostic because distinct nonzero-minor schedules can encode the same rational map on their overlap. The same-field destination remains soft-O(p), worse than rho; no complexity reduction follows from this chart.
