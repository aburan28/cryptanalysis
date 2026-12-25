# Run report

- **Task:** jets, integral, differential, ML, fibers, isogenies, and torsion variance; Conductor `T-14027`; umbrella PR `#3046`.
- **Coordinator:** OpenCode `openrouter/moonshotai/kimi-k3.1-pro`, harness-default thinking, session `ses_d7abe1fd4ffertqXA0OGqGOKZC`.
- **Research worker:** Anthropic `claude-mythos-5-1`, `effort=max`, 128,000 maximum output tokens, through Delphi WIF.

## Inputs and commands

1. Created branch `opencode/jets-integral-differential-ml-fibers-isogenies-20261218` and draft PR `#3046` after the `docs/ACTIVE.md` tracking commit.
2. A read-only inventory covers jet, integral, differential, ML, fiber, isogeny, and summation-polynomial/torsion evidence, including distinctions between equivalent hardness and different representation cost.
3. The evidence will be frozen before submitting the Mythos request.

## Collection and review

- Request `jets-integral-differential-ml-fibers-isogenies-mythos51-20261218` finished on 2026-12-18 with `status=succeeded`, `stop_reason=end_turn`, request hash `9e78eb4b2ba61f7d`, and 73,785 output tokens.
- `MYTHOS_REPORT.md` is 5,354 words and covers jets, integral, differential, ML, fibers, isogenies, torsion variation, eight classified leads, and three proposed experiments.
- The initial prose-lint pass found seven untagged mechanism/cost statements; they are now explicitly `[pcc:unverified]`.
- `INDEPENDENT_REVIEW.md` gives an overall **REVISE BEFORE PROMOTION** verdict: no lead is acceptable verbatim; L1/L3 are rejected as proposed and the other six require substantive revision. `DECISIONS.md` records the binding dispositions and cross-cutting corrections.
- Mythos revision request `jets-isogenies-report-revision-mythos51-20261218`: `succeeded`, `end_turn`, request hash `363e0e4cd6b81eb3`. `MYTHOS_REPORT_REV2.md` is 7,656 words, adds L9–L12 and the December 14 large-prime baseline, and rebuilds E1–E3. Independent `REV2_REVIEW.md` verified all original corrections and required 12 additional edits. Those edits are now applied: discriminant and graph-rank corrections, charged projection/translates, qualified G4 eligibility, bounded Miller-jet/Prym statements, membership complexity, equivalence containment, realizable base laws, common-rank support, and binding holdout power. The corrected report and review pass prose lint.

## Evidence limits

No new experiment, benchmark, proof, or PCC claim has been run. The report is promoted only after complete output, independent review, and prose-lint checks.
