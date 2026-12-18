# Run report

- **Task:** Conductor `T-14028`; umbrella PR `#3047`.
- **Coordinator:** OpenCode `openrouter/moonshotai/kimi-k3.1-pro`.
- **Designer/reviewer:** Anthropic `claude-mythos-5-1`, `effort=max`, 128,000 maximum output tokens, through Delphi WIF.

## Collection

- Protocol request `jets-torsion-experiment-protocol-mythos51-20261218`: `succeeded`, `end_turn`, finished 2026-12-18, request hash `feedc62d159ee622`, 63,375 output tokens.
- `PROTOCOL_DRAFT.md` contains complete panels A/B/C, exact formulas and controls, instance-search rules, T-checks versus H-checks, resource caps, Lean obligations, and replay requirements.
- Harness review request `jets-torsion-harness-review-mythos51-20261218`: `succeeded`, `end_turn`, request hash `768e2bda83d771bf`. `HARNESS_REVIEW.md` requires diagonal-jet, sampler, witness-validation, canonicalization, and cost-boundary corrections before frozen experiments. Corrections and expanded KAT/property tests are in progress.
- Independent `PROTOCOL_REVIEW.md` rejects the draft as written. It identifies six fatal issues: resultant artifacts treated as semantic relations, a false single-2-torsion singularity claim, non-relation-preserving K-lifts, an inexact finite-difference assertion, an overbroad Artinian-fibre statement, and incomplete vertical/infinity jet handling. It also requires corrected target, rank, cost, workload, twist-conversion, and replay rules.
- Mythos revision request `jets-torsion-experiment-protocol-revision-mythos51-20261218`: `succeeded`, `end_turn`, request hash `ab6b8ab87c7009e5`. `PROTOCOL_V1_1_AMENDMENTS.md` adjudicates the review, rejects its resultant-artifact finding using projective Semaev semantics, replaces the singularity criterion, and corrects additional C2/B3/B5/control issues. The original independent reviewer is adjudicating these conflicts before freeze.
- Independent `PROTOCOL_REVIEW_V1_1.md` accepts the integrated protocol for freeze, withdraws the earlier F1 objection, and confirms C-2′. `PROTOCOL.md` is the binding 3,853-word integrated protocol with SHA-256 `413c3afc5151ab2fa83884d2622a801ac950b815e6118c225831e09de5e7f484`.
- `SEEDS.json` is now `frozen_v1.1`, with the complete v1.1 contexts and deterministic sampling rules. No outcomes were observed before this freeze.

## Implementation

`suite/src/cryptanalysis/jets_torsion_twist.rs` provides counted prime-field arithmetic, validated affine points and twists, S3 and dense polynomial helpers, genuine value-plus-derivative jets, deterministic streams, and relation verification. After the Mythos corrections, its standalone test build passed 32/32 tests with warnings denied. Full Cargo validation also passed 32/32 selected tests with 4,585 unrelated tests filtered out, using an isolated Cargo home; the five warnings are pre-existing in unrelated suite files. These validate the arithmetic harness only, not the complete experimental driver or any scientific outcome.

## Execution status

The frozen driver compiles and passes 9/9 driver tests, including exhaustive micro-instance projective S3/S4/S5 semantic equivalence and C1.0 singularity checks. A1, B2–B5, C0, C2–C4, the optimized m=4 pipeline, and Lean integration remain explicitly `BLOCKED`; m=4 naive S5 rows are diagnostic only.

Durable manual checkpoints are refreshed in GCS and `/Volumes/data`. The driver-inclusive checkpoint is `20261218T180820Z-checkpoint.tar.gz`, SHA-256 `0be9b3496eafbb24ae8020262819cda4cc0bb9d68d35bd41830230099b9440bf`. The first frozen m=3 attempt halted in A2 at `[0,8,31,114]`. The projective zero was valid, but the semantic oracle omitted the target from its total and searched only `-R`. The corrected oracle includes the target and both target signs modulo global negation; an exact regression now passes and the driver has 10/10 tests. This was an implementation failure, not a mathematical counterexample or experiment outcome. A fresh full run was started after the correction. Unimplemented stages are not scientific outcomes, and all predictions remain `[pcc:unverified]` until raw results are collected and independently reviewed.

## Frozen m=3 outcome

The corrected run completed all implemented stages. A0, A2, B1, C1.0, C1, and A3 passed on all four instances; the overall run remains `BLOCKED` for missing stages. `RESULTS_M3.md` records the homogeneous H_A3/H_A3′ gates, 256/256 planted witness recoveries, and 13,232/13,232 C-2′/gradient agreements. Mythos outcome request `jets-torsion-outcome-review-small-mythos51-20261218`: `succeeded`, `end_turn`; it accepts the arithmetic and limited C1 claim but requires scoped wording and control caveats. Those corrections are applied, including M+S ratios 2.8620×/2.4480×/3.6427×/3.8235×, the exact mixed-tuple excess identity, zero non-degenerate pure-E singular cases, and reconciliation of planted witness recovery with non-degenerate decomposability. No B4/B5, end-to-end, or H_C conclusion is drawn. The raw 27 MiB run is archived by `run-m3.artifacts.json` in GCS and `/Volumes/data`.

## Promotion requirements

1. Complete independent protocol and Mythos harness reviews.
2. Correct all mathematical or implementation defects and freeze the final protocol and seed manifest.
3. Finish the executable driver and replay checks.
4. Pass prose lint and repository checks.
5. Execute only if the required checkpoint gate passes; otherwise deliver protocol and tested implementation without measurements.
