# Combined batched residuals and width-8 replay: protocol v1

Date: 2026-12-26. Branch: `research/combined-batched-wide-20261226`, stacked on PR #3633 and draft
PR #3647. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does combining Montgomery-batched candidate residual evaluation with the reviewed width-8 closed replay
reduce exact charged work against the stronger D0X/P8X incumbent while preserving residuals, replay
documents, rank, and coordinate-only target recovery? This is known constant-factor engineering. No
novelty, asymptotic, wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0X/P8X:** reviewed width-8 closed-replay baselines with independent candidate-residual inversions.
- **D0BX/P8BX:** identical streams and width-8 independent replay, but evaluate all `R-P_i` for each
  non-infinity walk state through `CountedCurve::sub_points_batch` with one shared inverse for nonzero
  denominators and the existing exceptional-case path.

D0BX/P8BX must produce byte-identical replay documents to D0X/P8X and identical independent-replay work,
including zero replay inversions and 508 actual width-8 table additions. Only candidate-generation work
may differ. Every prefix product, residual operation, filter, hash, graph, replay, and recovery step is
charged. The planted scalar remains in evaluator custody.

## Controls and required identities

Reuse the exhaustive batched-residual control and the width-4/width-8 subgroup replay controls. Add an
end-to-end D0X/D0BX control requiring identical documents and independent replay outcomes, fewer producer
inversions, lower complete work, successful width-8 replay, zero replay inversions, and 508 table additions.

D0X/P8X must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `baec94df92725bf958cfce8da37fbeae8d520a36f26acbea60c613f505a1e0e5`.
Additive diagnostics such as `candidate_batches` do not alter historical counters. Any point, verdict, or
recovery mismatch suppresses comparisons.

## Panel and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight
16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots. Every cell needs two clean
invocations, raw mathematical stdout/replay equality, rank B+1, correct coordinate-only target, complete
closed-relation/target replay, nonzero exact work, and total complete work <=100,000,000. CPU cap is 120
seconds and memory cap 2 GiB per process. Closed replay must replay no partial candidate and must account
for every skipped partial and every extra term. Report all cap-censored rows and admission transitions
separately.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0BX/D0X and P8BX/P8X on
mutually admitted cells. Report producer/replay/total work, batch and inverse counts, other field counters,
saved work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate ratios,
and descriptive finite fits. Parity applies to mutually admitted pairs; censoring alone does not suppress
other comparisons. A lower median and aggregate with exact correctness is a toy engineering reduction
only. Finite fits cannot establish asymptotic or sub-rho behavior.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/combined-batched-wide-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review. Package the result
in `isogeny-labs/artifacts` with a scoped verifier and portfolio lane 22.

## Sources checked

- Width-8 analysis at `6d18a3c916802daa354cd39f5f9133df9ebc1565`, independently audited, with analysis
  SHA-256 `baec94df92725bf958cfce8da37fbeae8d520a36f26acbea60c613f505a1e0e5`.
- Batched-residual analysis at `9bd06262893f606c65f4f77f3c25297d51e03698`, independently audited, with
  analysis SHA-256 `79ec04b6da1a723469a060f104f1742cf6ef1db930b20b00f9c630feb6bfd2d1`.
- Atlas `LEAD-RHO-batched-inversion-shared-pm`: Montgomery simultaneous inversion is known; no novelty
  is claimed for combining it with the existing replay path.

## Pre-ladder gate

Run arithmetic controls and a 12-bit four-arm smoke. Independent review must verify combined arm wiring,
replay mode, exact counter coverage, and baseline reproduction before the full 96-cell ladder. Do not infer
outcomes from operation-count estimates alone.
