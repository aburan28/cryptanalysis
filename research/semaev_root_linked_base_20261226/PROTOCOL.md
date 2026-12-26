# Semaev root-linked factor base: protocol v1

Date: 2026-12-26. Branch: `research/semaev-root-linked-base-20261226`, stacked on PR #3721 and draft
PR #3738. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does selecting factor-base points by Semaev root links improve full charged recovery against the batched
D0BT/P8BT incumbent? This is a factor-base selection experiment, not an arithmetic shortcut. No novelty,
asymptotic, wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0BT/P8BT:** reviewed batched-table incumbents using the first B valid curve points.
- **D0BL/P8BL:** identical streams, pair-table arithmetic, and reciprocal RREF, but the base is selected
  from the first `2B` valid curve points by Semaev root links.

For every unordered candidate pair `(x1,x2)`, compute the S3 coefficients and discriminant. For each
quadratic root `x3` that is itself in the candidate pool, increment the root-link score of `x1`, `x2`, and
`x3`. Select B highest-scoring points, breaking ties by smaller x, then restore ascending-x order. All
coefficient evaluation, discriminants, square roots, denominator inversions, root-membership hash/probe
lookups, score increments, score/x comparators, truncation, and final index construction are charged.
Target coordinates and factor-base points are used without discrete-log knowledge.

The baseline construction remains unchanged. Candidate and baseline factor bases may differ, so replay
documents need not match. Every candidate relation, partial candidate, rank-bearing relation, and target
must pass independent EC replay. Noncanonical bases and pools are ingested as coordinates with on-curve
and duplicate checks; the canonical replay path and its counters remain unchanged. No target scalar or base
logarithm may be used by the algorithm.

## Controls and required identities

Validate root-linked construction for determinism, distinct on-curve points, complete candidate indexing,
and no scalar access. Compare against the incumbent on identical curve/target coordinates. Require full
rank B+1 and correct coordinate-only recovery for every admitted cell. Independent replay must account for
all closed relations, skipped partials and extra terms, with zero inversions and 508 width-8 table
additions.

D0BT/P8BT must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `f85432f3c5fe42b5a3699b6c320eb1f040864fd63f74dafc2d7ebe3bb3a38094`.
Any invalid candidate replay, rank, or recovery blocks comparisons.

## Panel and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight
16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots. Every cell needs two clean
invocations, raw mathematical stdout/replay equality, rank B+1, correct coordinate-only target, complete
closed-relation/target replay, nonzero exact work, and total complete work <=100,000,000. CPU cap is 120
seconds and memory cap 2 GiB per process. Report all cap-censored rows and admission transitions.
Candidate/baseline missing reports remain censored without suppressing unrelated admitted comparisons.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target, including selection setup. Compare
D0BL/D0BT and P8BL/P8BT on mutually admitted cells. Report producer/replay/total work, selection counters,
saved work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate ratios,
and descriptive finite fits. Parity means independent replay validity on mutually admitted cells, not
identical documents or relation coefficients. Censoring alone does not suppress other comparisons.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/semaev-root-linked-base-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent algebraic, semantic, and measurement review. Package the result in
`isogeny-labs/artifacts` with a scoped verifier and portfolio lane 29.

## Sources checked

- Batched pair-table analysis at `cc55c2e6d81f19d5a896a9d749ac9cec70fece2a`, independently audited, with
  analysis SHA-256 `f85432f3c5fe42b5a3699b6c320eb1f040864fd63f74dafc2d7ebe3bb3a38094`.
- `s3_coefficients`, `FactorBase::build`, and independent replay in
  `suite/src/cryptanalysis/quasilinear_relations.rs`.
- Direct atlas searches for Semaev/discriminant/greedy factor-base selection found no closed prime-field
  root-link selection mechanism. Binary-subspace and generic pair-table selection results are separate.

## Pre-ladder gate

Run construction/replay controls and a 12-bit four-arm smoke. Independent review must verify the selection
formula, no-scalar gate, charged setup, independent replay, and baseline reproduction before the full
ladder. Preserve partial evidence and use collision-safe resume if an outer task times out.
