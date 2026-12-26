# Reciprocal RREF normalization: protocol v1

Date: 2026-12-26. Branch: `research/reciprocal-rref-arithmetic-20261226`, stacked on PR #3687 and draft
PR #3699. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does assigning exact one to the leading pivot entry during RREF normalization, rather than evaluating
`pivot * inverse(pivot)`, reduce charged scalar work while preserving RREF, rank, target recovery, and
width-8 replay documents? This is exact scalar implementation engineering. No novelty, asymptotic,
wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0BC/P8BC:** reviewed cancelling RREF baselines with zero, unit, negation, and equal-subtraction
  shortcuts.
- **D0BR/P8BR:** identical streams and replay, with an additional opt-in reciprocal-normalization path.
  After computing the same charged pivot inverse, it assigns exact one at the known leading column and
  uses the cancelling path for every other entry and operation.

The baseline insert methods remain unchanged. Candidate paths must return identical pivot columns, pivot
rows, right-hand sides, rank, and solution. Replay documents must be byte-identical, with zero replay
inversions and 508 width-8 table additions. Each independent pivot outside `{1,-1}` must save exactly one
scalar operation relative to its matched cancelling insertion; pivots in `{1,-1}` and dependent insertions
save zero because the existing unit and signed-negation paths already remove those self-products.

## Controls and required identities

Add direct nonunit-pivot controls proving exact RREF equality and a one-operation saving, unit-pivot and
dependent-row controls, plus original/sparse/reduced/signed/cancelling/reciprocal RREF differential
controls covering sparse rows, signed factors, zero right-hand sides, dependent rows, and full-rank
systems. Require exact RREF/solution equality and the unit/nonunit/dependent saving invariant. Add an
end-to-end D0BC/D0BR control requiring identical documents and replay outcomes, equal scalar and total-work
savings, lower complete work, correct target, and successful width-8 replay.

D0BC/P8BC must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `bbb198e299ac7d9e8038c87c256044bcd20b82feef08561642bc3aaeedc7bd4e`.
Additive diagnostics do not alter historical counters. Any RREF, verdict, or recovery mismatch suppresses
comparisons.

## Panel and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight
16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots. Every cell needs two clean
invocations, raw mathematical stdout/replay equality, rank B+1, correct coordinate-only target, complete
closed-relation/target replay, nonzero exact work, and total complete work <=100,000,000. CPU cap is 120
seconds and memory cap 2 GiB per process. Closed replay must account for every skipped partial and extra
term. Report all cap-censored rows and admission transitions separately.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0BR/D0BC and P8BR/P8BC on
mutually admitted cells. Report producer/replay/total work, scalar operations, other field counters, saved
work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate ratios, and
descriptive finite fits. Parity applies to mutually admitted pairs; censoring alone does not suppress other
comparisons. A lower median and aggregate with exact correctness is a toy engineering reduction only.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/reciprocal-rref-arithmetic-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review. Package the result
in `isogeny-labs/artifacts` with a scoped verifier and portfolio lane 27.

## Sources checked

- Cancelling RREF analysis at `b2069be597d04f9d0188c126c5337daf7c699230`, independently audited, with
  analysis SHA-256 `bbb198e299ac7d9e8038c87c256044bcd20b82feef08561642bc3aaeedc7bd4e`.
- `RankSystem::insert_impl` in `suite/src/cryptanalysis/quasilinear_relations.rs`: the baseline evaluates
  the leading reciprocal self-product even though its value is exactly one.
- Direct searches of `crypto-autoresearcher:knowledge/leads/ecdlp/` and `research-kb:docs/` for reciprocal
  pivot/self-normalization leads. The atlas CLI lacked its orchestration module and the research-kb
  executable was unavailable; no absence-of-prior-art claim is made.

## Pre-ladder gate

Run identity/RREF differential controls and a 12-bit four-arm smoke. Independent review must verify exact
non-leading arithmetic, pivot semantics, unit/nonunit savings, replay parity, and baseline reproduction before
the full ladder.
