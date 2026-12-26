# Batched dense pair-table affine inversion: protocol v1

Date: 2026-12-26. Branch: `research/batched-pair-table-20261226`, stacked on PR #3699 and draft
PR #3721. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does replacing per-pair affine inversions during dense 2-LP pair-table construction with two Montgomery
batches, one for `P_u+P_v` and one for `P_u-P_v`, reduce charged work while preserving every point, replay
document, rank, target, and admission decision? This is an engineering transfer of simultaneous inversion
already present in the generic pipeline. No novelty, asymptotic, wall-time, or sub-rho claim is proposed.

## Frozen arms

- **D0BR/P8BR:** reviewed reciprocal RREF baselines with sequential `add_point` for every pool pair.
- **D0BT/P8BT:** identical streams and reciprocal RREF, with `add_points_batch` for generic distinct-x
  pairs. Degenerate pairs use the original `add_point` path. Each sign has one Montgomery inversion batch
  with all prefix products, the charged full-product inverse, and backward products charged explicitly.

The baseline insert and pair-table methods remain unchanged. Candidate points and replay documents must be
byte-identical, with zero replay inversions and 508 width-8 table additions. Every batch result must equal
the corresponding sequential point. Batch setup, candidate generation, replay, rank, and target recovery
are all charged.

## Controls and required identities

Add a generic/degenerate `add_points_batch` differential covering ordinary distinct-x pairs, equal-x
inverses, doubling, infinity, and empty/single-element batches. Require exact point equality and fewer
field inversions for a multi-pair generic batch. Add an end-to-end D0BR/D0BT control requiring identical
documents and replay outcomes, lower producer and total work, correct target, and successful width-8
replay. Confirm that savings arise from replaced inversions, with all batch multiplications included.

D0BR/P8BR must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `94ed01d414b04c9a00f2bf3b65dcaa18db9c27c4b64c798a7ede8acb337bcdad`.
Any point, verdict, or recovery mismatch suppresses comparisons.

## Panel and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight
16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots. Every cell needs two clean
invocations, raw mathematical stdout/replay equality, rank B+1, correct coordinate-only target, complete
closed-relation/target replay, nonzero exact work, and total complete work <=100,000,000. CPU cap is 120
seconds and memory cap 2 GiB per process. Closed replay must account for every skipped partial and extra
term. Report all cap-censored rows and admission transitions separately. Candidate/baseline missing reports
remain censored without suppressing unrelated admitted comparisons.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0BT/D0BR and P8BT/P8BR on
mutually admitted cells. Report producer/replay/total work, field inversions and multiplications, other
counters, saved work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate
ratios, and descriptive finite fits. Parity applies to mutually admitted pairs; censoring alone does not
suppress other comparisons. A lower median and aggregate with exact correctness is a toy engineering
reduction only.

Archive smoke, raw logs/rows/replay documents/manifests, failures, interruption receipts, and analysis
under `gs://clyde-frog/artifacts/batched-pair-table-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review. Package the result
in `isogeny-labs/artifacts` with a scoped verifier and portfolio lane 28.

## Sources checked

- Reciprocal RREF analysis at `0de34c183837eac0da6ec8d9c7882cbf127266cb`, independently audited, with
  analysis SHA-256 `94ed01d414b04c9a00f2bf3b65dcaa18db9c27c4b64c798a7ede8acb337bcdad`.
- `CountedCurve::add_point`, `batch_invert`, and `sub_points_batch` in
  `suite/src/cryptanalysis/quasilinear_relations.rs`; sequential `add_point` still performs one inversion
  per generic pair in the dense pair-table loop.
- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-prime-ic-constant-engineering.yaml`:
  simultaneous inversion and blocked pair-table construction are prior art in the generic pipeline, so
  this experiment claims only an engineering transfer to dense 2-LP.

## Pre-ladder gate

Run point/RREF differential controls and a 12-bit four-arm smoke. Independent review must verify exact
batch points, degenerate fallbacks, charged inversion accounting, replay parity, and baseline reproduction
before the full ladder. Preserve partial evidence and use collision-safe resume if an outer task times out.
