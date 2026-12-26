# Cancelling RREF subtraction: protocol v1

Date: 2026-12-26. Branch: `research/cancelling-rref-arithmetic-20261226`, stacked on PR #3675 and draft
PR #3687. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does returning zero directly for equal-operand subtraction reduce charged scalar work while preserving
RREF, rank, target recovery, and width-8 replay documents? This is exact scalar implementation
engineering. No novelty, asymptotic, wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0BN/P8BN:** reviewed signed RREF baselines with zero, unit, and negation shortcuts.
- **D0BC/P8BC:** identical streams and replay, with an additional opt-in cancelling-arithmetic path. For
  prime modulus `r`, it returns zero for `a-a` without charging a modular subtraction. Every other input
  uses the signed path in the original order.

The baseline insert methods remain unchanged. Candidate paths must return identical pivot columns, pivot
rows, right-hand sides, rank, and solution. Replay documents must be byte-identical, with zero replay
inversions and 508 width-8 table additions.

## Controls and required identities

Add direct cancellation controls for zero, one, minus one, and non-identity operands, plus original/
reduced/signed/cancelling RREF differential controls covering sparse rows, signed factors, zero right-hand
sides, dependent rows, and full-rank systems. Require exact RREF/solution equality and strictly fewer
scalar operations when equal-operand subtractions occur. Add an end-to-end D0BN/D0BC control requiring
identical documents and replay outcomes, lower scalar work, lower complete work, correct target, and
successful width-8 replay.

D0BN/P8BN must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `17d6121019b852331f51318810ee88626a3bb717bb6255f887bec25d9b9eab2a`.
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

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0BC/D0BN and P8BC/P8BN on
mutually admitted cells. Report producer/replay/total work, scalar operations, other field counters, saved
work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate ratios, and
descriptive finite fits. Parity applies to mutually admitted pairs; censoring alone does not suppress other
comparisons. A lower median and aggregate with exact correctness is a toy engineering reduction only.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/cancelling-rref-arithmetic-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review. Package the result
in `isogeny-labs/artifacts` with a scoped verifier and portfolio lane 26.

## Sources checked

- Signed RREF analysis at `40718ba2f1538c2379b6b919baf3da88331cb99c`, independently audited, with
  analysis SHA-256 `17d6121019b852331f51318810ee88626a3bb717bb6255f887bec25d9b9eab2a`.
- `sub_reduced` and `scalar_sub_reduced` in `suite/src/cryptanalysis/quasilinear_relations.rs`: the
  baseline charges equal-operand subtraction; the candidate returns exact zero.

## Pre-ladder gate

Run identity/RREF differential controls and a 12-bit four-arm smoke. Independent review must verify exact
non-cancelling arithmetic, pivot semantics, replay parity, and baseline reproduction before the full ladder.
