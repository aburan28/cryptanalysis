# Signed RREF negation arithmetic: protocol v1

Date: 2026-12-26. Branch: `research/signed-rref-arithmetic-20261226`, stacked on PR #3664 and draft
PR #3675. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does replacing general modular multiplication by `-1` with exact modular negation reduce charged scalar
work while preserving RREF, rank, target recovery, and width-8 replay documents? This is exact scalar
implementation engineering. No novelty, asymptotic, wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0BE/P8BE:** reviewed reduced RREF baselines with zero and unit identity shortcuts.
- **D0BN/P8BN:** identical streams and replay, with an additional opt-in signed-arithmetic path. For prime
  modulus `r`, it computes `(-1)*a` as `r-a` when `a != 0` and `0` otherwise. Every other input uses the
  reduced path in the original order.

The baseline insert methods remain unchanged. Candidate paths must return identical pivot columns, pivot
rows, right-hand sides, rank, and solution. Replay documents must be byte-identical, with zero replay
inversions and 508 width-8 table additions.

## Controls and required identities

Add direct `-1` controls covering zero, one, minus one, and non-identity operands, plus original/reduced/
signed RREF differential controls covering sparse rows, signed factors, zero right-hand sides, dependent
rows, and full-rank systems. Require exact RREF/solution equality and strictly fewer scalar operations
when negation shortcuts occur. Add an end-to-end D0BE/D0BN control requiring identical documents and
replay outcomes, lower scalar work, lower complete work, correct target, and successful width-8 replay.

D0BE/P8BE must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `ecc65e21ee263e447f3f608bd2d0123d9b9d94fc9f15714f10ea310b8a413d4e`.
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

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0BN/D0BE and P8BN/P8BE on
mutually admitted cells. Report producer/replay/total work, scalar operations, other field counters, saved
work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate ratios, and
descriptive finite fits. Parity applies to mutually admitted pairs; censoring alone does not suppress other
comparisons. A lower median and aggregate with exact correctness is a toy engineering reduction only.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/signed-rref-arithmetic-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review. Package the result
in `isogeny-labs/artifacts` with a scoped verifier and portfolio lane 25.

## Sources checked

- Reduced RREF analysis at `07866e52f10510a46ff361321834a192edce522b`, independently audited, with
  analysis SHA-256 `ecc65e21ee263e447f3f608bd2d0123d9b9d94fc9f15714f10ea310b8a413d4e`.
- `mul_reduced` and `scalar_mul_reduced` in `suite/src/cryptanalysis/quasilinear_relations.rs`: the
  baseline uses general modular multiplication for `-1`; the candidate uses exact negation.

## Pre-ladder gate

Run identity/RREF differential controls and a 12-bit four-arm smoke. Independent review must verify exact
non-identity arithmetic, pivot semantics, replay parity, and baseline reproduction before the full ladder.
