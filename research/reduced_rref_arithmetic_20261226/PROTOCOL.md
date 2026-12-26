# Reduced RREF identity arithmetic: protocol v1

Date: 2026-12-26. Branch: `research/reduced-rref-arithmetic-20261226`, stacked on PR #3655 and draft
PR #3664. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does removing only multiplication by 0 or 1 and subtraction of 0 during RREF reduce exact charged scalar
work while preserving pivots, rank, target recovery, and width-8 replay documents? This is exact scalar
implementation engineering. No novelty, asymptotic, wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0BS/P8BS:** reviewed sparse-normalized baselines, which skip zero-valued new-row normalization
  multiplications.
- **D0BE/P8BE:** identical streams and replay, with an additional opt-in reduced-arithmetic path. It
  returns 0 for `0*a` or `a*0`, `a` for `1*a` or `a*1`, and `a` for `a-0` without charging a modular
  operation. Every other multiplication and subtraction follows the baseline path in the original order.

The baseline insert methods remain unchanged. Candidate paths must return identical pivot columns, pivot
rows, right-hand sides, rank, and solution. Replay documents must be byte-identical, with zero replay
inversions and 508 width-8 table additions.

## Controls and required identities

Add direct identity controls and differential RREF controls covering sparse rows, unit and zero factors,
zero right-hand sides, dependent rows, and full-rank systems. Require exact RREF/solution equality and
strictly fewer scalar operations when identity operations occur. Add an end-to-end D0BS/D0BE control
requiring identical documents and replay outcomes, lower scalar work, lower complete work, correct target,
and successful width-8 replay.

D0BS/P8BS must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `d3e65c3bdf21e01b8353d37e37a06af8249bc7fc92e477827d7ddfa737666491`.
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

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0BE/D0BS and P8BE/P8BS on
mutually admitted cells. Report producer/replay/total work, scalar operations, other field counters, saved
work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate ratios, and
descriptive finite fits. Parity applies to mutually admitted pairs; censoring alone does not suppress other
comparisons. A lower median and aggregate with exact correctness is a toy engineering reduction only.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/reduced-rref-arithmetic-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review. Package the result
in `isogeny-labs/artifacts` with a scoped verifier and portfolio lane 24.

## Sources checked

- Sparse-normalization analysis at `c0d5e178903575266705673f9d3b4df759d23a0e`, independently audited,
  with analysis SHA-256 `d3e65c3bdf21e01b8353d37e37a06af8249bc7fc92e477827d7ddfa737666491`.
- `RankSystem::insert_impl` in `suite/src/cryptanalysis/quasilinear_relations.rs`: the baseline charges
  identity multiplication and zero subtraction; the candidate removes only those no-op operations.

## Pre-ladder gate

Run identity/RREF differential controls and a 12-bit four-arm smoke. Independent review must verify exact
non-identity arithmetic, pivot semantics, replay parity, and baseline reproduction before the full ladder.
