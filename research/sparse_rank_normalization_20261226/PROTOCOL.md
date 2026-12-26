# Sparse-aware rank normalization: protocol v1

Date: 2026-12-26. Branch: `research/sparse-rank-normalization-20261226`, stacked on PR #3647 and draft
PR #3655. Public synthetic prime-field curves only. All results are `[pcc:unverified]`.

## Question

Does skipping modular multiplications whose input is zero during new-pivot normalization reduce exact
charged scalar work while preserving the RREF, rank, target recovery, and width-8 replay documents?
This is known sparse implementation engineering. No novelty, asymptotic, wall-time, or sub-rho claim is
preregistered.

## Frozen arms

- **D0BX/P8BX:** reviewed combined batched-residual and width-8 replay baselines.
- **D0BS/P8BS:** identical streams, candidate generation, and replay, but `RankSystem` skips a new-pivot
  normalization multiplication when the row value is zero. Every nonzero value is multiplied by the same
  inverse in the same order as the baseline.

The baseline `insert` API remains unchanged. The sparse-aware path must use an explicit opt-in method and
must return identical pivot columns, pivot rows, right-hand sides, rank, and solution on differential
controls. Only producer work may change. Replay documents must be byte-identical, with zero replay
inversions and 508 width-8 table additions.

## Controls and required identities

Add deterministic and seeded differential controls covering sparse rows, zero right-hand sides, dependent
rows, full-rank systems, and random matrices. Require exact RREF/solution equality and strictly fewer
scalar operations whenever a normalized new row contains zeros. Add an end-to-end D0BX/D0BS control
requiring identical documents and replay outcomes, lower scalar work, lower complete work, correct target,
and successful width-8 replay.

D0BX/P8BX must exactly reproduce producer, independent replay, total counters, rank, target, and replay
semantics from analysis SHA-256 `c4b4d775f46f2a0fc3da6e4140648d908d5d8e7b3c6fa8c1d10d4906e34e804b`.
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

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0BS/D0BX and P8BS/P8BX on
mutually admitted cells. Report producer/replay/total work, scalar operations, other field counters, saved
work, paired medians/ranges/win-loss counts, exact two-sided sign tests, matched aggregate ratios, and
descriptive finite fits. Parity applies to mutually admitted pairs; censoring alone does not suppress other
comparisons. A lower median and aggregate with exact correctness is a toy engineering reduction only.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/sparse-rank-normalization-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review. Package the result
in `isogeny-labs/artifacts` with a scoped verifier and portfolio lane 23.

## Sources checked

- Combined batched-width-8 analysis at `2092dab8030ca4308a86e2eb084ae42ba45b5161`, independently audited,
  with analysis SHA-256 `c4b4d775f46f2a0fc3da6e4140648d908d5d8e7b3c6fa8c1d10d4906e34e804b`.
- `RankSystem::insert` in `suite/src/cryptanalysis/quasilinear_relations.rs`: the frozen baseline
  normalizes every row value, including zeros. The candidate changes only zero-valued work.

## Pre-ladder gate

Run RREF differential controls and a 12-bit four-arm smoke. Independent review must verify exact nonzero
arithmetic, pivot semantics, replay parity, and baseline reproduction before the full 96-cell ladder.
