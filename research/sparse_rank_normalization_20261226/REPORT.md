# Sparse-aware rank normalization

Status: full panel and analysis complete; all empirical results are `[pcc:unverified]`.
Implementation commit: `90d0233f2f`; matched-scalar analysis commit: `ddbe833ade`; draft PR #3655.

## Question and frozen experiment

Does skipping modular multiplications whose input is zero during new-pivot normalization reduce exact
charged work while preserving the RREF, rank, target recovery, and width-8 replay documents? Public
synthetic prime-field curves use 12–26-bit primes, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`,
inversion weight 16, a 100,000,000 total-work cap, two clean repeats, a 120-second CPU cap, and a 2-GiB
memory cap. The exact protocol and seeds are frozen here.

D0BX/P8BX are the combined batched-residual/width-8 baselines. D0BS/P8BS use the explicit
`insert_sparse_normalized` path, which skips `inverse * 0` and performs every nonzero multiplication in
the original order. Candidate generation, pivot selection, right-hand sides, back-elimination, and replay
are unchanged. The combined baseline is pinned by SHA-256
`c4b4d775f46f2a0fc3da6e4140648d908d5d8e7b3c6fa8c1d10d4906e34e804b`.

## Results

All 96 cells and 192 invocation slots completed with identical repeat mathematical JSON and replay bytes.
All 48 D0BX/P8BX baselines reproduce exactly. All 46 admitted baseline/sparse pairs have byte-identical
replay documents and identical independent-replay work. Admission is 24/22/24/22, with no transitions.

| Matched comparison | Wins | Median sparse/baseline | Range | Matched aggregate | Saved charged work | Scalar-op ratio | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|---:|
| D0BS / D0BX | 24/24 | 0.9987218477067463 | 0.9981568832761772–0.9994108698055487 | 0.9986618527951536 | 571,822 | 0.98165936699282 | 1.1920928955078125e-7 |
| P8BS / P8BX | 22/22 | 0.9990372493168082 | 0.9985690462391090–0.9995501186331002 | 0.9988365991531604 | 354,245 | 0.982682796962571 | 4.76837158203125e-7 |

D0 scalar operations fall from 31,177,877 to 30,606,055 while producer work falls from 290,566,753 to
289,994,931. P8 scalar operations fall from 20,456,248 to 20,102,003 while producer work falls from
203,419,491 to 203,065,246. Independent replay is unchanged in every pair and has zero inversions.

The four censored rows are P8BX/P8BS 127510878/127395668 (26-bit seed 23) and 103310821/103216872
(26-bit seed 37). Descriptive finite fits give D0BX 1.9572628463479314, D0BS 1.9571911727317164, P8BX
1.8305833729147576, and P8BS 1.830406685945006. These fits establish no asymptotic result.

## Correctness and independent review

The RREF differential control compares pivot columns, pivot rows, right-hand sides, independence, rank,
and solutions on sparse, dependent, zero-RHS, and full-rank systems. Seventeen example tests, ten dense
library tests, and five analysis tests pass. The end-to-end control requires byte-identical documents,
lower scalar work, correct target recovery, 508 width-8 table additions, and zero replay inversions.
Independent agent-47 review cleared the arithmetic and wiring before the ladder.

Full replay totals are 47,578 closed relations, 67,234 accounted partial candidates, 258,358 extra
terms, 96 targets, and 48,768 = 96 × 508 actual table additions. No replay inversion occurs. Independent
full-panel audit found no scoped blocker, freshly replayed every primary document with zero outcome
mismatches, and confirmed that every total-work saving equals the scalar-operation saving exactly.

## Evidence and interpretation

Raw run: `research/sparse_rank_normalization_20261226/data/ladder-v1-20261226T093328Z`.
Remote archive: `gs://clyde-frog/artifacts/sparse-rank-normalization-20261226/v1/`.
The manifest binds 390 raw objects totaling 185,827,716 bytes. Full remote readback passed for all
391 objects (390 raw objects plus the manifest), with no size or hash failures.

- Results SHA-256: `d3e65c3bdf21e01b8353d37e37a06af8249bc7fc92e477827d7ddfa737666491`.
- Raw rows SHA-256: `0be198397dfd928d25e5a8535ed5b2b09becf4b4ea2dbed7b47c75524e162684`.
- Artifact manifest SHA-256: `3d57ddb84cee6c77a8787f2d8ed0043d9dff6cd026c0954b0765757c007987e7`.

This is a uniform toy sparse-implementation reduction with exact RREF and replay parity. It is not a novel
relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm. Scalar-linear-
algebra savings are larger than total-work savings but remain a constant-factor effect.
