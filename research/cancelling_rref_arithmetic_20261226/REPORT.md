# Cancelling RREF subtraction

Status: full panel and analysis complete; all empirical results are `[pcc:unverified]`.
Implementation and analysis commit: `38d56293f2`; draft PR #3687.

## Question and frozen experiment

Does returning zero directly for equal-operand subtraction reduce charged scalar work while preserving
RREF, rank, target recovery, and width-8 replay documents? Public synthetic prime-field curves use
12–26-bit primes, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight 16, a
100,000,000 total-work cap, two clean repeats, a 120-second CPU cap, and a 2-GiB memory cap. The exact
protocol and seeds are frozen here.

D0BN/P8BN are the reviewed signed RREF baselines. D0BC/P8BC use an explicit cancelling path that returns
zero for `a-a` without charging a modular subtraction. Every other input uses the signed path in the
original order. The signed baseline is pinned by SHA-256
`17d6121019b852331f51318810ee88626a3bb717bb6255f887bec25d9b9eab2a`.

## Results

All 96 cells and 192 invocation slots completed with identical repeat mathematical JSON and replay bytes.
All 48 D0BN/P8BN baselines reproduce exactly. All 46 admitted baseline/cancelling pairs have byte-identical
replay documents and identical independent-replay work. Admission is 24/22/24/22, with no transitions.

| Matched comparison | Wins | Median cancelling/baseline | Range | Matched aggregate | Saved charged work | Scalar-op ratio | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|---:|
| D0BC / D0BN | 24/24 | 0.9986838395779565 | 0.9984869705570553–0.9990615410510462 | 0.9987093385232939 | 548,055 | 0.9807600667937826 | 1.1920928955078125e-7 |
| P8BC / P8BN | 22/22 | 0.9987735067605854 | 0.9985068345863932–0.9988897531355188 | 0.9988141722463746 | 359,136 | 0.9809194754003321 | 4.76837158203125e-7 |

D0 scalar operations fall from 28,485,286 to 27,937,231 while producer work falls from 287,874,162 to
287,326,107. P8 scalar operations fall from 18,822,124 to 18,462,988 while producer work falls from
201,785,367 to 201,426,231. Independent replay is unchanged in every pair and has zero inversions.

The four censored rows are P8BN/P8BC 126886444/126755949 (26-bit seed 23) and 102815207/102699051
(26-bit seed 37). Descriptive finite fits give D0BN 1.9564853949755219, D0BC 1.9564701755471503, P8BN
1.829838796296541, and P8BC 1.829875141371551. These fits establish no asymptotic result.

## Correctness and independent review

Direct controls cover equal zero, one, `-1`, and arbitrary operands, plus a non-cancelling subtraction and
exact scalar charges. The RREF differential compares original, sparse, reduced, signed, and cancelling
pivots, right-hand sides, independence, rank, and solutions. Twenty example tests, ten dense library tests,
and five analysis tests pass. The end-to-end control requires byte-identical documents, lower scalar work,
correct target recovery, 508 table additions, and zero replay inversions. Independent agent-47 review
cleared the arithmetic and wiring before the ladder.

Full replay totals are 47,578 closed relations, 67,234 accounted partial candidates, 258,358 extra
terms, 96 targets, and 48,768 = 96 × 508 actual width-8 table additions. No replay inversion occurs.
Independent full-panel audit found no scoped blocker, freshly replayed every primary document with zero
outcome mismatches, and confirmed that every total-work saving equals the scalar-operation saving exactly.

## Evidence and interpretation

Raw run: `research/cancelling_rref_arithmetic_20261226/data/ladder-v1-20261226T115545Z`.
Remote archive: `gs://clyde-frog/artifacts/cancelling-rref-arithmetic-20261226/v1/`.
The manifest binds 390 raw objects totaling 185,828,848 bytes. Fresh recursive readback checked all 391
objects (390 raw objects plus the manifest), with matching sizes and SHA-256 digests and zero failures;
`data/GCS-READBACK.json` is the receipt.

- Results SHA-256: `bbb198e299ac7d9e8038c87c256044bcd20b82feef08561642bc3aaeedc7bd4e`.
- Raw rows SHA-256: `7787f6506aa1fec6353abaec221678b162b51e3b48a927afa3ca143a7dceebb1`.
- Artifact manifest SHA-256: `cf5aa7747c9621e9b16b161b4c9cf11b2286c850e3f70d13cfbb5858ad784c5c`.

This is a uniform toy scalar-implementation reduction with exact RREF and replay parity. It is not a novel
relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm. Equal-operand
cancellation removes actual modular subtractions and their charges; no work is moved to another counter.
