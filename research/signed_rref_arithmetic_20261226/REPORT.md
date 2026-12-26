# Signed RREF negation arithmetic

Status: full panel and analysis complete; all empirical results are `[pcc:unverified]`.
Implementation and analysis commit: `36833b395e`; draft PR #3675.

## Question and frozen experiment

Does replacing general modular multiplication by `-1` with exact modular negation reduce charged scalar
work while preserving RREF, rank, target recovery, and width-8 replay documents? Public synthetic
prime-field curves use 12–26-bit primes, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion
weight 16, a 100,000,000 total-work cap, two clean repeats, a 120-second CPU cap, and a 2-GiB memory cap.
The exact protocol and seeds are frozen here.

D0BE/P8BE are the reviewed reduced RREF baselines. D0BN/P8BN use an explicit signed path that computes
`(-1)*a` as `r-a` when `a != 0` and zero otherwise. Every other input uses the reduced path in the
original order. The reduced baseline is pinned by SHA-256
`ecc65e21ee263e447f3f608bd2d0123d9b9d94fc9f15714f10ea310b8a413d4e`.

## Results

All 96 cells and 192 invocation slots completed with identical repeat mathematical JSON and replay bytes.
All 48 D0BE/P8BE baselines reproduce exactly. All 46 admitted baseline/signed pairs have byte-identical
replay documents and identical independent-replay work. Admission is 24/22/24/22, with no transitions.

| Matched comparison | Wins | Median signed/baseline | Range | Matched aggregate | Saved charged work | Scalar-op ratio | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|---:|
| D0BN / D0BE | 24/24 | 0.9988899805240732 | 0.9967989284109426–0.9994113618011446 | 0.9981457427514634 | 788,838 | 0.9730534037500148 | 1.1920928955078125e-7 |
| P8BN / P8BE | 22/22 | 0.9989325889853438 | 0.9981841064868273–0.9995458619943554 | 0.9984564476995185 | 468,198 | 0.9757288654901666 | 4.76837158203125e-7 |

D0 scalar operations fall from 29,274,124 to 28,485,286 while producer work falls from 288,663,000 to
287,874,162. P8 scalar operations fall from 19,290,322 to 18,822,124 while producer work falls from
202,253,565 to 201,785,367. Independent replay is unchanged in every pair and has zero inversions.

The four censored rows are P8BE/P8BN 127075767/126886444 (26-bit seed 23) and 102961543/102815207
(26-bit seed 37). Descriptive finite fits give D0BE 1.9568540463773278, D0BN 1.9564853949755219, P8BE
1.8301120658731391, and P8BN 1.829838796296541. These fits establish no asymptotic result.

## Correctness and independent review

Direct controls cover `-1` with zero, arbitrary operands, and itself, plus exact scalar charges and
non-identity arithmetic. The RREF differential compares original, sparse, reduced, and signed pivots,
right-hand sides, independence, rank, and solutions. Nineteen example tests, ten dense library tests, and
five analysis tests pass. The end-to-end control requires byte-identical documents, lower scalar work,
correct target recovery, 508 table additions, and zero replay inversions. Independent agent-47 review
cleared the arithmetic and wiring before the ladder.

Full replay totals are 47,578 closed relations, 67,234 accounted partial candidates, 258,358 extra
terms, 96 targets, and 48,768 = 96 × 508 actual width-8 table additions. No replay inversion occurs.
Independent full-panel audit found no scoped blocker, freshly replayed every primary document with zero
outcome mismatches, and confirmed that every total-work saving equals the scalar-operation saving exactly.

## Evidence and interpretation

Raw run: `research/signed_rref_arithmetic_20261226/data/ladder-v1-20261226T110931Z`.
Remote archive: `gs://clyde-frog/artifacts/signed-rref-arithmetic-20261226/v1/`.
The manifest binds 390 raw objects totaling 185,826,614 bytes. Full remote readback passed for all
391 objects (390 raw objects plus the manifest), with no size or hash failures.

- Results SHA-256: `17d6121019b852331f51318810ee88626a3bb717bb6255f887bec25d9b9eab2a`.
- Raw rows SHA-256: `5cc53271f9f8669bafd9abe4405207b8fe36b4524c2b1a8c925a34725769b92e`.
- Artifact manifest SHA-256: `a18decbc7a95237f5565754a0cfb20358c1a46db1b7dec7f7817e864715b50b4`.

This is a uniform toy scalar-implementation reduction with exact RREF and replay parity. It is not a novel
relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm. Negation
shortcuts remove actual modular multiplications and their charges; no work is moved to another counter.
