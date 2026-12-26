# Reduced RREF identity arithmetic

Status: full panel and analysis complete; all empirical results are `[pcc:unverified]`.
Implementation and analysis commit: `a2252b0a6e`; draft PR #3664.

## Question and frozen experiment

Does removing only multiplication by 0 or 1 and subtraction of 0 during RREF reduce exact charged scalar
work while preserving pivots, rank, target recovery, and width-8 replay documents? Public synthetic
prime-field curves use 12–26-bit primes, seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion
weight 16, a 100,000,000 total-work cap, two clean repeats, a 120-second CPU cap, and a 2-GiB memory cap.
The exact protocol and seeds are frozen here.

D0BS/P8BS are the reviewed sparse-normalized baselines. D0BE/P8BE use an explicit reduced path that
returns directly for `0*a`, `a*0`, `1*a`, `a*1`, and `a-0`. Every other multiplication and subtraction
uses the original charged operation in the original order. The sparse baseline is pinned by SHA-256
`d3e65c3bdf21e01b8353d37e37a06af8249bc7fc92e477827d7ddfa737666491`.

## Results

All 96 cells and 192 invocation slots completed with identical repeat mathematical JSON and replay bytes.
All 48 D0BS/P8BS baselines reproduce exactly. All 46 admitted baseline/reduced pairs have byte-identical
replay documents and identical independent-replay work. Admission is 24/22/24/22, with no transitions.

| Matched comparison | Wins | Median reduced/baseline | Range | Matched aggregate | Saved charged work | Scalar-op ratio | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|---:|
| D0BE / D0BS | 24/24 | 0.9975129925511526 | 0.9954891009248081–0.9985302407113977 | 0.996878909963855 | 1,331,931 | 0.9564814544050189 | 1.1920928955078125e-7 |
| P8BE / P8BS | 22/22 | 0.9977315386817953 | 0.9969874430213148–0.9983066037735849 | 0.997331196618573 | 811,681 | 0.9596218844460425 | 4.76837158203125e-7 |

D0 scalar operations fall from 30,606,055 to 29,274,124 while producer work falls from 289,994,931 to
288,663,000. P8 scalar operations fall from 20,102,003 to 19,290,322 while producer work falls from
203,065,246 to 202,253,565. Independent replay is unchanged in every pair and has zero inversions.

The four censored rows are P8BS/P8BE 127395668/127075767 (26-bit seed 23) and 103216872/102961543
(26-bit seed 37). Descriptive finite fits give D0BS 1.9571911727317164, D0BE 1.9568540463773278, P8BS
1.830406685945006, and P8BE 1.8301120658731391. These fits establish no asymptotic result.

## Correctness and independent review

Direct controls cover all five identities and charged non-identity operations. The RREF differential
control compares original, sparse, and reduced pivots, right-hand sides, independence, rank, and solutions.
Eighteen example tests, ten dense library tests, and five analysis tests pass. The end-to-end control
requires byte-identical documents, lower scalar work, correct target recovery, 508 table additions, and
zero replay inversions. Independent agent-47 review cleared the arithmetic and wiring before the ladder.

Full replay totals are 47,578 closed relations, 67,234 accounted partial candidates, 258,358 extra
terms, 96 targets, and 48,768 = 96 × 508 actual width-8 table additions. No replay inversion occurs.
Independent full-panel audit found no scoped blocker, freshly replayed every primary document with zero
outcome mismatches, and confirmed that every total-work saving equals the scalar-operation saving exactly.

## Evidence and interpretation

Raw run: `research/reduced_rref_arithmetic_20261226/data/ladder-v1-20261226T101950Z`.
Remote archive: `gs://clyde-frog/artifacts/reduced-rref-arithmetic-20261226/v1/`.
The manifest binds 390 raw objects totaling 185,827,508 bytes. Full remote readback passed for all
391 objects (390 raw objects plus the manifest), with no size or hash failures.

- Results SHA-256: `ecc65e21ee263e447f3f608bd2d0123d9b9d94fc9f15714f10ea310b8a413d4e`.
- Raw rows SHA-256: `0274a6cc1442524b7da5eca1904d016b35232195368e447dd817287ee599847b`.
- Artifact manifest SHA-256: `b4b8996ed8f40f993bca9dff7be57574638e9a0b178b8e2ff88e17476ca4b4de`.

This is a uniform toy scalar-implementation reduction with exact RREF and replay parity. It is not a novel
relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm. Identity
shortcuts remove actual modular operations and their charges; no work is moved to another counter.
