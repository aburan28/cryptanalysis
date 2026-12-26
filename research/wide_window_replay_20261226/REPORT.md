# Width-8 repeated-base replay

Status: full-panel analysis, independent measurement audit, and remote readback complete. All
empirical results are `[pcc:unverified]`. Public synthetic prime-field curves only.
Run source: `9e19979d6e`; analysis: `ffaf33d7c2`. Draft PR #3626, stacked on #3620.

## Question and method

This study compares width-8 G/Q tables with the reviewed width-4 implementation. Each replay
document builds `[0]P,[1]P,...,[255]P` once per base and processes scalar octets with eight Jacobian
doublings and a table lookup. Other coefficients use the reviewed binary path.

The table counter derives from actual `jacobian_add` calls: `[1]P` is assigned directly, leaving
254 calls per base and **508 actual additions per document**. Independent review caught an initial
510-count error and a stale binary before the full ladder; the protocol amendment and rebuilt binary
were independently cleared. All setup and field operations remain charged.

Producer computation is unchanged and still checks every partial before graph insertion. Every
closed relation and target is freshly checked using projective infinity `Z=0`. Both modes use zero
inversions.

## Controls and integrity

Controls cover every G/Q scalar on the 12-bit subgroup, octet boundaries, zero, infinity, replay
mutation, and target recovery. An initial test incorrectly assumed a width-8 win; that expectation
was removed so small-rung regressions remain valid outcomes.

All **96 cells and 192 invocations** completed. Width-4 D0W/P8W exactly reproduce the reviewed
baseline's producer work, independent replay work, and total work. All 48 width-4/width-8 pairs have
byte-identical replay documents and componentwise identical producer work. Every wide replay records
508 actual table additions and zero inversions. No producer, verdict, or repeat mismatch occurred.

Admission is unchanged: D0W/D0X **24 each**, P8W/P8X **21 each**. All three 26-bit P8 pairs remain
cap-censored. There are no admission transitions.

## Measured crossover

| Comparison | Pairs | Lower / higher / ties | Median width-8/width-4 | Matched aggregate ratio | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0X / D0W | 24 | 17 / 7 / 0 | 0.9951254303364366 | 0.9944312910702420 | 0.06391465663909912 |
| P8X / P8W | 21 | 15 / 6 / 0 | 0.9977424202145210 | 0.9945046272086001 | 0.0783538818359375 |

Aggregate savings are **2,439,372** for D0 and **1,150,509** for P8. D0 total falls from
438,049,830 to 435,610,458; P8 falls from 209,359,591 to 208,209,082. These savings exactly equal
the independent-replay reductions, with no producer change.

| Bits | D0X wins | D0X median ratio | P8X wins | P8X median ratio |
|---:|---:|---:|---:|---:|
| 12 | 0/3 | 1.103834512 | 0/3 | 1.036156182 |
| 14 | 1/3 | 1.004156748 | 0/3 | 1.015411216 |
| 16 | 1/3 | 1.001840499 | 3/3 | 0.990660938 |
| 18 | 3/3 | 0.994239720 | 3/3 | 0.997790865 |
| 20 | 3/3 | 0.995126214 | 3/3 | 0.997193716 |
| 22 | 3/3 | 0.990947740 | 3/3 | 0.993560836 |
| 24 | 3/3 | 0.991589500 | 3/3 | 0.993827021 |

Width 8 is worse at 12 bits, mixed at 14–16 bits, and cheaper in all D0 pairs from 18 bits and all
P8 pairs from 16 bits. Aggregate ratios are below one, but paired sign tests are inconclusive.
This is a **mixed toy-scope engineering result with aggregate savings and explicit small-rung
regressions**, not a uniform or asymptotic claim.

Finite OLS exponents are D0W **1.978581796**, D0X **1.958939809**, P8W **1.845663006**, and P8X
**1.831020086**. These finite fits do not establish asymptotic or sub-rho behavior.

## Controls and review

Focused release controls pass **10/10 library tests**, **14/14 example tests**, and **3/3 analysis
tests**. Independent full-panel measurement audit found no discrepancies across all 192 invocations,
48 width-4/width-8 pairs, all 480 work/component/null/sensitivity checks, and every statistic. Fresh
CLI replay covered **47,578 closed relations and 96 targets** with zero failures and zero inversions.
Wide cells recorded **24,384 = 48 × 508 actual table additions**. All outcomes remain
`[pcc:unverified]`.

## Evidence

Protocol SHA-256: `af5b248d9c4fe8d2f6fda157c62ce9714583747ac8e06c519bd88a538852a0b8`.
Seeds SHA-256: `0bc33e7450a40cfe485588a15f8384886ce317031543c1616cae422ffacaa6aa`.
Analysis SHA-256: `baec94df92725bf958cfce8da37fbeae8d520a36f26acbea60c613f505a1e0e5`.
Raw rows SHA-256: `d361939aab3e611d5d059b8d8dc009d2d27f37b72fac1413ccb0810de54b7566`.

Raw smoke, full rows, logs, replay documents, manifests, and analysis are archived at
`gs://clyde-frog/artifacts/wide-window-replay-20261226/v1/`. `ARTIFACTS.json` lists **464 files** and
**187,244,288 bytes**, with manifest SHA-256
`adbcad36b8b9061dcb453a6065b7728ab5319ef3f36b40c785d96203090568bd`.
Full download and hash/size readback passed for **465 objects**, including the manifest, with zero
failures. The archived `GCS-READBACK.json` receipt has SHA-256
`69a345c4cf00f3f36ec75edf943cc5b82bc6c3a7f0a524e83169b9cbbccbe995`.
Exact per-cell producer/replay/total values are in `RESULTS.md` and the archived analysis. Bulk data
remains outside Git. The scoped artifacts package is completed before publication.

The result is a known table-width tradeoff, not a novel sub-rho algorithm.
