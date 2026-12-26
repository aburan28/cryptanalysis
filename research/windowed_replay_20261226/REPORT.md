# Fixed-window repeated-base replay

Status: full-panel analysis, independent measurement audit, and remote readback complete. All
empirical results are `[pcc:unverified]`. Public synthetic prime-field curves only.
Run source: `bd3741bae4`; analysis: `32fccea42a`. Draft PR #3620, stacked on #3610.

## Question and method

This study tests width-4 precomputed tables for repeatedly used G and Q against binary Jacobian
scalar multiplication. Each replay document constructs `[0]P,[1]P,...,[15]P` once per base, using
**28 charged additions total**, then processes scalar nibbles with four Jacobian doublings and the
appropriate table entry. Other coefficients use the reviewed binary path with counted negations.

Producer computation is unchanged and still checks every partial before graph insertion. Every
closed relation and target is freshly checked using projective infinity `Z=0`. Base/pool
reconstruction, table setup, and all field operations are charged. Both modes use zero inversions.

## Controls and integrity

Controls cover every G/Q scalar on the 12-bit subgroup, window boundaries, zero, infinity,
exceptional cases, replay mutation, target recovery, and one-time table setup. Independent arithmetic
review cleared table construction, nibble order, setup accounting, infinity semantics, and admission
before the ladder.

All **96 cells and 192 invocations** completed. Binary D0J/P8J exactly reproduce the reviewed
baseline's producer work, independent replay work, and total work. All 48 binary/windowed pairs have
byte-identical replay documents and componentwise identical producer work. Every windowed replay
records exactly 28 table additions and zero inversions. No producer, verdict, or repeat mismatch
occurred.

Admission is unchanged: D0J/D0W **24 each**, P8J/P8W **21 each**. The three 26-bit P8 pairs remain
cap-censored in both modes. There are no admission transitions.

## Measured reduction

| Comparison | Pairs | Windowed lower / higher / ties | Median windowed/binary | Matched aggregate ratio | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0W / D0J | 24 | 24 / 0 / 0 | 0.9803039366327648 | 0.9896398728587553 | 1.1920928955078125e-07 |
| P8W / P8J | 21 | 21 / 0 / 0 | 0.9853935150717515 | 0.9893880645077553 | 9.5367431640625e-07 |

Aggregate inputs and savings:

- D0 binary **442,635,591**, windowed **438,049,830**, saved **4,585,761** work.
- P8 binary **211,605,131**, windowed **209,359,591**, saved **2,245,540** work.
- D0 replay work falls from **143,782,069** to **139,196,308**, exactly the total saving.
- P8 replay work falls from **72,558,853** to **70,313,313**, exactly the total saving.

Width-4 is cheaper in all 45 admitted pairs after charging table setup. Median ratios are 0.98030
and 0.98539; matched aggregate ratios are 0.98964 and 0.98939. This is a **toy-scope constant-factor
engineering reduction** with complete closed-relation/target verification.

Finite OLS exponents are D0J **1.971588544**, D0W **1.978581796**, P8J **1.839192041**, and P8W
**1.845663006**. The finite windowed slopes are slightly higher, so these measurements do not show
an asymptotic exponent change or any near-linear, wall-time, or sub-rho result.

## Controls and review

Focused release controls pass **10/10 library tests**, **12/12 example tests**, and **3/3 analysis
tests**. Independent full-panel measurement audit found no discrepancies across all 192 invocations,
48 binary/windowed pairs, all 480 work/component/null/sensitivity checks, and every statistic. Fresh
CLI replay covered **47,578 closed relations and 96 targets** with zero failures and zero inversions.
Windowed cells recorded **1,344 = 48 × 28 table additions**. All outcomes remain
`[pcc:unverified]`.

## Evidence

Protocol SHA-256: `c8e7a4bb6e55243505c65cabbeecf1a2e99e75bc3d8aab76639b38ed9446fa70`.
Seeds SHA-256: `2d135b53781acdf9b1fb8a86bf394188b7945e1ca5b24a7aa7edfd5cbd8e895c`.
Analysis SHA-256: `36e7894f7e6852556c100ac328e73d00f3042961f212633d90fcad550adfcd7f`.
Raw rows SHA-256: `d28989a72edaf11b00aa412a3897009c46f0bb52451596ad1853601c0d59b0dc`.

Raw smoke, full rows, logs, replay documents, manifests, and analysis are archived at
`gs://clyde-frog/artifacts/windowed-replay-20261226/v1/`. `ARTIFACTS.json` lists **428 files** and
**186,506,077 bytes**, with manifest SHA-256
`239747c6dbd336d518dba47bad463c050148b6468caa96df12ef015da62f7e5e`.
Full download and hash/size readback passed for **429 objects**, including the manifest, with zero
failures. The archived `GCS-READBACK.json` receipt has SHA-256
`0b7affa15492e1893b42aa9b27881f3c822f0c287723c5ace767cfdb485e40ca`.
Exact per-cell producer/replay/total values are in `RESULTS.md` and the archived analysis. Bulk data
remains outside Git. The scoped artifacts package is completed before publication.

The result is a known repeated-base engineering improvement at toy sizes, not a novel sub-rho
algorithm.
