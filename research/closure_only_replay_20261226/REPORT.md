# Closed-relation-only independent replay

Status: full-panel analysis, independent measurement audit, and remote readback complete. All
empirical results are `[pcc:unverified]`. Public synthetic prime-field curves only.
Run source: `95afbc38a2`; analysis: `abe80ff684`. Draft PR #3600, stacked on #3590.

## Question and correctness boundary

The corrected replay-accounting panel measured independent replay as 37.8–40.7% of total work. This
study tests whether a fresh evaluator can replay every closed rank-bearing relation and the target,
without repeating every unclosed partial candidate, while leaving producer computation unchanged.

The producer still calls `verify_partial_relation` before every graph insertion. Unclosed partials
receive no echelon credit. A partial can affect rank only through an emitted closed relation, and
every emitted relation plus the recovered target is freshly replayed with exact counted arithmetic.
Base/pool reconstruction remains charged. Closure admission requires zero relation failures, every
closed relation replayed, correct target, exact candidate counts, and total work <=100,000,000.

Independent pre-ladder semantic review found no correctness, accounting, scalar-custody, or admission
blocker. Full D0/P8 mode still replays every partial and extra coefficient.

## Panel integrity

All **96 cells and 192 invocations** completed. D0/P8 exactly reproduce the corrected full-replay
baseline's producer work, independent replay work, and total work. Every one of the 48 full/closure
pairs has byte-identical replay documents and componentwise identical producer work. No producer,
relation, target, or repeat mismatch occurred.

Admission is unchanged: D0/D0C **24 each**, P8/P8C **21 each**. P8/P8C at 26 bits are both censored
for seeds 11/23/37; there are **zero newly admitted and zero newly censored closure cells**. Thus
the comparison cannot be explained by a changed cap outcome.

## Measured reduction

| Comparison | Pairs | Closure lower / higher / ties | Median closure/full | Matched aggregate closure/full | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0C / D0 | 24 | 24 / 0 / 0 | 0.8874630322904178 | 0.9394576999062505 | 1.1920928955078125e-07 |
| P8C / P8 | 21 | 21 / 0 / 0 | 0.884720784276126 | 0.9285921432476129 | 9.5367431640625e-07 |

Aggregate inputs and savings:

- D0 full **480,510,188**, closure **451,418,996**, saved **29,091,192** work.
- P8 full **232,243,898**, closure **215,659,859**, saved **16,584,039** work.
- D0 replay work falls from **181,656,666** to **152,565,474**, exactly the 29,091,192 total saving.
- P8 replay work falls from **93,197,620** to **76,613,581**, exactly the 16,584,039 total saving.

Closure is cheaper in every admitted paired cell: 24/24 for D0 and 21/21 for P8. Median ratios are
about 0.885–0.887, while matched aggregate ratios are 0.93946 and 0.92859. This is a **toy-scope
engineering reduction in charged total work**, with exact closed-relation/target verification and
no change to the producer algorithm.

Finite OLS exponents are D0 **1.915767266**, D0C **1.972927574**, P8 **1.791117472**, and P8C
**1.839893376**. The closure fits are higher than their full counterparts, so these measurements do
not show a better asymptotic exponent. The result is a constant-factor engineering reduction at the
measured sizes, not a near-linear, asymptotic-subquadratic, wall-time, or sub-rho claim.

## Controls and review

Focused release controls pass **10/10 library tests**, **8/8 example tests**, and **3/3 analysis
tests**. Controls require identical producer/documents, lower second-pass work, relation-mutation
rejection, explicit replay modes, checked work addition, and total-cap admission. Independent
full-panel audit found no discrepancies across all 192 invocations, 48 document/producer pairs,
every work/mode/admission identity, and every statistic. Fresh mode-specific CLI replay covered
**47,578 closed relations and 96 targets**; full arms additionally replayed **33,617 partials and
129,179 extra terms**. All outcomes remain `[pcc:unverified]`.

## Evidence

Protocol SHA-256: `e8567eea8e2aaa6d7e2217aa4bcb8e55b2161579b4349f20d8bbd84bf06380ff`.
Seeds SHA-256: `79135ec7ee33bcde9ebb766a35c3d0460f9e152da479ec9fc99cd83bd27af64c`.
Analysis SHA-256: `25bd5f0bb5791cde35e76115565128436edc8572346b5719b6a2b619dfa9996e`.
Raw rows SHA-256: `ae46c65345ba86d9bf9f4ab318ae1d4ca8b92679de84f8da37632d6ffab4d1b7`.

Raw smoke, full rows, logs, replay documents, run manifests, and analysis are archived at
`gs://clyde-frog/artifacts/closure-only-replay-20261226/v1/`. `ARTIFACTS.json` lists **433 files**
and **186,526,986 bytes**, with manifest SHA-256
`b3dc3bab54bd943901b1220f32d32dfdf7ee04f4e193d35e2f2e99342ae9554b`.
Full download and hash/size readback passed for **434 objects**, including the manifest, with zero
failures. The archived `GCS-READBACK.json` receipt has SHA-256
`106a73b114c43509d209659b9efe307db8662fea70f608f449dde04099371c3d`.
Exact per-cell producer/replay/total values are in `RESULTS.md` and the archived analysis. Bulk data
remains outside Git. The scoped artifacts package is completed before publication.

The next engineering target is relation formation and graph work: closed-relation/target replay is
still a material fraction of the remaining total. No novel sub-rho algorithm is established.
