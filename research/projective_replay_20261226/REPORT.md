# Jacobian closed-relation replay

Status: full-panel analysis, independent measurement audit, and remote readback complete. All
empirical results are `[pcc:unverified]`. Public synthetic prime-field curves only.
Run source: `a2ce0cf21c`; analysis: `7d2bb84543`. Draft PR #3610, stacked on #3600.

## Question and method

Charged inversions were 51.8% of D0C and 52.4% of P8C work in the reviewed affine closure panel.
This study replaces only the fresh closed-relation/target evaluator's affine scalar arithmetic with
Jacobian double-and-add. Relation and target identities are tested through projective infinity
`Z=0`, without normalization.

Producer computation is unchanged and still checks every partial before graph insertion. Unclosed
partials receive no rank credit. Every closed relation and the target is freshly checked with exact
counted arithmetic. Base/pool reconstruction, structural checks, point negations, and all field
operations remain charged. Jacobian replay uses **zero F_p inversions**.

## Controls and integrity

Differential controls cover every scalar on the 12-bit subgroup, infinity, doubling, inverse points,
relation mutations, and target recovery. Independent arithmetic review approved the formulas and
projective-infinity semantics but found uncharged point negation. The final implementation charges
target Q, negative coefficient inputs, and every signed-term subtraction through `neg_f`, with an
explicit counter control. Final review cleared the corrected implementation for the full ladder.

All **96 cells and 192 invocations** completed. Affine D0C/P8C exactly reproduce the reviewed
baseline's producer work, independent replay work, and total work. All 48 affine/Jacobian pairs have
byte-identical replay documents and componentwise identical producer work. Every Jacobian replay
has `fp_inv=0`. No producer, verdict, or repeat mismatch occurred.

Admission is unchanged: D0C/D0J **24 each**, P8C/P8J **21 each**. The three 26-bit P8 pairs remain
cap-censored in both coordinate systems. There are no admission transitions.

## Measured reduction

| Comparison | Pairs | Jacobian lower / higher / ties | Median Jacobian/affine | Matched aggregate ratio | Exact sign-test p |
|---|---:|---:|---:|---:|---:|
| D0J / D0C | 24 | 24 / 0 / 0 | 0.9805672360470430 | 0.9805426774729702 | 1.1920928955078125e-07 |
| P8J / P8C | 21 | 21 / 0 / 0 | 0.9805999211993209 | 0.9811985038903323 | 9.5367431640625e-07 |

Aggregate inputs and savings:

- D0 affine **451,418,996**, Jacobian **442,635,591**, saved **8,783,405** work.
- P8 affine **215,659,859**, Jacobian **211,605,131**, saved **4,054,728** work.
- D0 replay work falls from **152,565,474** to **143,782,069**, exactly the total saving.
- P8 replay work falls from **76,613,581** to **72,558,853**, exactly the total saving.

Jacobian is cheaper in all 45 admitted pairs, with median ratios about 0.9806 and aggregate ratios
0.98054 and 0.98120. This is a **toy-scope constant-factor engineering reduction** in exact charged
work, with complete closed-relation/target verification.

Finite OLS exponents are D0C **1.972927574**, D0J **1.971588544**, P8C **1.839893376**, and P8J
**1.839192041**. The small finite differences do not establish an asymptotic exponent change or any
near-linear, wall-time, or sub-rho result.

## Controls and review

Focused release controls pass **10/10 library tests**, **10/10 example tests**, and **3/3 analysis
tests**. Independent full-panel measurement audit found no discrepancies across all 192 invocations,
48 affine/Jacobian pairs, all 480 work/component/null/sensitivity checks, and every statistic. Fresh
CLI replay covered **47,578 closed relations and 96 targets** with zero failures and zero Jacobian
inversions. All outcomes remain `[pcc:unverified]`.

## Evidence

Protocol SHA-256: `6c812620e1be682003804172a330756ac581f847945cb00f7d627411fc7923f3`.
Seeds SHA-256: `aff3adf4f974a40f3842c868396855ed39515b274a9fb1c56967a0ced804be50`.
Analysis SHA-256: `ee46e8fc012288b0c687b3371308b9e583544eb25b413a1b69c42205fc5b8307`.
Raw rows SHA-256: `cb09e5a4a40cc5d5294fae18829640c487313a0ec4aabc1cf2ffb0cb9a7f6e34`.

Raw smoke, full rows, logs, replay documents, manifests, and analysis are archived at
`gs://clyde-frog/artifacts/projective-replay-20261226/v1/`. `ARTIFACTS.json` lists **466 files** and
**187,191,957 bytes**, with manifest SHA-256
`cdfb31565c0bb07cecf07247b453c21c8bc27895d87327f69749e72a11d31d03`.
Full download and hash/size readback passed for **467 objects**, including the manifest, with zero
failures. The archived `GCS-READBACK.json` receipt has SHA-256
`1a5e535ff7a9dbbf9b4278b6e43767c773fcffc37ba352e266846a3908712857`.
Exact per-cell producer/replay/total values are in `RESULTS.md` and the archived analysis. Bulk data
remains outside Git. The scoped artifacts package is completed before publication.

The result motivates measuring further replay arithmetic only through exact charged comparisons;
it does not establish a novel sub-rho algorithm.
