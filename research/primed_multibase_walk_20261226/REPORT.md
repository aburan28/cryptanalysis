# Setup-primed multi-base 2LP walks

Status: complete; **negative for complete-work improvement**. All empirical results are
`[pcc:unverified]`. Public synthetic prime-field curves only. Source commit:
`6d06a37e55d9c2c35805d3e9267b8e27d1857b80`. Draft PR: #3580, stacked on #3565.

## Question and method

P4/P8 apply 4/8 signed factor-base steps once during setup, then follow exactly the original D0
G/Q walk stream. The experiment tested whether the resulting multi-base coefficients reduce the
charged cost of reaching rank B+1 and recovering the held-out target, without restarts or periodic
base steps.

The frozen panel used 12/14/16/18/20/22/24/26-bit primes, seeds 11/23/37,
B=ceil(r^(1/3)), L=ceil(B^1.10), inversion weight 16, a 100,000,000-work cap, and two clean
repeats per cell. The complete-work counter includes setup, natural and base steps, coefficient
updates, negations, graph operations, independent replay, linear algebra, and target recovery.
Protocol and seeds are pinned by SHA-256:

- `PROTOCOL.md`: `242e3eb82bffc2158cc932e3a068e3bbe76a03c1a1c17b1d73e9047576639db5`
- `SEEDS.json`: `59c2988d9aaf50586d5a11fd24592aef2f8c9bb2df5a9871e89c7f57111bd80c`
- replay binary: `7802439202e54e09c462c329614b75eec6b137061d9192a4b6313eb3fa0b479b`

## Outcome

All **72/72 cells were admitted**, with two clean invocations per cell, rank B+1, correct target,
complete producer and independent replay, exact setup/step/width identities, and cap compliance.
The pinned corrected D0 reference reproduced exactly on all 12 original cells, allowing all 24 new
D0 rows to be used in the paired P4/P8 comparisons.

| Metric | D0 | P4 | P8 |
|---|---:|---:|---:|
| Aggregate complete work | 298,853,522 | 361,973,944 | 360,878,790 |
| Aggregate work / D0 | 1.000000000 | 1.211208560 | 1.207544042 |
| Independent rows | 2,929 | 2,929 | 2,929 |
| Natural partials | 16,874 | 17,314 | 16,743 |
| Partials / independent row | 5.761010584 | 5.911232503 | 5.716285422 |
| Complete work / independent row | 102,032.612496 | 123,582.773643 | 123,208.873336 |
| Finite-panel OLS exponent | 1.950166938 | 1.898654181 | 1.864626684 |

P4 and P8 each cost more than D0 in **17/24 paired cells**, cost less in 7/24, and tied in none.
Their paired median complete-work ratios were **1.179646040** and **1.188728378**, respectively;
the exact two-sided sign-test p-value was 0.063914657 for each. Per-size medians and all exact cell
rows are in `RESULTS.md`.

P8 slightly reduced natural partials per independent row, but replay and multi-base work more than
offset that yield change. Neither arm lowered aggregate or median complete work. The lower fitted
slopes are noisy finite-panel summaries over 24 samples and 20 distinct B values, not evidence of
asymptotic scaling. No near-linear, asymptotic-subquadratic, wall-time, or sub-rho claim is
supported.

Decision: **do not promote P4 or P8 over D0**. The next collector experiment should reduce the
marginal cost of multi-base relation formation/replay rather than add setup offsets to every hit.

## Independent audit

An independent implementation and measurement re-review found no failures or discrepancies. It
checked all 72 expected cells and 144 invocations, byte-identical mathematical/replay repeats,
all 288 charged-work identities, all 72 setup/step/width identities, and fresh CLI replay of all
72 primary documents: 36,192 relations, 50,931 partials, 196,106 extra terms, and 72 targets. It
independently recomputed every fit, paired statistic, and yield field. This review does not change
the `[pcc:unverified]` standing.

Earlier focused validation passed 10/10 library tests, 7/7 example tests, and 3/3 analysis guard
tests. The release example built without warnings.

## Evidence

Raw smoke and full-panel evidence, replay documents, logs, run manifests, source/binary hashes,
and analysis are archived at:

`gs://clyde-frog/artifacts/primed-multibase-walk-20261226/v1/`

`ARTIFACTS.json` lists 332 run files totalling 144,066,058 bytes. A full download and hash/size
readback passed for **333 objects**, including the manifest; there were zero failures. Manifest
SHA-256: `197058d7d2be3eeed6d3c75df60278e44af67b3938ba7639affb6b36763bde98`.
Analysis SHA-256: `7a763cfb7a5f9e7ab816905f0aee225087636ae77d2a67ab8a6e1097f15ff7bf`.

The run manifest identifies an AMD Ryzen Threadripper PRO 9975WX host and labels the measurements
as algorithmic diagnostics. No isolated timing claim is made. Bulk data remains outside Git.

## Limits and next action

These are small synthetic curves, three curve seeds per size, and repeated deterministic runs are
repeatability checks rather than independent samples. The study establishes only the measured
finite-panel outcome above. The broader prime-field sub-rho objective remains open.

Next discriminating work: test a collector that avoids paying full independent EC replay for every
extra base coefficient on non-rank-increasing partials, while retaining charged duplicate/rank
selection and complete replay of every admitted relation. Compare it on the same frozen D0 cells
before any new scaling claim.
