# L5 — Cubic inverse: Gowers U^3 inverse theorem as a relation source

**Lead**: house-lane L5 (answers/house-lane.md; 2026-12-20) — the cheapest
discriminating experiment in the set
**Fields mixed**: higher-order Fourier analysis (Gowers U^3 norm; inverse
theorem: large U^3 => correlation with cubic phase functions / 2-step
nilsequences) x additive combinatorics x arithmetic geometry of E(F_p) (theta
translates and Heisenberg structure as the finite-field home of 2-step
nilsequences).
**Status**: `open` — pre-registered, not run

## Claim

The live lead 6a9a3d measures U^3 of the log image of F_beta = {x < p^beta}.
The new step is the inverse theorem as a constructor: if U^3(A) >= eps for the
log image A of the factor base, the inverse algorithm exhibits an explicit
cubic/nilsequence character Phi with |sum_{P in A} Phi(P)| >= eps' — and on
E(F_p) the 2-step nilsequences are theta-translate character sums, computable
by point counts. A large U^3 then yields a weighted relation source: the
nilsequence-weighted m-tuple count sum_{P in F} Phi(P)*N_{m-1}(-P) counts
decompositions with weights, biasing collection toward the correlated stratum —
a relation source beyond sumsets, at cubic order. Distinct from every nulled
U2-level statistic: the quadratic-phase exponential sum (refuted, null 9/9
decisive curves) is a quadratic phase; U^3 is cubic, and an inverse construction
is a different object from a band check.

## Cheapest discriminating test

One curve with n <= 2^16 (the 6a9a3d plan): beta in {0.3, 0.4, 0.5, 0.6};
compute U^3 of the log image of F_beta by 4 Bluestein FFTs (minutes); nulls =
20 random negation-closed subsets + planted quadratic control (must fire). For
any A outside the band: run the cube-conditioning inverse (Gowers rank-1
decomposition) and measure the correlation of the recovered Phi with the m =
2/3 decomposition indicator. Rust, <=8 GB, <=1 CPU-hour. Signal: U^3 outside
the band at >=2 beta values with correlation >=0.05 => a cubic relation source
exists and the inverse is computable; inside the band => the log image is
U^3-random and the whole higher-order branch is dead.

## Pre-registered falsifier

U^3 of the log image inside the random band at every beta (the outcome the
orbit-sequence sibling dc7411 found) — the band check itself, minutes, kills
the lead.

## Merge map

Subsumes Gowers U^3 of the log image (6a9a3d): its measurement is step 1; the
inverse construction is the new content. Merges with F1 unsupervised U2
character learning (MOON-8): U2 is the quadratic case of the same program; the
Cubic Inverse supplies the cubic analogue, and L1's tilt budget caps both.

## Prior-art check

Refuted, not duplicated: dc7411 (U^3 of orbit sequences — different object),
b8d3b0 (energy of x(kP), L<p — U2 level), LEAD-EXO-quadratic-phase-small-x-
leakage (quadratic-phase sums — U2-type, null), 9b7fa3 (variance identity).
Unexamined siblings: 6a9a3d (subsumed), MOON-8 (merged). Prior batch: FA-1/GM-1
(U2 energy certificates), FA-3 (moment/Hankel — different transform), DG/M2
(mean yield only). Heatmap: "nilsequence", "inverse theorem": 0 hits (verified
2026-12-20).

## Cost and hardware

<=8 GB, <=1 CPU-hour, `exp compute`. Rust-first; the inverse theorem for Z/N is
theorem-grade (Gowers/Green-Tao/Ziegler); nilsequence-theta equidistribution on
E(F_p) is heuristic; the relation-construction step is speculation.

## Launch

1. Pick the 6a9a3d instance (n <= 2^16 prime-order curve; ecdb lookup first).
2. Implement U^3 via 4 Bluestein FFTs + null panel + planted control.
3. If outside the band: cube-conditioning inverse and correlation measurement.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 5 + §2 (cheapest experiment).
- RESULT.md (pending — create when run).
