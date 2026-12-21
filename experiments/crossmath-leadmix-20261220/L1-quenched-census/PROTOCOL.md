# L1 — Quenched census: the replica tilt budget for factor-base yield

**Lead**: house-lane L1 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: disordered systems (replica method, quenched/annealed free
energy) x additive combinatorics and finite Fourier analysis on E(F_p) (additive
energy, spectral moments) x large deviations / importance sampling.
**Status**: `open` — pre-registered, not run

## Claim

Every prime-field IC cost model assumes the annealed decomposition probability
Pr[R in mF] ~ H^m/(m! r). The exact all-target census (GM-1 instrument: N_m(Q)
by length-r FFT convolution of the factor-base indicator over Z/r) gives the
full distribution of N_m(Q), not just its mean. The new objects are the quenched
rate function I(s) of s = N_m(Q)/<N_m> and the higher cumulants kappa_3..kappa_5
(kappa_2 is the refuted identity record 9b7fa3 — a floor, not a lever). Two
outputs: (i) the exact tilt gain G = max_w E_w[relations/query] / E_uniform — a
hard upper bound on every smart-target mechanism; (ii) the best cheaply
predictable tilt (degree-d polynomial filters on x(Q) — what an F1/MOON-8
feature span could realize). Barrier attacked: factor-base yield (the ceiling
on all yield mechanisms) and the information budget of the F1 program.

## Cheapest discriminating test

Rust module `suite/src/cryptanalysis/replica_census.rs` (new; GM-1-style FFT
machinery). Prime-order curves p = 65537, 1048583, 16777213, 33554467 (ecdb-
verified or least-b scan); factor base F = interval {x in [0,B)}; m = 3 with
B = floor(r^(1/3)) and m = 2 with B = floor(r^(1/2)); exact census by Bluestein
FFT over Z/r (r <= 2^25: ~256 MB); extract kappa_j, j <= 5; Poisson comparison
over all r targets; compute G exactly and the degree-d predictable tilt
(d in {1,2,3} filters fitted on half the targets, evaluated on the other half).
<=6 CPU-hours under `exp compute`, <=8 GB. Signal: G >= 3 and kappa_3 or
kappa_4 outside the Poisson band at 5 sigma => tilt is real and F1 is worth
scaling; G < 1.5 => every feature-learning target predictor is capped.

## Pre-registered falsifier

On >=2 of 4 curves and both m in {2,3}, the empirical N_m distribution matches
Poisson(mu) within 5 sigma in total variation => I(s) == 0, G = 1: dead as an
attack, surviving only as a bound on F1/C4.

## Merge map

Supplies the gold-standard instrument and information bound for F1 unsupervised
U2 character learning (MOON-8) and for correlated targets for sub-quadratic
linear algebra (SUBEXP-3/C4). Reuses the prior-batch GM-1 census as instrument.
Independent of L2-L8.

## Prior-art check

kappa_2 identity: 9b7fa3 (reused as known floor, not re-derived). GM-1
(prior batch): census + energy certificate — instrument reused; the distribution
beyond kappa_2, the rate function and the tilt budget appear nowhere there, nor
in FA-1/GM-2. Refuted, not duplicated: b8d3b0 (energy of x(kP), L<p — different
statistic), b2 subcube prefix bias (different locality), F3 coord spectrum null.
Heatmap: 0 hits for "replica", "rate function", "tilt", "importance" (verified
2026-12-20).

## Cost and hardware

<=6 CPU-hours, <=8 GB, `exp compute`. Rust-first: new module under
`suite/src/cryptanalysis/` with unit controls and the clippy gate.

## Launch

1. `exp build -- cargo build --release --lib` in suite if not built.
2. Implement the census (FFT convolution over Z/r) with a planted-control test
   (known decomposition counts must be recovered exactly).
3. Run the four-curve panel; freeze the seed manifest before any random draws
   (docs/experiment-seeds.md).

## Artifacts and evidence

- `answers/house-lane.md` §Lead 1 (full mechanism text).
- RESULT.md (pending — create when run).
