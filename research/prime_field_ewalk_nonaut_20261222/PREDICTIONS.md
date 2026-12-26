# Predictions: EWALK-NONAUT-EQUIV-20261222

All predictions are pre-registered before implementation and measurement.

## P1: Charged `F_p` Cost Ratio (Part A)
For every generic prime-order curve (`p in {1009, 4099, 16411, 65537}`) and
every non-automorphism subgroup `H` with `|H| > 6` (`h in {12, 24, 48, h_near_n13}`):
- Group steps to collision drop approximately as `sqrt(2 / h)` (or `sqrt(1 / h)`
  when `h` is odd).
- Charged `F_p` ops per step grow as `Omega(h)` (linear in `h` times scalar-mul
  cost `~log2(h)` or `~h` field ops).
- Therefore, total charged `F_p` ops ratio `candidate / baseline` is strictly
  `> 1.0` (and grows as `Omega(sqrt(h))` or steeper) on all 4 primes.

## P2: Automorphism Positive Control (Part A)
On `j = 0` (`p in {1009, 4099, 16411}`) with `Aut(E) = mu_6`:
- Because `x -> beta x` costs only `2` `F_p` multiplications per step, group
  steps drop by `~1/sqrt(6)` (`~0.41x`) and total charged `F_p` ops are
  `< 1.0x` baseline (near `0.41x–0.65x` depending on step add cost).
On `j = 1728` (`p = 65537`) with `Aut(E) = mu_4`:
- Negation/automorphism canonicalisation gives `< 1.0x` baseline in group steps.

## P3: Exact Invariant Polynomial Nullspace (Part B)
- For all generic curves and all `h in {6, 12, 24, 48, h_near_n13}`, the exact
  `F_p` linear system `f(x([h] P)) - f(x(P)) = 0` has nullspace dimension `0`
  (among non-constant polynomials) for every degree `d in {1, 2, 3, 4, 8}`.
- On `j = 0` positive controls, `d = 3` finds `f(x) = x^3` with exact
  `H`-orbit variance ratio `0.0000`.
- On `j = 1728` positive control, `d = 2` finds `f(x) = x^2` with exact
  `H`-orbit variance ratio `0.0000`.

## P4: Variance Ratio of Low-Degree & Legendre Functions (Part B)
- For all non-automorphism subgroups `|H| > 6`, every tested monomial
  `x^1..x^8`, sampled degree-`d` polynomial, and shifted Legendre function
  `legendre(x + c, p)` has `H`-orbit variance ratio in `[0.85, 1.15]`
  (consistent with the uniform random null `~1.0000`), and strictly `>= 0.50`
  across all primes `p >= 4099`.

## P5: Pre-registered Falsifier Outcome
Predicted verdict: **obstruction confirmed** (falsifier NOT triggered).
