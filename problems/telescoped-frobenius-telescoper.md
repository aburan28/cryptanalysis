# Missing non-low-rank analytic telescoper for box-weighted Frobenius decomposition

- **Status:** `open`
- **Kind:** proof gap; empirical bottleneck; implementation gap
- **Affected work:** `research/telescoped_frobenius_20261230/REPORT.md`
- **Next action owner:** unassigned
- **Last updated:** 2026-12-30

## Problem

The two-summand additive-character family has small exact reciprocal L-degree, but no method is known for summing the Dirichlet-weighted traces into an exact interval-decomposition count with sublinear total cost. This prevents a Frobenius-trace point-decomposition oracle and any ECDLP speedup conclusion.

The current construction concerns toy short-Weierstrass curves y²=x³+x+1 and the interval convention 0≤x<X. The original acceptance criterion is an exact public-target oracle supporting failed targets and sub-box witness recovery, with complete m=4 cost strictly below B, rather than a per-character trace identity or a low-rank visualization.

## Evidence and uncertainty

- **Observed:** exact degree-6 generic and degree-3 axis L-polynomials, exact box/Fourier controls, full dual support in five cyclic toy groups, linear two-summand configuration ranks, four-summand n+1 balanced ranks, and Kummer-saturated target-family ranks. See `frobenius-results.txt` and `tensor-results.txt`.
- **Derived or proved:** every two-summand configuration matrix has row and column sums at most 2, so its spectral norm is at most 2 and its rank is at least one quarter of its squared Frobenius norm. The four-summand balanced factorization is the ordinary intermediate-sum identity. These arguments have the exact scope stated in the report and do not bound arbitrary analytic telescopes.
- **Suspected explanation:** the box indicator has too much configuration complexity for the tested primal, dual, or tensor-low-rank representations. Whether a non-low-rank p-adic deformation can avoid this complexity is unknown.
- **Missing capability:** an explicit rigid-cohomology/Dwork basis and connection for the weighted family, with coefficient, precision, specialization, and restricted-box evaluation costs.
- **What this evidence does not establish:** no impossibility theorem for Frobenius telescoping, no lower bound for all p-adic algorithms, no general statement for m≥3, and no security or attack claim for deployed curves.

## What would unblock it

- [ ] Publish an explicit non-low-rank analytic telescoper for the Dirichlet-weighted family, including its basis, connection coefficients, p-adic precision, and failed-target specialization cost.
- [ ] Demonstrate exact arbitrary-sub-box counts and witness recovery with complete m=4 cost strictly below B on a growing public toy family, independently replayed.
- [ ] If the construction is asymptotic, separate precomputation from single-target online cost and include linear algebra and target descent before any rho comparison.

The first condition is necessary to make the proposal executable; the second is sufficient to establish a new decomposition-stage result. Even if both hold, an end-to-end ECDLP improvement would remain a separate obligation.

## Next discriminating step

- **Action or proof obligation:** derive the target-and-character deformation for the rank-six m=2 family and attempt to telescope its Dirichlet weights without enumerating all (s,t).
- **Inputs and controls:** the exact p=5 degree-6 family, degree-3 axes, and independent trace recurrences in `frobenius-results.txt`; direct interval counts and configuration matrices in `tensor-results.txt`.
- **Execution limits and stop condition:** begin with m=2 as a geometric test only. Do not extrapolate to m=4 unless the telescoper and its costs are explicit. A bounded computational search is not a nonexistence proof.
- **Outcomes and next actions:** an explicit small-cost telescoper motivates an m=4 cost test; rank/precision growth at or above the existing configuration scale closes this formulation; inconclusive deformation leaves the problem open.
- **Recheck trigger:** a new analytic-telescoping theorem, a working rigid-cohomology evaluator, or a proved lower bound covering this weighted family.

## Resolution and history

Unresolved. The 2026-12-30 replay corrected the second-target leading coefficient and the four-summand zero-sum boundary totals, then confirmed the rank and saturation results. These corrections do not alter the missing-oracle conclusion.
