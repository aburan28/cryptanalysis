# Pre-Registered Predictions (`L11-SPLIT-JACOBIAN-MI-20261220`)

Frozen before any measurement on branch `research/prime-l11-split-jacobian-mi-20261220` `[pcc:unverified]`.

- **P1 (null MI on random-abscissa, small-`x`, and subgroup factor bases):** For `V` of size `B = ceil((6 * r)^(1/3))` in `random`, `smallx`, and `subgroup_rand` regimes across all three primes `p in {100003, 131071, 199999}` (`10` seeds each, `N = 4000` targets per seed, `200`-permutation null), both Arm 1 (`theta_e1`, `theta_mumford`) and Arm 2 (`div35`) have median `MI_raw <= null_p99` and `MI_unbiased < 0.05` bits on every prime `[pcc:unverified]`.
- **P2 (planted positive control detects 2-descent coset structure):** In `planted_coset` (`V subset G_r` evaluated on full-group targets `R in E_1(F_p)`), `theta_e1` and `theta_mumford` both achieve `MI_raw > 0.20` bits and `MI_unbiased > 0.20` bits (exceeding `null_p99`) on all three primes `p in {100003, 131071, 199999}`, proving the MI estimator detects genuine 2-descent structure `[pcc:unverified]`.
- **P3 (exact algebraic and control integrity):** Zero curve-membership violations, zero projection-morphism violations (`pi_1`, `pi_2`), zero division-polynomial torsion-characterization violations (`psi_3`, `psi_5`), and `SplitJacobian.lean` compiles with `0 sorry` and standard axioms only `[pcc:unverified]`.

## Falsifier

If unbiased `MI >= 0.05` bits exceeding `null_p99` occurs on `>= 2` primes in any non-planted regime (`random`, `smallx`, or `subgroup_rand`) with all controls passing, the falsifier fires and Experiment L11 is flagged as an **OPEN BREAKTHROUGH LEAD** (stopping before any ad-hoc tuning to build a divisor-level decoder) `[pcc:unverified]`.
