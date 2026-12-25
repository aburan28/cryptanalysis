# Pre-Registered Predictions (`L5-CUBIC-INVERSE-20261221`)

Frozen before any measurement on branch `research/prime-l5-cubic-inverse-20261221` `[pcc:unverified]`.

- **P1 (planted quadratic-Bohr positive control `A_{quad}`):** Across all `12` primary planted quadratic-Bohr positive-control trials (`p in {1009, 2017, 4099}` at matched size `|A_{quad}| = |F_{0.65}|`, `4` independent seeded `(c_2, c_1)` pairs per prime), `z_{U3} >= 10.0` in every trial AND the Gowers `U^3` derivative-frequency inverse constructor recovers the exact planted quadratic coefficient `alpha == c_2 mod r` in `12/12` trials (`100%` recovery), while the linear `U^2` max-Fourier peak `xi_{max}^{(U^2)}` fails to recover `c_2` (`0/12` exact matches to `c_2 mod r`), validating the `U^3` inverse instrument `[pcc:unverified]`.
- **P2 (real factor-base slices `F_beta` across all `12` `(p, beta)` cells):** On real `A = log_G(F_beta)` across all `12` `(p, beta)` cells (`p in {1009, 2017, 4099}`, `beta in {0.35, 0.45, 0.55, 0.65}`), `|z_{U3}| < 3.0` AND the inverse-extracted quadratic phase `Phi(k) = exp(2 pi i (alpha k^2 + gamma k) / r)` has centered `L^2(Z/rZ)` correlation `corr(Phi, 1_{S_3}) < 0.05` with `m = 3` decomposability `1_{S_3}`, closing the higher-order `U^3` rank-1 quadratic-phase nilsequence branch `[pcc:unverified]`.
- **P3 (A/A null control & formal proof):** Every held-out A/A random negation-closed control subset across the `12` `(p, beta)` cells has `|z_{U3}| < 3.5` and `corr(Phi, 1_{S_3}) < 0.05`, exact `O(r^2 + |A|^3)` integer `U^3` values match brute-force `O(r^4)` 8-point cube sums with `0` discrepancies on unit-test primes, and `lean/GowersU3.lean` compiles under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only `[pcc:unverified]`.

## Falsifier

If real `F_beta` achieves `z_{U3} >= 3.0` at `>= 2` `beta` values with recovered phase correlation `corr(Phi, 1_{S_3}) >= 0.05` on `>= 2` primes (with controls passing), P2 is falsified and the finding is flagged as a **BREAKTHROUGH** `[pcc:unverified]`.
