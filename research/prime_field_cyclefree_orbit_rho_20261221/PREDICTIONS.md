# Pre-Registered Predictions (`CYCLEFREE-AUT-ORBIT-RHO-20261221`)

Frozen before any code or measurement on branch `research/prime-cyclefree-orbit-rho-20261221` `[pcc:unverified]`.

- **P1 (exact coordinate-only scalar recovery & fruitless-cycle pathology):** `plain_brent_k20`, `plain_dp_k32`, `canon_dp_orbit2`, `canon_dp_orbit4`, and `canon_dp_orbit6` achieve `100%` exact coordinate-only scalar recovery (`[d_hat]G == Q`) across all tested `(curve_family, k)` cells (`16` instances per cell), with `< 1.0` mean fruitless-cycle restarts per solve at every `k` for `canon_dp_orbit{2,4,6}`, while `naive_neg_k8` exhibits rising mean fruitless-cycle restarts as `k -> 28` (exceeding `100` mean fruitless restarts per solve at `k in {26, 28}`) `[pcc:unverified]`.
- **P2 (asymptotic `1 / sqrt(2m)` step ratios & `r^{0.50}` scaling):** At `k in {26, 28}`, the mean distinguished-point step ratios `S_dp(arm) / S_dp(plain_dp_k32)` on matched curves fall within `+-20%` of the theoretical `1 / sqrt(2m)` constants: `canon_dp_orbit2` within `[0.566, 0.849]` around `1/sqrt(2) = 0.707`, `canon_dp_orbit4` (on `j = 1728`) within `[0.400, 0.600]` around `1/2 = 0.500`, and `canon_dp_orbit6` (on `j = 0`) within `[0.327, 0.490]` around `1/sqrt(6) = 0.408`, with zero `r`-dependent blowup and fitted OLS exponent `beta_hat` in `0.50 +- 0.04` (`[0.46, 0.54]`) in `r` across `k in {14, 18, 22, 26, 28}` `[pcc:unverified]`.
- **P3 (net `F_p` arithmetic gain & Brent cycle-detection factor):** At `k in {26, 28}`, mean `S_fops(arm) / S_fops(plain_dp_k32)` satisfies `< 0.85` for `canon_dp_orbit2`, `< 0.65` for `canon_dp_orbit4`, and `< 0.55` for `canon_dp_orbit6` after charging all canonicalization field multiplications; and `plain_brent_k20` exhibits mean `S_brent / S_dp_k20` in `[1.20, 1.75]` `[pcc:unverified]`.
- **P4 (controls & formal verification):** The disjoint-seed A/A control `plain_dp_k32_aa` stays within `+-15%` of `plain_dp_k32` at `k in {26, 28}`, deterministic replay at `k = 22` matches bit-for-bit (`0` mismatches), `otto audit` passes, and `lean/OrbitCanonical.lean` builds with `0 sorry` and standard axioms only `[pcc:unverified]`.

## Falsifier

Any arm achieving a fitted OLS step exponent `beta_hat < 0.45` in `r` across `k in {14, 18, 22, 26, 28}` fires the falsifier (an asymptotic sub-`sqrt(r)` anomaly) and must be flagged immediately.
