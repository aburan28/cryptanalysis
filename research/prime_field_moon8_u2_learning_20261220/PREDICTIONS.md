# Pre-Registered Predictions (`MOON-8-20261220`)

Frozen before any measurement on branch `research/prime-moon8-u2-learning-20261220` `[pcc:unverified]`.

- **P1 (flat `U^2` spectral null on ordinary curves):** In every `(p, beta, span)` cell (`p in {65537, 262147}`, `beta in {0.3, 0.5}`, `span in {bits, grid, legendre, combined}` — `16` cells total), the `x`-interval factor base `V` satisfies `|z_E2| < 3.0` and `|z_M| < 3.0` against the `40` size-matched random negation-closed nulls, consistent with the flat `U^2` result of `#2796` `[pcc:unverified]`.
- **P2 (planted positive control spectral power):** The planted arithmetic-progression subset `V_planted` in `log_G(V)` yields `z_E2 >= 5.0` in all `16/16` `(p, beta, span)` cells, demonstrating that the `U^2` additive-energy operator and power-iteration extractor have strong spectral power when genuine additive structure is present `[pcc:unverified]`.
- **P3 (A/A null calibration):** The independent A/A random negation-closed control `R_aa` satisfies `|z_E2| < 3.0` in at least `15/16` cells (consistent with `N(0, 1)` tail rate `0.27%`) `[pcc:unverified]`.

## Falsifier

If `|z_E2| >= 3.0` (or `|z_M| >= 3.0`) on **both** primes `p = 65537` and `p = 262147` for any feature span (with controls passing), the falsifier fires: stop treating `MOON-8` as closed and flag the exact `(beta, span)` cell and eigenvalues as an **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`.
