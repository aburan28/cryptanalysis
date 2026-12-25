# Pre-registered Predictions: BESTOFK-W32-HIGHPOWER-20261222

All predictions are frozen prior to implementation and measurement. Empirical outcomes will carry `[pcc:unverified]`.

## Analytical Theory

For `k = 2` candidates `(P + R, P - R)` sharing one Montgomery batch inversion:
- Expected **step speedup** (idealized uniform `min` of 2 candidates): `sqrt(4/3) = 1.154701x` (`[pcc:unverified]` target reference from PR `#3283`).
- Under the exact per-round cost model (`c_base(W) = (6W - 3 + inv_weight) / W`, `c_extra = 2`):
  `best_of_2_shared_pm` beats `plain_dp_rho` analytically iff
  `3 * (c_base + c_extra)^2 < 4 * c_base^2`.
  - At `inv_weight = 10`: `3 * (6W + 7 + 2W)^2 < 4 * (6W + 7)^2` holds only at `W = 1` (`3*15^2 = 675 < 676 = 4*13^2`, ratio `0.9993x`) and fails for `W >= 2` (`W = 4`: `1.0933x`, `W = 16`: `1.1243x`, `W = 32`: `1.1322x`, `W = 64`: `1.1362x`, `W = 256`: `1.1392x`).
  - At `inv_weight = 30`: holds for `W <= 3` (`W = 1`: `0.9185x`), fails for `W >= 4` (`W = 4`: `1.0019x`).

## Predictions

1. **P1 (Harness integrity):** `24,000/24,000` (`100%`) blind solves recover the exact `x_secret` with `0` fruitless cycles, and the 2-way matched-seed A/A control ratio equals `1.000000` on all 3 curves (`[pcc:unverified]`).
2. **P2 (Step speedup):** Pooled geometric-mean step speedup of `best_of_2_shared_pm` over `plain_dp_rho` at `n = 500` solves/cell will be near `sqrt(4/3) = 1.1547x` (within Rayleigh SE `< 1.5%`) — testing whether PR `#3283`'s `1.3699x` (`[pcc:unverified]`) was small-sample variance or a genuine structural effect from `prev_x` non-backtracking.
3. **P3 (Pre-registered falsifier at `W = 16, 32`, `inv_weight = 10`):**
   - If step speedup is strictly `~1.155x`, then `best_of_2_shared_pm / plain_dp_rho` net `F_p` ops at `W = 16, 32` (`inv_weight = 10`) will be **`> 1.00x`** (falsifying PR `#3283`'s `0.9513x / 0.9445x` dip as Rayleigh noise) `[pcc:unverified]`.
   - If `prev_x` non-backtracking or `best_of_2_shared_pm` genuinely yields a step speedup significantly above `sqrt(4/3)` (e.g., `>= 1.35x` with tight 95% CI), then net `F_p` ops at `W = 16` or `W = 32` (`inv_weight = 10`) could clear the **`< 0.97x` upper 95% CI** gate on `>= 2/3` primes `[pcc:unverified]`.
