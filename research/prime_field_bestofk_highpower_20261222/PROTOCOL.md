# Protocol: BESTOFK-W32-HIGHPOWER-20261222

**Experiment ID:** `BESTOFK-W32-HIGHPOWER-20261222`  
**Branch:** `research/prime-bestofk-highpower-20261222`  
**Directory:** `research/prime_field_bestofk_highpower_20261222/`  
**Status:** Frozen prior to implementation and measurement.

All empirical numbers and claims produced under this protocol MUST be tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted. This is a constant-factor engineering experiment; the asymptotic prime-field ECDLP exponent remains `0.50`.

## 1. Scientific Question

PR `#3283` (`RHO-BESTOF-K-INDEGREE`) tested `best_of_2_shared_pm` (`(P + R, P - R)` sharing one Montgomery batch inversion) against `plain_dp_rho` at `n = 40` solves/cell (Rayleigh SE `~8%`) and observed `0.9513x` (`W = 16`), `0.9445x` (`W = 32`), `1.0722x` (`W = 64`), and `1.0665x` (`W = 256`) at `inv_weight = 10` (`[pcc:unverified]` reference values from PR `#3283`). At `n = 40`, Rayleigh variance cannot cleanly distinguish a true sub-`1.0x` constant-factor win at `W <= 32` from noise.

This experiment performs a high-power replication at **`n = 500` matched-seed blind `[x_secret]G = Q` solves/cell** (Rayleigh SE `< 1.5%` per cell) to measure:
1. Exact step speedup of `best_of_2_shared_pm` vs `plain_dp_rho` compared to the theoretical `sqrt(4/3) = 1.154701x` `[pcc:unverified]`.
2. Exact net `F_p` operation ratio (`best_of_2_shared_pm / plain_dp_rho`) at every `(p, W, inv_weight)` cell `[pcc:unverified]`.
3. Exact Rayleigh-free break-even batch size `W*` `[pcc:unverified]`.

## 2. Curves

Three prime-order short Weierstrass curves `E: y^2 = x^3 + a*x + b (mod p)` over primes `p in {65537, 262147, 1048583}` (17-bit, 19-bit, and 21-bit prime fields). Exact curve parameters `(p, a, b, Gx, Gy, n_order)` are chosen deterministically as the smallest `b >= 1` with `a = 1` yielding a prime group order `#E(F_p) = n_order`, verified by exact point counting and primality checking in Rust unit tests `[pcc:unverified]`.

## 3. Experimental Arms

1. **`plain_dp_rho`**: Batched distinguished-point (DP) Pollard rho with `W` walkers per round using Montgomery batch inversion across active walkers.
   - Step table: `R_j = u_j * G + v_j * Q` for `j in 0..32`, deterministic from `(p, seed_table)`.
   - Walker state: `(x, y, a, b)` representing `P = a*G + b*Q`.
   - Step selection: `j = x mod 32`.
   - Affine addition `P + R_j` via batch-inverted denominator `dx = x_R - x_P`.
   - Special-case escape: if `dx == 0`, double `P` (`2P`, `a <- 2a`, `b <- 2b`) when `y != 0` (or escape step via `R_0` if `P == -R_j` would return `O`).
2. **`best_of_2_shared_pm`**: Batched DP Pollard rho evaluating **both** `P + R_j` and `P - R_j` using the **same** batch-inverted denominator `dx = x_R - x_P`.
   - Computes `x3+ = ((y_R - y_P) * dx_inv)^2 - x_P - x_R` and `x3- = ((-y_R - y_P) * dx_inv)^2 - x_P - x_R`.
   - Applies `prev_x` non-backtracking (if one candidate equals `prev_x`, pick the other).
   - Otherwise selects the candidate minimizing `x3` (deterministic comparison).
   - Computes `y3` only for the chosen candidate.
   - Uses the same `dx == 0` doubling escape.
3. **2-way A/A Replicate Control**: Two independent runs of `plain_dp_rho` on identical curves and matched seeds (comparing `control_a` vs `control_b`) at `W = 32`, `n = 500` solves/curve to verify zero harness drift (`ratio == 1.000000`).

## 4. Cost Model

In each round with `m <= W` active walkers:
- **Montgomery batch inversion** of `m` elements: `3 * (m - 1)` `F_p` multiplications + `1` `F_p` inversion.
- **`plain_dp_rho` per-walker step**: `3` `F_p` muls (`lambda` mul, `lambda^2` sqr, `y3` mul).
- **`best_of_2_shared_pm` per-walker step**: `5` `F_p` muls (`lambda+` mul, `lambda-` mul, `lambda+^2` sqr, `lambda-^2` sqr, chosen `y3` mul).
- **Doubling / escape fallback**: counted explicitly at exact `F_p` mul/inv cost.
- **Total `F_p` ops**:
  `ops(inv_weight) = muls + inv_weight * invs`
  evaluated at both `inv_weight = 10` and `inv_weight = 30`.
- Distinguished point predicate: trailing `d` zero bits of `x`, chosen per curve so DP density is small relative to `sqrt(n_order)` (`d = 3` for `p = 65537`, `d = 4` for `p = 262147`, `d = 5` for `p = 1048583`).
- `fruitless_cycles` (number of solves hitting a `db == 0` collision without recovering `x_secret` after escape) MUST be `0`.

## 5. Grid and Statistical Analysis

- **Primes:** `p in {65537, 262147, 1048583}` (3 primes)
- **Batch sizes:** `W in {1, 4, 8, 16, 32, 64, 256}` (7 batch sizes)
- **Inversion weights:** `inv_weight in {10, 30}` (2 weights)
- **Solves per cell:** `n = 500` matched-seed blind `[x_secret]G = Q` solves (each solve uses a fresh secret scalar `x_secret in [2, n_order - 1]` and fresh starting walker states derived deterministically from `SEEDS.json`).
- **Total grid solves:** `3 * 7 * 2 * 500 = 21,000` blind solves + `3 * 2 * 500 = 3,000` A/A control solves = `24,000` blind solves (note: `inv_weight = 10` and `inv_weight = 30` share the exact same underlying walks and differ only in `ops = muls + inv_weight * invs`, so `10,500` distinct walk-arm runs x 2 arms? Wait: `3 * 7 * 2 arms * 500 = 21,000` walk solves + `3 * 2 * 500 = 3,000` A/A control solves = `24,000` total solves!).
- **Bootstrap 95% CIs:** `B = 10,000` paired bootstrap resamples (resampling the `500` matched solve indices with replacement per cell, seeded from `SEEDS.json`) computing the ratio of total `ops` (and total `steps`) across the resampled solves: `sum(ops_treat) / sum(ops_base)` and `sum(steps_base) / sum(steps_treat)`.
- **Pooled geometric mean:** geometric mean of the 3 per-prime ratios, with paired bootstrap CIs computed by resampling the 500 matched solves within each prime simultaneously.

## 6. Pre-registered Falsifier

- **Primary Pass Criterion (Upgrade Gate):** Upper `95%` bootstrap CI of `best_of_2_shared_pm / plain_dp_rho` net `F_p` ops is **`< 0.97x`** at `W = 16` or `W = 32` (`inv_weight = 10`) on **`>= 2/3` primes**.
- **Null / Noise Outcome:** If the `95%` CI includes or lies above `1.00x` at `W = 16` and `W = 32` (`inv_weight = 10`) on `>= 2/3` primes, PR `#3283`'s dip at `W = 16, 32` is attributed to `n = 40` Rayleigh variance.
- **Intermediate Outcome:** Point estimate `< 1.00x` but upper `95%` CI `>= 0.97x` (or `< 0.97x` on only `1/3` primes) is classified as `INCONCLUSIVE`.
