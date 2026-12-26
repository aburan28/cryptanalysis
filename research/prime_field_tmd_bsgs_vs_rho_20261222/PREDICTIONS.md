# Predictions: TMD-BSGS-VS-RHO-20261222

Date: 2026-12-22
Status: **FROZEN** before implementation and measurement.

## P1 — Falsifier Verdict (Cold Sub-`sqrt(n)` BSGS vs `cyclefree_pollard_rho`)
- **Prediction:** Falsifier **NOT triggered**. At `24` and `26` bits, neither `bsgs_m1_16` nor `bsgs_m1_4` will beat `cyclefree_pollard_rho` in pooled cold `ops30` or wall-clock `ns/solve`.
- **Quantitative basis:**
  - `bsgs_m1_16` (`c_M = 1/16`): expected steps `E[T] ~ (1/16 + 8) * sqrt(n) = 8.06 * sqrt(n)`.
  - `bsgs_m1_4` (`c_M = 1/4`): expected steps `E[T] ~ (1/4 + 2) * sqrt(n) = 2.25 * sqrt(n)`.
  - `cyclefree_pollard_rho` (`W = 16`): expected steps `E[T] ~ 1.4–1.9 * sqrt(n)` with `O(sqrt(n) / L)` memory.

## P2 — Balanced BSGS Optimality Across `c_M`
- **Prediction:** Among `{bsgs_m1_16, bsgs_m1_4, bsgs_m1, bsgs_m4}`, **`bsgs_m1`** (`c_M = 1`) achieves the lowest `mean_steps`, `mean_ops30`, and `mean_wall_ns` at all four bit sizes (`20, 22, 24, 26`).
- **Expected `E[T] / sqrt(n)`:**
  - `c_M = 1/16`: `~ 8.06`
  - `c_M = 1/4`: `~ 2.25`
  - `c_M = 1`: `~ 1.50`
  - `c_M = 4`: `~ 4.125`

## P3 — `T * M` Invariance
- **Prediction:** For every BSGS arm and every curve, the giant-step product `T_giant * M / n` stays tightly clustered around **`0.50`** (sampling band `[0.38, 0.62]` for `n_solves = 48` uniform secrets). The total-step product `T_total * M / n` follows **`0.50 + c_M^2`**.

## P4 — Memory Scaling & Exact Recovery
- **Prediction:**
  - `exact_recovery_rate == 1.000` (`1,920 / 1,920`) across all 40 cells (`A` and `A'`).
  - `cyclefree_pollard_rho` uses strictly fewer `memory_bytes` than `bsgs_m1` and `bsgs_m4` at all four bit sizes (`20–26` bits), and less than `bsgs_m1_4` at `24–26` bits.

## P5 — A/A' Replicate Consistency
- **Prediction:** Independent streams `A` and `A'` agree within sampling noise (`|c_A - c_A'| / c_A < 0.25` for all curve/arm pairs; tighter for deterministic-table BSGS giant steps).
