# Predictions: COMBINED-2CORE-LP1-BESTOFK-E2E-20261222

Status: **FROZEN** prior to implementation and measurement (Commit 1).
All numerical expectations are hypotheses carrying `[pcc:unverified]`.

## Hypotheses

- **P1 (Exact blind recovery):** All four solvers and the A/A replicate control achieve `100%` (`80/80` per solver, `400/400` total) exact blind recovery `[x_cand]G == Q` `[pcc:unverified]`.
- **P2 (IC combined speedup):** `ic_combined_2core_lp1_m2` achieves a large multiplicative reduction in both trials and total cold `ops30` / wall `ms/solve` relative to `ic_baseline_fullrank_m2` across all four curves (`>= 5x` fewer trials `[pcc:unverified]`).
- **P3 (Rho shared-inversion speedup):** `rho_bestof2_shared_pm_w16` achieves `< 1.0x` ratio (strict improvement) over `rho_plain_dp_w16` in both `ops30/solve` and wall `ms/solve` `[pcc:unverified]`.
- **P4 (Gap vs rho and scaling slope):** Even after combining `2`-core `col_G`-pivot and `1LP` (`|L_1| = 4B`), `rho_bestof2_shared_pm_w16` still outperforms `ic_combined_2core_lp1_m2` at `p >= 1048583` (`20..22` bits), and `ic_combined_2core_lp1_m2` has OLS scaling slope `>= 0.50` in `ops30` and wall `ms/solve` (consistent with constant-factor wins leaving asymptotic dominance unchanged) `[pcc:unverified]`.
- **P5 (A/A control):** `rho_plain_dp_w16_aa` produces byte-identical deterministic `ops10`, `ops30`, and `steps` to `rho_plain_dp_w16` (`ratio = 1.000000`), with wall-clock ratio within `[0.90, 1.10]` `[pcc:unverified]`.

## Pre-registered Falsifier

Falsifies null iff:
- `ic_combined_2core_lp1_m2 < rho_bestof2_shared_pm_w16` at `p = 1048583` or `p = 4194319` in `ops10`, `ops30`, or wall `ms/solve`, OR
- OLS slope of `log_2(cost)` vs `log_2(r)` for `ic_combined_2core_lp1_m2` is `< 0.50` in `ops10`, `ops30`, or wall `ms/solve`.
