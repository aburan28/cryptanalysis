# Pre-registered Predictions: RHO-ADVICE-AND-GRUMPY-20261222

Date: 2026-12-22
Status: **FROZEN** before running any solver.

All predictions below are pre-experimental hypotheses (not measured claims).

1. **Exact recovery:** All 4 primary schedules (`plain_dp_rho`, `best_of_2_shared_pm_w16`, `grumpy_store_all`, `advice_table_bl`) plus diagnostic `bsgs_balanced` achieve `100/100` (`1.000`) exact blind scalar recovery on all three curves (`c16`, `c18`, `c20`) in both A and A' streams.
2. **`grumpy_store_all` constant:** Zero-precomputation store-all `r`-adding walk (no negation map) visits `E[steps] / sqrt(r) ≈ sqrt(pi / 2) ≈ 1.253` (well above the `0.80` falsifier floor), with zero DP-tail overhead but `peak_entries = steps ≈ 1.25 * sqrt(r)`. Diagnostic `bsgs_balanced` (`M = floor(sqrt(r / 2))`, no negation) achieves `E[steps] / sqrt(r) ≈ sqrt(2) ≈ 1.414` with `peak_entries ≈ 0.707 * sqrt(r)`.
3. **`plain_dp_rho` (`W = 16`):** Single-walk birthday collision plus DP tail `2^{dp_bits}` gives `E[steps] / sqrt(r) ≈ sqrt(pi / 2) + 2^{dp_bits} / sqrt(r)` (approximately `1.32` on `c16`–`c18` and `1.28` on `c20`), with much lower memory (`~sqrt(r) / 2^{dp_bits}` DP entries) than `grumpy_store_all`.
4. **`best_of_2_shared_pm_w16`:** Evaluates both `P + R` and `P - R` using one shared denominator inversion per lane at `W = 16`. It should achieve roughly comparable step counts to `plain_dp_rho` while changing charged `F_p` ops per step slightly (fewer inversions per candidate evaluated, more `mul`/`sqr` per step for the second branch), and DP-first selection should keep DP entry density slightly higher or tail length shorter.
5. **`advice_table_bl` (`K = 16`):** Online steps obey the Bernstein–Lange tradeoff `T_online ≈ r / (T_adv * L) + L ≈ 2 * sqrt(r / T_adv)` (plus small overlap/DP-miss restart overhead), so `online_steps * sqrt(T_adv) / sqrt(r) ≈ 2.0–3.0` and `online_ops_w10 * sqrt(T_adv) / sqrt(r) >> 0.50`. Amortized total steps over `K = 16` targets (`W_off / 16 + T_online`) will be strictly lower than `plain_dp_rho` on `c16`–`c20`, showing the genuine multi-target reuse advantage.
6. **Falsifier verdict:** Neither falsifier condition triggers (`grumpy_store_all` stays strictly above `0.80 * sqrt(r)` and `advice_table_bl` stays strictly above `0.50 * sqrt(r)` in `online_ops_w10 * sqrt(table_entries)`).
7. **A/A replicate control:** A and A' independent seed streams agree within statistical sampling noise (`|c_A - c_A'| / c_A < 0.25` for `n = 100` solves, where birthday SE is roughly `~0.65 / sqrt(100) ≈ 6.5%`).
