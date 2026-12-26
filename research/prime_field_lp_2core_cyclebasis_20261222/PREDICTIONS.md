# PREDICTIONS: LP-2CORE-CYCLEBASIS-20261222

Frozen prior to implementation and measurement (Commit 1).

1. **P1 (Blind Recovery Integrity):** All four arms (`full_only_2core`, `lp1_2core`, `lp2_2core`, `cyclefree_pollard_rho`) achieve `100%` (`160/160`) verified blind scalar recovery `[x_cand]G == Q` across all four curves and both `m in {2, 3}`.
2. **P2 (Trial Reduction vs `full_only_2core`):** `lp1_2core` and `lp2_2core` reduce mean cold relation-collection trials relative to `full_only_2core` by a constant multiplicative factor (predicted `~1.5x–6x` at `|L_1| = 4B`), with `lp2_2core` yielding the largest trial reduction on `m = 2` due to exact cycle closure across the large-prime graph.
3. **P3 (Charged Cost vs Pollard Rho):** Despite trial savings over `full_only_2core`, both `lp1_2core` and `lp2_2core` remain strictly more expensive than `cyclefree_pollard_rho` in total charged `F_p + F_r` operations at `p >= 1048583`, with the gap widening as `p` grows.
4. **P4 (OLS Scaling Exponent):**
   - `cyclefree_pollard_rho`: OLS slope of `log_2(total_charged)` vs `log_2(r)` near `0.50` (`0.40..0.60`).
   - `full_only_2core`, `lp1_2core`, `lp2_2core`: OLS slope of `log_2(total_charged)` vs `log_2(r)` strictly above `0.50` (predicted `~0.85..1.15`, reflecting constant-factor enrichment without asymptotic exponent collapse).
5. **P5 (Controls):**
   - A/A replicate control matches identically (ratio `1.000`, `0` discrepancies).
   - Planted positive control recovers all targets on trial `0`.
6. **Pre-registered Falsifier Outcome (Predicted):** **NOT triggered** (no IC arm beats `cyclefree_pollard_rho` at `p >= 1048583`, and no IC arm achieves OLS exponent `< 0.50`).
