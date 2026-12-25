# Predictions: `GLV6-BESTOFK-256BIT-COST-20261222` (Frozen at Commit 1)

1. **Per-step field operation counts (exact, deterministic):**
   - `glv6_only`: `3` step muls + `1` sqr + `(3 - 3/W)` batch-inv muls + `1/W` inv.
   - `glv6_bestof2_full`: `7` step muls + `2` sqrs + `(3 - 3/W)` batch-inv muls + `1/W` inv.
   - `glv6_bestof2_fused_1mul`: `5` step muls + `2` sqrs + `(3 - 3/W)` batch-inv muls + `1/W` inv.
   - `glv6_bestofk_fused_1mul_k3`: `7` step muls + `3` sqrs + `(6 - 3/W)` batch-inv muls + `1/W` inv (due to inverting both `dx0` and `dx1`).

2. **Monotonicity with batch width `W`:**
   - As `W` increases from `16` to `1024`, the amortized inversion term `m_inv / W` shrinks, so `t_step(k, W) / t_step(1, W)` strictly **increases** (worsens) for `k = 2` and `k = 3`, and `ratio_required(k, W) = t_step(1, W) / t_step(k, W)` strictly **decreases** (becomes harder to clear).

3. **Falsifier prediction (pre-measurement):**
   - At `W = 256` and `W = 1024`, the amortized inversion cost is small (`~1` mul-equivalent), so the extra candidate evaluations dominate `t_step(k, W)`. We predict **`REFUTED_256BIT_WALL`**: neither `glv6_bestof2_fused_1mul` (step ratio `0.9149x` `[pcc:unverified]`) nor `glv6_bestofk_fused_1mul_k3` (step ratio `0.8111x` `[pcc:unverified]`) will clear `expected_cost(k, W) / expected_cost(1, W) < 0.98` with upper 95% CI `< 1.00`.
   - At `W = 16`, the amortized inversion cost is much larger (`~1/16` of a 256-bit inversion), so the relative step-cost penalty will be noticeably smaller than at `W = 1024` (and closer to break-even).
   - Stream A and Stream A' mean `t_step(k, W)` values will agree within `~5%` per cell.
