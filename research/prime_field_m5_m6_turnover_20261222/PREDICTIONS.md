# Predictions: M5-M6-EXPONENT-TURNOVER-20261222

- **Experiment ID:** `M5-M6-EXPONENT-TURNOVER-20261222`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).

1. **P1 (`m = 5` wide turnover upward):** The local `total_ops30` slope for `m = 5` wide turns upward above `0.50` on `(20, 22)` or `(22, 24)` bits as the `3`-sum table build cost `O(|B|^3) = O(p^{3/5})` (theoretical exponent `0.60`) overtakes finite-size amortization.
2. **P2 (`m = 6` wide approaches `0.50`):** The local `total_ops30` slope for `m = 6` wide approaches `0.50` from below or above as both `3`-sum tables scale as `O(|B|^3) = O(p^{3/6}) = O(p^{1/2})`.
3. **P3 (`cyclefree_pollard_rho` exponent):** `cyclefree_pollard_rho` (`W = 16`) scales near `0.50` (`[0.44, 0.56]`) in `total_ops30/solve` across `16..24` bits.
4. **P4 (No rho crossover):** Neither `m = 5` nor `m = 6` wide beats `cyclefree_pollard_rho` in cold `total_ops30/solve` or `total_wall_ns/solve` at `p = 16777259` (`24` bits); the gap remains strictly `> 1x` and widens as table build dominates.
5. **P5 (Table memory dominates):** For `m = 5` and `m = 6` wide at `24` bits, `table_left_entries` is orders of magnitude larger than `fb_b`, and `tb_ops30` accounts for the majority of `total_ops30`.
6. **P6 (Exactness):** `100%` of Stream A and Stream A' blind solves verify `[x_cand]G == Q`.
