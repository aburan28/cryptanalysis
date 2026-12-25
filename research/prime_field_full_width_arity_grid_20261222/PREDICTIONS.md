# Predictions: FULL-WIDTH-ARITY-GRID-20261222

- **Experiment ID:** `FULL-WIDTH-ARITY-GRID-20261222`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).

1. **P1 (`cyclefree_pollard_rho` exponent):** `cyclefree_pollard_rho` cold blind `ops30/solve` scales near `0.50` (`[0.42, 0.58]`) against `log_2(r)` across `12..20` bits.
2. **P2 (IC vs rho scaling gap):** No `(m, width)` cell for either `ic_plain_mitm` or `ic_2core_lp1` achieves total cold blind `ops30/solve` slope `< 0.45` AND beats `cyclefree_pollard_rho` at `p = 1048583`.
3. **P3 (`1LP` + `2`-core constant win):** Across balanced cells, `ic_2core_lp1` reduces total cold `ops30/solve` and `wall_ns/solve` relative to `ic_plain_mitm` at the same `(m, |B|, p)`, with the largest win at `m = 2` where `|B|` is largest and `1LP` collisions are cheapest per trial.
4. **P4 (Width trade-off):** Wider factor bases (`|B| ≈ p^{1/m}`) reduce relation-search trials per relation but increase table construction and linear-algebra (`la_ops30`) cost, so total cold `ops30/solve` is minimized at an interior width (typically `balanced` or `narrow` for `m = 2`, and `balanced` or `wide` for larger `m` where `|B|` is small).
5. **P5 (Exactness):** `100%` of Stream A and Stream A' blind solves verify `[x_cand]G == Q`.
6. **P6 (Optimal arity `m*(p)`):** As `p` grows from `12` to `20` bits, the optimal arity `m*(p)` shifts weakly upward (`2 -> 3` or `3 -> 4`) under `ops30`, while `total_ops30(m*(p)) / rho_ops30(p)` remains strictly `> 1` and widens at `p = 1048583`.
