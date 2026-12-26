# Protocol: COMBINED-2CORE-LP1-BESTOFK-E2E-20261222

- **Experiment ID:** `COMBINED-2CORE-LP1-BESTOFK-E2E-20261222`
- **Lead:** `LEAD-ICP-prime-ic-constant-engineering`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

## 1. Scientific Question

Across prior verified experiments in this workstream, four constant-factor speedups were measured separately (all `[pcc:unverified]`):

1. PR `#3136` (`graeffe_sym_cz`): symmetric Graeffe pre-filter reducing `F_p` multiplications per relation over unfiltered Cantor-Zassenhaus (`81%-93.5%` fewer `[pcc:unverified]`).
2. PR `#3251` (`streaming_2core`): streaming `2`-core peeling paired with homogeneous `col_G`-pivot extraction (`9.71x` fewer trials at `m = 2, |B| = 4096` `[pcc:unverified]`).
3. PR `#3273` (`lp1_2core`): single-large-prime (`1LP`, `|L_1| = 4B`) enrichment stacked on `2`-core `col_G`-pivot (`12.9x-75.5x` additional trial cut at `m = 2` `[pcc:unverified]`).
4. PRs `#3290`/`#3293` (`best_of_2_shared_pm`): shared-inversion `(P + R, P - R)` cycle-free DP Pollard rho (`0.864x` wall `ns/solve`, `0.760x` `ops30/solve` at `W = 16` `[pcc:unverified]`).

This experiment runs a **single end-to-end head-to-head cold DLP benchmark** combining our best prior IC stack (`ic_combined_2core_lp1_m2`) against baseline full-rank IC (`ic_baseline_fullrank_m2`), plain batched DP rho (`rho_plain_dp_w16`), and shared-inversion best-of-2 DP rho (`rho_bestof2_shared_pm_w16`) on identical prime-order curves and blind targets `[x_secret]G = Q` `[pcc:unverified]`.

We measure BOTH:
- **Charged `F_p + F_r` operations** under inversion weights `inv_w in {10, 30}` (`ops10`, `ops30`), AND
- **Real single-thread wall-clock time** (`ms/solve`).

We compute:
- Exact multiplicative speedup of `ic_combined_2core_lp1_m2` over `ic_baseline_fullrank_m2` `[pcc:unverified]`,
- Exact multiplicative speedup of `rho_bestof2_shared_pm_w16` over `rho_plain_dp_w16` `[pcc:unverified]`,
- The gap ratio `ic_combined_2core_lp1_m2 / rho_bestof2_shared_pm_w16` across `p` (`16 -> 22` bits),
- OLS log-log scaling slopes against `log_2(r)` with `95%` bootstrap confidence intervals (`2000` resamples),
- `100%` exact blind recovery (`[x_cand]G == Q`), and
- An A/A replicate control on `rho_plain_dp_w16` vs `rho_plain_dp_w16` (same seeds, separate pass) to bound wall-clock and deterministic noise.

Note on PR `#3136` (`graeffe_sym_cz`): in the `m = 2` canonical point-splitting formulation used here, relation decomposition directly uses canonical `x`-coordinate table lookup over `F` and `L_1` without polynomial Cantor-Zassenhaus root-finding. Thus `graeffe_sym_cz` enters only as context for the broader constant-factor inventory (and would only further apply to `m >= 3` polynomial root filtering); both IC arms are compared fairly with exact `F_p` EC arithmetic and exact `F_r` linear algebra.

## 2. Frozen Prime-Order Curves

Four non-anomalous prime-order short-Weierstrass curves `E/F_p : y^2 = x^3 + A x + B` with prime order `r = #E(F_p)`, `r != p`, `4 A^3 + 27 B^2 != 0 (mod p)`, and `r G = O`:

| Curve ID | `p` | `bits(p)` | `A` | `B` | `r` | `bits(r)` | `G = (x, y)` | `B_fb = round(p^{1/3})` | `dp_bits` |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `p65537` | `65537` | `16` | `2` | `25` | `65371` | `16` | `(2, 13243)` | `40` | `4` |
| `p262147` | `262147` | `18` | `1` | `6` | `262111` | `18` | `(2, 4)` | `64` | `5` |
| `p1048583` | `1048583` | `20` | `1` | `104` | `1048601` | `20` | `(4, 49280)` | `102` | `6` |
| `p4194319` | `4194319` | `22` | `1` | `57` | `4194389` | `22` | `(2, 2565856)` | `161` | `6` |

## 3. Factor Base, Large-Prime Pool, and Blind Targets

- **Factor base `F`:** first `B_fb = round(p^{1/3})` valid canonical curve points `P_j = (x_j, min(y_j, p - y_j))` with `x_j >= 1`.
- **Large-prime pool `L_1`:** next `|L_1| = 4 * B_fb` valid canonical curve points immediately following `F` in `x`-order.
- **Targets:** `20` blind scalars `x_secret in [2, r - 2]` per curve (`80` distinct targets total, shared across all four solvers).
- **Blindness:** every solver receives only `(E, G, Q)` where `Q = [x_secret]G`, never `x_secret`. Every returned `x_cand` is checked against `[x_cand]G == Q` `[pcc:unverified]`.

## 4. Four End-to-End Cold DLP Solvers

1. **`ic_baseline_fullrank_m2`:** Standard `m = 2` Pure-IC with full-rank `|F| + 1` stopping and no `1LP` enrichment. Generates seeded `(a, b)` trials, computes `R = [a]G + [b]Q` (charged exact `F_p` EC ops), scans `F` for `P_i` with `R - P_i` in `F` (canonical `x`-lookup), inserts exact linear rows over `F_r` into incremental Gaussian elimination, and stops only when full rank `|F| + 1` is reached or `col_G` resolves after saturation.
2. **`ic_combined_2core_lp1_m2`:** Combined `m = 2` Pure-IC stacking `1LP` (`|L_1| = 4 * B_fb`) collision merging with streaming `2`-core peeling and homogeneous `col_G`-pivot extraction over `F_r`. Consumes the identical seeded `(a, b)` trial stream as `ic_baseline_fullrank_m2`.
3. **`rho_plain_dp_w16`:** Montgomery-batched cycle-free DP Pollard rho (`W = 16`, `r_steps = 32`), `dp_mask = (1 << dp_bits) - 1`, `max_trail = 20 * (1 << dp_bits)` with re-seeding on stalled trails or fruitless collisions.
4. **`rho_bestof2_shared_pm_w16`:** PR `#3290`/`#3293` shared-inversion `(P + R, P - R)` cycle-free DP Pollard rho (`W = 16`, `r_steps = 32`), non-backtracking via `prev_x`, doubling escape when `dx == 0`, preferring distinguished-point candidates (else smaller `x`), computing `y_c` only for the chosen branch.

Plus **A/A control arm:** `rho_plain_dp_w16_aa` executing `rho_plain_dp_w16` on the exact same curves, targets, and seeds as a replicate check.

## 5. Charged Cost Model (`F_p + F_r`)

For each solve:
- `fp_ops_inv10 = fp_mul + fp_sqr + 10 * fp_inv`
- `fp_ops_inv30 = fp_mul + fp_sqr + 30 * fp_inv`
- `fr_ops_inv10 = fr_mul + 10 * fr_inv`
- `fr_ops_inv30 = fr_mul + 30 * fr_inv`
- `ops10 = fp_ops_inv10 + fr_ops_inv10 + table_ops`
- `ops30 = fp_ops_inv30 + fr_ops_inv30 + table_ops`
- `wall_ms`: single-thread monotonic elapsed wall time in milliseconds per solve.
- `trials` (IC arms) or `steps` (rho arms).
- `verified`: `1` iff `[x_cand]G == Q` `[pcc:unverified]`.

## 6. Pre-registered Falsifier

The experiment falsifies the null ("constant-factor engineering does not close the asymptotic rho gap") if EITHER:
1. `ic_combined_2core_lp1_m2` beats `rho_bestof2_shared_pm_w16` at `p >= 1048583` (`20..22` bits) in mean total cold `ops10`, `ops30`, or wall `ms/solve`, OR
2. `ic_combined_2core_lp1_m2` achieves OLS scaling slope `< 0.50` against `log_2(r)` in `ops10`, `ops30`, or wall `ms/solve`.
