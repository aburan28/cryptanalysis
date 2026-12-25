# Pre-Registered Predictions: RHO-BESTOF-K-INDEGREE-20261222

> Written and frozen before any implementation or benchmark run. All numbers are analytical expectations prior to measurement `[pcc:unverified]`.

## Analytical Op-Cost Model (per walk step, steady state)

For a batch of `W` walks sharing one Montgomery batch inversion of `m = W * d` denominators (`d` denominators per walk):

| Walk | `k` | `S_theory(k)` | Non-inv step ops | `d` | Total ops/step (`W = 1`, `I = 10`) | Total ops/step (`W = 256`, `I = 10`) | Total ops/step (`W = 1`, `I = 30`) | Total ops/step (`W = 256`, `I = 30`) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `plain_dp_rho` | `1` | `1.0000x` | `2M + 1S` | `1` | `13.0` | `6.04` | `33.0` | `6.12` |
| `best_of_2_shared_pm` | `2` | `1.1547x` | `3M + 2S` | `1` | `15.0` | `8.04` | `35.0` | `8.12` |
| `best_of_3_rho` | `3` | `1.3416x` | `4M + 3S` | `3` | `23.0` | `16.01` | `43.0` | `16.04` |
| `best_of_4_rho` | `4` | `1.5119x` | `5M + 4S` | `2` | `22.0` | `15.02` | `42.0` | `15.06` |

## Specific Predictions

- **P1 (Collision-step speedup):** Across all 3 curves and large `W`, empirical `mean_steps(plain) / mean_steps(k)` tracks `sqrt(k^2 / (2k - 1))` `[pcc:unverified]`:
  - `best_of_2_shared_pm`: `~1.15x` (within `[1.02, 1.28]` given `n_solves = 40` sampling variance of `~10%` on rho steps).
  - `best_of_3_rho`: `~1.34x`.
  - `best_of_4_rho`: `~1.51x`.
- **P2 (Primary falsifier at `W in {16, 32, 64, 256}`, `inv_weight = 10`):**
  - Predicted **FALSIFIED** (`cost_ratio_w10 > 0.97x`). Because Montgomery batch inversion reduces the amortized inversion cost to `3M + I/W`, adding the second candidate costs `+1M + 1S = +2` ops on top of `~6` ops/step (`+33%`), exceeding the `13.4%` step reduction (`1 - 1/1.1547`).
  - Predicted `cost_ratio_w10(k=2, W=256) ≈ 8.04 / (6.04 * 1.1547) ≈ 1.15x` (`+15%` **slower**).
- **P3 (Break-even batch size `W*`):** `[pcc:unverified]`
  - Under `inv_weight = 10`: `best_of_2_shared_pm` breaks even at `W = 1` (`15 / (13 * 1.1547) ≈ 0.999x`), and loses at all `W >= 4` `[pcc:unverified]`.
  - Under `inv_weight = 30`: `best_of_2_shared_pm` wins at `W = 1` (`35 / (33 * 1.1547) ≈ 0.918x`) and small `W` (`W* ≈ 4`), then loses at `W >= 8..16` once batch inversion amortizes `I = 30` down to `< 4` ops/step.
- **P4 (`k = 3` and `k = 4`):** Both are strictly more expensive per solve than `plain_dp_rho` at all batched `W >= 4` because extra denominators add `3M` batch-inversion overhead plus `1M + 1S` candidate evaluation each.
- **P5 (Correctness & A/A control):** `100%` (`3360/3360`) blind scalar recovery with `0` fruitless cycles and A/A replicate ratio within `[0.97, 1.03]`.
