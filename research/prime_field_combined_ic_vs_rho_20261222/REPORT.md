# COMBINED-2CORE-LP1-BESTOFK-E2E-20261222: End-to-End Prime-Field IC vs DP Pollard Rho

- **Lead:** `LEAD-ICP-prime-ic-constant-engineering`
- **Status:** Measured, Lean-verified, Otto-audited, exploratory (`[pcc:unverified]`, zero `PCC-*` IDs minted)
- **Frozen protocol:** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (Commit `359a906ada`)
- **Implementation:** `native/` (zero-dep `#![forbid(unsafe_code)]` Rust), `lean/CombinedConstantFactor.lean` (zero-dep Lean 4 `v4.34.1`, `0 sorry`) (Commit `f5ce033abd`)
- **Otto audit:** `otto_lab/` — `outcome: supported`, `90.01%` decrease in `mean_ops30` on `p1048583` (`control: 0.00%`), `audit --reverify` exit `0` (`head sha256:013d833387289d60c89a680341168b074fc0f5e7fd31e8a6945c1e9fabc0b556`) `[pcc:unverified]`

## 1. Summary & Falsifier Verdict

Across `4` non-anomalous prime-order curves `p in {65537, 262147, 1048583, 4194319}` (`16..22` bits) and `20` blind targets `[x_secret]G = Q` per curve (`400/400` exact blind recoveries `[pcc:unverified]`), stacking streaming `2`-core `col_G`-pivot extraction (`PR #3251`) with `1LP` (`|L_1| = 4B`, `PR #3273`) produces a genuine, growing constant-factor speedup over full-rank `m = 2` IC baseline: **`6.79x -> 12.32x` fewer trials**, **`6.68x -> 11.76x` fewer charged `ops30`**, and **`6.42x -> 10.53x` lower wall `ms/solve`** `[pcc:unverified]`.

On the rho side, PR `#3290`/`#3293`'s shared-inversion `(P + R, P - R)` cycle-free DP Pollard rho (`W = 16`) beats plain Montgomery-batched DP Pollard rho (`W = 16`) in **`ops30/solve` (`0.631x–0.821x`)** and **wall `ms/solve` (`0.882x–0.996x`)** across all four curves `[pcc:unverified]`.

However, the **gap between the best combined IC (`ic_combined_2core_lp1_m2`) and best rho (`rho_bestof2_shared_pm_w16`) widens monotonically with curve size** `[pcc:unverified]`:
- `ops30` gap (`IC / rho`): **`218.3x` (`16b`) -> `365.3x` (`18b`) -> `384.7x` (`20b`) -> `678.1x` (`22b`)** `[pcc:unverified]`
- Wall `ms/solve` gap (`IC / rho`): **`8.79x` (`16b`) -> `24.61x` (`18b`) -> `62.80x` (`20b`) -> `134.49x` (`22b`)** `[pcc:unverified]`

**Pre-registered falsifier verdict:** **NOT triggered** (`ic_combined_2core_lp1_m2` never beats `rho_bestof2_shared_pm_w16` at `p >= 1048583`, and its OLS scaling slopes are all well above `0.50` `[pcc:unverified]`).

Context note on PR `#3136` (`graeffe_sym_cz`): that `81%–93.5%` reduction applies to polynomial Cantor-Zassenhaus root filtering for `m >= 3` `[pcc:unverified]`; in the `m = 2` canonical point-splitting benchmark here, relation decomposition uses direct canonical `x`-coordinate lookup with Montgomery batch inversion over `F` and `L_1`.

## 2. Per-Curve Head-to-Head Ratios (`20` Blind Targets/Curve)

All values below are exploratory measurements from `results_raw.json` / `summary.json` `[pcc:unverified]`.

| Curve | `p` | `bits(r)` | `B_fb` | `IC` trial ratio (`[pcc:unverified]`) | `IC` `ops30` ratio | `IC` wall ratio | `rho` `ops30` ratio | `rho` wall ratio | Gap `ops30` (`IC/rho`) | Gap wall (`IC/rho`) | `A/A` wall ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p65537` | `65537` | `16` | `40` | `6.79x` | `6.68x` | `6.70x` | `0.701x` | `0.996x` | `218.3x` | `8.79x` | `0.999x` |
| `p262147` | `262147` | `18` | `64` | `6.84x` | `6.68x` | `6.42x` | `0.631x` | `0.882x` | `365.3x` | `24.61x` | `0.907x` |
| `p1048583` | `1048583` | `20` | `102` | `10.35x` | `10.01x` | `8.89x` | `0.821x` | `0.992x` | `384.7x` | `62.80x` | `0.997x` |
| `p4194319` | `4194319` | `22` | `161` | `12.32x` | `11.76x` | `10.53x` | `0.748x` | `0.967x` | `678.1x` | `134.49x` | `0.997x` |

## 3. OLS Log-Log Scaling Slopes vs `log_2(r)` (`95%` Bootstrap CI, `2000` Resamples)

All slopes and intervals are exploratory `[pcc:unverified]`.

| Solver | `ops10` slope `[95% CI]` | `ops30` slope `[95% CI]` | Wall `ms` slope `[95% CI]` |
|---|---:|---:|---:|
| `ic_baseline_fullrank_m2` | `0.948 [0.916, 0.979]` | `0.901 [0.868, 0.932]` | `0.952 [0.920, 0.984]` |
| `ic_combined_2core_lp1_m2` | `0.801 [0.757, 0.838]` | `0.749 [0.706, 0.787]` | `0.831 [0.786, 0.869]` |
| `rho_plain_dp_w16` | `0.468 [0.416, 0.519]` | `0.467 [0.415, 0.518]` | `0.171 [0.163, 0.180]` |
| `rho_bestof2_shared_pm_w16` | `0.502 [0.438, 0.571]` | `0.500 [0.437, 0.568]` | `0.174 [0.166, 0.181]` |

The rho wall-clock slope (`0.171–0.174` `[pcc:unverified]`) reflects fixed `W = 16` walker initialization overhead at `16..22`-bit toy scales, whereas the counted operation slopes (`0.467–0.502` `[pcc:unverified]`) match the expected `0.50` Pollard-rho scaling exponent.

## 4. Controls & Verification

- **Exact blind recovery:** `400/400` (`100%`) verified `[x_cand]G == Q` across all 4 solvers and the A/A control `[pcc:unverified]`.
- **A/A replicate control:** `rho_plain_dp_w16_aa` matches `rho_plain_dp_w16` identically on every `trials_or_steps`, `ops10`, and `ops30` count (`aa_exact_match: true`, wall ratio `0.907x–0.999x` `[pcc:unverified]`).
- **Rust tests & lints:** `cargo test --release` (`3/3` pass) and `cargo clippy --all-targets -- -D warnings` (`0` warnings) `[pcc:unverified]`.
- **Lean 4 proof:** `lean/CombinedConstantFactor.lean` builds cleanly under `leanprover/lean4:v4.34.1` with `0 sorry`, proving `compose_three_speedups`, `constant_speedup_preserves_dominance`, `threshold_obstruction`, and `competing_speedups_ratio`.
- **Artifacts:** `REPORT.svg` (`6452 B`), `REPORT.pdf` (`2283 B`, both well under `64 KiB`).
