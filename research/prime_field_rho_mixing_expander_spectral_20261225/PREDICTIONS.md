# Preregistered Predictions: Prime-Field Pollard-Rho Mixing & Cayley Expander Spectral Wall (`PRIME-POLLARD-RHO-MIXING-EXPANDER-SPECTRAL-WALL-20261225`)

Frozen in Commit 1 before any solver or Lean 4 code is written or executed. All numerical predictions carry `[pcc:unverified]`.

## Predictions

- **P1 (Panel 1 — Exact Parseval Conservation, Welch–Alon–Boppana Floor, & Rapid Mixing `r = 3 -> 20 -> 64`):**
  Across all `16` prime orders (`9b..12b`, `N in [503, 4099]`) and all `7` walk sizes `r in {3, 4, 8, 16, 20, 32, 64}` (`112` cells):
  - `112/112` (`100.0%`) satisfy exact Parseval conservation `|sum_{m=0}^{N-1} |lambda_m|^2 - N/r| < 1e-9`;
  - `112/112` (`0` violations) satisfy the exact Welch / Alon–Boppana lower bound `max_{m >= 1} |lambda_m| >= sqrt((N - r) / (r * (N - 1)))`;
  - Mean spectral gap `gamma(r) = 1 - lambda_2` rises steeply and monotonically from `r = 3` (`< 0.05`) through `r = 20` (`~0.35..0.50`) to `r = 64` (`>= 0.60`);
  - Mean exact TV mixing time `t_mix(1/4)` drops by `>= 10x` (`10x..100x+`) from `r = 3` to `r = 20`, confirming Kim–Montenegro–Peres–Tetali rapid mixing (`t_mix(1/4) << sqrt(N)` once `r >= 16`) (`confidence: 0.98`) `[pcc:unverified]`.

- **P2 (Panel 2 — Live Constant-Factor Engineering Hierarchy on `24` Curves `12b..16b`):**
  Across `24` prime-order curves (`12` seeds/curve -> `288` solves per algorithm, `1,728/1,728` verified `[k_rec]G == Q`):
  - `C_walk = E[L_coll] / sqrt(N)` drops from `~1.50..1.70` (`classic_3branch_floyd`) to `~1.253` (`teske_r20_*`, bracketing `sqrt(pi/2)`) and `~0.886` (`teske_r20_neg_dp`, bracketing `sqrt(pi/4)`);
  - `C_total = E[total_ops] / sqrt(N)` decreases strictly monotonically across all `6` rungs:
    `classic_3branch_floyd (~3.8..4.5)` > `teske_r20_floyd (~3.0..3.4)` > `teske_r20_brent (~1.95..2.25)` > `teske_r20_nivasch (~1.55..1.80)` > `teske_r20_dp (~1.30..1.45)` > `teske_r20_neg_dp (~0.92..1.08)`;
  - Total constant-factor speedup `classic_3branch_floyd / teske_r20_neg_dp` lands in `[3.5x, 5.0x]` (`confidence: 0.94`) `[pcc:unverified]`.

- **P3 (Panel 3 — Core Cold Prime-Field Birthday Saturation Wall at `sqrt(pi/4) = 0.8862`):**
  Across `28` cold prime-order curves (`12b..18b`, `8` seeds/curve -> `224` solves/config, `1,120/1,120` verified `[k_rec]G == Q`):
  - All `5` walk variants (`teske_r20_neg_dp`, `teske_r64_neg_dp`, `teske_r256_neg_dp`, `ramanujan_opt_r16_neg_dp`, `nonbacktrack_r20_neg_dp`) saturate rigidly inside `C_walk in [0.82, 0.96]` (mean `~0.89`);
  - Every upgraded variant has `|Welch Z| < 2.0` vs `teske_r20_neg_dp` on `C_walk`, with `0` sub-`sqrt(pi/4)` breakthroughs;
  - Every variant locks onto an OLS log-log scaling exponent `alpha in [0.45, 0.55]` (`~0.50`) (`confidence: 0.95`) `[pcc:unverified]`.

- **P4 (Panel 4 — End-to-End Live Benchmarks & Universal `0.50` Scaling Law):**
  Across `28` cold prime-order curves (`12b..18b`, `8` seeds/curve -> `1,344/1,344` verified solves across `6` algorithms, plus `32/32` bit-exact A/A replays):
  - All `6` algorithms lock onto OLS log-log scaling exponents in `[0.45, 0.55]` with bootstrap 95% CIs bracketing `0.50`;
  - `teske_r20_neg_dp` achieves the Pareto optimum across `(C_total, wall_time, RAM)`, with neither `teske_r256_neg_dp` nor `ramanujan_opt_r16_neg_dp` breaking its `C_total` or wall-time frontier (`confidence: 0.95`) `[pcc:unverified]`.

- **P5 (Panel 5 — Core Lean 4 Formalization):**
  `lean/PollardRhoMixingExpanderWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies in `< 15 s`, providing `>= 105` public constructive theorems, `0 sorry`, and standard axioms only (`confidence: 0.99`) `[pcc:unverified]`.
