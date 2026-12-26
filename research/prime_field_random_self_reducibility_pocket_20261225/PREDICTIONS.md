# Pre-Registered Predictions (`PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225`)

All expected ranges and falsification thresholds below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A1 — Fixed-Density `RSR` `1/delta` Geometric Scaling):** Across `24` prime-order curves (`12b..22b`) and `delta in {1/4, 1/8, 1/16, 1/32}` (`3,840` worst-case solves with `k` placed strictly outside the pocket), `100.0%` (`3,840/3,840`) verify `[k_rec]G == Q`, pooled `obs / (1/delta)` lies in `[0.90, 1.10]` for every `delta`, and the OLS log-log slope of mean trials vs `1/delta` lies in `[0.94, 1.06]` (`~ +1.00`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed verification, `obs / (1/delta)` outside `[0.85, 1.15]`, or slope outside `[0.90, 1.10]` `[pcc:unverified]`.

- **P2 (Positive Control A2 — Planted `delta = N^{-1/4}` `O(1)`-Pocket Live Sub-Rho):** Across all `24` prime-order curves (`12b..22b`), `RSR` amplification of the planted `delta = N^{-1/4}` `O(1)`-pocket oracle achieves `100.0%` (`24/24` curves, `96/96` solves) exact worst-case recovery at live sub-rho OLS slope in `[0.18, 0.32]` (`~ 0.25 << 0.50` in trials, and `< 0.35 << 0.50` in `fmul_eq`), beating matched `W = 16` `<-1>`-Pollard rho (`96/96` verified, slope `[0.45, 0.55]`) by `10x..100x+` in both trials/steps and `fmul_eq` at `20b..22b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed recovery, trials slope `>= 0.35`, or speedup `< 10x` at `20b..22b` `[pcc:unverified]`.

- **P3 (Positive Control B — Composite Subgroup Non-Transitivity vs Prime-Order Uniformity):** On `20` composite-order curves (`#E = d * r`, `12b..16b`), invertible scalar multiplication `[a]Q` preserves `ord(Q)` on `2,000/2,000` trials and produces exact `0/2,000` crossings into `E[d]` (while `d`-torsion points stay `2,000/2,000` trapped in `E[d]`). Conversely, on `20` prime-order curves (`7b..9b`), `Q' = [a]Q + [b]G` passes exact chi-squared uniformity on `20/20` curves with mean `chi^2 / df` in `[0.90, 1.10]` (`[pcc:unverified]`).

- **P4 (Panel 3A — Short-Interval Rerandomization Kangaroo Penalty `O(sqrt(N / delta))`):** Across `20` cold prime-order curves (`12b..16b`) and `delta in {1, 1/4, 1/16, 1/64}` (`320/320` verified `[k_rec]G == Q`), `T_eff(delta)` strictly increases as `delta` shrinks, with OLS log-log slope vs `1/delta` in `[0.42, 0.58]` (`~ +0.50`) and `delta = 1/64` requiring `5x..12x` (`~8x`) more steps and `fmul_eq` than `delta = 1` (`[pcc:unverified]`).
  - *Falsification / positive lead:* If shrinking `delta` reduced `T_eff` or yielded OLS slope `< 0.30` in `1/delta` `[pcc:unverified]`.

- **P5 (Panel 3B — Zero Leakage Inside Cold Coordinate-Defined Pockets):** Across `28` cold prime-order curves (`12b..18b`) and `28,000` pocket-conditioned points (`small_x`, `smooth_x`, `low_hw` at `delta in {1/4, 1/8, 1/16}`), empirical hit rates match exact density (`obs / delta in [0.95, 1.05]`), all scalar-feature ROC-AUCs (`MSB`, `LSB`, `k' mod 3`, `k' < N/2`) lie in `[0.493, 0.507]`, Miller–Madow bias-corrected `MI_bc <= 0.0002` bits, and the pooled Kolmogorov–Smirnov test on `k'/N` passes uniformity (`p > 0.05`) (`[pcc:unverified]`).
  - *Falsification / positive lead:* Any coordinate pocket exhibiting `|AUC - 0.50| > 0.015` or `MI_bc > 0.002` bits consistently across curves `[pcc:unverified]`.

- **P6 (Panel 4 — End-to-End Cold Prime-Field Benchmarks `12b..18b`):** Across all `28` curves (`100%` verified `[k_rec]G == Q`):
  1. `rsr_planted_o1_pocket_control` (`28/28`) achieves live sub-rho OLS slope `~ 0.25 << 0.50` (`[0.15, 0.35]`),
  2. `pollard_rho_w16_neg` (`112/112`) achieves OLS slope in `[0.44, 0.56]` with `O(1)` RAM and beats both cold `RSR` pocket arms on `28/28` curves in `fmul_eq` (and `>= 26/28` in wall time),
  3. `rsr_small_x_pocket_then_rho` (`112/112`) exhibits OLS slope in `[0.44, 0.56]`, `walk_ratio` in `[0.90, 1.10]` (zero walk speedup), and strict `> 1.0x` total `fmul_eq` overhead from pre-filtering,
  4. `rsr_short_interval_kangaroo_d16` (`28/28`) exhibits OLS slope in `[0.44, 0.58]` and costs `4x..10x` (`~4x..8x`) more `fmul_eq` than `pollard_rho_w16_neg` (`[pcc:unverified]`).

- **P7 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):** `lean/RandomSelfReducibilityPocketWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, zero custom axioms, and zero `native_decide`, certifying `RSR` affine bijectivity & worst-case-to-uniform invariance, prime transitivity vs composite subgroup obstruction, Kangaroo penalty, coordinate pre-filter wall, and `RSR` sub-rho equivalence (`[pcc:unverified]`).
