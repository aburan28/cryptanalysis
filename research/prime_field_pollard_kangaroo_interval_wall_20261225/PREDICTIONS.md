# Preregistered Predictions: `PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Short-Interval `W = N^{1/2}` & `W = N^{3/4}` Recovery, `24` Curves `12b..22b`)

- **P1.1 (100% exact verification):** All `672/672` (`100.0%`) Panel 1 solves (`96` per solver at `W = N^{1/2}`, `96` per solver at `W = N^{3/4}`, and `96` cold `W = 16` `<-1>`-Pollard rho) satisfy exact `[k_rec]G == Q` [pcc:unverified].
- **P1.2 (Live sub-rho OLS slopes):** Across `12b..22b`, OLS log-log slopes of `group_ops` vs `N` land in `[0.20, 0.30]` (target `~ 0.25`) for all three Kangaroos at `W = N^{1/2}`, in `[0.33, 0.42]` (target `~ 0.375`) at `W = N^{3/4}`, and in `[0.45, 0.55]` (target `~ 0.50`) for cold `W = 16` `<-1>`-Pollard rho [pcc:unverified].
- **P1.3 (Dramatic short-interval speedup at `20b..22b`):** At `20b..22b`, `W = N^{1/2}` `gpr_neg_kangaroo` strictly beats cold `W = 16` `<-1>`-Pollard rho by `>= 10x` (expected `~ 15x..40x+`) [pcc:unverified].

## Panel 2 — Positive Control B (Exact Constant-Factor Hierarchy on `W = N`, `24` Curves `12b..16b`, `192` Solves/Alg)

- **P2.1 (Exact strict ordering):** All `768/768` (`100.0%`) solves verify `[k_rec]G == Q`, and the empirical constant `C = E[group_ops] / sqrt(N)` satisfies the strict chain `C(pollard_rho_w16_neg) < C(gpr_neg_kangaroo) < C(gaudry_schost_4_kangaroo) < C(standard_2_kangaroo)` [pcc:unverified].
- **P2.2 (Quantitative constant bands):**
  - `standard_2_kangaroo`: `C in [1.95, 2.25]` (target `~ 2.00..2.20`) [pcc:unverified],
  - `gaudry_schost_4_kangaroo`: `C in [1.60, 1.90]` (target `~ 1.65..1.85`) [pcc:unverified],
  - `gpr_neg_kangaroo`: `C in [1.30, 1.60]` (target `~ 1.35..1.55`) [pcc:unverified],
  - `pollard_rho_w16_neg`: `C in [0.85, 1.08]` (target `~ 0.89..1.05`) [pcc:unverified].

## Panel 3 — Core Cold Full-Range `W = N` Obstruction (Split-Interval `sqrt(M)` Penalty & Zero Localization)

- **P3.1 (Exact `sqrt(M)` split-interval penalty):** Across `20` curves (`12b..16b`, `320/320` verified `[k_rec]G == Q`), total work grows with bucket count `M in {1, 4, 16, 64}` at OLS slope in `log_2(M)` inside `[0.42, 0.58]` (target `~ +0.50`), with `M = 64` strictly **`>= 5.5x` worse** (target `~ 6x..8x`) than `M = 1` [pcc:unverified].
- **P3.2 (Zero cold interval localization):** Across `28,000` cold targets on `28` curves (`12b..18b`), all four coordinate-only observables (`x(Q)/p`, `y(Q)/p`, `Legendre(x(Q)/p)`, `x([2]Q)/p`) yield half-interval **`AUC in [0.493, 0.507]`** and quartile/octant Miller–Madow bias-corrected **`MI_bc <= 0.0002` bits**, preserving full interval entropy `H(k | obs) / log_2(N) >= 0.999` [pcc:unverified].

## Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves `12b..18b`)

- **P4.1 (100% E2E verification):** All `504/504` (`100.0%`) E2E solves satisfy exact `[k_rec]G == Q` [pcc:unverified].
- **P4.2 (Cold full-range dominance of `<-1>`-Pollard rho):** On cold full-range `[0, N)`, `pollard_rho_w16_neg` (`OLS ~ 0.50`) achieves the lowest mean `ops / sqrt(N)` across all cold solvers, strictly beating `gpr_neg_kangaroo_full`, `gaudry_schost_4k_full`, `standard_2k_full`, and `split_16bucket_kangaroo` (`~ 4x` worse than `1`-bucket Kangaroo and `~ 8x` worse than `<-1>`-rho), while `planted_sqrt_n_gpr_kangaroo` achieves `OLS ~ 0.25 << 0.50` [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 formalization):** `lean/PollardKangarooIntervalWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
