# Preregistered Predictions: `PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Live Cheon `d | (N - 1)` on `24` Curves, `14b..24b`)

- **P1.1 (Exact recovery & `O(N^{1/4})` sub-rho slope):** Exact Cheon `d | (N - 1)` given `(G, Q, [k^d]G)` achieves `24/24` (`100.0%`) verified `[k_rec]G == Q` recovery with `cheon_steps` log-log OLS slope in `[0.20, 0.30]` (`<< 0.50`), beating matched `W = 16` `<-1>`-Pollard rho (`OLS in [0.43, 0.57]`) on `24/24` curves and by `10x..100x+` at `20b..24b` [pcc:unverified].
- **P1.2 (Full EC-op accounting):** Even when every EC point addition and doubling (including fixed-base comb precomputation) is charged, `cheon_ec_ops` beats `W = 16` `<-1>`-Floyd Pollard rho at `20b..24b` with sub-rho slope `< 0.38` [pcc:unverified].

## Panel 2 — Positive Control B (`d`-Sweep Tradeoff & `d | (N + 1)` Extension)

- **P2.1 (U-shaped `d`-sweep curve):** Across `12` smooth-`(N - 1)` curves (`16b..20b`, `72` runs across `6` divisor targets `{1, N^{1/6}, N^{1/3}, N^{1/2}, N^{2/3}, N - 1}`), Cheon achieves `72/72` (`100.0%`) exact `[k_rec]G == Q` recovery, `T(d)` minimizes strictly at `d ~ N^{1/2}` on `12/12` curves, and `T(d)` rises symmetrically back to `O(sqrt(N))` at `d = 1` and `d = N - 1` [pcc:unverified].
- **P2.2 (`d | (N + 1)` torus extension on safe-order curves):** Across `12` safe-order curves (`14b..18b`, `(N - 1)/2` prime yet smooth `N + 1` with even `d ~ sqrt(N)`), Cheon's `T_2(F_N)` norm-1 torus algorithm recovers exact `k` (`12/12` = `100.0%` verified `[k_rec]G == Q`) from `(G, [k]G, ..., [k^d]G)` with BSGS search cost `O(sqrt(N/d) + sqrt(d))` [pcc:unverified].

## Panel 3 — Core Cold Cohort Comparison (`28` Cohort U vs `28` Cohort S, `12b..18b`)

- **P3.1 (Zero cold multiplicative-index leakage):** Across `28,000` cold targets on Cohort U, all `12` `(observable, label)` pairs linking `(x(Q), y(Q), Legendre(x(Q)/p), x([2]Q))` to `(u mod d, u mod ((N-1)/d), k^{(N-1)/d} mod N)` stay in `AUC in [0.493, 0.507]` and `MI_bc <= 0.0002` bits [pcc:unverified].
- **P3.2 (Zero coordinate-only `[k^2]G` / `[k^d]G` synthesis):** Degree `<= 3` `F_p`-polynomial coordinate interpolation probes achieve `<= 0.0005` (`~ 1/p`) exact hit rate across `5,600` held-out cold targets for both `x([k^2]G)` and `x([k^d]G)`, whereas the algebraic doubling positive control `x([2]Q)` achieves `5,600/5,600` (`100.0%`) [pcc:unverified].

## Panel 4 — End-to-End Live Benchmarks (`28` Cohort U + `28` Cohort S, `12b..18b`)

- **P4.1 (Auxiliary `[k^d]G` breaks Cohort U, blocked by Cohort S):** `cheon_aux_kd_cohort_u` achieves `28/28` verified solves at OLS slope in `[0.20, 0.30]`, beating cold rho on `28/28` curves; `cheon_aux_kd_cohort_s` (`N = 2q + 1`, `d = 2`) achieves `28/28` verified solves at OLS slope in `[0.43, 0.57]`, proving safe-order blocks Cheon even with auxiliary `[k^2]G` [pcc:unverified].
- **P4.2 (Cold smooth-`(N - 1)` invariance):** `cold_rho_w16_cohort_u` (`112/112` verified) and `cold_rho_w16_cohort_s` (`112/112` verified) are statistically indistinguishable (`OLS` both `~ 0.50`, normalized `S` ratio in `[0.85, 1.15]`, `|Welch Z| < 2.0`), confirming ultra-smooth `N - 1` yields zero cold ECDLP advantage [pcc:unverified].
- **P4.3 (Cold emulation strictly slower):** `cold_emulated_cheon_via_rho` (`28/28` verified) is strictly `> 1.0x` slower than cold `W = 16` Pollard rho on `28/28` curves [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 certification):** `lean/CheonSdhAuxPowerWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
