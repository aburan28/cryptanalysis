# Preregistered Predictions: `PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225`

Frozen in Commit 1 prior to executing any experiment or observing any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A: Live Multi-Target Oorschot–Wiener / Kuhn–Struik Batch Pollard Rho

- **P1.1 (Exact `100.0%` recovery):** Across all `24` prime-order `E(F_p)` curves (`12..18b`) and `T in {1, 4, 16, 64}` (`2,040` target solves total), `100.0%` of recovered discrete logarithms satisfy `[k_i]G == Q_i` [pcc:unverified].
- **P1.2 (Kuhn–Struik `sqrt(T * N)` total-work scaling):** Pooled OLS slope of `log2(W_tot)` vs `log2(T)` lies in `[0.42, 0.58]` (`~ +0.50`) and pooled OLS slope of `log2(W_tot)` vs `log2(N)` lies in `[0.44, 0.56]` (`~ +0.50`) [pcc:unverified].
- **P1.3 (`sqrt(T)` per-target amortized speedup):** Amortized work `W_tot(T) / T` scales with OLS slope in `log2(T)` within `[-0.58, -0.42]` (`~ -0.50`), delivering `~ 2x` (`[1.5, 2.5]x`) speedup at `T = 4`, `~ 4x` (`[3.0, 5.0]x`) at `T = 16`, and **`~ 6..8x` (`[5.5, 9.5]x`) speedup at `T = 64`** relative to `T = 1` [pcc:unverified].
- **P1.4 (First-target scaling):** Parallel per-walker rounds to first target `R_first(T)` decreases monotonically with `T` (at least as fast as `O(sqrt(N / T))`), while total work to first target `W_first_tot(T)` obeys the cold `Omega(sqrt(N))` floor [pcc:unverified].

## Panel 2 — Positive Control B: Live Batch BSGS (`B = ceil(sqrt(T * N))`)

- **P2.1 (Exact `100.0%` recovery and `2 * sqrt(T * N)` ceiling):** Across `16` prime-order curves (`12..18b`) and `T in {1, 4, 16, 64}` (`1,360` target solves), `100.0%` satisfy `[k_i]G == Q_i` and every cell satisfies `W_tot(T) <= 2.05 * sqrt(T * N)` (`<= 2 * sqrt(T * N) + 4`) [pcc:unverified].
- **P2.2 (Exact `sqrt(T * N)` OLS scaling):** Fitted OLS slope of `log2(W_tot)` vs `log2(T)` lies in `[0.47, 0.53]` (`~ +0.50`) and vs `log2(N)` lies in `[0.47, 0.53]` (`~ +0.50`), confirming the universal `sqrt(T * N)` law across both `O(1)`-RAM rho and `O(sqrt(T * N))`-RAM BSGS [pcc:unverified].

## Panel 3A — Exact Refutation of the Self-Shifted Single-Target Fallacy `Q_i = Q + [r_i]G`

- **P3A.1 (`100.0%` recovery):** Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` targets/curve = `112` targets per `T`, `560` total solves), `100.0%` verify `[k_rec]G == Q` [pcc:unverified].
- **P3A.2 (Strict invariance for `T <= sqrt(N)`):** For every `T <= sqrt(N)` (all `T in {4, 16}` across `12..18b`, and `T = 64` on `14..18b`), total group work `W_tot(T)` stays strictly invariant at `Theta(sqrt(N))` with **`|Welch Z| < 2.0`** relative to `T = 1` and `OLS` slope in `log2(N)` within `[0.44, 0.56]` (`~ 0.50`), yielding `0` speedup [pcc:unverified].
- **P3A.3 (Strict degradation for `T > sqrt(N)`):** Once `T > sqrt(N)` (specifically `T = 256` on `12b` where `sqrt(N) ~ 64` and `14b` where `sqrt(N) ~ 128`), `W_tot(T) >= T - 1 >> sqrt(N)` strictly increases (`> 2.5x` slower than `T = 1` at `12b`, `Welch Z > +10`) [pcc:unverified].

## Panel 3B — Cold `E(F_p)` Multi-Target Pairwise Difference & Cross-Target Leakage Wall

- **P3B.1 (Zero cold cross-target leakage):** Across `28` cold prime-order curves (`12..18b`, `T = 64` targets/curve = `1,792` targets, `56,448` pairs, `168` curve-channel tests), **`0/28` cold curves leak**, with `mean AUC in [0.495, 0.505]`, `mean MI_bc <= 0.002` bits (`~ 0.000` bits), and `max |Z| < 3.5` (Bonferroni leak threshold `4.0`) [pcc:unverified].
- **P3B.2 (Positive control fires cleanly):** The additive-group pairwise difference control achieves `mean AUC >= 0.99`, `MI_bc >= 0.90` bits, and `|Z| > 30` across all `28` curves [pcc:unverified].

## Panel 4 — E2E Head-to-Head Benchmarks

- **P4.1 (Three-way head-to-head separation):** Single-target `W = 16` `O(1)`-RAM negation Pollard rho achieves `112/112` verified solves with `OLS in [0.44, 0.56]`; genuine `T = 64` multi-target Oorschot–Wiener achieves `~ 6..8x` amortized speedup while remaining at `OLS in [0.44, 0.56]` in `log2(N)`; self-shifted single-target rho achieves `~ 1.0x` (`0` speedup, `|Welch Z| < 2.0` for `T <= sqrt(N)`) and degrades sharply at `T = 256` on `12b` [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 certification):** `lean/MultiTargetBatchEcdlpKuhnStruikWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 150` public constructive theorems**, `0 sorry`, no custom `axiom`, no `native_decide`, and standard axioms `[propext, Quot.sound]` only, certifying `self_shifted_total_work_sqrt_wall`, `kuhn_struik_batch_total_work`, the `1`-of-`T` security floor, and concrete `secp256k1` (`2^{128}`, `2^{112}`, `2^{144}`) bounds [pcc:unverified].
