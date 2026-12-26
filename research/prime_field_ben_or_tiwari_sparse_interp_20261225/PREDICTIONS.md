# Preregistered Predictions: `PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225`

Frozen in Commit 1 prior to running any experiment or generating empirical outputs. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Exact Ben-Or–Tiwari / Prony Sparse Interpolation)

- **P1.1 (Exact 100% sparse recovery):** Across all `24` smooth-`(p - 1)` primes (`12b..20b`) and `4` sparsities `t in {4, 8, 12, 16}` (`96` high-degree polynomials with exponents in `[0, p - 2]`), exact Ben-Or–Tiwari / Prony recovers `96/96` (`100.0%`) exact exponent sets and exact coefficient vectors in `2t` black-box queries [pcc:unverified].
- **P1.2 (Sub-`0.15` polynomial scaling & `50x..10,000x+` query speedup):** Fixed-`t` OLS scaling slopes of `log_2(fmul)` vs `log_2(p)` across `12b..20b` satisfy `OLS < 0.15 << 0.50`, and query count `2t` beats dense `O(p)` interpolation by `>= 50x` (minimum at `12b, t = 16`) up to `> 10,000x` (at `20b, t = 4`) [pcc:unverified].

## Panel 2 — Positive Control B (Exact Hankel-Rank Sparsity Detection)

- **P2.1 (Exact `m = 20` Hankel rank calibration):** Across all `24` smooth-`(p - 1)` primes (`12b..20b`), exact `F_p` Hankel rank satisfies `rank(H_20) == 1` for `F_p^+` additive `t = 1` (`24/24`), `rank(H_20) == 4` for `t = 4` (`24/24`), `rank(H_20) == 8` for `t = 8` (`24/24`), and full rank `rank(H_20) == 20` for dense random degree-`(p - 2)` polynomials (`24/24`) [pcc:unverified].
- **P2.2 (`2`-query `F_p^+` global DLP solve):** Exact `t = 1` Prony solves `24/24` `F_p^+` additive groups globally in `2` queries, verifying `240/240` held-out additive DLP challenges [pcc:unverified].

## Panel 3 — Core Cold Prime-Field `E(F_p)` Exact Monomial-Sparsity & Hankel-Rank Audit

- **P3.1 (Maximal monomial density across standard and shifted bases):** Across all `16` prime-order `E(F_p)` curves (`p in [257, 1031]`), exact interpolation `P_{DLP}(x)` on all `M = (N - 1)/2` curve abscissas (`16` standard + `64` shifted `(x - c)` polynomials) achieves `100.0%` (`64/64` shifted, `16/16` standard) maximal monomial density `||P_{DLP}||_0 / M in [0.97, 1.00]`, matching random density `1 - 1/p` with `0` sparse collapses and OLS slope of `log_2(||P_{DLP}||_0)` vs `log_2(N)` in `[0.95, 1.05]` [pcc:unverified].
- **P3.2 (Full Hankel rank on `28` cold curves `12b..18b`):** Across all `28` cold prime-order curves and `m in {16, 32, 48}` (`84` `(curve, m)` pairs), exact Hankel rank achieves `84/84` (`100.0%`) full rank `rank(H_m) == m` over both `F_p` and `F_N` (`0` rank drops, `0` sparse locators) [pcc:unverified].
- **P3.3 (Zero cold Ben-Or–Tiwari generalization & leakage):** Across `28` cold curves x `500` held-out targets (`14,000` held-out cold targets), Ben-Or–Tiwari yields `0/28` cold curve recoveries, `AUC in [0.493, 0.507]`, and Miller–Madow `MI_bc <= 0.0002` bits against `dlog_G(Q)` (`MSB`, `LSB`, `dlog mod 3`) [pcc:unverified].

## Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + `24` Sparse Controls)

- **P4.1 (Positive controls beat `0.50`):** `ben_or_tiwari_sparse_poly_control` (`96/96`) and `fp_additive_t1_prony_control` (`24/24`) both achieve `100.0%` exact recovery with `OLS < 0.15 << 0.50` [pcc:unverified].
- **P4.2 (`cold_ec_pollard_rho_w16_neg` wins all cold EC arms):** Verifies `112/112` solves (`[k_rec]G == Q`), `OLS ~ 0.50` (`in [0.42, 0.58]`), `O(1)` RAM, beating both cold EC Prony arms on `28/28` curves [pcc:unverified].
- **P4.3 (Cold Ben-Or–Tiwari probe fails `0/28` and dense Prony floor scales as `Omega(N^2)`):** `cold_ec_ben_or_tiwari_probe` achieves `0/28` curve recoveries (`0/112` targets), while `cold_ec_dense_prony_floor` at observed `t ~ M = (N - 1)/2` scales with `OLS ~ 2.00` (`in [1.95, 2.05]`), losing `28/28` curves to `cold_ec_pollard_rho_w16_neg` by `> 10^6x` at `18b` [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 formalization):** `lean/BenOrTiwariSparseInterpEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
