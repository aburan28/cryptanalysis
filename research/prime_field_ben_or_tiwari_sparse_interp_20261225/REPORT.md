# Wave 90A Report: Prime-Field `E(F_p)` Ben-Or–Tiwari / Prony Sparse Polynomial Interpolation vs Maximal Monomial Density (`||P_{DLP}||_0 ~ p`) Wall (`PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225`)

- **Study ID:** `PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225` (`EXP-PNPS-001`)
- **Bench Record:** `20261226T1140Z-prime-ben-or-tiwari-sparse-interp` (`commit_dirty: false`, `wall_s: 1.796 s`, `commit: c3bf9ae8e0`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-ben-or-tiwari-sparse-interp/results.json` (`10,120 B`, SHA-256 `fa65c71065e5bb1b2c4cdc71c8ad6b515d4b175bb4426a85f75f71a448a4a4d4`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/BenOrTiwariSparseInterpEcWall.lean` (`leanprover/lean4:v4.34.1`, `133` public theorems, `0 sorry`, standard axioms only, `lake build` `4.143 s`) [pcc:unverified]
- **Verdict:** **CLOSED OBSTRUCTION** on cold prime-order `E(F_p)` ECDLP — exact Ben-Or–Tiwari / Prony sparse interpolation recovers `t`-sparse degree-`p - 2` polynomials in `2t` queries and `O(t^2 log p)` time (`OLS = 0.1470 << 0.50`, up to `125,352.5x` query speedup), yet prime-field `E(F_p)` discrete-log interpolation polynomials `P_{DLP}(x)` saturate maximal monomial density (`98.91%..100.00%`, matching `1 - 1/p` across standard and all `64/64` shifted `(x - c)` bases) and full Hankel rank (`84/84` over `F_p` and `F_N`), forcing Prony to `Omega(N)` queries and `Omega(N^2)` operations (`1,402,397.4x` slower than `W = 16` Pollard rho at `18b`) [pcc:unverified].

---

## Executive Summary

1. **Panel 1 — Positive Control A (Exact Zero-Dep Ben-Or–Tiwari / Prony Sparse Interpolation over `F_p`):**
   - Across `24` smooth-`(p - 1)` primes (`12b..20b`, `31`-smooth `p - 1`) and `4` sparsities `t in {4, 8, 12, 16}` (`96` high-degree polynomials with exponents up to `p - 2`), exact Berlekamp–Massey + Cantor–Zassenhaus root extraction + Pohlig–Hellman exponent recovery + `O(t^2)` Zippel/Lagrange transposed Vandermonde solve recovers **`96/96` (`100.0%`)** exact exponent sets and exact coefficient vectors in `2t` black-box queries (`96/96` extra evaluation checks) [pcc:unverified].
   - Fixed-`t` OLS scaling slopes of `log_2(fmul)` vs `log_2(p)` average **`0.1470 < 0.15 << 0.50`**, while query count `2t` beats dense `O(p)` interpolation by **`85.3x` to `125,352.5x`** [pcc:unverified].
2. **Panel 2 — Positive Control B (Exact `m = 20` Hankel-Rank Sparsity Detection):**
   - Across all `24` primes (`96` `20 x 20` Hankel matrices), exact `F_p` Gaussian elimination returns **`96/96` (`100.0%`)** exact Hankel ranks: **`24/24`** `rank == 1` for the `F_p^+` additive map `f(x) = g^{-1} x`, **`24/24`** `rank == 4` for `t = 4`, **`24/24`** `rank == 8` for `t = 8`, and **`24/24`** full `rank == 20` for dense random polynomials [pcc:unverified].
   - On `F_p^+`, exact `t = 1` Prony solves **`24/24`** additive groups globally in **`2` queries** (`mean 314.3` fmuls), checking **`240/240` (`100.0%`)** held-out `F_p^+` additive DLP challenges [pcc:unverified].
3. **Panel 3 — Core Cold Prime-Field `E(F_p)` Monomial-Sparsity & Hankel-Rank Audit:**
   - **Panel 3A (`16` Prime-Order Curves, `p in [277, 967]`):** Exact `O(M^2)` Newton divided-difference interpolation of `x(P) |-> min(k, N - k)` across all `M = (N - 1)/2` distinct curve abscissas checks **`4,386/4,386` (`100.0%`)** points [pcc:unverified]. Exact monomial sparsity `||P_{DLP}||_0 / M` saturates **`[0.9891, 1.0000]`** on **`16/16`** standard polynomials (`mean = 0.9985`), **`[0.9918, 1.0000]`** on **`64/64` (`100.0%`)** randomly shifted `(x - c)` bases (`mean = 0.9986`), and `mean = 0.9985` on **`16/16`** full `F_p^*` extensions — matching exact random-polynomial density `1 - 1/p` (`mean = 0.9978`), with **`0`** sparse collapses and `log_2(||P_{DLP}||_0)` vs `log_2(N)` OLS slope **`1.0027 +/- 0.0018` (`R^2 = 0.999953`)** [pcc:unverified].
   - **Panel 3B (`28` Cold Prime-Order Curves `12b..18b`, `14,000` Held-Out Cold Targets):** Across `m in {16, 32, 48}` (`84` `(curve, m)` pairs), exact Hankel rank achieves **`84/84` (`100.0%`)** full rank over `F_p`, **`84/84` (`100.0%`)** full rank over `F_N`, and **`84/84` (`100.0%`)** full rank on the direct `F_p^*` `g^j` grid (`0` rank drops, `0` sparse locators, mean `0.93` `F_p`-roots out of degree `48`) [pcc:unverified]. Out-of-sample Ben-Or–Tiwari evaluation yields **`0/28`** cold curve recoveries, `AUC in [0.4932, 0.5051]` (`max |AUC - 0.5| = 0.00676 <= 0.007`), and Miller–Madow `max MI_bc = 0.000152` bits (`<= 0.0002` bits) across `14,000` held-out cold targets [pcc:unverified].
4. **Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + `24` Sparse Controls, `100%` Checked) [pcc:unverified]:**
   - `ben_or_tiwari_sparse_poly_control` (`96/96`, `OLS = 0.1470`) and `fp_additive_t1_prony_control` (`24/24`, `2` queries, `314.3` fmuls) solve sparse targets well below `0.50` [pcc:unverified].
   - `cold_ec_pollard_rho_w16_neg` (`O(1)`-RAM Brent `<-1>` walk with memoryless 2-cycle escape) checks **`112/112` (`100.0%`)** cold solves at **`steps OLS = 0.4470 +/- 0.0371`** (`fmuls OLS = 0.4907`, `mean S = 1.3469`, `10,538` fmuls at `18b`), winning **`28/28`** curves against both cold EC Prony arms [pcc:unverified].
   - `cold_ec_ben_or_tiwari_probe` (`m = 48`, `96` queries) recovers **`0/28`** curves (`1/112` incidental target hit at `12b` when a target fell in the `48`-point training set), while `cold_ec_dense_prony_floor` (`>= 2 t^2` fmuls at `t = M = (N - 1)/2`) scales at **`OLS = 2.0001 +/- 0.0000`**, losing **`28/28`** curves by **`1,402,397.4x`** at `18b` [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization (`lean/BenOrTiwariSparseInterpEcWall.lean`):**
   - Machine-checks **`133` public theorems** (`leanprover/lean4:v4.34.1`, `0 sorry`, zero external dependencies, standard axioms only, `4.143 s` build) covering Prony annihilating recurrence over `Int` and `Z / pZ`, explicit monic product-locator construction, Hankel-rank sparsity upper bound & contrapositive full-rank obstruction, constructive synthetic-division interpolation uniqueness, Vandermonde invertibility, `O(t^2)` Zippel coefficient recovery, shifted-basis invariance, and exact `Omega(N^2)` vs `O(sqrt(N))` Pollard rho separation [pcc:unverified].

---

## 1. Panel 1: Exact Ben-Or–Tiwari / Prony Sparse Interpolation (`96` Polynomials)

All values tagged `[pcc:unverified]`:

| Sparsity `t` | Queries `2t` | Exact Recovered | Mean `max_deg / (p-2)` | `fmul` OLS (`+/- SE`) | `R^2` | `12b -> 20b` fmuls | Query Ratio vs Dense `O(p)` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 8 | 24/24 | 0.8663 | `0.1419 +/- 0.0199` | 0.6980 | `3,636 -> 8,093` | `341.3x .. 125,352.5x` |
| 8 | 16 | 24/24 | 0.8965 | `0.1370 +/- 0.0123` | 0.8484 | `9,882 -> 21,703` | `170.6x .. 62,676.3x` |
| 12 | 24 | 24/24 | 0.9226 | `0.1572 +/- 0.0086` | 0.9386 | `17,848 -> 43,705` | `113.8x .. 41,784.2x` |
| 16 | 32 | 24/24 | 0.9401 | `0.1517 +/- 0.0066` | 0.9602 | `29,188 -> 68,113` | `85.3x .. 31,338.1x` |
| **Total / Mean** | **`2t`** | **96/96** | **0.9064** | **`0.1470 < 0.15`** | — | `O(t^2 log p)` | **`85.3x .. 125,352.5x`** |

All `96/96` recovered polynomials matched both exact exponents and exact coefficients, and passed `5/5` extra out-of-sample evaluation checks (`96/96`) [pcc:unverified].

---

## 2. Panel 2: Exact `m = 20` Hankel-Rank Sparsity Detection (`96` Matrices)

All values tagged `[pcc:unverified]`:

| Regime (`24` smooth-`(p-1)` primes `12b..20b`) | Expected `rank(H_20)` | Exact Matches | Notes |
|:---|---:|---:|:---|
| `F_p^+` additive map `f(x) = g^{-1} x` (`t = 1`) | 1 | `24/24` | `24/24` `2`-query global Prony solves (`240/240` held-out DLP checks, mean `314.3` fmuls) |
| Low-sparsity random polynomial (`t = 4`) | 4 | `24/24` | Exact rank `4` across all `12b..20b` primes |
| Low-sparsity random polynomial (`t = 8`) | 8 | `24/24` | Exact rank `8` across all `12b..20b` primes |
| Dense random high-degree polynomial | 20 (full) | `24/24` | Exact full rank `20/20` (`0` rank drops) |
| **Total** | — | **`96/96`** | **`100.0%` exact Hankel-rank separation** |

---

## 3. Panel 3: Cold Prime-Field `E(F_p)` Monomial Sparsity & Hankel-Rank Wall

### 3.1 Panel 3A: Exhaustive Exact `||P_{DLP}||_0` Across `16` Curves (`p in [277, 967]`)

All values tagged `[pcc:unverified]`:

| Prime `p` | Order `N` | `M = (N-1)/2` | `||P_{DLP}||_0` (std) | Std Density | `4`-Shift Density Range | Random `1 - 1/p` | `F_p^*` Full Density |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 277 | 311 | 155 | 155 | `1.0000` | `[0.9935, 1.0000]` | `0.9964` | `0.9928` |
| 281 | 257 | 128 | 128 | `1.0000` | `[0.9922, 1.0000]` | `0.9964` | `1.0000` |
| 307 | 313 | 156 | 156 | `1.0000` | `[1.0000, 1.0000]` | `0.9967` | `1.0000` |
| 347 | 367 | 183 | 181 | `0.9891` | `[0.9945, 1.0000]` | `0.9971` | `1.0000` |
| 349 | 373 | 186 | 185 | `0.9946` | `[0.9946, 1.0000]` | `0.9971` | `0.9943` |
| 389 | 409 | 204 | 204 | `1.0000` | `[0.9951, 1.0000]` | `0.9974` | `0.9974` |
| 401 | 389 | 194 | 194 | `1.0000` | `[0.9948, 1.0000]` | `0.9975` | `0.9975` |
| 421 | 389 | 194 | 194 | `1.0000` | `[0.9948, 1.0000]` | `0.9976` | `0.9976` |
| 463 | 491 | 245 | 245 | `1.0000` | `[0.9918, 1.0000]` | `0.9978` | `1.0000` |
| 557 | 587 | 293 | 293 | `1.0000` | `[0.9932, 1.0000]` | `0.9982` | `0.9982` |
| 607 | 593 | 296 | 295 | `0.9966` | `[0.9966, 1.0000]` | `0.9984` | `1.0000` |
| 751 | 727 | 363 | 363 | `1.0000` | `[0.9972, 1.0000]` | `0.9987` | `0.9987` |
| 829 | 859 | 429 | 428 | `0.9977` | `[0.9977, 1.0000]` | `0.9988` | `1.0000` |
| 887 | 839 | 419 | 419 | `1.0000` | `[1.0000, 1.0000]` | `0.9989` | `1.0000` |
| 911 | 907 | 453 | 453 | `1.0000` | `[0.9978, 1.0000]` | `0.9989` | `0.9989` |
| 967 | 977 | 488 | 487 | `0.9980` | `[0.9959, 1.0000]` | `0.9990` | `1.0000` |
| **Summary** | `4,386` pts | — | **`16/16` in `[0.97,1]`** | **Mean `0.9985`** | **`64/64` mean `0.9986`** | **Mean `0.9978`** | **Mean `0.9985`** |

Fitting `log_2(||P_{DLP}||_0)` vs `log_2(N)` yields exact linear monomial growth **`OLS = 1.0027 +/- 0.0018` (`R^2 = 0.999953`)**, ruling out any hidden monomial sparsity in `x` or any shifted `(x - c)` coordinate system [pcc:unverified].

### 3.2 Panel 3B: Full-Rank Hankel Obstruction (`28` Cold Curves `12b..18b`, `14,000` Targets)

All values tagged `[pcc:unverified]`:

| Hankel Dim `m` | `(curve, m)` Pairs | Full `F_p` Rank | Full `F_N` Rank | Direct `F_p^*`-Grid Full Rank | Rank Drops | Sparse Locators |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 28 | `28/28` | `28/28` | `28/28` | 0 | 0 |
| 32 | 28 | `28/28` | `28/28` | `28/28` | 0 | 0 |
| 48 | 28 | `28/28` | `28/28` | `28/28` | 0 | 0 |
| **Total** | **84** | **`84/84`** | **`84/84`** | **`84/84`** | **0** | **0** |

- **Locator non-splitting:** At `m = 48`, the degree-`48` Berlekamp–Massey locator averages **`0.9286`** roots in `F_p` (matching random polynomial expectation `~ 1`, vs `48` distinct roots required by Ben-Or–Tiwari) [pcc:unverified].
- **Zero cold generalization & leakage (`14,000` held-out cold targets):** **`0/28`** cold curve recoveries; `Lambda(x(Q))` ROC-AUCs are `0.4998` (`MSB`), `0.5042` (`LSB`), `0.5031` (`mod 3`); fallback `P_48(x(Q))` ROC-AUCs are `0.4932` (`MSB`), `0.4983` (`LSB`), `0.5051` (`mod 3`) (`max |AUC - 0.5| = 0.00676 <= 0.007`); Miller–Madow **`max MI_bc = 0.000152` bits (`<= 0.0002` bits)** across all `6` predictor-label pairs [pcc:unverified].

---

## 4. Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + `24` Controls)

All values tagged `[pcc:unverified]`:

| Bits `b` | Mean `N` | `pollard_rho_w16_neg` steps / fmuls / `S` | `bot_probe_m48` fmuls (`0/28` curves) | `dense_prony_floor` queries / fmuls (`2 t^2`) | Dense Prony / Rho (`fmuls`) |
|---:|---:|---:|---:|---:|---:|
| 12 | 3,274 | `76.6` / `1,484` / `1.344` | `47,988` | `3,273` / `5.59e6` | `3,764.5x` |
| 13 | 7,010 | `121.5` / `2,302` / `1.465` | `59,231` | `7,009` / `2.47e7` | `10,734.7x` |
| 14 | 12,644 | `167.5` / `3,258` / `1.474` | `61,230` | `12,643` / `8.22e7` | `25,226.0x` |
| 15 | 21,514 | `196.6` / `3,973` / `1.364` | `71,226` | `21,513` / `2.39e8` | `60,233.1x` |
| 16 | 50,312 | `317.7` / `6,624` / `1.432` | `80,157` | `50,311` / `1.29e9` | `195,160.6x` |
| 17 | 87,080 | `358.2` / `7,826` / `1.233` | `77,282` | `87,079` / `3.97e9` | `506,864.1x` |
| **18** | **171,718** | **`464.3` / `10,538` / `1.116`** | **`90,268`** | **`171,717` / `1.48e10`** | **`1,402,397.4x`** |

- **Positive controls:** `ben_or_tiwari_sparse_poly_control` (`96/96`, `OLS = 0.1470`) and `fp_additive_t1_prony_control` (`24/24`, `2` queries, `314.3` fmuls) cleanly separate sparse algebra from cold `E(F_p)` [pcc:unverified].
- **Cold EC winner:** `cold_ec_pollard_rho_w16_neg` (`112/112` checked, `steps OLS = 0.4470 +/- 0.0371`, `fmuls OLS = 0.4907`, `mean S = 1.3469`, `O(1)` RAM) beats both `cold_ec_ben_or_tiwari_probe` (`0/28` curves) and `cold_ec_dense_prony_floor` (`OLS = 2.0001 +/- 0.0000`, `1.40M x` slower at `18b`) on **`28/28` curves** [pcc:unverified].

---

## 5. Panel 5: Core Lean 4 Formalization (`lean/BenOrTiwariSparseInterpEcWall.lean`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` `4.143 s`, **`133` public theorems**, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms only) [pcc:unverified]:

| Section | Key Machine-Checked Theorems | Main Formal Result |
|:---|:---|:---|
| 1. Finite Sums & Exp-Sums | `finSum_swap`, `finSum_single_nonzero`, `polyEval_add`, `expSum_add_coeffs` | Linearity, double-sum exchange, and `t`-sparse exponential-sum algebra |
| 2. Prony Annihilating Recurrence | `prony_linear_comb_identity`, `prony_annihilating_recurrence`, `prony_mod_p_annihilation`, `polyEval_prodLocatorCoeffs`, `prony_prodLocator_annihilates_expSum` | `forall j < t, Lambda(alpha_j) = 0 -> forall n, sum_{r=0}^d l_r y(n+r) = 0` over `Int` and `Z / pZ` |
| 3. Hankel-Rank Lower Bound | `hankel_annihilator_col_dep`, `hankel_rank_le_sparsity`, `full_hankel_rank_rules_out_t_sparse`, `full_hankel_rank_mod_p_rules_out_sparse`, `hankel_t1_additive_rank_one` | Full Hankel rank `m` over `Int` or `F_p` rules out ALL `t`-sparse representations with `t < m` |
| 4. Vandermonde & Interpolation | `polyEval_synthetic_division`, `poly_vanishes_at_distinct_points_zero`, `interp_uniqueness_general`, `vandermonde_kernel_trivial`, `ben_or_tiwari_coeff_recovery_formula` | Constructive root factoring, interpolation uniqueness, Vandermonde invertibility, and `O(t^2)` Zippel coefficient formula |
| 5. Shifted Basis & `E(F_p)` Quotient | `sparsityCount_le_bound`, `shifted_deg2_preserves_lead`, `ec_neg_quotient_abscissa_count`, `ec_maximal_density_forces_quarter_N` | Exact `M = (N - 1)/2` folded abscissas and `97%` density `-> t >= N / 4` |
| 6. Density vs Pollard Rho Wall | `bot_queries_ge_half_N_strict`, `bot_ops_ge_N_sq_div_16`, `n_sq_gt_four_n`, `half_n_sq_gt_n`, `bot_dense_queries_exceed_sqrt_n`, `ec_maximal_density_dominates_pollard_rho`, `secp256k1_bot_dense_vs_rho` | Exact `2t >= N / 2 > sqrt(N)` and `16 t^2 >= N^2 > 16 N` (`secp256k1`: `2^506 >> 2^128`) |

---

## 6. Reproducibility & Audit Trail

- **Preregistration Commit:** `ca0b88c398` (`PROTOCOL.md`, `PREDICTIONS.md`, immutable `SEEDS.json`, `expspec`-validated `EXP-PNPS-001.yaml`, `experiment.yaml`).
- **Implementation & Formalization Commit:** `c3bf9ae8e0` (zero-dep `#![forbid(unsafe_code)]` Rust crate, `0` clippy warnings, `6/6` release tests in `0.00 s`; `133`-theorem zero-dep Lean 4 formalization in `4.143 s`).
- **Clean-Tree Benchrec Run:** `benchmarks/records/20261226T1140Z-prime-ben-or-tiwari-sparse-interp.json` (`commit_dirty: false`, `wall_s: 1.796 s`) [pcc:unverified].
- **Otto Certificate Audit:** Checked via `otto_lab/check_wave90a.py` (`otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md` exit `0`) [pcc:unverified].
