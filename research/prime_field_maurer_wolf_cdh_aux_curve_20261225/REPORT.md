# Wave 78C Report: Maurer–Wolf `CDH => DLP` Equivalence via Smooth-Order Auxiliary Curves `E_aux(F_N)`, Bilinear `k = 2` `DDH` Controls, and Coordinate-Only `CDH` Obstruction on Cold Prime-Order `E(F_p)` (`PRIME-MAURER-WOLF-CDH-AUX-CURVE-REDUCTION-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-AUX-CURVE-REDUCTION-20261225` (`EXP-PMWC-001`)
- **Branch:** `research/prime-maurer-wolf-cdh-aux-curve-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0735Z-prime-maurer-wolf-cdh-aux-curve.json` (`commit_dirty: false`, `wall_s: 6.491 s`, raw `benchmarks/20261225-prime-maurer-wolf-cdh-aux-curve/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.04 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/MaurerWolfCdhAuxCurve.lean`, `leanprover/lean4:v4.34.1`, `103` theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 78C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Maurer–Wolf's smooth-order auxiliary-curve reduction `E_aux(F_N)` converts a live `CDH` oracle into a sub-`sqrt(N)` `DLP` solver (`alpha_maurer = 0.1146` vs `alpha_rho = 0.5095`, beating `W = 16` `<-1>`-rho by `34.3x` in `E_aux` ops at `22b` and `119.5x` / `8.78x` in `E_aux` / raw `CDH` ops at `26b`), while cold prime-order `E(F_p)` coordinates leak zero `DDH` or `CDH` signal (`19,200` balanced `DDH` tuples `max |Z| = 0.724`; `12,000` holdout pairs `1` random `1/p` exact polynomial hit, OLS `R^2 = -0.0197`), forcing live `rho`-emulated `CDH` inside Maurer–Wolf to scale at `alpha_emul = 0.6026` (`846.5x` worse than direct `<-1>`-rho at `20b`) `[pcc:unverified]`.**

1. **Panel 1 (Live Positive Control A — Exact Maurer–Wolf `CDH => DLP` via Smooth Cyclic `E_aux(F_N)`, `12..22b` Core + `24..26b` Extension):** Across `24` core cold curves (`12..22b`, `120/120` verified) and `32` extended curves (`12..26b`, **`160/160`** verified `[k_rec]G == Q`), exact implicit-representation arithmetic on smooth cyclic auxiliary curves `E_aux(F_N)` (Euler-criterion shift embedding + implicit Tonelli–Shanks square root + implicit Jacobian/affine Weierstrass arithmetic + product-tree Pohlig–Hellman) achieves OLS `CDH`-call slope **`0.1256 [0.1076, 0.1436]`** on `12..22b` and **`0.1146 [0.1037, 0.1255]`** on `12..26b` (`E_aux`-op slope **`0.1114`**), far below honest `O(1)`-RAM `W = 16` `<-1>`-rho (**`0.5183`** on `12..22b`, **`0.5095`** on `12..26b`), beating rho by **`33.2x..34.3x`** in `E_aux` ops (`2.46x..2.59x` in raw `CDH` calls) at `20..22b` and **`80.2x..119.5x`** (`5.80x..8.78x` in raw `CDH` calls) at `24..26b` `[pcc:unverified]`.
2. **Panel 2 (Live Positive Control B — `k = 2` Supersingular Bilinear `DDH` vs Cold `E(F_p)` `DDH` Indistinguishability, `12..18b`):**
   - **Supersingular `k = 2` Control (`12` curves, `2,400` balanced tuples):** Live Miller-loop reduced Tate pairing with distortion map $\psi(x, y) = (-x, i y)$ decides `DDH` with **`2,400 / 2,400` (`100.0%` accuracy, `AUC = 1.000000`, `0` FP, `0` FN, `Z = 48.98`, `MI = 0.9997` bits)** in mean **`83.5`** $\mathbb{F}_{p^2}$ operations (`72.7 -> 101.3` across `12..18b`, $O(\log N)$) `[pcc:unverified]`.
   - **Cold Prime-Order `E(F_p)` (`24` curves, `min k_emb = 44`, `19,200` balanced tuples):** All `6` coordinate-only `DDH` discriminators remain indistinguishable from random guessing: **`AUC in [0.4971, 0.5030]`**, **`max |Z| = 0.7236 < 2.0`**, and **`max MI_bc = 0.000159` bits** (`4/6` discriminators yield exact `0.000000` bits) `[pcc:unverified]`.
3. **Panel 3A (Coordinate-Only `CDH` Degree-$\le 3$ Polynomial Non-Approximability, `24` Cold Curves, `12..18b`):** Exact `10 x 10` $\mathbb{F}_p$ interpolation recovers the additive $(\mathbb{F}_p, +)$ positive control (`g^{-1} x_A x_B mod p`) with **`12,000 / 12,000` (`100.0%`)** exact holdout matches and **`100.0%`** `LSB` accuracy, whereas on cold `E(F_p)` it obtains **`1 / 12,000`** (`0.0083%`, matching `~1/p`) exact match and **`50.68%`** `LSB` (`Z = +1.479`), while real-valued degree-$\le 3$ OLS yields mean holdout **`R^2 = -0.0197`**, `LSB` accuracy **`50.36%`** (`Z = +0.785`), and `LSB` **`AUC = 0.5035`** (`Z = +0.659`) `[pcc:unverified]`.
4. **Panel 3B (End-to-End Live Solver Comparison & `CDH <=> DLP` Equivalence Barrier, `20` Curves, `12..20b`, `100` Shared Targets):** All **`300 / 300`** solves verify exact `[k_rec]G == Q`. Free-oracle `maurer_wolf_cdh_oracle` scales at **`0.1177 [0.0926, 0.1429]`** vs coordinate-only `O(1)`-RAM `rho_neg_w16` at **`0.5001 [0.4512, 0.5490]`**, while replacing the `CDH` oracle with live `rho_neg_w16` (`maurer_wolf_with_rho_emulated_cdh`) degrades to **`0.6026 [0.5777, 0.6275]`** ($R^2 = 0.9921$) and loses to direct `rho_neg_w16` on **`100 / 100`** targets by **`498.4x`** (`12b`) to **`846.5x`** (`20b`) `[pcc:unverified]`.
5. **Machine-Checked Core Lean 4 Formalization:** `lean/MaurerWolfCdhAuxCurve.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, `0` custom axioms, `lake build` in `1.73 s`) proves **`103`** constructive theorems certifying implicit Fermat inversion, Euler criterion, Tonelli–Shanks loop invariant, Weierstrass chord/tangent homomorphisms, smooth-order Pohlig–Hellman complexity, `CDH <=> DLP` equivalence & emulated-`CDH` overhead, bilinear `DDH` soundness/completeness, and Shoup's GGM quadratic-polynomial $\Omega(\sqrt{N})$ `CDH` lower bound `[pcc:unverified]`.

---

## 2. Panel 1 — Live Positive Control A: Exact Maurer–Wolf `CDH => DLP` via Smooth `E_aux(F_N)` (`12..26b`)

Every Maurer–Wolf solve operated strictly across a Rust module privacy boundary (`mod impl_oracle`) where secret scalars are inaccessible to the solver; every intermediate operation used only `E(F_p)` additions, public scalar multiplications, equality tests, and counted `CDH` oracle calls (`160 / 160` verified `[k_rec]G == Q`) `[pcc:unverified]`.

| Bit-Size `b` | Mean Order `N` | Max `E_aux` Prime `q` | Mean `CDH` Calls (`[pcc:unverified]`) | Mean `E_aux` Ops | Mean `W=16 <-1>-Rho` Ops | Speedup `Rho / CDH` | Speedup `Rho / E_aux` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2,847.5` | `7` | `499.65` | `37.55` | `80.65` | `0.16x` | `2.15x` |
| `14b` | `13,333.0` | `23` | `646.10` | `48.70` | `300.60` | `0.47x` | `6.17x` |
| `16b` | `57,791.5` | `23` | `759.75` | `56.70` | `490.50` | `0.65x` | `8.65x` |
| `18b` | `185,364.5` | `41` | `854.55` | `62.15` | `691.20` | `0.81x` | `11.12x` |
| `20b` | `704,769.0` | `47` | `941.50` | `69.85` | `2,320.05` | **`2.46x`** | **`33.21x`** |
| `22b` | `3,594,030.0` | `67` | `1,287.10` | `96.95` | `3,329.90` | **`2.59x`** | **`34.35x`** |
| `24b` | `12,521,290.5` | `109` | `1,306.45` | `94.45` | `7,574.30` | **`5.80x`** | **`80.19x`** |
| `26b` | `50,139,029.0` | `127` | `1,545.50` | `113.55` | `13,570.40` | **`8.78x`** | **`119.51x`** |

- **Core `12..22b` OLS Scaling (`24` curves, `120/120` verified):** `alpha_maurer_cdh = 0.1256 [0.1076, 0.1436]` ($R^2 = 0.8947$), `alpha_maurer_eaux = 0.1234 [0.1041, 0.1428]` ($R^2 = 0.8769$), vs `alpha_rho = 0.5183 [0.4523, 0.5842]` ($R^2 = 0.9152$) `[pcc:unverified]`.
- **Extended `12..26b` OLS Scaling (`32` curves, `160/160` verified):** `alpha_maurer_cdh = 0.1146 [0.1037, 0.1255]` ($R^2 = 0.9341$), `alpha_maurer_eaux = 0.1114 [0.0996, 0.1232]` ($R^2 = 0.9198$), vs `alpha_rho = 0.5095 [0.4693, 0.5497]` ($R^2 = 0.9536$) `[pcc:unverified]`.

---

## 3. Panel 2 — Live Positive Control B (`k = 2` Bilinear `DDH`) vs Cold `E(F_p)` `DDH` Indistinguishability (`12..18b`)

### 3.1 Supersingular `k = 2` Miller-Loop Reduced Tate Pairing (`12` Curves, `2,400` Tuples)

| Bit-Size | Curves | Balanced Tuples | Exact Decisions (`[pcc:unverified]`) | Accuracy | Mean $\mathbb{F}_{p^2}$ Ops |
|---:|---:|---:|---:|---:|---:|
| `12b` | `3` | `600` | `600 / 600` | `100.00%` | `72.67` |
| `14b` | `3` | `600` | `600 / 600` | `100.00%` | `74.00` |
| `16b` | `3` | `600` | `600 / 600` | `100.00%` | `86.00` |
| `18b` | `3` | `600` | `600 / 600` | `100.00%` | `101.33` |
| **Total** | **`12`** | **`2,400`** | **`2,400 / 2,400`** (`0` FP, `0` FN) | **`100.00%`** (`AUC = 1.000000`) | **`83.50`** |

### 3.2 Cold Prime-Order `E(F_p)` Coordinate-Only `DDH` Audit (`24` Curves, `19,200` Balanced Tuples)

All `24` cold curves verified prime order $N \neq p$ and high embedding degree ($\min k_{\text{emb}} = 44$) `[pcc:unverified]`:

| Coordinate-Only `DDH` Discriminator | Tuples | ROC-`AUC` (`[pcc:unverified]`) | Mann–Whitney `Z` | `|Z|` | `MI_bc` (bits, 8 bins) |
|---|---:|---:|---:|---:|---:|
| `weierstrass_x_cross_ratio` | `19,200` | `0.501662` | `+0.399` | `0.399` | `0.000159` |
| `semaev_s3_residual` | `19,200` | `0.501626` | `+0.390` | `0.390` | `0.000000` |
| `legendre_product` | `19,200` | `0.502934` | `+0.710` | `0.710` | `0.000000` |
| `x_add_minus_xc` | `19,200` | `0.497093` | `-0.698` | `0.698` | `0.000000` |
| `lowdeg_bilinear_corr` | `19,200` | `0.503015` | `+0.724` | `0.724` | `0.000072` |
| `slope_product_residual` | `19,200` | `0.498819` | `-0.283` | `0.283` | `0.000000` |

Every discriminator falls well inside `AUC in [0.49, 0.51]`, `max |Z| = 0.724 < 2.0`, and `max MI_bc = 0.000159` bits `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold `E(F_p)` Coordinate-Only `CDH` Audit & End-to-End Live Solvers

### 4.1 Part 3A: Bivariate Degree-$\le 3$ Polynomial `CDH` Non-Approximability (`24` Curves, `12,000` Holdout Pairs)

| Target Group & Estimator | Holdout Pairs | Exact $\mathbb{F}_p$ Matches (`[pcc:unverified]`) | Exact Rate | `LSB` Accuracy (`Z`) | Holdout `R^2` / `AUC` |
|---|---:|---:|---:|---:|---|
| **Additive $(\mathbb{F}_p, +)$ Exact $\mathbb{F}_p$ Interp (Control)** | `12,000` | **`12,000 / 12,000`** | **`100.000%`** | **`100.00%`** | Exact $g^{-1} x_A x_B \bmod p$ |
| **Cold `E(F_p)` Exact $\mathbb{F}_p$ Interp (`10 x 10`)** | `12,000` | `1 / 12,000` | `0.0083%` (`~1/p`) | `50.68%` (`Z = +1.479`) | Random coincidence |
| **Cold `E(F_p)` Real Degree-$\le 3$ OLS (`500` train)** | `12,000` | — | — | `50.36%` (`Z = +0.785`) | **`R^2 = -0.0197`**, **`AUC = 0.5035`** (`Z = +0.659`) |

Without an explicit `CDH` oracle, low-degree coordinate polynomials carry zero out-of-sample predictive power for $x([ab]G)$ or its least significant bit on cold prime-order `E(F_p)`, blocking implicit multiplication on $E_{\text{aux}}(\mathbb{F}_N)$ `[pcc:unverified]`.

### 4.2 Part 3B: End-to-End Live Solver Comparison (`20` Curves, `12..20b`, `100` Shared Targets, `300/300` Verified) `[pcc:unverified]`

| Bit-Size | Shared Targets | `maurer_wolf_cdh_oracle` (`CDH` Calls) | `rho_neg_w16` (EC Ops, `O(1)` RAM) | `maurer_wolf_with_rho_emulated_cdh` (EC Ops) | Emulated / Direct Rho (`[pcc:unverified]`) |
|---:|---:|---:|---:|---:|---:|
| `12b` | `20` | `498.65` | `118.15` | `58,883.05` | **`498.4x`** worse |
| `14b` | `20` | `632.40` | `293.10` | `157,162.00` | **`536.2x`** worse |
| `16b` | `20` | `766.20` | `616.35` | `386,369.95` | **`626.9x`** worse |
| `18b` | `20` | `836.00` | `968.75` | `744,108.90` | **`768.1x`** worse |
| `20b` | `20` | `953.05` | `1,921.45` | `1,626,477.95` | **`846.5x`** worse |
| **OLS Slope `[95% CI]`** | **`100` (`300/300`)** | **`0.1177`** `[0.093, 0.143]` ($R^2=0.824$) | **`0.5001`** `[0.451, 0.549]` ($R^2=0.957$) | **`0.6026`** `[0.578, 0.627]` ($R^2=0.992$) | **`100 / 100`** worse |

Replacing the free `CDH` oracle with live `W = 16` `<-1>`-rho turns Maurer–Wolf's sub-$\sqrt{N}$ reduction into `N^{0.6026}` (matching $\alpha_{\rho} + \alpha_{\text{maurer}} = 0.5001 + 0.1177 = 0.6178$), losing to direct `<-1>`-rho on `100 / 100` targets by the exact `CDH`-call overhead factor `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`103` Theorems, `0 sorry`)

File: `lean/MaurerWolfCdhAuxCurve.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, builds cleanly in `1.73 s`, **`103`** constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Modular Ring & Prime Field Foundations (`14` theorems):** `nat_gcd_linear_comb`, `prime_dvd_mul`, `prime_mod_mul_cancel_left`, `mod_inv_unique`, and `fermat_exp_gives_inv` certify prime-field cancellation and Fermat inversion from scratch `[pcc:unverified]`.
2. **Implicit-Representation Field Algebra (`16` theorems):** `implPow_correct`, `implPowCalls_le_two_mul_bits`, `implInv_fermat_correct` (`cdh (Impl a) (implInv (Impl a)) = Impl 1`), `impl_euler_criterion_qr` (`implPow (Impl z) ((N-1)/2) = Impl 1`), `impl_sqrt_mod4_eq3_correct`, `tonelli_shanks_loop_invariant`, and `tonelli_shanks_termination_gives_sqrt` certify exact implicit exponent arithmetic `[pcc:unverified]`.
3. **Implicit Weierstrass $E_{\text{aux}}(\mathbb{F}_N)$ Group Law (`12` theorems):** `impl_weierstrass_rhs_hom`, `impl_chord_slope_hom`, `impl_chord_x3_hom`, `impl_chord_y3_hom`, `impl_tangent_slope_hom`, `impl_tangent_x3_hom`, `aux_neg_stays_on_curve`, `aux_neg_preserves_x`, and `aux_embedding_shift_recovers_k` certify exact implicit curve addition and shift-$d$ key recovery `[pcc:unverified]`.
4. **Smooth-Order Pohlig–Hellman Complexity (`14` theorems):** `crt_unique_mod_mul`, `bsgs_covers_subgroup`, `bsgs_decomp_unique`, `smooth_order_ph_cost_bound`, `sum_exponents_le_log2_bound`, `maurer_wolf_beats_sqrt_asymptotic`, and `hasse_interval_width` certify $O(\sum_i e_i (\sqrt{q_i} + \log N))$ complexity `[pcc:unverified]`.
5. **Exact `CDH <=> DLP` Equivalence & Emulation Barrier (`10` theorems):** `dlp_reduces_cdh_one_call`, `cdh_reduces_dlp_via_aux_curve`, `emulated_cdh_strictly_worse_than_direct_dlp`, `self_reduction_implies_same_hardness`, and `cdh_lower_bound_from_dlp_lower_bound` certify both reduction directions and the `C_mw`-fold emulated-`CDH` penalty `[pcc:unverified]`.
6. **Bilinear $k = 2$ `DDH` & Distortion Map (`10` theorems):** `bilinear_ddh_sound`, `bilinear_ddh_complete`, `bilinear_ddh_iff` (0 axioms), `bilinear_ddh_zero_fp_fn`, `supersingular_distortion_algebraic`, and `supersingular_k2_divides_p_sq_sub_one` certify exact bilinear `DDH` decision `[pcc:unverified]`.
7. **Shoup GGM Quadratic-Polynomial Root Bound & $\Omega(\sqrt{N})$ `CDH` Lower Bound (`16` theorems + `11` structural identities):** `ggm_linear_2var_roots_le_N_of_u2`, `ggm_linear_2var_roots_le_N_of_u1`, `cdh_deg2_unique_b_when_a_ne_c2`, `ggm_cdh_deg2_roots_le_2N` (`<= 2N` solutions out of `N^2` for `a*b ≡ c0 + c1*a + c2*b mod N`), `shoup_ggm_cdh_sqrt_lower_bound` (`N <= q^2 + 3q`), `shoup_ggm_cdh_forces_linear_in_isqrt`, and `additive_cdh_exact_deg2_poly` certify the exact GGM `CDH` lower bound and the additive escape `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `160/160` (`120/120` core) Maurer–Wolf verified; `alpha_maurer_cdh < 0.25`; `alpha_rho in [0.45, 0.56]`; `>= 10x` `E_aux` @`20..22b`, `>= 8x` raw `CDH` @`26b` | `160/160` (`120/120`) verified; `alpha_cdh = 0.1256` (`12..22b`) / `0.1146` (`12..26b`); `alpha_rho = 0.5183` / `0.5095`; `33.2x..34.3x` `E_aux` @`20..22b`, `8.78x` raw `CDH` (`119.5x` `E_aux`) @`26b` | **Confirmed** `[pcc:unverified]` |
| **P2** | `k = 2` Tate `2,400/2,400` (`AUC = 1.000000`); `24` cold curves (`19,200` tuples, `6` discriminators): `AUC in [0.49, 0.51]`, `MI_bc <= 0.0005`, `max |Z| < 2.5` | `2,400/2,400` (`AUC = 1.000000`, `0` FP/FN); cold `AUC in [0.4971, 0.5030]`, `max |Z| = 0.724`, `max MI_bc = 0.000159` bits | **Confirmed** `[pcc:unverified]` |
| **P3** | Additive control `12,000/12,000` exact; cold `<= 10` exact hits, `OLS R^2 <= 0.005`, `LSB AUC in [0.49, 0.51]`, `|Z| < 2.5` | Additive `12,000/12,000`; cold `1/12,000` exact (`0.0083%`), `OLS R^2 = -0.0197`, `LSB AUC = 0.5035`, `interp/OLS |Z| = 1.479 / 0.785` | **Confirmed** `[pcc:unverified]` |
| **P4** | `300/300` E2E solves (`12..20b`); `alpha_maurer < 0.25`, `alpha_rho in [0.45, 0.56]`, `alpha_emul > 0.55`; emulated loses on `100/100` by `> 100x` | `300/300` verified; `alpha_maurer = 0.1177`, `alpha_rho = 0.5001`, `alpha_emul = 0.6026`; emulated loses `100/100` by `498.4x..846.5x` | **Confirmed** `[pcc:unverified]` |
| **P5** | Lean 4 `v4.34.1` builds `< 15 s`, `>= 80` theorems, `0 sorry`, standard axioms only | Builds in `1.73 s`, `103` theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |
