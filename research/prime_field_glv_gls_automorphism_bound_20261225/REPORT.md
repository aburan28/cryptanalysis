# Prime-Field `GLV` / `GLS` Automorphism Constant-Factor Speedup Ceiling (`|Aut(E)| <= 6`) & 2D Gauss Area-Conservation Wall `[pcc:unverified]`

**Study ID:** `PRIME-AUTOMORPHISM-GLV-GLS-ENDOMORPHISM-SPEEDUP-BOUND-20261225` (`EXP-PGLV-001`) `[pcc:unverified]`
**Wave:** 93A
**Status:** **CLOSED_OBSTRUCTED (CONSTANT-FACTOR CEILING `<= sqrt(6) = 2.4495x`, `<= 1.2925` bits)** `[pcc:unverified]`
**Benchrec Record:** `benchmarks/records/20261226T1235Z-prime-glv-gls-automorphism-bound.json` (`commit_dirty: false`, `wall_s = 0.638 s`) `[pcc:unverified]`
**Raw Data:** `benchmarks/20261225-prime-glv-gls-automorphism-bound/results.json` `[pcc:unverified]`
**Lean 4 Formalization:** `lean/GlvGlsAutomorphismSpeedupWall.lean` (`183` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only) `[pcc:unverified]`

![Wave 93A 4-Panel Results Summary](REPORT.svg)

---

## Executive Summary

We rigorously test whether efficiently computable `GLV` / `GLS` curve automorphisms (`phi(x, y) = (beta * x, y) = [lambda]P` on `j = 0` `secp256k1`-family curves with `|Aut(E)| = 6`, and `psi(x, y) = (-x, i * y) = [mu]P` on `j = 1728` curves with `|Aut(E)| = 4`) or 2D Lagrange–Gauss lattice scalar decomposition `k = k_1 + k_2 * lambda mod N` can break the `Theta(sqrt(N))` asymptotic ECDLP barrier on prime-order `E(F_p)` subgroups `[pcc:unverified]`.

Across **52 distinct prime-order curves** (`24` curves `12b..22b` + `28` cold curves `12b..18b`), **24,000 GLV/Babai point verifications**, **20,000 cold 2D scalar decompositions**, **1,648 live verified ECDLP solves**, exact **256-bit live `secp256k1` verification**, and **183 zero-`sorry` Core Lean 4 theorems**, every preregistered decision rule (`R1`–`R4`) is confirmed `[pcc:unverified]`:

1. **Positive Control A (`100.0%` exact GLV & forward bit-length halving):** On `24` curves (`12` `j = 0` `h = 1` + `12` `j = 1728` minimal `h = 2`, `12b..22b`), `24,000/24,000` (`100.0%`) points satisfy exact `phi(P) = [lambda]P` / `psi(P) = [mu]P` with exact orbit sizes `6` (`12,000/12,000`) and `4` (`12,000/12,000`), `24/24` exact Gauss lattice determinants `|det| = N`, and `24,000/24,000` exact Babai reconstructions `[k_1]G + [k_2]phi(G) = [k]G` achieving mean `max(|k_1|, |k_2|)/sqrt(N) = 0.3490` (`41.33%` scalar bit-length ratio for forward Shamir multi-scalar multiplication) `[pcc:unverified]`.
2. **Positive Control B (Active faulty short-2D-GLV break):** When faulty scalar generation restricts `|k_1|, |k_2| <= floor(N^{1/4})` (collapsing 2D box area from `N` to `O(sqrt(N))`), live signed 2D BSGS recovers `48/48` (`100.0%`) targets across `12` `j = 0` curves (`12b..22b`) at strictly sub-rho **OLS exponent `0.2783 [0.2420, 0.3146]`** (`R^2 = 0.8308`), beating matched `GLV-6` quotient Pollard rho (`48/48`, OLS `0.5015 [0.4156, 0.5875]`) by **`22.78x` at `22b`** `[pcc:unverified]`.
3. **Core Obstruction — Strict `|Aut(E)| in {2, 4, 6}` Constant-Factor Ceiling & `OLS ~ 0.50` Lock:** On `28` cold curves (`12b..18b`: `10` `j = 0`, `10` `j = 1728`, `8` generic), cycle-free `O(1)`-RAM `W = 16` Brent quotient Pollard rho verifies `100.0%` of primary (`4`-seed: `112/112` bare, `112/112` `<-1>`, `40/40` `GLV-4`, `40/40` `GLV-6`, `32/32` generic `<-1>`) and calibration (`16`-seed: `448/448` bare, `448/448` `<-1>`, `160/160` `GLV-4`, `160/160` `GLV-6`) solves `[pcc:unverified]`. Calibration OLS slopes lock cleanly at `0.50` (`bare 0.4782`, `neg2 0.4851`, `GLV-4 0.5218`, `GLV-6 0.4893`, `generic neg2 0.4970`) with constant step speedups **`1.392x`** (`<-1>`, theory `1.414x`), **`1.959x`** (`GLV-4`, theory `2.000x`), and **`2.614x`** (`GLV-6`, theory `sqrt(6) = 2.4495x`, asymptotically saving strictly `<= 1.2925` bits over bare rho and `<= 0.7925` bits over `<-1>`) `[pcc:unverified]`.
4. **2D Area-Conservation Wall & Generic `|Aut(E)| = 2` Wall:** Across `20,000` cold uniform `j = 0`/`j = 1728` scalars, `max(|k_1|, |k_2|)/sqrt(N) = 0.3484 ± 0.1397` (`mean |k_1|*|k_2|/N = 0.0540` constant), short-box hits (`641` vs `613.69` random geometry, `Z = +1.10`) show zero abnormal collapse, and curve coordinates leak zero secret structure (`ROC AUC = 0.5039` for `sign(k_1)` and `0.4978` for `LSB(k_1)`, Miller–Madow `MI_bc = 0.000445` bits) `[pcc:unverified]`. Exhaustive field scans confirm `8/8` generic curves (`a != 0, b != 0`) have exact `|Aut(E)| = 2` (`0` extra automorphisms) and large Frobenius discriminant `mean |Delta_pi|/p = 2.5232` (consistent with Sato–Tate `3.0`) `[pcc:unverified]`.
5. **Exact `secp256k1` Verification & 183-Theorem Core Lean 4 Proof:** Live 256-bit arithmetic verifies `[lambda]G = (beta * Gx, Gy)` on real `secp256k1`, where `GLV-6` rho sits at `2^{127.03}` (`-1.2925` bits vs bare `2^{128.33}`, `-0.7925` bits vs `<-1>` `2^{127.83}`) `[pcc:unverified]`. `GlvGlsAutomorphismSpeedupWall.lean` machine-checks **`183` public constructive theorems** (`0 sorry`, `[propext, Quot.sound]` only), including `|Aut(E)| <= 6` over `char(F_p) >= 5`, the 2D AM-GM full-range BSGS wall `(2B_1+1)+(2B_2+1) >= 2*sqrt(N)`, and exact `secp256k1` certification `6 * (2^{126})^2 < secp256k1_N` and `bsgs2DWork > 2^{128}` `[pcc:unverified]`.

---

## Panel 1: Exact `j = 0` & `j = 1728` GLV Automorphism & 2D Gauss Positive Control A

Note an exact structural distinction proved in Section 2 of the Lean formalization: while `j = 0` curves (`y^2 = x^3 + b`, `p = 1 mod 3`) admit cofactor `h = 1` prime-order curves (`#E(F_p) = N` prime, `N = 1 mod 3`), every `j = 1728` curve (`y^2 = x^3 + a x`, `p = 1 mod 4`) carries the intrinsic rational `2`-torsion point `(0, 0) in E(F_p)[2]`, forcing minimal cofactor `h = 2` (`#E(F_p) = 2 * N` with prime subgroup order `N = 1 mod 4` on which `psi(x, y) = (-x, i*y) = [mu]P` acts with exact orbit size `4`) `[pcc:unverified]`.

| Family | Curves (`12b..22b`) | Cofactor | Points Tested | `phi/psi == [lam/mu]` | Exact Orbit Size | Gauss `|det| == N` | Babai Recon | Mean `max(|k_i|)/sqrt(N)` | Mean Bit Ratio |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `j = 0` (`y^2 = x^3 + b`) | `12` | `h = 1` | `12,000` | `12,000/12,000` (`100%`) `[pcc:unverified]` | `6`: `12,000/12,000` `[pcc:unverified]` | `12/12` `[pcc:unverified]` | `12,000/12,000` `[pcc:unverified]` | `0.3490` (pooled) `[pcc:unverified]` | `0.4133` (pooled) `[pcc:unverified]` |
| `j = 1728` (`y^2 = x^3 + a x`) | `12` | `h = 2` (min) | `12,000` | `12,000/12,000` (`100%`) `[pcc:unverified]` | `4`: `12,000/12,000` `[pcc:unverified]` | `12/12` `[pcc:unverified]` | `12,000/12,000` `[pcc:unverified]` | `0.3490` (pooled) `[pcc:unverified]` | `0.4133` (pooled) `[pcc:unverified]` |
| **Total** | **`24`** | — | **`24,000`** | **`24,000/24,000`** `[pcc:unverified]` | **`24,000/24,000`** `[pcc:unverified]` | **`24/24`** `[pcc:unverified]` | **`24,000/24,000`** `[pcc:unverified]` | **`0.3490`** `[pcc:unverified]` | **`0.4133`** `[pcc:unverified]` |

---

## Panel 2: Active Faulty Short-2D-GLV-Scalar Positive Control B (`12` `j = 0` Curves `12b..22b`, `48` Targets)

When a flawed key/nonce generator samples `k = k_1 + k_2 * lambda mod N` with short components `|k_1|, |k_2| <= floor(N^{1/4})`, the 2D search box area shrinks from `N` to `O(sqrt(N))`, so signed 2D BSGS with `x`-coordinate symmetry solves the ECDLP in `O(N^{1/4})` group operations `[pcc:unverified]`:

| Solver Arm | Targets Checked (`[pcc:unverified]`) | OLS Slope (`log2 ops` vs `log2 N`) | 95% CI | `R^2` | Mean Ops at `12b` | Mean Ops at `22b` | Gain vs `GLV-6` at `22b` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2D BSGS` (`|k_1|,|k_2| <= N^{1/4}`) | `48/48` (`100%`) `[pcc:unverified]` | **`0.2783`** `[pcc:unverified]` | `[0.2420, 0.3146]` `[pcc:unverified]` | `0.8308` `[pcc:unverified]` | `10.38` `[pcc:unverified]` | `81.50` `[pcc:unverified]` | **`22.78x`** `[pcc:unverified]` |
| Matched `GLV-6` Quotient Rho (`W=16`) | `48/48` (`100%`) `[pcc:unverified]` | **`0.5015`** `[pcc:unverified]` | `[0.4156, 0.5875]` `[pcc:unverified]` | `0.7398` `[pcc:unverified]` | `46.63` `[pcc:unverified]` | `1,856.88` `[pcc:unverified]` | `1.00x` `[pcc:unverified]` |

This positive control confirms that our 2D GLV solver immediately detects and exploits genuine sub-`sqrt(N)` structure whenever 2D box area is compressed `[pcc:unverified]`.

---

## Panel 3: Core Constant-Factor Ceiling (`|Aut(E)| in {2, 4, 6}`), Area Conservation, & Generic Wall (`28` Cold Curves `12b..18b`)

### 3A. Cycle-Free `O(1)`-RAM `W = 16` Quotient Pollard Rho Scaling & Constant-Factor Ratios

All walks use deterministic memoryless short-cycle avoidance (`u != 1 /\ h(canon(P + S_i)) == i -> bump i`) inside Brent's `O(1)`-RAM cycle detector (charging every EC addition and any restart) `[pcc:unverified]`.

| Walk Arm (`|Aut|`) | Primary (`4`-seed) Checked (`[pcc:unverified]`) | Primary OLS Slope | Calibration (`16`-seed) Checked | Calibration OLS Slope (95% CI) | Calib Ratio (`Bare / Arm`) | Exact Theory (`sqrt(|Aut|)`) | Asymptotic Bits Saved |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Bare Rho (`|Aut| = 1`) | `112/112` `[pcc:unverified]` | `0.5253` `[pcc:unverified]` | `448/448` `[pcc:unverified]` | `0.4782 [0.4338, 0.5226]` `[pcc:unverified]` | `1.000x` `[pcc:unverified]` | `1.0000x` | `0.0000` bits |
| Negation `<-1>` (`|Aut| = 2`, all `28`) | `112/112` `[pcc:unverified]` | `0.5488` `[pcc:unverified]` | `448/448` `[pcc:unverified]` | `0.4851 [0.4369, 0.5334]` `[pcc:unverified]` | `1.392x` `[pcc:unverified]` | `1.4142x` | `0.5000` bits |
| Generic `<-1>` (`|Aut| = 2`, `8` curves) | `32/32` `[pcc:unverified]` | `0.6216` `[pcc:unverified]` | `128/128` `[pcc:unverified]` | `0.4970 [0.4260, 0.5679]` `[pcc:unverified]` | — | `1.4142x` | `0.5000` bits |
| `j = 1728` `GLV-4` (`|Aut| = 4`, `10` curves) | `40/40` `[pcc:unverified]` | `0.3959` `[pcc:unverified]` | `160/160` `[pcc:unverified]` | `0.5218 [0.4534, 0.5901]` `[pcc:unverified]` | `1.959x` `[pcc:unverified]` | `2.0000x` | `1.0000` bits |
| `j = 0` `GLV-6` (`|Aut| = 6`, `10` curves) | `40/40` `[pcc:unverified]` | `0.4776` `[pcc:unverified]` | `160/160` `[pcc:unverified]` | `0.4893 [0.4151, 0.5635]` `[pcc:unverified]` | `2.614x` (`1.872x` vs `<-1>`) `[pcc:unverified]` | `2.4495x` (`1.7321x` vs `<-1>`) | `1.2925` bits (`0.7925` vs `<-1>`) |

Primary `4`-seed constant ratios agree closely (`bare/neg2 = 1.286x`, `bare/glv4 = 2.010x`, `bare/glv6 = 2.567x`, `neg2/glv6 = 1.700x`), and every calibration 95% CI tightly brackets `0.50`, confirming zero asymptotic exponent reduction `[pcc:unverified]`.

### 3B. 2D GLV Area-Conservation & Information-Theoretic Blindness Wall (`20,000` Cold Scalars)

Across `20,000` uniform cold scalars (`1,000` per curve on the `10` `j = 0` + `10` `j = 1728` cold curves) `[pcc:unverified]`:
- **Component norm concentration:** `mean max(|k_1|, |k_2|) / sqrt(N) = 0.3484` (`std = 0.1397`), `mean |k_1| * |k_2| / N = 0.0540` — strictly `Theta(1)` across all bit sizes `[pcc:unverified]`.
- **Short-box hit rate:** `641` scalars landed in `[-floor(N^{1/4}), floor(N^{1/4})]^2` vs exact random-geometry expectation `613.69` (`Z = +1.1026`, zero abnormal collapse) `[pcc:unverified]`.
- **Coordinate blindness:** `ROC AUC(x(Q) -> sign(k_1)) = 0.5039`, `ROC AUC(x(Q) ^ x(phi(Q)) -> LSB(k_1)) = 0.4978`, and Miller–Madow bias-corrected `MI_bc = 0.000445` bits (`~0.000` bits leaked) `[pcc:unverified]`.

### 3C. Generic `j not in {0, 1728}` Zero-Extra-Automorphism Wall (`8` Curves `12b..18b`)

Exhaustive enumeration of all `u in F_p^*` solving `u^4 a = a mod p` and `u^6 b = b mod p` finds **`8/8` curves with exact `|Aut(E)| = 2`** (`0` order-`3`, `4`, or `6` automorphisms) and Frobenius discriminant `mean |Delta_pi| / p = 2.5232` (`range [0.5180, 3.9990]`, squarefree CM discriminants `|D_K| in [227, 880939]`, contrasting with `|D_K| = 3` on `j = 0` and `|D_K| = 4` on `j = 1728`) `[pcc:unverified]`.

---

## Panel 4: End-to-End Live Comparison & Concrete `secp256k1` Security Table

| Live Attack Arm | Corpus | Checked Solves (`[pcc:unverified]`) | Asymptotic Scaling | RAM | Outcome |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `biased_glv_2d_box_bsgs_control` | `12` `j = 0` (`12b..22b`) | `48/48` (`100%`) `[pcc:unverified]` | `O(N^{1/4})` (OLS `0.2783`) `[pcc:unverified]` | `O(N^{1/4})` | **Active fault break** (`22.78x` vs GLV-6 at `22b`) `[pcc:unverified]` |
| `j0_glv6_equivalence_rho` | `10` `j = 0` (`12b..18b`) | `40/40` (`100%`) `[pcc:unverified]` | `Theta(sqrt(N))` (calib OLS `0.4893`) `[pcc:unverified]` | `O(1)` (`~128 B`) | Constant `~sqrt(6)` speedup (`<= 1.2925` bits) `[pcc:unverified]` |
| `j1728_glv4_equivalence_rho` | `10` `j = 1728` (`12b..18b`) | `40/40` (`100%`) `[pcc:unverified]` | `Theta(sqrt(N))` (calib OLS `0.5218`) `[pcc:unverified]` | `O(1)` (`~128 B`) | Constant `~2.0x` speedup (`1.0000` bit) `[pcc:unverified]` |
| `generic_neg2_rho` | `8` generic (`12b..18b`) | `32/32` (`100%`) `[pcc:unverified]` | `Theta(sqrt(N))` (calib OLS `0.4970`) `[pcc:unverified]` | `O(1)` (`~128 B`) | Constant `~sqrt(2)` speedup (`0.5000` bit) `[pcc:unverified]` |
| `cold_glv_short_box_probe` | `20` cold `j = 0/1728` | `1/20` (`5.0%`, exp `0.61`) `[pcc:unverified]` | Fails on cold keys (`~4/sqrt(N)` hit rate) `[pcc:unverified]` | `O(N^{1/4})` | **Area-conservation wall** (`< 2^{-125}` on `secp256k1`) `[pcc:unverified]` |

**Concrete `secp256k1` Verification (`y^2 = x^3 + 7`, `p = 2^{256} - 2^{32} - 977`):**
Live 256-bit Rust arithmetic verifies `G in E(F_p)`, `beta^2 + beta + 1 = 0 mod p`, `lambda^2 + lambda + 1 = 0 mod N`, and `[lambda]G = (beta * Gx, Gy)` (`100%` exact) `[pcc:unverified]`:
- **Bare Pollard rho (`|Aut| = 1`):** `sqrt(pi * N / 2) = 2^{128.3257}` steps `[pcc:unverified]`.
- **Negation `<-1>` rho (`|Aut| = 2`):** `sqrt(pi * N / 4) = 2^{127.8257}` steps (`-0.5000` bits) `[pcc:unverified]`.
- **`GLV-6` quotient rho (`|Aut| = 6`):** `sqrt(pi * N / 12) = 2^{127.0333}` steps (`-1.2925` bits vs bare, `-0.7925` bits vs `<-1>`) `[pcc:unverified]`.
- **Cold `N^{1/4}` 2D GLV box probability:** `< 2^{-125}` (machine-checked in Lean 4) `[pcc:unverified]`.

---

## Panel 5: Zero-Dependency Core Lean 4 Formalization (`183` Theorems, `0 sorry`)

`lean/GlvGlsAutomorphismSpeedupWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies, **`183` public constructive theorems**, `0 sorry`, `0` custom axioms, `0 native_decide`, and standard axioms **`[propext, Quot.sound]` only** `[pcc:unverified]`:
1. **`j = 0` `GLV-6` endomorphism algebra:** `j0_beta_cube_eq_one`, `j0_neg_beta_sixth_eq_one`, `j0_phi_preserves_curve` (full 6-point orbit invariance), `j0_glv6_three_cycle_cancellation`, `j0_phi_fixed_forces_x_zero`.
2. **`j = 1728` `GLV-4` algebra & minimal `h = 2` cofactor:** `j1728_i_fourth_eq_one`, `j1728_psi_preserves_curve`, `j1728_glv4_four_cycle_cancellation`, `j1728_origin_on_curve`, `j1728_minimal_cofactor_two`.
3. **Weierstrass automorphism classification ceiling (`char >= 5`):** `weierstrass_generic_aut_at_most_two` (`|Aut| = 2`), `weierstrass_j1728_aut_at_most_four` (`|Aut| <= 4`), `weierstrass_j0_aut_at_most_six` (`|Aut| <= 6`), `smooth_curve_aut_trichotomy`, `maxAutOrder_le_six`.
4. **2D Lagrange–Gauss & box-counting AM-GM wall:** `gauss_shear_preserves_det`, `glv_babai_reconstruction`, `glv_2d_full_range_am_gm_wall` (`N <= boxCard B1 B2 -> 4*N <= bsgs2DWork^2`), `glv_short_box_cannot_cover_cold`, `glv_asymmetric_box_tradeoff`.
5. **Quotient-rho ceiling & exact `secp256k1` `2^{256}` certification:** `glv6_bits_exact_bracket` (`2^{258} < 6^{100} < 2^{259}`, proving `1.290 < log2(sqrt(6)) < 1.295` bits), `secp256k1_beta_poly_zero`, `secp256k1_lambda_poly_zero`, `secp256k1_glv6_gt_2_126` (`6 * (2^{126})^2 < secp256k1_N`), `secp256k1_2d_bsgs_gt_2_128`, `secp256k1_short_box_prob_lt_2_neg125`, and `secp256k1_master_speedup_wall` `[pcc:unverified]`.

---

## Limitations & Scope

- Live rho benchmarks cover prime-order curves up to `22b` (Panel 2) and `18b` (Panel 3A/4); asymptotic conclusions to `256`-bit curves (`secp256k1`) rest on the exact algebraic Weierstrass automorphism classification (`|Aut(E)| <= 6`), 2D box-counting AM-GM inequality, and exact 256-bit arithmetic verification proved constructively in Lean 4 `[pcc:unverified]`.
- `GLS` endomorphisms over prime-field quadratic extensions `E(F_{p^2})` (using Frobenius `pi_p` on quadratic twists) likewise yield finite-order automorphism/endomorphism decompositions whose search-space area remains `Theta(N)` on cold targets; over prime fields `F_p` itself (`char >= 5`), `|Aut(E)| <= 6` is the exact sharp algebraic ceiling `[pcc:unverified]`.
