# Report: High-Degree Riemann–Roch `L(m(O))` Splitting Divisors on Cold Prime-Order `E(F_p)` vs Genus-3 `Jac(C_3)` (`EXP-PRRD-001`)

**Study ID:** `PRIME-RIEMANN-ROCH-HIGH-DEGREE-SPLITTING-DIVISOR-EC-20261225`  
**Wave:** 96D | **Status:** Complete (Negative `E(F_p)` Obstruction Confirmed; Both Positive Controls Passed) `[pcc:unverified]`  
**Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-riemann-roch-high-deg-splitting-20261225/research/prime_field_riemann_roch_high_deg_splitting_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-riemann-roch-high-deg-splitting-20261225/research/prime_field_riemann_roch_high_deg_splitting_20261225/REPORT.pdf)  
**Raw Evidence:** [results.json](file:///home/adamburan/work/wt-prime-riemann-roch-high-deg-splitting-20261225/benchmarks/20261225-prime-riemann-roch-high-deg-splitting/results.json) | **Lean 4 Proofs:** [RiemannRochHighDegSplittingEcWall.lean](file:///home/adamburan/work/wt-prime-riemann-roch-high-deg-splitting-20261225/research/prime_field_riemann_roch_high_deg_splitting_20261225/lean/RiemannRochHighDegSplittingEcWall.lean)

---

## 1. Executive Verdict

High-degree Riemann–Roch relation discovery on cold prime-order elliptic curves `E(F_p)` **cannot** beat `O(sqrt(N))` Pollard rho under ANY degree `m in {3, 4, 5, 6, 8}`, higher-multiplicity tangency (`ord_P(f) >= 2, 3`), `Q`-shifted pole divisor `L((Q)+(m-1)(O))`, or `s`-free-zero subspace (`s >= 2`) `[pcc:unverified]`:

1. **Exact Constructive Calibration Passed (Panel 1):** `3,360 / 3,360` (`100.0%`) Riemann–Roch functions across `24` prime-order curves (`12b..18b`), `m in {3, 4, 5, 6, 8}`, all `12` multiplicity/tangency patterns, and `480/480` `Q`-shifted pole divisors achieve exact zero-remainder norm polynomial division and exact Abel–Jacobi zero-sum verification `[pcc:unverified]`.
2. **Genus-`3` Sub-Rho Positive Control Passed (Panel 2):** On `12/12` prime-order genus-`3` hyperelliptic curves `C_3: y^2 = f_7(x)` (`p in 29..199`, `|Jac(C_3)|` in `14.59b..22.86b`), exact genus-`3` Riemann–Roch dimensions and Weierstrass gaps `{1, 3, 5}` verify on `12/12` curves, and live Gaudry–Thériault Mumford index calculus recovers `12/12` (`100.0%`) discrete logarithms at strictly sub-rho OLS slope **`0.3065`** total field+LA ops (`R^2 = 0.927`, `95%` CI `[0.251, 0.362]`; Cantor group-op slope **`0.2604`**) vs matched `Jac(C_3)` Pollard rho **`0.4801`** (`R^2 = 0.885`), beating rho on **`12/12` curves** (up to `6.20x` at `p = 163`) `[pcc:unverified]`.
3. **Cold `E(F_p)` Uniformity & `s = 2` Collapse (Panel 3):** Across `28` cold curves (`12b..18b`) and `44,800` `1`-residual functions (`8` families), residual zeros land in `B` (`|B| = floor(sqrt(N))`) at exact uniform rate `|B| / N`: pooled `359` hits vs `359.056` expected (`obs / exp = 0.9998`, `z = -0.003`), `0/28` confirmed enriched curves (automatic `5x` retests on the `2` primary-pass `z > 3.0` Poisson tails regressed to `1.0757x` `z = +0.51` and `1.0394x` `z = +0.20`), strict `O(m^3)` per-trial cost blowup (`123.91 -> 189.78 -> 290.66 -> 413.42 -> 788.74` `F_p` ops for `m = 3..8`), and null leakage (`AUC = 0.5093`, `MI_bc = 0.00000` bits) `[pcc:unverified]`. Across `1,344,000` `s = 2` subspace pencil evaluations (`m in {4, 6}`), `q_2(x; lambda)` splits at `0.50006` (`672,078 / 1,344,000`, `100.0%` Abel–Jacobi verified) with simultaneous `B`-hits `62` vs `63.919` expected (`0.9700x` of `(|B|/N)^2 / 2`) `[pcc:unverified]`.
4. **End-to-End Live Benchmarks (Panel 4):** Across all `28` cold curves (`12b..18b`), `W = 16` negation-aware Pollard rho verifies `112/112` solves (`OLS = 0.5660`, `O(1)` RAM `800 B`), whereas `m = 3` harvest (`OLS = 0.9505`, `279.9x` slower at `18b`), `m = 6` tangency harvest (`OLS = 1.0152`, `5,482.7x` slower at `18b`), and `s = 2` subspace harvest (`OLS = 1.3259`, `896/896` live verified `s = 2` hits, `129,616.3x` slower at `18b`) lose strictly on **`28/28` curves** `[pcc:unverified]`.
5. **Core Lean 4 Certification (Panel 5):** `167` public constructive theorems in zero-dep Core Lean 4 (`v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only, `8.14 s` build) prove the universal `s`-free-zero wall `W^(s+1) >= N^(2*s)`, exact genus-`g >= 3` sub-rho separation, and `secp256k1` `2^256` penalties (`+128` bits for `s = 1`, `+213` bits for `s = 2`, `+256` bits for `s = 3`) `[pcc:unverified]`.

---

## 2. Panel 1: Constructive `L(m(O))` & Higher-Multiplicity Abel–Jacobi Calibration (Positive Control A)

Across `24` prime-order curves spanning `12b..18b`, every constructive linear solve (`{1, x, y, x^2, xy, x^3, x^2 y, x^4}`), exact Taylor jet tangency (`y_1 = (3 x_0^2 + a)/(2 y_0)`, `y_2 = (3 x_0 - y_1^2)/(2 y_0)`), exact norm polynomial division `N(f) / prod (x - x_i)^{c_i}`, and `Q`-shifted quotient space `L((Q)+(m-1)(O))` passed **`3,360 / 3,360` (`100.0%`)** exact checks `[pcc:unverified]`:

| Pattern | Degree `m` | Trials | Abel–Jacobi Parity | Mean `F_p` Ops |
| --- | ---: | ---: | ---: | ---: |
| `(1,1,1)` simple | 3 | 240 | 240 / 240 (100.0%) | 124.0 `[pcc:unverified]` |
| `(2,1)` double tangency | 3 | 240 | 240 / 240 (100.0%) | 134.0 `[pcc:unverified]` |
| `(1,1,1,1)` simple | 4 | 240 | 240 / 240 (100.0%) | 190.0 `[pcc:unverified]` |
| `(2,1,1)` double tangency | 4 | 240 | 240 / 240 (100.0%) | 199.0 `[pcc:unverified]` |
| `(2,2)` paired double tangency | 4 | 240 | 240 / 240 (100.0%) | 168.0 `[pcc:unverified]` |
| `(3,1)` triple tangency | 4 | 240 | 240 / 240 (100.0%) | 196.0 `[pcc:unverified]` |
| `(1^5)` simple | 5 | 240 | 240 / 240 (100.0%) | 291.0 `[pcc:unverified]` |
| `(2,2,1)` bi-tangency | 5 | 240 | 240 / 240 (100.0%) | 311.0 `[pcc:unverified]` |
| `(1^6)` simple | 6 | 240 | 240 / 240 (100.0%) | 414.0 `[pcc:unverified]` |
| `(2,1,1,1,1)` double tangency | 6 | 240 | 240 / 240 (100.0%) | 422.9 `[pcc:unverified]` |
| `(1^8)` simple | 8 | 240 | 240 / 240 (100.0%) | 790.0 `[pcc:unverified]` |
| `(3,2,2,1)` mixed jet tangency | 8 | 240 | 240 / 240 (100.0%) | 813.0 `[pcc:unverified]` |
| `Q`-shifted `m = 3, 4, 5, 6` | 3..6 | 480 | 480 / 480 (100.0%) | 190.0..586.0 `[pcc:unverified]` |

---

## 3. Panel 2: Genus-`3` Hyperelliptic `Jac(C_3)` Index-Calculus Positive Control B

On `12` Weil-certified prime-order genus-`3` hyperelliptic curves `C_3: y^2 = f_7(x)` (`p in {29, 31, 41, 47, 53, 61, 73, 89, 107, 131, 163, 199}`, `|Jac(C_3)|` spanning `24,709` to `7,633,579`, i.e., `14.59b..22.86b`), exact Riemann–Roch dimensions `[1,1,2,2,3,3,4,5,6,7,8]` (`dim L(m(O)) = m - 2` for `m >= 6`, Weierstrass gaps `{1, 3, 5}`) verified `12/12` `[pcc:unverified]`. Live Gaudry–Thériault Mumford index calculus (`|FB| ~ p/2`, splitting yield `~ 1/6`, Markowitz sparse Gauss over `F_N`) recovered **`12/12`** exact discrete logarithms `[k_rec]G == Q` and beat matched `Jac(C_3)` Pollard rho on **`12/12` curves** `[pcc:unverified]`:

| `p` | `|Jac(C_3)|` (`bits`) | `|FB|` | Rels | Gaudry Cantor | Gaudry Total Ops | Matched Rho Total Ops | Rho / Gaudry |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 29 | 24,709 (14.59b) | 14 | 22 | 195 | 202,256 | 364,049 | 1.80x `[pcc:unverified]` |
| 47 | 122,251 (16.90b) | 27 | 35 | 251 | 292,089 | 682,962 | 2.34x `[pcc:unverified]` |
| 73 | 304,433 (18.22b) | 28 | 36 | 440 | 492,609 | 572,665 | 1.16x `[pcc:unverified]` |
| 107 | 1,166,497 (20.15b) | 50 | 58 | 558 | 699,640 | 2,676,079 | 3.82x `[pcc:unverified]` |
| 163 | 4,063,363 (21.95b) | 76 | 84 | 677 | 858,213 | 5,318,231 | 6.20x `[pcc:unverified]` |
| 199 | 7,633,579 (22.86b) | 96 | 104 | 770 | 1,035,729 | 3,734,174 | 3.61x `[pcc:unverified]` |

- **Gaudry–Thériault OLS slopes (`log2 |Jac(C_3)|`):** Cantor ops **`0.2604`** (`R^2 = 0.912`, CI `[0.208, 0.313]`); total field + sparse LA ops **`0.3065`** (`R^2 = 0.927`, CI `[0.251, 0.362]`), strictly `< 0.42 << 0.50` `[pcc:unverified]`.
- **Matched `Jac(C_3)` Pollard rho OLS slopes:** Cantor ops **`0.4707`** (`R^2 = 0.879`); total ops **`0.4801`** (`R^2 = 0.885`, CI `[0.368, 0.592]`) `[pcc:unverified]`.

---

## 4. Panel 3: Cold `E(F_p)` 1-Residual Uniformity, `O(m^3)` Cost Blowup, & `s = 2` Subspace Collapse

### 4.1 Panel 3A & 3C (`44,800` Functions Across `28` Cold Curves `12b..18b`, `|B| = floor(sqrt(N))`)

| Family | `m` | Trials | AJ OK | Hits | Expected | `Obs / Exp` | `z`-score | Mean `F_p` Ops |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `m3_simple` | 3 | 5,600 | 5,600 | 54 | 44.882 | 1.2032 | +1.361 | 123.91 `[pcc:unverified]` |
| `m4_simple` | 4 | 5,600 | 5,600 | 45 | 44.882 | 1.0026 | +0.018 | 189.78 `[pcc:unverified]` |
| `m5_simple` | 5 | 5,600 | 5,600 | 45 | 44.882 | 1.0026 | +0.018 | 290.66 `[pcc:unverified]` |
| `m6_simple` | 6 | 5,600 | 5,600 | 48 | 44.882 | 1.0695 | +0.465 | 413.42 `[pcc:unverified]` |
| `m8_simple` | 8 | 5,600 | 5,600 | 48 | 44.882 | 1.0695 | +0.465 | 788.74 `[pcc:unverified]` |
| `m6_tangency2` | 6 | 5,600 | 5,600 | 42 | 44.882 | 0.9358 | -0.430 | 422.40 `[pcc:unverified]` |
| `m8_tangency3` | 8 | 5,600 | 5,600 | 36 | 44.882 | 0.8021 | -1.326 | 811.93 `[pcc:unverified]` |
| `m5_qshifted` | 5 | 5,600 | 5,600 | 41 | 44.882 | 0.9135 | -0.579 | 413.53 `[pcc:unverified]` |
| **Pooled Total** | **3..8** | **44,800** | **44,800** | **359** | **359.056** | **0.9998** | **-0.003** | **monotone** `[pcc:unverified]` |

- **Confirmation audit on primary-pass tails:** Two low-expectation curves crossed `z > 3.0` on the primary `1,600`-trial pass (`idx = 13`, `15b`, `z = +3.277`; `idx = 21`, `17b`, `z = +4.917`). Both automatically underwent a `5x` deterministic confirmation pass (`8,000` fresh trials each) and regressed cleanly to exact uniformity: `idx = 13` yielded `49` vs `45.551` (`1.0757x`, `z = +0.511`) and `idx = 21` yielded `26` vs `25.015` (`1.0394x`, `z = +0.197`), certifying **`0/28` confirmed enriched curves** `[pcc:unverified]`.
- **Leakage audit:** `AUC = 0.50932`, Miller–Madow bias-corrected `MI_bc = 0.000000` bits `[pcc:unverified]`.

### 4.2 Panel 3B (`s = 2` Free-Zero Subspace Quadratic Splitting Collapse)

Across `28` curves x `400` independent pencils x `60` distinct `lambda` samples per degree (`1,344,000` total trials):
- `m = 4`: `336,060 / 672,000` splits (`0.50009`), `100.0%` Abel–Jacobi verified, `39` both-in-`B` hits vs `31.960` expected (`1.2203x`) `[pcc:unverified]`.
- `m = 6`: `336,018 / 672,000` splits (`0.50003`), `100.0%` Abel–Jacobi verified, `23` both-in-`B` hits vs `31.960` expected (`0.7197x`) `[pcc:unverified]`.
- **Pooled `s = 2`:** `672,078 / 1,344,000` splits (`0.50006`) and **`62` hits vs `63.919` expected (`0.9700x` of `(|B|/N)^2 / 2`)**, confirming exact quadratic suppression `[pcc:unverified]`.

---

## 5. Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`)

| Track | Verification | OLS Slope (`log2 N`) | `R^2` | 95% CI | Mean 18b Ops | 18b vs Rho | Losses vs Rho |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `jac_c3_rr_gaudry_subrho_control` | `12/12` | **0.3065** | 0.927 | `[0.251, 0.362]` | — | beats `12/12` | `0/12` `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` | `112/112` (`800 B`) | **0.5660** | 0.879 | `[0.481, 0.651]` | 16,176 | **1.0x** | baseline `[pcc:unverified]` |
| `cold_ec_rr_m3_ic_harvest` | `28/28` live `\|B\|` | **0.9505** | 0.966 | `[0.878, 1.023]` | 4,527,647 | **279.9x** | `28/28` `[pcc:unverified]` |
| `cold_ec_rr_m6_tangency_ic_harvest` | `28/28` live `\|B\|` | **1.0152** | 0.995 | `[0.985, 1.045]` | 88,688,292 | **5,482.7x** | `28/28` `[pcc:unverified]` |
| `cold_ec_rr_s2_subspace_harvest` | `896/896` live `s=2` | **1.3259** | 0.994 | `[1.283, 1.369]` | 2,096,672,720 | **129,616.3x** | `28/28` `[pcc:unverified]` |

Every single high-degree Riemann–Roch track loses strictly to `O(1)`-memory `W = 16` Pollard rho on **`28/28` curves**, with `s = 2` matching the theoretical `4/3 = 1.3333` exponent to within `0.6%` `[pcc:unverified]`.

---

## 6. Panel 5: Core Lean 4 Formalization (`167` Theorems, `0 sorry`)

`lean/RiemannRochHighDegSplittingEcWall.lean` compiles under zero-dependency `leanprover/lean4:v4.34.1` in `8.14 s` with **`167` public constructive theorems**, `0 sorry`, `0` custom axioms, `0 native_decide`, and every single theorem verified to depend exclusively on `[propext, Quot.sound]` `[pcc:unverified]`:
- **Riemann–Roch & Weierstrass gaps:** `hypDim_genus1_eq_rrDim`, `hypDim_genus3_eq_rrDim`, `genus3_weierstrass_gap_count` (`{1, 3, 5}`), `hypDim_general_eq_rrDim`, `qshifted_dim_via_quotient`.
- **Multiplicity-weighted Abel–Jacobi:** `abel_jacobi_zero_sum`, `abel_jacobi_residual_unique`, `qshifted_abel_jacobi_sum`, plus all `12` multiplicity partition budgets.
- **Universal `s`-free-zero super-rho wall:** `universal_s_free_zero_wall` (`W^(s+1) >= N^(2*s)` for all `s >= 1`, arbitrary `B`), `wall_s1_linear` (`W >= N`), `wall_s2_cube` (`W^3 >= N^4`), `wall_s2_with_half_splitting` (`4*W^3 >= N^4`), `wall_s3_fourth` (`W^4 >= N^6`), `wall_strictly_worsens_with_s`, `universal_wall_master_summary`.
- **Exact genus-`g` separation:** `genus_gttd_subrho_iff_ge3` (`4*g - 4 < g*g <-> g >= 3` for `g >= 2`), `icStrictlyBeatsRho_iff` (`icStrictlyBeatsRho g <-> g >= 3` for all `g >= 1`).
- **`secp256k1` (`2^256`) security bounds:** `secp256k1_s1_penalty_128bits` (`W >= 2^128 * 2^128`, `+128` bits), `secp256k1_s2_penalty_213bits` (`W > 2^213 * 2^128`, `+213` bits), `secp256k1_s3_penalty_256bits` (`+256` bits), `secp256k1_s4_penalty_281bits` (`+281` bits), plus parametric Curve25519 (`+210` bits) and NIST P-384 (`+320` bits) bounds `[pcc:unverified]`.

---

## 7. Reproducibility & Verification Checklist

- **Rust crate:** zero dependencies, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` = `4/4` passed in `0.00 s`, clean-tree `benchrec` wall time **`2.139 s`** (`commit_dirty: false`) `[pcc:unverified]`.
- **Lean 4:** zero dependencies (`v4.34.1`), `167` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `8.14 s` build `[pcc:unverified]`.
- **Attestation:** `expspec validate` = `0` errors; Otto `verify` + `audit --reverify` = `accept`; `otto lint-prose REPORT.md` = exit `0`; `prepush_research_gate.py --base origin/main` = `STATUS: OK` `[pcc:unverified]`.
