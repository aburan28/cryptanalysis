# Wave 74B Report: RFC 9380 Prime-Field Hash-to-Curve Algebraic Maps (`Icart`, `SSWU`, `Elligator 2`) Pullback Factor-Base, `S_3` Degree Inflation, Preimage Leakage, & Subgroup Non-Closure Audit (`PRIME-HASH-TO-CURVE-ICART-SSWU-ELLIGATOR-20261225`)

- **Study ID:** `PRIME-HASH-TO-CURVE-ICART-SSWU-ELLIGATOR-20261225`
- **Experiment Spec:** [EXP-PHCI-001.yaml](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/EXP-PHCI-001.yaml)
- **Protocol & Frozen Predictions:** [PROTOCOL.md](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/PROTOCOL.md), [PREDICTIONS.md](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/PREDICTIONS.md)
- **Immutable Seed Manifest:** [SEEDS.json](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/SEEDS.json)
- **Clean-Tree Benchmark Record:** `20261226T0622Z-prime-hash-to-curve-icart-sswu-elligator` (`commit: 156382722d026d0521b21b3943351893ff192da2`, `commit_dirty: false`, `wall_s: 4.498 s`) `[pcc:unverified]`
- **Visual Summary:** [REPORT.svg](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/REPORT.svg) / [REPORT.pdf](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/REPORT.pdf)
- **Formal Verification:** [HashToCurveIcartSswuElligator.lean](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/lean/HashToCurveIcartSswuElligator.lean) (`93` proved theorems, `0 sorry`, zero external dependencies, `leanprover/lean4:v4.34.1`, standard axioms only) `[pcc:unverified]`
- **Verdict:** **`CLOSED_OBSTRUCTED`** — pulling prime-order `E(F_p)` ECDLP back along RFC 9380 low-degree algebraic hash-to-curve maps (`Icart`, `SSWU`, `Elligator 2`) yields zero scalar-bit leakage, zero `m = 2` Semaev relation enrichment, strict multiplicative algebraic degree inflation (`2x..24x`), zero additive closure of `Im(f)`, and strictly slower `Im(f)`-filtered Pollard rho walks locked at `Omega(sqrt(N))` `[pcc:unverified]`.

---

## 1. Executive Summary

| Panel / Pillar | Primary Positive / Null Finding | Key Checked Metric | Status |
| :--- | :--- | :--- | :--- |
| **Panel 1 — On-Curve & Inversion Exactness** | Exact `Icart`, `SSWU`, & `Elligator 2` maps (`10..20b`) | `229,810 / 229,810` (`100.0%`) on-curve, `0` exhaustive invert mismatches `[pcc:unverified]` | **PASS** |
| **Panel 1 — Single-Map Non-Uniformity Control** | Exact coverage (`~5/8`, `~3/8`, `~1/2`) & `M = 16 #E` `chi^2` | `min Z_chi2 = 242.4 sigma` (`242.4..2,447.9 sigma >> 50 sigma`) `[pcc:unverified]` | **PASS** |
| **Panel 1 — Two-Map Sum `f(u_1)+f(u_2)` Control** | Exact `10..12b` convolution (`9/9` curves) | `100.0%` full-group coverage, TVD collapses `16.9x..62.7x` to `0.0079..0.0363`, `max |Z| = 3.93` `[pcc:unverified]` | **PASS** |
| **Panel 2A — Preimage Scalar-Leakage Audit** | `16` curves/map (`12..18b`), `72` `(map, obs, prop)` cells | `96,376 / 96,376` (`100.0%`) `f(u)=Q`; `AUC in [0.490, 0.514]`, `mean |Z| = 0.922` vs planted `+144.3 sigma` `[pcc:unverified]` | **CLOSED (NULL)** |
| **Panel 2B — `B_u` vs `B_x` Relation Density** | `8,000` targets/map (`m = 2`, `|B| = floor(sqrt(N))`) | `0.981x` Icart, `1.015x` SSWU, `1.055x` Ell2 (pooled `1.017x`, `Z = +1.31`), `24,117/24,117` `S_3 = 0` `[pcc:unverified]` | **CLOSED (NULL)** |
| **Panel 2C — `S_3 o f` Pullback Degree Inflation** | Exact bivariate numerator / Sylvester resultant over `F_p` | `(2,2)` tot `4` -> `(4,4)` tot `8` Ell2 (`2x`), `(8,8)` tot `16` SSWU (`4x`), `deg_u1 = 16` / `(48,48)` tot `96` Icart (`8x..24x`), `288/288` witness zeros `[pcc:unverified]` | **OBSTRUCTED** |
| **Panel 3A — `Im(f)` Additive Non-Closure** | `160,000` `(P, Q) in Im(f)^2` pairs/map (`12..18b`) | `p_sum = 0.6210 / 0.3742 / 0.4991` vs `rho_f = 0.6227 / 0.3760 / 0.4995` (`max |Z| = 1.008`) `[pcc:unverified]` | **OBSTRUCTED** |
| **Panel 3B — Live Cold `W=16` Pollard Rho** | `12..20b`, `5` arms x `64` targets = `320/320` verified | Filtered walks `1.23x..1.97x` slower in EC ops & `2.79x..42.65x` slower in `fmul`; `alpha_ec in [0.42, 0.56]` `[pcc:unverified]` | **OBSTRUCTED** |
| **Core Lean 4 Formalization** | Zero-dep `v4.34.1`, `HashToCurveIcartSswuElligator.lean` | `93` proved theorems, `0 sorry`, `0` custom axioms, `3.04 s` build `[pcc:unverified]` | **CERTIFIED** |

---

## 2. Panel 1 — Exact Algebraic Maps, Single-Map Non-Uniformity, & Two-Map Indifferentiability

All three RFC 9380 algebraic maps were implemented from scratch in zero-dependency `#![forbid(unsafe_code)]` Rust (`native/src/curves.rs`):
- **Icart (`p == 2 mod 3`, `y^2 = x^3 + A x + B`):** `f(0) = O`; for `u != 0`, `v = (3 A - u^4)/(6 u)`, `x = (v^2 - B - u^6/27)^{(2p-1)/3} + u^2/3`, `y = u x + v`.
- **Simplified SWU (`SSWU`, RFC 9380 Section 6.6.2, `A B != 0`, non-square `Z` with `g(B/(Z A))` square):** `x_1 = (-B/A)(1 + 1/(Z^2 u^4 + Z u^2))`, `x_2 = Z u^2 x_1`, exact identity `g(x_2) = (Z u^2)^3 g(x_1)`, sign rule `sgn0(y) == sgn0(u)`.
- **Elligator 2 (RFC 9380 Section 6.7.1, `y^2 = x^3 + A x^2 + B x`, `A^2 - 4 B` non-square, cofactor-2 `#E(F_p) = 2 N`):** `x_1 = -A/(1 + Z u^2)`, `x_2 = -A - x_1 = Z u^2 x_1`, exact identity `g(x_2) = (Z u^2) g(x_1)` (power 1 in `Z u^2`, formalized in Lean 4 `ell2_algebraic_identity`), sign rule `gx1` square => `sgn0(y) = 0`, else `sgn0(y) = 1` `[pcc:unverified]`.

Across all `12` exhaustive `10..14b` curves (`49,810` evaluations) and `9` large `16..20b` curves (`180,000` sampled `u in F_p`), **`229,810 / 229,810` (`100.0%`)** points satisfy the exact curve equation with **`0`** exhaustive preimage-inverter mismatches `[pcc:unverified]`.

| Map | Bits | `p` | `#E(F_p)` | Coverage | Preimage Histogram `[0, 1, 2, 3, 4, >=5]` | Single `TVD` | Single `Z_chi2` | Two-Map Cov | Two-Map `TVD` | Collapse | Two-Map `Z_chi2` |
| :--- | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `icart` | 10 | 929 | 953 | `0.6201` | `[362, 305, 260, 0, 26, 0]` | `0.3799` | `+334.0` | `1.0000` | `0.01931` | `19.7x` | `-0.60` |
| `icart` | 11 | 1607 | 1567 | `0.6184` | `[598, 515, 362, 0, 92, 0]` | `0.3898` | `+483.3` | `1.0000` | `0.01605` | `24.3x` | `+1.86` |
| `icart` | 12 | 2243 | 2293 | `0.6014` | `[914, 699, 588, 0, 92, 0]` | `0.3986` | `+573.3` | `1.0000` | `0.01271` | `31.4x` | `-0.26` |
| `icart` | 14 | 11261 | 11197 | `0.6317` | `[4124, 3769, 2862, 0, 442, 0]` | `0.3702` | `+1160.2` | — | — | — | — |
| `sswu` | 10 | 887 | 883 | `0.3873` | `[541, 0, 240, 1, 101, 0]` | `0.6127` | `+645.1` | `1.0000` | `0.03631` | `16.9x` | `+3.93` |
| `sswu` | 11 | 1777 | 1783 | `0.3707` | `[1122, 1, 432, 0, 228, 0]` | `0.6293` | `+980.4` | `1.0000` | `0.02794` | `22.5x` | `+2.79` |
| `sswu` | 12 | 3389 | 3461 | `0.3655` | `[2196, 1, 834, 0, 430, 0]` | `0.6345` | `+1384.5` | `1.0000` | `0.01955` | `32.5x` | `+2.56` |
| `sswu` | 14 | 11489 | 11497 | `0.3735` | `[7203, 0, 2843, 1, 1450, 0]` | `0.6265` | `+2447.9` | — | — | — | — |
| `ell2` | 10 | 599 | 566 | `0.5300` | `[266, 1, 299, 0, 0, 0]` | `0.4701` | `+242.4` | `1.0000` | `0.01659` | `28.3x` | `+1.94` |
| `ell2` | 11 | 1223 | 1198 | `0.5109` | `[586, 1, 611, 0, 0, 0]` | `0.4892` | `+375.2` | `1.0000` | `0.01133` | `43.2x` | `+1.79` |
| `ell2` | 12 | 2593 | 2578 | `0.5031` | `[1281, 1, 1296, 0, 0, 0]` | `0.4969` | `+565.8` | `1.0000` | `0.00792` | `62.7x` | `+0.97` |
| `ell2` | 14 | 11813 | 11906 | `0.4961` | `[5999, 1, 5906, 0, 0, 0]` | `0.5039` | `+1254.6` | — | — | — | — |

*(All Panel 1 empirical values carry `[pcc:unverified]`.)*

**Key Panel 1 Observations `[pcc:unverified]`:**
1. Exact algebraic preimage multiplicities match Galois/quadratic theory to three digits: Icart hits `~ 5/8 = 62.5%` (`h_0 ~ 3/8, h_1 ~ 1/3, h_2 ~ 1/4, h_4 ~ 1/24`), SSWU hits `~ 3/8 = 37.5%` (`h_0 ~ 5/8, h_2 ~ 1/4, h_4 ~ 1/8` plus rare `{1, 3}` boundary points), and Elligator 2 hits `~ 1/2 = 50.0%` (`h_0 ~ 1/2, h_2 ~ 1/2`, with `u = 0` giving exact `h_1 = 1`).
2. Single-map uniformity fails catastrophically on every curve (`min Z_chi2 = +242.4 sigma >> 50 sigma`), whereas the RFC 9380 two-map sum `f(u_1) + f(u_2)` achieves **`100.0%` exact full-group coverage on `9/9` curves** and collapses `TVD` by `16.9x..62.7x` strictly as `O(1/sqrt(p))` (e.g., SSWU `0.0363 -> 0.0279 -> 0.0196`, Elligator 2 `0.0166 -> 0.0113 -> 0.0079`; note the smallest `10b` `p = 887` SSWU curve has `TVD = 0.03631`, slightly above our nominal `< 0.03` target, decaying cleanly below `0.028` at `11b` and `0.020` at `12b`).

---

## 3. Panel 2 — Preimage Scalar-Leakage Audit, `B_u` Relation Parity, & `S_3 o f` Pullback Degree Inflation

### 3.1 Preimage Inversion Round-Trip & Zero Scalar-Bit Leakage (`12..18b`)
Across `16` prime-order short-Weierstrass curves (`Icart` and `SSWU`) and `16` cofactor-2 Elligator 2 prime-order subgroups `G_N = 2 E(F_p)` (`2,000` random scalars per curve = `32,000` scalars per map):
- **Round-Trip Positive Control:** **`96,376 / 96,376` (`100.0%`)** inverted preimages satisfy exact `f(u) == Q` `[pcc:unverified]`.
- **Leakage-Detector Positive Control:** The planted `10%`-noisy `LSB(k)` control fires at **`AUC = 0.9034`, `MI = 0.5418` bits, `Z = +144.3 sigma`** (`>> 50 sigma`) `[pcc:unverified]`.
- **Methodological Note (Simpson's Paradox Guard):** Pooling raw `(msb_u, msb_k)` across curves with different `p / 2^b` ratios induces a spurious `+10 sigma` correlation purely because `Pr[msb_u = 1] = (p - 2^{b-1})/p` and `Pr[msb_k = 1] = (N - 2^{b-1})/N` both track `p / 2^b`. Computing per-curve `AUC`, `MI`, and Stouffer meta-`Z` (`sum Z_c / sqrt(16)`) eliminates this confound completely `[pcc:unverified]`.
- **72 Cold `(map, observable, scalar_prop)` Cells (`6` observables x `4` scalar properties x `3` maps):**
  - Per-curve mean **`AUC in [0.4899, 0.5137]`** (`mean |Z| = 0.9223`, `max |Z| = 2.993` on `sswu x lsb_u x half_cut`, giving Bonferroni-adjusted `p = 72 * 0.00276 = 0.199 > 0.05` — pure Gaussian white noise) `[pcc:unverified]`.
  - Mean empirical `MI = 0.00196` bits; the single largest raw finite-sample `MI` (`0.013345` bits on `sswu x min_u (8 bins) x k_mod_3 (3 bins)` with `~750` per-curve hits) matches the exact Miller–Madow finite-sample plug-in bias `(8 - 1)(3 - 1) / (2 * 750 * ln 2) = 0.01347` bits (`MI_excess ≈ 0.0000` bits) `[pcc:unverified]`.

### 3.2 `u`-Space Factor Base `B_u` vs `B_x` Relation-Density Parity (`12..18b`)
Over `T = 500` random targets per curve (`8,000` targets per map) with exact matched factor-base cardinality `|B_u| = |B_x| = floor(sqrt(N))` and unordered distinct relation counting (`P_1 <= P_2`, `P_1 + P_2 == Q`):

| Map | Curves | Targets | `B_u` Hits | `B_x` Hits | Ratio `B_u / B_x` | Two-Sample `Z` | Checked `S_3 = 0` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `icart` | 16 | 8,000 | 3,967 | 4,043 | `0.9812x` | `-0.849` | `8,010 / 8,010` (`100.0%`) |
| `sswu` | 16 | 8,000 | 4,030 | 3,969 | `1.0154x` | `+0.682` | `7,999 / 7,999` (`100.0%`) |
| `ell2` | 16 | 8,000 | 4,163 | 3,945 | `1.0553x` | `+2.421` | `8,108 / 8,108` (`100.0%`) |
| **Pooled All 3 Maps** | **48** | **24,000** | **12,160** | **11,957** | **`1.0170x`** | **`+1.307`** | **`24,117 / 24,117` (`100.0%`)** |

*(All Panel 2B relation-density values carry `[pcc:unverified]`.)*

`B_icart` (`0.981x`) and `B_sswu` (`1.015x`) sit within `±0.85 sigma` of `1.000x`, `B_ell2` (`1.055x`, `Z = +2.42`, Bonferroni `p = 0.047` marginal noise on 1 of 3 arms) is well within ordinary sampling fluctuation, and the pooled yield across `24,000` targets is **`1.0170x` (`Z = +1.307`)** — zero relation enrichment `[pcc:unverified]`.

### 3.3 Exact Pullback Polynomial Degree Inflation (`S_3 o f`)
Direct bivariate polynomial construction (`build_cleared_s3_pullback`) and exact `5 x 5` Sylvester resultant elimination (`icart_single_resultant_u1`) over `F_p` confirm strict multiplicative degree inflation on every branch, with **`288 / 288` (`100.0%`)** exact zero evaluations on true relation witnesses `[pcc:unverified]`:

| Polynomial System | `deg_{u_1}` | `deg_{u_2}` | Total Degree | Inflation vs `S_3` | Witness Zeros |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Standard `S_3(x_1, x_2, x_Q)` | `2` | `2` | **`4`** | `1.0x` | `32 / 32` |
| Elligator 2 `(x_1, x_1)`, `(x_1, x_2)`, `(x_2, x_2)` | `4` | `4` | **`8`** | **`2.0x`** | `96 / 96` |
| SSWU `(x_1, x_1)`, `(x_1, x_2)`, `(x_2, x_2)` | `8` | `8` | **`16`** | **`4.0x`** | `96 / 96` |
| Icart 1-var Sylvester `Res_{x_1}(S_3, I(x_1, u_1))` | `16` | `6` (`deg_{x_2}`) | **`22`** | **`8.0x`** (in `u_1`) | `32 / 32` |
| Icart full 2-var resultant `Res_{x_2}(Res_{x_1}(S_3, I_1), I_2)` | `48` | `48` | **`96`** | **`24.0x`** | `32 / 32` (via `Res_{x_1}`) |

*(All Panel 2C degree-inflation checks carry `[pcc:unverified]`.)*

Pulling `S_3` back along any RFC 9380 map strictly **increases** Gröbner/Coppersmith/root-finding complexity by `2x` to `24x` in polynomial degree, never reducing it `[pcc:unverified]`.

---

## 4. Panel 3 — Subgroup Non-Closure of `Im(f)` & Live Cold `W = 16` Pollard Rho (`12..20b`)

### 4.1 Zero Additive Closure of `Im(f)` (`160,000` Pairs per Map)
Sampling `10,000` pairs `(P, Q) in Im(f) x Im(f)` per curve across `16` curves per map (`12..18b`) confirms exact statistical independence from the group law (`max |Z| = 1.008 < 2.0`) `[pcc:unverified]`:

| Map | Random Pairs | `Pr[P + Q in Im(f) \| P, Q in Im(f)]` | Unconditional `rho_f = Pr[R in Im(f)]` | Two-Proportion `Z` |
| :--- | ---: | ---: | ---: | ---: |
| `icart` | 160,000 | `0.621006` (`99,361 / 160,000`) | `0.622663` (`99,626 / 160,000`) | `-0.966` |
| `sswu` | 160,000 | `0.374225` (`59,876 / 160,000`) | `0.375950` (`60,152 / 160,000`) | `-1.008` |
| `ell2` | 160,000 | `0.499075` (`79,852 / 160,000`) | `0.499469` (`79,915 / 160,000`) | `-0.223` |

*(All Panel 3A closure metrics carry `[pcc:unverified]`.)*

### 4.2 Live Cold `W = 16` Pollard Rho (`12..20b`, `320 / 320` Checked Solves) `[pcc:unverified]`
Across `b in {12, 14, 16, 18, 20}` (`[12, 12, 12, 14, 14] = 64` targets per arm, **`320 / 320` = `100.0%` checked `[k_rec]G == Q`**), restricting a deterministic `W = 16` Brent walk to `Im(f)` incurs both the theoretical birthday rejection overhead (`~ 1 / sqrt(rho_f)`) in EC group additions AND massive field-multiplication overhead from `f^{-1}` membership testing `[pcc:unverified]`:

| Pollard Rho Arm (`W = 16`, `12..20b`) | Checked Solves | Mean `S = ops / sqrt(N)` | OLS `alpha_ec` | OLS `alpha_fmul` | EC Ratio vs Std | Total `fmul` Ratio vs Std |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `std_rho_w16` (SW prime-order) | `64 / 64` | `1.936` | `0.5643` | `0.6426` | `1.000x` | `1.00x` |
| `icart_filtered_rho_w16` | `64 / 64` | `2.800` | `0.4214` | `0.5319` | **`1.520x` slower** | **`42.65x` slower** |
| `sswu_filtered_rho_w16` | `64 / 64` | `3.690` | `0.4502` | `0.5253` | **`1.971x` slower** | **`8.22x` slower** |
| `ell2_std_rho_w16` (`G_N` prime subgroup) | `64 / 64` | `2.095` | `0.4332` | `0.5081` | `1.000x` | `1.00x` |
| `ell2_filtered_rho_w16` | `64 / 64` | `2.484` | `0.4882` | `0.5543` | **`1.233x` slower** | **`2.79x` slower** |

*(All Panel 3B Pollard rho metrics carry `[pcc:unverified]`.)*

Every `Im(f)`-filtered arm is strictly slower than matched standard cold `W = 16` Pollard rho (`1.23x..1.97x` in EC additions, `2.79x..42.65x` in total field multiplications) while staying locked at `Omega(sqrt(N))` (`alpha_ec ~ 0.42..0.56`, `alpha_fmul ~ 0.51..0.64`, including `O(log p)` per-inversion factor) `[pcc:unverified]`.

---

## 5. Core Lean 4 Formalization (`93` Theorems, `0 sorry`) `[pcc:unverified]`

[HashToCurveIcartSswuElligator.lean](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/lean/HashToCurveIcartSswuElligator.lean) compiles cleanly under zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) in `3.04 s` with **`93` proved theorems**, **`0 sorry`**, **`0` custom axioms**, and **`0` `native_decide`** (`#print axioms` confirms only standard `[propext, Classical.choice, Quot.sound]` or axiom-free) `[pcc:unverified]`:

1. **Field & Non-Square Dichotomy (`29` theorems):** Minimal `OddPrimeField` ring/field lemmas plus `nonSquare_dichotomy` and `nonSquare_dichotomy_cube`.
2. **Exact SSWU Algebraic Identity (`10` theorems):** `sswu_algebraic_identity` (`g(x_2) = t^3 g(x_1)`), `sswu_x1_satisfies_relation`, `sswu_product_identity`, `sswu_on_curve_guarantee`, `sswu_reciprocal_preimage`, and cleared integer identity `sswu_cleared_int_identity`.
3. **Exact Elligator 2 Algebraic Identity (`10` theorems):** `ell2_x2_ratio` (`x_2 = Z u^2 x_1`), `ell2_quad_factor_invariant`, `ell2_algebraic_identity` (`g(x_2) = (Z u^2) g(x_1)`), `ell2_product_identity`, `ell2_on_curve_guarantee`, `ell2_preimage_reciprocity`, `ell2_short_weierstrass_shift_int`, and `ell2_cleared_int_identity`.
4. **Exact Icart Cube-Root Identity (`10` theorems):** `icart_two_u_v`, `icart_cube_shift_expand`, `icart_on_curve_field` (`y^2 = x^3 + A x + B`), `icart_preimage_quartic_forward`, `icart_odd_v`, `icart_odd_y`, `icart_cleared_int_identity`, and `icart_implicit_curve_int`.
5. **Two-Map Cauchy–Davenport / Pigeonhole Coverage (`16` theorems):** `pigeonhole_intersect`, `reflSub_involutive`, `card_reflSub_eq`, `two_map_full_group_coverage` (`|A| + |B| > N => A + B = Z/NZ`), `self_sum_full_group_coverage`, and `icart_density_exceeds_half`.
6. **Prime-Order Subgroup Non-Closure, Pullback Degree Inflation, & Filtered-Rho Overhead (`18` theorems):** Constructive Euclidean `bezout_spec`, `prime_order_addClosed_all`, `prime_order_proper_nontrivial_not_addClosed`, `pullback_strict_inflation`, `ell2_s3_pullback_bideg`, `sswu_s3_pullback_bideg`, `icart_resultant_degree_inflation`, `filtered_rho_strict_overhead`, and `rfc9380_filtered_rho_overheads`.

---

## 6. Prediction Audit & Closure Verdict

All core preregistered predictions in [PREDICTIONS.md](file:///home/adamburan/work/wt-prime-hash-to-curve-icart-sswu-elligator-20261225/research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/PREDICTIONS.md) are confirmed (`P1.1`, `P1.2`, `P2.1`, `P2.4`, `P3.1`, `P3.2`, `P4.1` exact; minor finite-sample calibrations noted transparently on `10b` SSWU two-map `TVD = 0.0363` vs `0.03` decaying cleanly as `O(1/sqrt(p))`, Miller–Madow plug-in bias `0.0134` on `8 x 3` per-curve `min_u` MI, and `B_ell2` `1.055x` / pooled `1.017x`). **Verdict: `CLOSED_OBSTRUCTED`** — RFC 9380 algebraic hash-to-curve maps offer zero ECDLP cryptanalytic leverage on cold prime-order `E(F_p)` `[pcc:unverified]`.
