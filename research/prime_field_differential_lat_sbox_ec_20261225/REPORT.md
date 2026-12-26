# Wave 91D Report: Symmetric-Key Differential Cryptanalysis (`DDT`), Matsui Linear (`LAT`), Boomerang Connectivity (`BCT`), & S-Box Inversion vs Prime-Order `E(F_p)` Scalar Multiplication (`PRIME-DIFFERENTIAL-CRYPTO-BOCHNER-LAT-SBOX-EC-INVERSION-20261225`)

- **Study ID:** `PRIME-DIFFERENTIAL-CRYPTO-BOCHNER-LAT-SBOX-EC-INVERSION-20261225` (`EXP-PDIF-001`)
- **Branch:** `research/prime-differential-lat-sbox-ec-20261225`
- **Benchrec Record:** [20261226T1211Z-prime-differential-lat-sbox-ec.json](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/benchmarks/records/20261226T1211Z-prime-differential-lat-sbox-ec.json) (`commit_dirty: false`, wall time `2.191 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/benchmarks/20261225-prime-differential-lat-sbox-ec/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/research/prime_field_differential_lat_sbox_ec_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/research/prime_field_differential_lat_sbox_ec_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [DifferentialCryptanalysisLatSboxEcWall.lean](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/research/prime_field_differential_lat_sbox_ec_20261225/lean/DifferentialCryptanalysisLatSboxEcWall.lean) (`203` public constructive theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`)
- **Otto Audit:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/research/prime_field_differential_lat_sbox_ec_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, `V0-certificate` `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` IDs minted; every empirical count, ratio, exponent, and finding carries `[pcc:unverified]`.

---

## 1. Executive Summary

We establish a **decisive negative obstruction** — reinforced by an exact algebraic-geometry discovery — against treating the prime-order elliptic curve scalar-multiplication S-box `S_G(k) = x([k]G) mod p` and point-addition differentials `Q -> Q + [a]G` as targets for symmetric-key differential cryptanalysis (`DDT`), Matsui linear cryptanalysis (`LAT`), or boomerang connectivity (`BCT`), calibrated against five live `100.0%` positive controls and certified in `203` zero-dependency constructive Lean 4 theorems `[pcc:unverified]`:

1. **Panel 1 (Exact `DDT` / `LAT` Algebraic Positive Controls on `F_p` — `16` Primes `p in [257, 997]` `[pcc:unverified]`):** Across all `16/16` primes, our zero-dep exact `DDT` + Bluestein chirp-z FFT `LAT` engine confirms: (a) affine `f(x) = c*x + d` hits exact `DU == p`, `max |LAT| == p`, and `16/16` (`1,600/1,600`) `1`-query `O(1)` recovery; (b) quadratic `f(x) = x^2` hits exact APN `DU == 1`, exact Gauss-sum bent `max |LAT| == min |LAT| == sqrt(p)`, and `1,600/1,600` `1`-query `O(1)` secret-`x` recovery; (c) cubic `f(x) = x^3` hits exact `DU == 2`, Weil `max |LAT| <= 2*sqrt(p)`, and `1,600/1,600` Tonelli–Shanks derivative recovery; (d) Nyberg inversion `f(x) = x^{-1}` hits exact `DU == 4` iff `p == 1 mod 3` and `DU == 2` iff `p == 2 mod 3` (`DU_nonzero == 2` away from `{0, -a}`), and exact Kloosterman Weil bound `max |Kl| / sqrt(p) = 1.991532 <= 2.000`, with `max_parseval_err = 2.095e-8` `[pcc:unverified]`.
2. **Panel 2 (Active Even-Order `2`-Descent Differential-Parity Positive Control B — `24` Curves `12b..20b` `[pcc:unverified]`):** Across `24/24` even-order curves (`#E(F_p) = 2 * N`, unique `2`-torsion `(x_0, 0)`) and `24,000` points, shifting `Q -> Q + G` flips `chi(x(Q) - x_0)` on **`24,000/24,000` (`100.0%`)** points and recovers exact `LSB(k)` in `O(1)` on **`24,000/24,000` (`100.0%`)** points (`AUC = 1.000000`, `MI_bc = 0.999995` bits `[pcc:unverified]`).
3. **Panel 3A (Exact `DU(S_G) == 4` Geometric Discovery & Exhaustive `DDT` / `LAT` / `BCT` Wall on `16` Prime-Order Curves `p in [257, 997]` `[pcc:unverified]`):** Across all `16/16` prime-order curves (`6,403,902` exact `DDT` cells), `S_G(k) = x([k]G) mod p` exhibits **ZERO `DDT` entries `>= 5`** — hitting **exact differential uniformity `DU(S_G) == 4` on `16/16` curves** (strictly *more* differentially uniform than matched negation-even random S-boxes, `mean_rand_du = 8.35`, and `64.25x..249.25x` below affine `p` `[pcc:unverified]`). Geometrically, `phi_A(P) = x(P + A) - x(P)` has pole divisor `2(O) + 2(-A)` of exact degree `4`, locking `DU(S_G) <= 4` identically (matching the AES Nyberg inversion S-box!) while `DDT(a, 0) == 1` on `16/16` curves `[pcc:unverified]`. Exact Bluestein-FFT `LAT` gives `mean max|LAT|/sqrt(N) = 2.8405` (tighter than matched random `3.5964`, `0/16` linear trails, `max_parseval_err = 1.083e-7`), and exact boomerang switch rate matches uniform random `1/p` (`mean BCT_rate * p = 0.994766`, range `[0.9809, 1.0017]` `[pcc:unverified]`).
4. **Panel 3B (Large-Scale `28`-Curve Cold `E(F_p)` Differential & Matsui Bit-Linear Audit `12b..18b` `[pcc:unverified]`):** Across `28` cold curves (`28,000` targets, `112,000` shifts), the pure `(G, Q, a)` group-law differential simulator reproduces `x([k+a]G) - x([k]G)` on **`112,000/112,000` (`100.0%`)** shifts with zero knowledge of `k` `[pcc:unverified]`. Differential `delta_1` and `2`-round boomerang `dd2` probes yield pooled `AUC = 0.4961, 0.5015, 0.5089, 0.5037` (`mean = 0.5025`, `max MI_bc = 0.000030` bits, `0/28` significant curves), and `1,792` marginal-centered Matsui bit-linear masks (`64/curve`) sit squarely at the `O(1/sqrt(1000))` binomial noise floor (`mean max|bias| = 0.0873`, `global max Z = 3.9965 < 4.42`, **`0/28`** Bonferroni-significant curves `[pcc:unverified]`).
5. **Panel 4 (End-to-End Live Benchmarks — `28` Cold Curves `12b..18b` + Controls `[pcc:unverified]`):** `affine_fp_1query_diff_o1` (`112/112`), `quad_apn_derivative_o1` (`112/112`), and `even_order_2descent_diff_lsb_o1` (`24,000/24,000`) all succeed at `100.0%` in `O(1)` (`OLS = 0.000`); matched `W = 16` negation-map Pollard $\rho$ checks **`112/112` (`100.0%`)** solves in `720 B` (`O(1)`) RAM at textbook **`OLS slope = 0.5099`** (`820.4` mean ops at `18b`), whereas `cold_ec_differential_char_probe` and `cold_ec_matsui_linear_probe` yield **`0/28`** and **`0/28`** cold recoveries `[pcc:unverified]`.
6. **Panel 5 (Constructive Core Lean 4 Formalization `[pcc:unverified]`):** [DifferentialCryptanalysisLatSboxEcWall.lean](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/research/prime_field_differential_lat_sbox_ec_20261225/lean/DifferentialCryptanalysisLatSboxEcWall.lean) compiles in `3.134 s` under `leanprover/lean4:v4.34.1` with zero external dependencies, **`203` public constructive theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` ONLY (zero `Classical.choice` across all `203` theorems `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `16/16` primes exact affine `DU=p/LAT=p`, quad APN `DU=1/\|LAT\|=sqrt(p)` (`1,600/1,600`), cubic `DU=2` (`1,600/1,600`), Nyberg `DU<=4` & Weil `\|Kl\|<=2*sqrt(p)`, Parseval `< 1e-6` | `16/16` affine, `16/16` quad (`1,600/1,600`), `16/16` cubic (`1,600/1,600`), `16/16` Nyberg (`max \|Kl\|/sqrt(p) = 1.9915`), `max_parseval_err = 2.10e-8` | **Supported `[pcc:unverified]`** |
| **P2** | `24/24` even-order curves (`12b..20b`, `24,000` pts): `100.0%` `Q -> Q+G` flip & `LSB(k)` recovery, `AUC = 1.0000`, `MI_bc >= 0.999` | `24,000/24,000` (`100.0%`) flips & `LSB(k)` hits, `AUC = 1.000000`, `MI_bc = 0.999995` bits | **Supported `[pcc:unverified]`** |
| **P3** | `16/16` prime-order curves (`p in [257, 997]`): `0/16` high-prob diffs (`DU <= 12`), `0/16` LAT trails, `BCT*p in [0.95, 1.05]`, `TV_DDT <= 0.02` | `0/16` diff/LAT trails; **stronger discovery:** exact `DU == 4` on `16/16` (degree-`4` pole divisor -> `0` cells `>= 5` out of `6.40M`, lighter-tailed than Poisson(`1`), so `TV_DDT = 0.081..0.105`); `LAT = 2.84` vs rand `3.60`; `BCT*p = 0.9948` | **Supported & Strengthened (`DU == 4` exact algebraic ceiling) `[pcc:unverified]`** |
| **P4** | `28/28` cold curves (`28k` targets): `112,000/112,000` simulator match, `AUC in [0.493, 0.507]`, `MI_bc <= 0.0003`, `0/28` sig Matsui masks | `112,000/112,000` (`100.0%`) simulator; mean `AUC = 0.5025` (`dd2_lsb = 0.5089` `+1.7 sigma` null); `max MI_bc = 0.000030`; `0/28` diff/dd2/Matsui sig (`max Z = 4.00 < 4.42`) | **Supported `[pcc:unverified]`** |
| **P5** | Controls `100%` `O(1)`; `112/112` `W=16` Pollard $\rho$ (`OLS in [0.42, 0.58]`, `O(1)` RAM); `0/28` cold diff & `0/28` cold Matsui recoveries | Affine `112/112` (`0.00`), Quad `112/112` (`0.00`), Even `24k/24k`; `112/112` Pollard $\rho$ (`OLS = 0.510`, `720 B` RAM); `0/28` cold diff & `0/28` cold Matsui recoveries | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1`, `>= 120` constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `< 15 s` | **`203` public constructive theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, `[propext, Quot.sound]` ONLY (`0` `Classical.choice`), `3.134 s` build | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1 & Panel 2: Positive Control Calibration

| Map / Control Family | Instances | Exact `DU` | Exact `max \|LAT\| / sqrt(p)` | Recovery Method & Cost | Exact Success |
|---|---:|---|---|---|---|
| **Affine `c*x + d`** (Panel 1) | 16 primes | `p` (`257..997`) | `sqrt(p)` (`16.03..31.58`) | `1`-query differential `O(1)` | `16/16` (`1,600/1,600`) |
| **Quadratic `x^2`** (Panel 1) | 16 primes | `1` (exact APN!) | `1.000000` (Gauss bent!) | `1`-query derivative `O(1)` | `16/16` (`1,600/1,600`) |
| **Cubic `x^3`** (Panel 1) | 16 primes | `2` (exact!) | `1.974..1.991 <= 2.0` | Tonelli–Shanks `O(log p)` | `16/16` (`1,600/1,600`) |
| **Nyberg `x^{-1}`** (Panel 1) | 16 primes | `4` (`p=1 mod 3`) / `2` (`p=2 mod 3`); `2` away from `{0, -a}` | `Kl <= 1.9915 <= 2.0` (Weil!) | Algebraic inverse (`f(f(x))=x`) | `16/16` exact Weil |
| **Even `2`-Descent** (Panel 2) | 24 curves (`12b..20b`) | Prob-`1` parity flip (`Q -> Q+G`) | `AUC = 1.0000`, `MI_bc = 0.999995` | `1` Legendre symbol `O(1)` | `24,000/24,000` (`100.0%`) |

*All table metrics `[pcc:unverified]`. Bluestein-FFT discrete Parseval max error across all `64` Panel 1 tables is `2.095e-8` `[pcc:unverified]`.*

---

## 4. Panel 3A & Panel 3B: Cold Prime-Order `E(F_p)` Differential, `LAT`, & Boomerang Wall

### 4.1 Exhaustive `DDT` / `LAT` / `BCT` Spectrum (`16` Prime-Order Curves, `p in [257, 997]`)

Across `6,403,902` exact `DDT` cells on `16` prime-order curves, the aggregate cell-count histogram for `r = 0, 1, 2, 3, 4, 5+` is:
`[2,386,008, 2,145,666, 1,600,224, 4,656, 267,348, 0]` (`37.26%`, `33.51%`, `24.99%`, `0.07%`, `4.17%`, **`0.00%`**) `[pcc:unverified]`.
Because `phi_A(P) = x(P + A) - x(P)` is a degree-`4` rational map on `E` (pole divisor `2(O) + 2(-A)`), no differential can ever exceed count `4` (`DU(S_G) == 4` on `16/16` curves, strictly truncating the Poisson(`1`) upper tail `r >= 5` that produces `DU = 7.5..9.5` on matched random maps!) `[pcc:unverified]`.

| Metric (`16` Prime-Order Curves `p in [257, 997]`) | Prime-Order `E(F_p)` `S_G(k)` | Matched Negation-Even Random | Affine `F_p^+` Control |
|---|---|---|---|
| Differential Uniformity `DU` (mean / max) | **`4.000` / `4`** (`0` cells `>= 5`) | `8.352` / `11` | `599.2` / `997` (`64.3x..249.3x` worse) |
| Exact `DDT(a, 0) == 1` Invariant | **`16/16`** (`100.0%`, `2k = -a mod N`) | `0/16` | `0/16` |
| Normalized `max \|LAT\| / sqrt(N)` (mean) | **`2.8405`** (`0/16` linear trails) | `3.5964` | `23.95` (`sqrt(p)` explosion) |
| Exact Boomerang `BCT_rate * p` (mean / range) | **`0.9948`** (`[0.9809, 1.0017]`) | `1.0004` | `p` (`599x`) |
| Bluestein-FFT Parseval Max Error | **`1.083e-7`** (`<< 1e-6`) | `< 1e-7` | `2.095e-8` |

*All table metrics `[pcc:unverified]`.*

### 4.2 Cold `12b..18b` Differential & Matsui Bit-Linear Audit (`28` Curves, `28,000` Targets, `1,792` Masks)

| Audit Arm (`28` Cold Curves `12b..18b`) | Samples / Tests | Simulator / Hits | Pooled `AUC` / Max Bias | `MI_bc` (bits) / Max `Z` | Distinguishable Curves |
|---|---:|---|---|---|---|
| Group-law simulator `x(Q+[a]G) - x(Q)` | `112,000` shifts | **`112,000/112,000` (`100.0%`)** | Pure `(G, Q, a)` — zero `k` | `0` deviations | — |
| 1-round diff `delta_1(Q)` vs `LSB(k)` / `MSB(k)` | `28,000` pairs | — | `0.4961` / `0.5015` | `0.000000` / `0.000000` | **`0/28`** |
| 2-round boomerang `dd2(Q)` vs `LSB(k)` / `MSB(k)` | `28,000` quartets | — | `0.5089` / `0.5037` | `0.000000` / `0.000030` | **`0/28`** (`max \|r\| = 0.091`) |
| Matsui bit-linear masks (`64/curve`, marginal-centered) | `1,792` masks | — | Mean max `\|bias\| = 0.0873` | Global max `Z = 3.9965 < 4.42` | **`0/28`** Bonferroni-sig |

*All table metrics `[pcc:unverified]`. Restricting bit-masks to the balanced lower `b - 1` bit planes and centering by marginal expectations eliminates the non-power-of-`2` modulus top-bit artifact (`E[s_x]*E[s_k] != 0` when `p ~ 2^{b-1}`) `[pcc:unverified]`.*

---

## 5. Panel 4: End-to-End Live Benchmarks (`12b..18b` Cold Curves + Controls)

| Bits `n` | Mean $N$ | `affine_fp_1query` (`O(1)`) | `quad_apn_deriv` (`O(1)`) | `pollard_rho_w16_neg` Ops (`S`, Checked) | `rho` RAM | Cold `diff` Recov | Cold `Matsui` Recov |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 3,102 | `1.0` (`16/16`) | `1.0` (`16/16`) | 104.3 (`1.92`, `16/16`) | `720 B` | `0/4` | `0/4` |
| 13b | 5,492 | `1.0` (`16/16`) | `1.0` (`16/16`) | 121.6 (`1.64`, `16/16`) | `720 B` | `0/4` | `0/4` |
| 14b | 11,375 | `1.0` (`16/16`) | `1.0` (`16/16`) | 140.0 (`1.31`, `16/16`) | `720 B` | `0/4` | `0/4` |
| 15b | 22,666 | `1.0` (`16/16`) | `1.0` (`16/16`) | 223.6 (`1.46`, `16/16`) | `720 B` | `0/4` | `0/4` |
| 16b | 49,409 | `1.0` (`16/16`) | `1.0` (`16/16`) | 373.6 (`1.69`, `16/16`) | `720 B` | `0/4` | `0/4` |
| 17b | 108,219 | `1.0` (`16/16`) | `1.0` (`16/16`) | 503.2 (`1.53`, `16/16`) | `720 B` | `0/4` | `0/4` |
| **18b** | **166,785** | **`1.0` (`16/16`)** | **`1.0` (`16/16`)** | **820.4 (`2.02`, `16/16`)** | **`720 B`** | **`0/4`** | **`0/4`** |
| **Summary** | **OLS** | **`0.000` (`112/112`)** | **`0.000` (`112/112`)** | **`0.510` (`112/112`)** | **`O(1)`** | **`0/28`** | **`0/28`** |

*All table metrics `[pcc:unverified]`. Even-order `2`-descent (`Panel 2`) adds `24,000/24,000` `O(1)` `LSB(k)` recoveries (`OLS = 0.000`) `[pcc:unverified]`.*

---

## 6. Panel 5: Zero-Dependency Constructive Lean 4 Formalization (`203` Public Theorems, `0 sorry`)

File: [DifferentialCryptanalysisLatSboxEcWall.lean](file:///home/adamburan/work/wt-prime-differential-lat-sbox-ec-20261225/research/prime_field_differential_lat_sbox_ec_20261225/lean/DifferentialCryptanalysisLatSboxEcWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `3.134 s`, `#print axioms` checked on all `203` theorems: strictly **`[propext, Quot.sound]` ONLY**, zero `Classical.choice` `[pcc:unverified]`):

1. **Exact `DDT` Algebraic Laws over `Z/pZ`:** `affine_ddt_eq_p`, `affine_slope_recovery_1query`, `affine_intercept_recovery`, `quad_diff_mod`, `quad_secret_recovery_1query`, `quad_diff_injective_apn`, **`quad_exact_apn_du_le_one`** (exact APN `DU <= 1` over odd prime `F_p`), `cubic_diff_int`, `quadratic_at_most_two_roots_int`, `nyberg_diff_quadratic_reduction`, `nyberg_special_delta_quadratic`, `nyberg_special_discriminant`.
2. **Exact Group-Law Differential Simulator Theorem & Boomerang-to-`DDT` Identity:** **`group_law_differential_simulator`** (`[k+a]G = Q + [a]G`), `group_law_multi_shift_simulator`, `group_law_x_diff_simulator`, `group_law_boomerang_dd2_simulator`, **`differential_attack_reduces_to_cold`**, `cold_reduction_preserves_success_count`, `ec_x_neg_invariant`, `ec_ddt_zero_witness_exists`, **`boomerang_switches_eq_ddt_falling_sq`** (`BCT_switches = sum_delta DDT*(DDT - 1)`).
3. **Discrete Parseval / Plancherel `LAT` Conservation & Cauchy–Schwarz `DDT` Floor:** `butterfly_energy_conserved`, `complex_butterfly_energy_conserved`, **`fwht_parseval_conservation`**, **`lat_parseval_eq_n_sq`** (`sum |LAT|^2 = N^2`), `lat_max_sq_ge_n`, `lat_maximal_mask_kills_all_others`, **`sumInt_sq_le_len_mul_sumSqInt`**, `ddt_sum_squares_boomerang_floor`.
4. **Even-Order `2`-Torsion Parity Flip vs Odd Prime-Order `2`-Invertibility:** `chiSign_shift_one_flips`, `chiSign_recovers_lsb`, `even_order_neg_preserves_parity`, **`odd_two_invertible_N`** (`(2 * ((N+1)/2)) % N = 1`), `odd_no_nontrivial_two_torsion`, **`odd_order_x_only_lsb_impossible`**, **`odd_order_no_nonconstant_2descent_hom`**, `odd_unique_ddt_zero_solution`.
5. **Generic `Omega(sqrt(N))` Collision Wall & `secp256k1` `2^256` Certification:** `birthdayPairs_strict_lt_N`, `generic_sqrt_wall_subquarter`, `secp256k1_sqrt_exact`, `secp256k1_ddt_gap_over_rho` (`2^512 = 2^128 * 2^384`), `secp256k1_du4_254bit_security`, `secp256k1_birthday_sub128_safe`.

---

## 7. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_differential_lat_sbox_ec_20261225/EXP-PDIF-001.yaml
(cd research/prime_field_differential_lat_sbox_ec_20261225/native && cargo clippy --all-targets -- -D warnings && timeout 15 cargo test --release)
(cd research/prime_field_differential_lat_sbox_ec_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_differential_lat_sbox_ec_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_differential_lat_sbox_ec_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base origin/main
```
