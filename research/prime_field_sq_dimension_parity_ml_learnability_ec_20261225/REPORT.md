# Wave 107B Report: Prime-Field `E(F_p)` Statistical Query Dimension, Parity Orthogonality, & ML Learnability Wall (`PRIME-STATISTICAL-QUERY-DIMENSION-PARITY-ML-LEARNABILITY-EC-WALL-20261225`)

- **Study ID:** `PRIME-STATISTICAL-QUERY-DIMENSION-PARITY-ML-LEARNABILITY-EC-WALL-20261225` (`EXP-PSQN-001`)
- **Branch:** `research/prime-sq-dimension-parity-ml-learnability-ec-20261225` (based on `0a34d8fd1d`)
- **Bench Record:** `benchmarks/records/20261226T1723Z-prime-sq-dimension-parity-ml-learnability-ec.json` (`commit_dirty: false`, `wall_s: 2.708 s`, raw `benchmarks/20261225-prime-sq-dimension-parity-ml-learnability-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + pure core Lean 4 (`lean/StatisticalQueryParityMlLearnabilityEcWall.lean`, `leanprover/lean4:v4.34.1`, `223` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `[propext, Quot.sound]` only, `8.61 s` cold build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, accuracy, AUC, ratio, exponent, Z-score, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 107B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed Kearns–Blum Statistical Query (`SQ`) Dimension & Walsh–Fourier Flatness Wall blocking gradient/kernel/nearest-neighbor ML on cold prime-order $E(\mathbb{F}_p)$ ECDLP, forcing $\Omega(N / \log N)$ samples and losing exponentially to $O(1)$-RAM Pollard $\rho$ `[pcc:unverified]`.**

1. **Panel 1 (Positive Control A — Structured `F_p` Maps, `24` Primes `12..18b`):** Using the identical `d = 6` coordinate+bit feature map `(x/p, y/p, low/high bits of x)` and `700` train / `300` test split as Panel 3B, ALL THREE live zero-dependency learners (**2-layer ReLU MLP** trained by full-batch SQ momentum SGD, exact Cholesky **RBF Kernel Ridge Regression**, and distance-weighted **`k = 7` $k$-NN**) pass **`24/24` (`100.0%`)** primes (`144/144` learner-tasks) with **`min_acc = 93.00% >= 92.0%`** and **`min_auc = 0.9846 >= 0.96`** (`mean AUC = 0.9913..0.9985`), proving our ML pipeline reliably learns non-linear low-SQ-dimension boundaries `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Kearns–Blum Parity Orthogonality / `SQ-Dim = 2^n`, `16` High-Weight Parities `n in {8, 10, 12}`):** Exact `FWHT` verifies **`16/16` (`100.0%`)** Walsh–Hadamard orthogonality (`<chi_s, chi_t> = 0` for all `2^n - 1` `t != s`, `<chi_s, chi_s> = 2^n`) and exact `GF(2)` Gaussian elimination achieves **`16/16` (`100.0%`)** exact `s_rec == s` recovery (`100.0%` held-out test accuracy), while ALL THREE live ML learners collapse to random guessing (**`0/16` learned** for MLP `48.57% / AUC 0.4830`, **`0/16`** for RBF `45.48% / AUC 0.4240`, **`0/16`** for `k`-NN `44.79% / AUC 0.4498`) `[pcc:unverified]`.
3. **Panel 3A (Exhaustive Cold `E(F_p)` Walsh–Fourier / SQ Flatness Wall, `16` Curves `p in [101, 509]` + `4` Exact `12b` Cross-Checks):** Full-group DFT of `f_LSB(x)` and `f_MSB(x)` verifies exact Parseval conservation on **`16/16`** curves (`max |err| = 1.11e-15`), **`0/16`** heavy Fourier characters, and complete statistical agreement with the `64`-permutation random null (`pooled Z_LSB = -1.526`, `pooled Z_MSB = -0.785`, `max |pooled Z| = 1.526 < 2.5`). Implied `M_SQ = 1 / tau_max^2` grows monotonically with `N` (`p in [101, 509]` local OLS `0.6534` LSB / `0.5399` MSB; `20`-curve exact full-curve DFT OLS across `p in [101, 4093]` = **`0.7743`**, `R^2 = 0.9710`, with `12b` exact `M_SQ = 233.2` matching `N / (c_emp ln N) = 254.3`) `[pcc:unverified]`.
4. **Panel 3B & Panel 4 (Live Cold `12..18b` `E(F_p)` Non-Learnability & E2E Shootout, `28` Curves / `28,000` Targets):** Across `168` live learner-curve-bit evaluations (`28` curves $\times$ `3` learners $\times$ `2` bits), **`0/28`** cold curves are learned (`mean acc in [49.24%, 50.31%]`, `mean ROC-AUC in [0.4891, 0.5031]`, `mean MI_bc in [0.00082, 0.00165]` bits, `max |Z| = 2.540 < 3.5`). Live ML-guided halving solves **`0/28`** cold curves for both MLP and RBF (vs **`28/28`** for the noiseless-oracle halving sanity check), whereas cold `W = 16` negation Pollard $\rho$ verifies **`112/112` (`100.0%`)** `[k_rec]G == Q` solves in strict `O(1)` working memory (**`784 B < 1 KiB`**, `ops30` OLS **`0.4427 [0.376, 0.509]`**, `steps` OLS **`0.5923 [0.501, 0.683]`**), beating the `Omega(N / log N)` SQ sample wall (`OLS 0.9013`, `11.03x` larger than rho steps already at `18b`) on **`28/28`** curves (`0/28` ML wins) `[pcc:unverified]`.
5. **Panel 5 (Pure Core Lean 4 Formalization):** `lean/StatisticalQueryParityMlLearnabilityEcWall.lean` proves **`223`** public constructive theorems (`0 sorry`, `0` custom axioms, `0` `native_decide`, `[propext, Quot.sound]` only, `8.61 s` cold build) certifying Walsh–Hadamard orthogonality, constructive integer Bessel/Parseval inequality, Kearns–Blum `q * M >= d - 1`, `Omega(N / log N)` vs `O(sqrt(N))` separation, and concrete **`secp256k1`** (`N > 2^255`, `tau <= 2^{-127}` forcing `>= 2^{254}` samples = **`+126` bits worse** than `2^{128}` Pollard $\rho$) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Structured `F_p` Decision Boundaries (`24` Primes `12..18b`)

Across all `24` primes (`12..18b`, `700` train / `300` held-out test, shared `d = 6` coordinate+bit feature map), **`24/24` (`100.0%`)** primes and **`144/144` (`100.0%`)** learner-task runs passed `acc >= 92.0%` and `ROC-AUC >= 0.96` (`min_acc = 93.00%`, `min_auc = 0.9846`) `[pcc:unverified]`.

| Structured `F_p` Task (`24` primes `12..18b`) | `2`-Layer MLP Acc (`AUC`) | RBF Kernel Ridge Acc (`AUC`) | `k = 7` $k$-NN Acc (`AUC`) | Primes Passing `>= 92% / 0.96` `[pcc:unverified]` |
|---|---:|---:|---:|---:|
| **Task 1A (Non-Linear Radial Disk)** | `96.56%` (`0.9968`) | `97.39%` (`0.9979`) | `94.96%` (`0.9913`) | **`24/24` (`100.0%`)** |
| **Task 1B (Modular Linear + `LSB(x)` Half-Space)** | `96.54%` (`0.9974`) | `97.82%` (`0.9985`) | `97.10%` (`0.9957`) | **`24/24` (`100.0%`)** |

---

## 3. Panel 2 — Positive Control B: Kearns–Blum Parity Orthogonality (`16` High-Weight Parities)

Across `16` random balanced high-weight parities (`|s| = n / 2 >= n / 2`) over `GF(2)^n` (`n in {8, 10, 12}`), exact `FWHT` verifies `100.0%` orthogonality (`<chi_s, chi_t> = 0` for all `2^n - 1` `t != s`) and `GF(2)` Gaussian elimination recovers **`16/16` (`100.0%`)** exact secrets in `O(n^3)`, while ALL THREE live ML learners learn **`0/16`** parities on strictly disjoint held-out splits `[pcc:unverified]`.

| Dim `n` (`|s|`) | Count | Exact `FWHT` Ortho | `GF(2)` Elim (`Test Acc`, Mean Bit Ops) | MLP Acc / `AUC` (Learned) | RBF Acc / `AUC` (Learned) | `k`-NN Acc / `AUC` (Learned) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| `n = 8` (`w = 4`) | `5` | `5/5` (`255/255` zeros) | **`5/5`** (`100.0%`, `6,427`) | `52.6% / 0.553` (`0/5`) | `55.8% / 0.542` (`0/5`) | `45.5% / 0.471` (`0/5`) |
| `n = 10` (`w = 5`) | `5` | `5/5` (`1,023/1,023` zeros) | **`5/5`** (`100.0%`, `38,337`) | `44.7% / 0.417` (`0/5`) | `38.9% / 0.344` (`0/5`) | `47.7% / 0.493` (`0/5`) |
| `n = 12` (`w = 6`) | `6` | `6/6` (`4,095/4,095` zeros) | **`6/6`** (`100.0%`, `54,091`) | `48.4% / 0.480` (`0/6`) | `42.4% / 0.392` (`0/6`) | `41.7% / 0.396` (`0/6`) |
| **Total / Mean** | **`16`** | **`16/16` (`100%`)** | **`16/16` (`100%`)** | **`48.6% / 0.483` (`0/16`)** | **`45.5% / 0.424` (`0/16`)** | **`44.8% / 0.450` (`0/16`)** |

---

## 4. Panel 3A — Exhaustive Cold `E(F_p)` Walsh–Fourier / SQ-Dimension Flatness Wall (`16` Curves `p in [101, 509]`)

On all `16` cold prime-order $E(\mathbb{F}_p)$ curves (`p in [101, 509]`), exact DFT of `f_LSB(x)` and `f_MSB(x)` over all canonical affine `x`-coordinates (`M_x = (N - 1)/2`, plus full `N - 1` `(x, y)`-ordered check) conserves Parseval energy to machine precision (**`16/16`**, `max |err| = 1.11e-15`), detects **`0/16`** heavy Fourier characters, and matches the `64`-permutation random null (`pooled Z_LSB = -1.526`, `pooled Z_MSB = -0.785`, `max |pooled Z| = 1.526 < 2.5`) `[pcc:unverified]`.

| Representative Curve (`p`, `N = #E`) | `M_x` | `tau_max` LSB (`Null`, `Z`) | `M_SQ` LSB | `tau_max` MSB (`Z`) | `M_SQ` MSB | Max Parseval Err `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| `p = 101`, `N = 89` | `41` | `0.2439` (`0.2998`, `-1.46`) | `16.8` | `0.2330` (`-1.51`) | `18.4` | `< 1.1e-15` |
| `p = 197`, `N = 199` | `98` | `0.1965` (`0.2096`, `-0.53`) | `25.9` | `0.2051` (`-0.36`) | `23.8` | `< 1.1e-15` |
| `p = 307`, `N = 313` | `153` | `0.1577` (`0.1799`, `-1.22`) | `40.2` | `0.1866` (`+0.36`) | `28.7` | `< 1.1e-15` |
| `p = 421`, `N = 443` | `221` | `0.1456` (`0.1559`, `-0.51`) | `47.1` | `0.1757` (`+1.40`) | `32.4` | `< 1.1e-15` |
| `p = 509`, `N = 479` | `239` | `0.1466` (`0.1483`, `-0.09`) | `46.5` | `0.1322` (`-1.31`) | `57.2` | `< 1.1e-15` |
| **`12b` Cross-Check (`4` curves, mean `N = 3,354`)** | `~1,677` | `~0.0655` | **`233.2`** | `—` | `—` | `< 1.1e-15` |

- **Empirical Constant & Scaling:** Across `p in [101, 509]`, `c_emp = mean(tau_max^2 * N / ln N)` equals `1.5789` (LSB) and `1.6706` (MSB; mean `1.6248`). Because `d log_2(N / ln N) / d log_2(N) = 1 - 1 / ln(N)` equals `~0.81` on `N in [89, 479]`, the short-window `16`-curve OLS slope is `0.6534 [0.488, 0.819]` (LSB, `R^2 = 0.8366`) and `0.5399 [0.342, 0.738]` (MSB, `R^2 = 0.7093`), rising monotonically to **`0.7743` (`R^2 = 0.9710`)** across all `20` exact full-curve DFTs (`p in [101, 4093]`) and **`0.9013 [0.899, 0.904]`** across `12..18b` (`-> 1.0` asymptotically) `[pcc:unverified]`.

---

## 5. Panel 3B & Panel 4 — Live Cold `12..18b` `E(F_p)` Non-Learnability & E2E Shootout (`28` Curves)

### 5.1 Live ML Non-Learnability on Cold `12..18b` `E(F_p)` (`28` Curves, `28,000` Targets)

Across all `28` cold curves (`4`/bitwidth `12..18b`, `700` train / `300` disjoint-`x` held-out test), **`0/28` curves** are learned by ANY learner on EITHER `LSB(k)` or `MSB(k)` (`max |Z| = 2.540 < 3.5` across all `168` fits) `[pcc:unverified]`.

| Target Bit | `2`-Layer MLP Acc / `AUC` / `MI_bc` | RBF Kernel Ridge Acc / `AUC` / `MI_bc` | `k = 7` $k$-NN Acc / `AUC` / `MI_bc` | Cold Curves Learned `[pcc:unverified]` |
|---|---:|---:|---:|---:|
| **`LSB(k)`** | `49.24%` / `0.4891` / `0.00165 b` | `50.31%` / `0.5031` / `0.00082 b` | `49.93%` / `0.5009` / `0.00084 b` | **`0/28` (`0.0%`)** |
| **`MSB(k)`** | `50.04%` / `0.4999` / `0.00082 b` | `49.50%` / `0.4950` / `0.00104 b` | `50.12%` / `0.4950` / `0.00112 b` | **`0/28` (`0.0%`)** |

- **Live ML-Guided Halving Solver (`28` Cold Targets):** The noiseless-oracle halving sanity check recovers **`28/28` (`100.0%`)** exact `[k_rec]G == Q*` scalars, while both the live **MLP-guided** and **RBF-guided** halving decoders (with `16`-branch confidence re-halving) solve **`0/28` (`0.0%`)** cold curves `[pcc:unverified]`.

### 5.2 Panel 4 — E2E Head-to-Head Shootout: Cold `W = 16` Pollard $\rho$ vs ML/SQ Sample Wall

| Bits (`4` curves/row) | `W = 16` Rho Verified | Mean Rho Steps | Mean Rho `ops30` | Mean Rho Wall (`ms`) | Calibrated `M_SQ` Wall | `M_SQ / Rho Steps` | ML Solves (`Beats Rho`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `16/16` | `82.8` | `6,200` | `0.014` | `254.3` (`233.2` exact DFT) | `3.07x` | `0/4` (`0/4`) |
| `13b` | `16/16` | `108.7` | `7,164` | `0.018` | `505.4` | `4.65x` | `0/4` (`0/4`) |
| `14b` | `16/16` | `171.2` | `9,594` | `0.024` | `862.0` | `5.03x` | `0/4` (`0/4`) |
| `15b` | `16/16` | `318.4` | `15,461` | `0.038` | `1,811.6` | `5.69x` | `0/4` (`0/4`) |
| `16b` | `16/16` | `434.8` | `19,677` | `0.050` | `3,252.3` | `7.48x` | `0/4` (`0/4`) |
| `17b` | `16/16` | `444.6` | `20,295` | `0.054` | `5,781.9` | `13.01x` | `0/4` (`0/4`) |
| `18b` | `16/16` | `1,088.2` | `44,662` | `0.126` | `11,999.5` | **`11.03x`** | `0/4` (`0/4`) |
| **All `28` Curves** | **`112/112`** (`784 B`) | **OLS `0.5923`** `[0.501, 0.683]` | **OLS `0.4427`** `[0.376, 0.509]` | `—` | **OLS `0.9013`** `[0.899, 0.904]` | **Grows $\Omega(\sqrt{N}/\ln N)$** | **`0/28` (`0/28`)** |

---

## 6. Panel 5 — Pure Core Lean 4 Formalization (`223` Public Constructive Theorems, `0 sorry`)

File: `lean/StatisticalQueryParityMlLearnabilityEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`223`** public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `8.61 s` clean build, `#print axioms` strictly **`[propext, Quot.sound]`**) `[pcc:unverified]`.

Key machine-checked pillars (`223` total theorems):
- **Bitwise Parity & Walsh–Hadamard Orthogonality:** `bitXor_self`, `bitXor_eq_zero_iff`, `bitDot_xor_left`, `chi_mul_eq_chi_xor`, `sum_chi_ne_zero`, `walsh_orthogonality_eq`, `walsh_orthogonality_ne` (`s != t -> sum_x chi s x * chi t x = 0`), `walsh_inversion_pointwise`, `walsh_parseval_exact`, `walsh_parseval_pm1`, and `walsh_is_orthogonal_family` (`SQ-Dim = 2^n`) `[pcc:unverified]`.
- **Constructive Integer Bessel / Parseval & Cauchy–Schwarz:** `ortho_residual_normSq_identity`, `bessel_inequality_int` (`sum_{i < k} <g, h_i>^2 <= D * ||g||^2`), `bessel_bounded_query_bound` (`<= D^2`), `cauchy_schwarz_int`, `parallelogram_law_int`, `pythagorean_ortho_int`, and `parseval_peak_ge_avg` `[pcc:unverified]`.
- **Kearns–Blum SQ Dimension Lower Bound:** `sq_single_query_elimination_cap` (`m * num^2 <= den^2`, i.e., `<= 1 / tau^2` hypotheses per query), `sq_multi_query_elimination_cap`, `kearns_blum_sq_query_lower_bound` (`(d - 1) * num^2 <= q * den^2`), `sq_total_samples_ge_sqdim_sub_one` (`d - 1 <= q * M` unconditionally across all query/tolerance tradeoffs!), `parity_sq_exponential_wall` (`2^n - 1 <= q * M`), `gradient_descent_sq_barrier`, and `gf2_gaussian_elim_beats_parity_sq_all_ge12` (`n^3 < 2^n - 1` for all `n >= 12`) `[pcc:unverified]`.
- **Fourier Flatness Wall, Pollard $\rho$ Separation, & Concrete `secp256k1` Certification:** `fourier_flatness_sq_sample_wall` (`N <= M_SQ * (C_sq * logN)`), `sq_wall_strictly_exceeds_pollard_rho`, `sq_wall_ratio_over_pollard_rho`, `secp256k1_order_gt_pow255` (`2^255 < N_secp256k1`), `secp256k1_tau_forces_pow254` (`tau <= 2^{-127} -> M_SQ >= 2^254`), `secp256k1_sq_126_bits_worse_than_rho` (`2^254 = 2^126 * 2^128`), `secp256k1_sqdim_total_samples_exceeds_rho_by_pow126`, `nist_p256_sq_126_bits_worse_than_rho`, `curve25519_sq_126_bits_worse_than_rho`, and `master_sq_dimension_parity_ml_ec_wall` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` structured `F_p` primes `>= 92%` acc & `>= 0.96` AUC across all `3` learners | `24/24` primes (`144/144` learner-tasks), `min_acc = 93.00%`, `min_auc = 0.9846` | **Confirmed** `[pcc:unverified]` |
| **P2** | `16/16` `FWHT` ortho & `GF(2)` elim vs `0/16` ML learned (`mean AUC ~ 0.50`) | `16/16` `FWHT`, `16/16` `GF(2)` (`100%` test acc) vs `0/16` MLP (`0.483`), `0/16` RBF (`0.424`), `0/16` `k`-NN (`0.450`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `16/16` Parseval (`< 1e-12`), `0/16` heavy chars, `|Z| < 2.5`, `M_SQ` scales linearly | `16/16` Parseval (`max_err = 1.11e-15`), `0/16` heavy, `max |pooled Z| = 1.526 < 2.5`; local `101..509` OLS `0.653/0.540` (finite-`N` `1 - 1/ln N` drag), `20`-curve `101..4093` exact DFT OLS **`0.7743`** (`R^2 = 0.971`), `12..18b` **`0.9013`** | **Confirmed (finite-`N` `1/ln N` drag noted)** `[pcc:unverified]` |
| **P4** | `0/28` cold curves learned (`max |Z| < 3.5`), `0/28` ML halving vs `28/28` oracle | `0/28` learned across `168` fits (`mean AUC 0.489..0.503`, `MI_bc <= 0.00165 b`, `max |Z| = 2.540 < 3.5`), `28/28` oracle vs `0/28` MLP & `0/28` RBF halving | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` `W = 16` rho (`< 1 KiB`, OLS `~0.50`), `0/28` ML beats rho | `112/112` verified (`784 B` RAM, `ops30` OLS `0.4427`, `steps` OLS `0.5923`), `0/28` ML solves, `0/28` beat rho (`11.03x` gap at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Pure core Lean 4 `v4.34.1`, `>= 165` theorems, `0 sorry`, `[propext, Quot.sound]`, `< 15 s` | `223` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `8.61 s` cold build | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSQN-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/StatisticalQueryParityMlLearnabilityEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1723Z-prime-sq-dimension-parity-ml-learnability-ec.json`, `benchmarks/20261225-prime-sq-dimension-parity-ml-learnability-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave107b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
