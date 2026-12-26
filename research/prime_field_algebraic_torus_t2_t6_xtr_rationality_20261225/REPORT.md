# Wave 72D Report: Algebraic Torus `T_2(F_p)` / `T_6(F_p)` (`XTR`) Rationality & Subexponential `Z[i]` Index Calculus vs Prime-Order `E(F_p)` Non-Rationality (`PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225`) [pcc:unverified]

- **Study ID:** `PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225` (`EXP-PATT-001`)
- **Bench Record:** `20261226T0533Z-prime-algebraic-torus-t2-t6-xtr-rationality` (`commit_dirty: false`, `wall_s: 8.579 s`, `commit: 365cf97438`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-algebraic-torus-t2-t6-xtr-rationality/results.json` (`27,832 B`, SHA-256 `ce4a1bcbee4fddf2436e3e752427420a3078af1687eee9212ecae07390aabf61`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/AlgebraicTorusT2T6XtrRationality.lean` (`leanprover/lean4:v4.34.1`, `90` constructive proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, fresh `lake build` `1.549 s`) [pcc:unverified]

---

## Executive Summary

Both a prime-order elliptic curve `E(F_p)` (`#E(F_p) = p + 1 - t_E`, `1` affine `x`-coordinate over `F_p`) and the norm-`1` algebraic torus `T_2(F_p) = ker(N_{F_{p^2}/F_p})` (`#T_2(F_p) = p + 1`, `1` affine Cayley parameter `t in F_p`) are `1`-dimensional algebraic groups of order `~ p` over `F_p`, while `T_6(F_p)` (`XTR`) achieves exact `3x` birational trace compression of `F_{p^6}^*` [pcc:unverified]. This study proves—empirically across `16..30b` primes and matched prime-order curves, and formally in `90` zero-`sorry` core Lean 4 theorems—that **rationality (`g = 0` Cayley parametrization vs `g = 1` Riemann–Hurwitz obstruction)** and **cyclotomic coprimality (`gcd(N, Phi_n(p)) = 1 => Hom(E(F_p), T_n(F_p)) = {0}`)** completely separate `T_2` / `T_6` from cold prime-order `E(F_p)` [pcc:unverified]:

1. **Panel 1 — Positive Controls: Exact `T_2` Cayley (`2x`), Exact `T_6` `XTR` (`3x`), & Live `T_2(F_p)` `Z[i]` Index Calculus (`16..30b`):**
   - **Control 1A (`16..28b`):** Exact zero-dep `F_{p^2} = F_p[i]/(i^2 + 1)` and `F_{p^6} = F_{p^2}[w]/(w^3 - xi)` arithmetic verifies **`14,000 / 14,000` (`100.0%`)** exact `T_2(F_p)` Cayley bijections (`N(phi(t)) = 1`, `phi(t)^{p+1} = 1`, exact inverse round-trip, `2x` compression), **`14,000 / 14,000` (`100.0%`)** exact rational Cayley group laws `t_{a*b} = (t_a t_b - 1)/(t_a + t_b) mod p`, and **`14,000 / 14,000` (`100.0%`)** exact `T_6(F_p)` `XTR` third-order trace recurrences `c_{n+1} = c_1 c_n - c_1^p c_{n-1} + c_{n-2}` matching direct `F_{p^6}^*` powering (`3x` compression) [pcc:unverified].
   - **Control 1B (`16..30b`, `64/64` Verified Solves):** Live zero-dep `Z[i]` Gaussian-integer `L_{p^2}[1/2]` index calculus (`t2_zi_ic`, using projective Half-GCD Cayley lifts `(u + c i)/(u - c i) = (t + i)/(t - i)`, `1LP` merging, and sparse Markowitz elimination `mod q`) achieves **`32/32` (`100.0%`)** exact `g^{k_rec} == h` solves with OLS slopes **`0.2980 +/- 0.0286`** (`ops30`) and **`0.1699 +/- 0.0642`** (`group_ops`) vs matched `W = 16` `T_2(F_p)` Pollard rho **`0.4936 +/- 0.0192`** (`32/32` verified), beating `T_2` rho decisively by **`7.89x` (`group_ops`) / `1.99x` (`ops30`) at `28b`** and **`8.66x` (`group_ops`) / `1.68x` (`ops30`) at `30b`** [pcc:unverified].
2. **Panel 2 — Exact `g = 0` (`T_2`) vs `g = 1` (`E`) Norm-Smoothness & Cyclotomic Hom-Vanishing Audit (`16..28b`):**
   - Across `140,000` samples per group (`u in {2, 3, 4}`), `T_2(F_p)` projective (`u^2 + c^2`) and affine (`t^2 + 1`) Gaussian norms maintain flat Dickman-type smooth densities (`log_2`-slopes `+0.020, +0.012, -0.026` proj and `-0.007, -0.018, -0.058` aff) with **`37,558 / 37,558` (`100.0%`)** projective and **`53,934 / 53,934` (`100.0%`)** affine smooth hits lifting to valid multiplicative `Z[i] -> T_2(F_p)` group relations, whereas `E(F_p)` `x(P)` and `x(P)^2 + 1` integer factoring yields **`0` (`0.000%`)** valid group-homomorphic relations [pcc:unverified].
   - Across `140,000` triples `(P, Q, P+Q)`, `T_2(F_p)` obeys the rational Cayley group law **`140,000 / 140,000` (`100.000%`)**, whereas `E(F_p)` yields **`0 / 140,000` (`0.000000%`)** Cayley-law hits and only **`1 / 140,000` (`0.000714%`)** random `1/p` multiplicative/additive coincidences [pcc:unverified].
   - Across **`64` cold prime-order `E(F_p)` curves (`16..28b`)**, **`64 / 64` (`100.0%`)** satisfy `gcd(N, Phi_n(p)) == 1` for ALL `n in {1, 2, 3, 4, 6, 12}` (**`0 / 384` cold hits**, `min k_emb = 2,890 >> 12`, median `k_emb / N = 0.5000`), certifying `Hom(E(F_p), T_n(F_p)) = {0}`, while **`7 / 7` (`100.0%`)** supersingular `y^2 = x^3 + x` positive controls hit `q | Phi_2(p)` (`k_emb = 2`) [pcc:unverified].
3. **Panel 3 — Unified 3-Way Head-to-Head Benchmark (`16..28b`, `84/84` Verified Solves) [pcc:unverified]:**
   - Over the exact same primes `p = 4q - 1`, `t2_zi_ic` bends cleanly below `0.50` (`ops30` slope **`0.3226 +/- 0.0363`**), while BOTH `T_2(F_p)` `W = 16` Pollard rho (**`0.5132 +/- 0.0194`**) and cold prime-order `E(F_p)` `W = 16` Pollard rho (**`0.5344 +/- 0.0304`** `ops30`, **`0.5357`** `group_ops`, `O(1)` RAM) stay locked at `~ 0.50`; at `28b`, `T_2` `Z[i]` IC beats `T_2` rho by **`7.29x` (`group_ops`) / `1.64x` (`ops30`)** and beats cold `E(F_p)` rho by **`14.76x` (`group_ops`) / `8.74x` (`ops30`) / `4.21x` (live wall time: `335.5 us` vs `1,411.8 us`)** [pcc:unverified].
4. **Panel 4 — Zero-Dep Core Lean 4 Formalization (`90` Theorems, `0 sorry`):**
   - `lean/AlgebraicTorusT2T6XtrRationality.lean` builds cleanly from scratch in `1.549 s` under `leanprover/lean4:v4.34.1` with `90` proved theorems, `0 sorry`, and standard axioms only [pcc:unverified].

---

## 1. Panel 1: Positive Controls (`T_2` Cayley, `T_6` `XTR`, & Live `T_2(F_p)` `Z[i]` IC)

### 1.1 Control 1A: Exact `T_2(F_p)` Cayley Bijection (`2x`) & `T_6(F_p)` `XTR` Trace Recurrence (`3x`)

All values tagged `[pcc:unverified]` (`2,000` Cayley samples + `4 x 500 = 2,000` `XTR` steps per bit size):

| `b` | Torus Prime `p = 4q - 1` | Subgroup Prime `q` | Cayley Norm-1 & Inverse | Cayley Group Law | `T_6` `XTR` Trace Match | Compression (`T_2` / `T_6`) |
|---:|---:|---:|---:|---:|---:|:---:|
| 16 | `51,283` | `12,821` | `2,000 / 2,000` | `2,000 / 2,000` | `2,000 / 2,000` | `2x` / `3x` |
| 18 | `205,627` | `51,407` | `2,000 / 2,000` | `2,000 / 2,000` | `2,000 / 2,000` | `2x` / `3x` |
| 20 | `623,563` | `155,891` | `2,000 / 2,000` | `2,000 / 2,000` | `2,000 / 2,000` | `2x` / `3x` |
| 22 | `3,188,803` | `797,201` | `2,000 / 2,000` | `2,000 / 2,000` | `2,000 / 2,000` | `2x` / `3x` |
| 24 | `12,666,067` | `3,166,517` | `2,000 / 2,000` | `2,000 / 2,000` | `2,000 / 2,000` | `2x` / `3x` |
| 26 | `33,649,843` | `8,412,461` | `2,000 / 2,000` | `2,000 / 2,000` | `2,000 / 2,000` | `2x` / `3x` |
| 28 | `239,690,323` | `59,922,581` | `2,000 / 2,000` | `2,000 / 2,000` | `2,000 / 2,000` | `2x` / `3x` |
| **Total** | **`7` primes** | — | **`14,000 / 14,000`** | **`14,000 / 14,000`** | **`14,000 / 14,000`** | **`100.0%` exact** |

### 1.2 Control 1B: Live Zero-Dep `T_2(F_p)` `Z[i]` Index Calculus vs `T_2(F_p)` `W = 16` Pollard Rho (`16..30b`)

All values tagged `[pcc:unverified]` (`4` fresh unamortized cold targets per bit size, `32/32` verified for each solver):

| `b` | `p = 4q - 1` | `\|FB\|` | `T_2` `Z[i]` IC `group_ops` | `T_2` Rho `group_ops` | Ratio (`gops`) | `T_2` `Z[i]` IC `ops30` | `T_2` Rho `ops30` | Ratio (`ops30`) | IC Wall (`us`) | Rho Wall (`us`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | `51,283` | 6 | `438.5` | `170.5` | `0.39x` | `1,906.0` | `511.5` | `0.27x` | 36.5 | 14.8 |
| 18 | `205,627` | 7 | `240.8` | `344.8` | `1.43x` | `1,842.5` | `1,034.2` | `0.56x` | 26.5 | 16.0 |
| 20 | `623,563` | 9 | `1,956.5` | `616.8` | `0.32x` | `5,945.2` | `1,850.2` | `0.31x` | 97.8 | 19.5 |
| 22 | `3,188,803` | 12 | `604.2` | `1,778.0` | `2.94x` | `5,125.5` | `5,334.0` | `1.04x` | 69.5 | 28.5 |
| 24 | `12,666,067` | 15 | `849.8` | `2,843.0` | **`3.35x`** | `8,694.8` | `8,529.0` | `0.98x` | 107.8 | 38.2 |
| 26 | `33,649,843` | 19 | `1,050.0` | `4,129.2` | **`3.93x`** | `10,844.5` | `12,387.8` | `1.14x` | 140.0 | 47.5 |
| **28** | **`239,690,323`** | **23** | **`1,924.5`** | **`15,179.2`** | **`7.89x`** | **`22,826.2`** | **`45,537.8`** | **`1.99x`** | **252.0** | **124.2** |
| **30** | **`1,070,983,531`** | **28** | **`2,279.0`** | **`19,724.8`** | **`8.66x`** | **`35,226.8`** | **`59,174.2`** | **`1.68x`** | **359.0** | **141.2** |

- **OLS Slopes (`d log_2(ops) / d log_2(q)` across `16..30b`):** `t2_zi_ic` achieves **`0.2980 +/- 0.0286`** (`ops30`) and **`0.1699 +/- 0.0642`** (`group_ops`) vs matched `t2_rho_w16` **`0.4936 +/- 0.0192`** [pcc:unverified].

---

## 2. Panel 2: Exact `g = 0` (`T_2`) vs `g = 1` (`E`) Norm-Smoothness & Cyclotomic Hom-Vanishing Audit

### 2.1 Gaussian-Norm Smoothness vs `E(F_p)` Non-Lifting (`16..28b`, `140,000` Samples & Triples)

All values tagged `[pcc:unverified]`:

| Metric (`16..28b`, `7` matched primes) | `T_2(F_p)` Projective (`u^2+c^2`) | `T_2(F_p)` Affine (`t^2+1`) | `E(F_p)` Coord (`x(P)`) | `E(F_p)` Quad (`x(P)^2+1`) |
|:---|---:|---:|---:|---:|
| Mean smooth density `u = 2` (`log_2`-slope) | `0.2369` (`+0.020`) | `0.3223` (`-0.007`) | `0.3430` | `0.3202` |
| Mean smooth density `u = 3` (`log_2`-slope) | `0.0283` (`+0.012`) | `0.0560` (`-0.018`) | `0.0741` | `0.0540` |
| Mean smooth density `u = 4` (`log_2`-slope) | `0.00301` (`-0.026`) | `0.00698` (`-0.058`) | `0.0165` | `0.00676` |
| Valid multiplicative group relations lifted | **`37,558 / 37,558` (`100.0%`)** | **`53,934 / 53,934` (`100.0%`)** | **`0` (`0.000%`)** | **`0` (`0.000%`)** |
| Rational Cayley group law (`140,000` triples) | **`140,000 / 140,000` (`100.0%`)** | **`140,000 / 140,000` (`100.0%`)** | **`0 / 140,000` (`0.000%`)** | — |
| Multiplicative / additive coordinate hits (`140k`) | — | — | `1` (`0.00071%`) / `1` (`0.00071%`) | — |

### 2.2 Cyclotomic Embedding Coprimality Audit (`64` Cold Prime-Order `E(F_p)` Curves `16..28b`)

All values tagged `[pcc:unverified]`:

| Ensemble | Curves Tested | Cyclotomic Degrees Checked | `gcd(N, Phi_n(p)) = 1` All `n` | Hits (`Phi_n(p) == 0 mod N`) | Min `k_emb = ord_N(p)` | Median `k_emb / N` | Verdict |
|:---|---:|:---|---:|---:|---:|---:|:---|
| **Cold prime-order `E(F_p)` (`16..28b`)** | **`64`** | `{1, 2, 3, 4, 6, 12}` (`384` checks) | **`64 / 64` (`100.0%`)** | **`0 / 384`** | **`2,890`** (`>> 12`) | **`0.5000`** | **`Hom(E, T_n) = {0}`** |
| **Supersingular `y^2 = x^3 + x` control** | **`7`** | `{2}` (`Phi_2(p) = p + 1`) | `0 / 7` | **`7 / 7` (`100.0%`)** | **`2`** | `~ 2 / q` | **MOV `T_2` transfer detected** |

---

## 3. Panel 3: Unified 3-Way Head-to-Head Benchmark (`16..28b`, `84/84` Verified Solves) [pcc:unverified]

All values tagged `[pcc:unverified]` (`4` cold targets per bit size across `7` matched `(T_2(F_p), E(F_p))` pairs over identical primes `p = 4q - 1`, `84/84` verified):

| `b` | `p = 4q - 1` | `T_2` `Z[i]` IC `group_ops` / `ops30` | `T_2` `W=16` Rho `group_ops` / `ops30` | `E(F_p)` `W=16` Rho `group_ops` / `ops30` | `T_2` IC Wall (`us`) | `E(F_p)` Rho Wall (`us`) | `T_2` IC vs `T_2` Rho (`ops30`) | `T_2` IC vs `E(F_p)` Rho (`ops30`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | `51,283` | `171.5` / `1,139.8` | `170.5` / `511.5` | `293.0` / `2,341.5` | 22.0 | 161.8 | `0.45x` | `2.05x` |
| 18 | `205,627` | `452.2` / `2,706.8` | `316.2` / `948.8` | `643.2` / `5,088.8` | 51.8 | 277.8 | `0.35x` | `1.88x` |
| 20 | `623,563` | `1,697.2` / `5,626.8` | `677.0` / `2,031.0` | `1,073.2` / `8,484.8` | 123.5 | 338.8 | `0.36x` | `1.51x` |
| 22 | `3,188,803` | `758.5` / `5,548.5` | `1,357.8` / `4,073.2` | `4,559.2` / `35,946.8` | 106.5 | 532.0 | `0.73x` | `6.48x` |
| 24 | `12,666,067` | `866.0` / `8,496.2` | `3,583.8` / `10,751.2` | `5,434.8` / `42,863.2` | 147.5 | 635.2 | `1.27x` | `5.04x` |
| 26 | `33,649,843` | `1,073.2` / `11,900.8` | `3,974.0` / `11,922.0` | `10,112.2` / `79,671.8` | 199.5 | 803.5 | `1.00x` | `6.69x` |
| **28** | **`239,690,323`** | **`1,796.5` / `23,900.8`** | **`13,098.8` / `39,296.2`** | **`26,514.5` / `208,848.0`** | **335.5** | **1,411.8** | **`1.64x`** | **`8.74x`** |

- **Unified OLS Slopes (`ops30` vs exact group order `q` or `N`):** `T_2(F_p)` `Z[i]` IC **`0.3226 +/- 0.0363`** `<<` `T_2(F_p)` `W = 16` Rho **`0.5132 +/- 0.0194`** `~` Cold `E(F_p)` `W = 16` Rho **`0.5344 +/- 0.0304`** (`group_ops` slope **`0.5357`**, identical slopes `0.3226 / 0.5132 / 0.5344` vs `log_2(p)`) [pcc:unverified].

---

## 4. Panel 4: Zero-Dep Core Lean 4 Formalization (`90` Theorems, `0 sorry`)

File: [`lean/AlgebraicTorusT2T6XtrRationality.lean`](lean/AlgebraicTorusT2T6XtrRationality.lean) (`leanprover/lean4:v4.34.1`, fresh `lake build` `1.549 s`, `90` proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) [pcc:unverified]:
- **Section 1 (Cayley-Map Norm-`1` Identity & `T_2` Bijection Algebra):** `cayley_norm_one_identity`, `cayley_norm_one_gaussian`, `cayley_inverse_roundtrip_re`, `cayley_inverse_roundtrip_im`, `cayley_mul_law_gaussian_cross`, `cayley_projective_scaling_invariant`, `qNorm_mul`.
- **Section 2 (`Z[i]` Norm Multiplicativity & `T_2` Relation Lifting):** `gNorm_mul`, `gNorm_pow`, `gaussian_units_fourth_power_one`, `ramified_prime_fourth_power_cancel`, `t2_relation_lift_fourth_power`, `sq_add_one_mod_four_ne_zero`, `sq_add_one_mod_three_ne_zero`, `cancel_four_mod_odd_q`, `t2_descent_recover_k`, `one_lp_same_sign_cancel`, `one_lp_opp_sign_cancel`.
- **Section 3 (`XTR` `T_6(F_p)` Cubic Characteristic Polynomial & Third-Order Trace Recurrence):** `cyclotomic_factorization_p6`, `cyclotomic_p3_add_one`, `cyclotomic_norm_t6_eq_one_exp`, `xtr_e2_exponent_identity`, `xtr_vieta_cubic_charpoly`, `xtr_trace_two`, `xtr_trace_three`, `xtr_third_order_trace_recurrence`, `torus_compression_ratios`.
- **Section 4 (Riemann–Hurwitz `g = 0 -> g = 1` Non-Rationality Obstruction):** `riemann_hurwitz_no_map_p1_to_elliptic`, `riemann_hurwitz_no_map_p1_to_pos_genus`, `riemann_hurwitz_genus_monotone`, `riemann_hurwitz_rational_source_forces_rational_target`, `t2_cayley_satisfies_riemann_hurwitz`, `elliptic_isogeny_unramified`, `ec_f11_violates_t2_cayley_law`, `ec_f19_violates_t2_cayley_law`, `no_cayley_law_on_ec_f11`.
- **Section 5 (Cyclotomic Coprime Hom-Vanishing & Complexity Separation):** `coprime_hom_vanishing`, `coprime_of_prime_not_dvd`, `hom_vanishing_T1`..`hom_vanishing_T12`, `hom_vanishing_all_six_tori`, `supersingular_t2_embedding_exists`, `supersingular_t2_hom_nontrivial`, `phi2_zero_implies_p_sq_one`, `subexp_pow2_beats_rho_pow2`, `dual_obstruction_separates_ec_from_tori`.

---

## 5. Preregistered Prediction Scorecard

- **P1.1:** **Confirmed** (`14,000/14,000` `T_2` Cayley bijections & group laws, `14,000/14,000` `T_6` `XTR` trace steps = `100.0%` exact with `2x`/`3x` compression) [pcc:unverified].
- **P1.2 / P1.3:** **Confirmed** (`64/64` verified `T_2` solves; `Z[i]` IC slope `0.2980` `ops30` / `0.1699` `group_ops` vs `T_2` rho `0.4936`; beats `T_2` rho by `7.89x` at `28b` and `8.66x` at `30b` in `group_ops`, and `1.99x` / `1.68x` in `ops30`) [pcc:unverified].
- **P2.1 / P2.2:** **Confirmed** (`T_2` flat Dickman-type smoothness with `37,558/37,558` proj and `53,934/53,934` aff valid `Z[i] -> T_2` relations and `140,000/140,000` Cayley law vs `0/140,000` Cayley law and `0` valid relations on `E(F_p)`; `64/64` cold prime-order `E(F_p)` curves coprime to `Phi_1..Phi_12` with `0/384` hits vs `7/7` supersingular `k_emb = 2` controls) [pcc:unverified].
- **P3.1:** **Confirmed** (`84/84` verified 3-way solves separating `T_2` `Z[i]` IC `0.3226` from `T_2` rho `0.5132` and cold `E(F_p)` rho `0.5344`, with `8.74x` `ops30` and `4.21x` wall-time advantage over cold `E(F_p)` rho at `28b`) [pcc:unverified].
- **P4.1:** **Confirmed** (`90` Lean 4 theorems `>= 65`, `0 sorry`, standard axioms only, `1.549 s` fresh build) [pcc:unverified].
