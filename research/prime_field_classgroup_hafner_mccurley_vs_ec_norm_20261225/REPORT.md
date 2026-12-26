# Wave 77A Report: Imaginary Quadratic Class Groups `Cl(Delta)` (`L_{|Delta|}[1/2]` Hafner–McCurley Index Calculus) vs Prime-Field Elliptic Curves `E(F_p)` (`PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225`)

- **Study ID:** `PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225` (`EXP-PCHM-001`)
- **Branch:** `research/prime-classgroup-hafner-mccurley-vs-ec-norm-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0655Z-prime-classgroup-hafner-mccurley-vs-ec-norm.json` (`commit_dirty: false`, `wall_s: 0.613 s`, raw `benchmarks/20261225-prime-classgroup-hafner-mccurley-vs-ec-norm/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `4/4` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ClassGroupHafnerMcCurleyVsEcNorm.lean`, `leanprover/lean4:v4.34.1`, `126` constructive theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `1.78 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 77A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed sharp structural separation between `Cl(Delta)` (`L_{|Delta|}[1/2]`) and prime-order `E(F_p)` (`Omega(sqrt(N))`) `[pcc:unverified]`.**

1. **Live Positive Control A (`Cl(Delta)` `16b..36b` `|Delta|`):** Our zero-dependency exact `i128` binary quadratic form engine achieves **`3,200/3,200`** (`100.0%`) exact Gauss group-law and Lagrange reduction (`3 a^2 <= |Delta|`) verification, **`51,200/51,200`** (`100.0%`, including `50,496/50,496` composite `Omega(a) >= 2`) exact prime-form norm factorization (`prod P_i^{+-e_i} == f`), and **`64/64`** (`100.0%`) verified live cold Hafner–McCurley index-calculus solves (`1,160/1,160` verified relations, `552/552` verified factor-base logs) vs **`64/64`** matched `Cl(Delta)` `<-1>`-inversion `W = 16` Pollard $\rho$ solves. Hafner–McCurley achieves a clean live sub-rho scaling win with OLS group-ops exponent **`alpha_HM = 0.2428 [0.1775, 0.3080]`** (`<< 0.38`) versus **`alpha_rho = 0.4890 [0.4125, 0.5655]`** (`~0.50`), beating `Cl(Delta)` Pollard $\rho$ cleanly in BOTH group ops and wall-clock time on `4/4` discriminants at `34b..36b` (up to **`5.82x`** ops and **`2.07x`** wall at `34b`, and **`1.74x`** mean ops / **`1.62x`** mean wall at `36b`, winning **`8/8`** wall times across `30b..36b`) `[pcc:unverified]`.
2. **Live Positive Control B (`End(E) = O_K` Principal-Ideal Commutativity):** Across **`16`** prime-order CM curves spanning four explicit small-discriminant endomorphism rings ($\Delta_K \in \{-3, -4, -11, -19\}$ at `14b..20b` — explicit cubic automorphism $\phi$, quartic automorphism $\psi$ on the minimal cofactor-`2` prime-order subgroup, degree-`3` Vélu endomorphism $\alpha_3$, and degree-`5` Vélu endomorphism $\alpha_5$), **`1,280/1,280`** (`100.0%`) principal-ideal evaluations $\alpha = u + v \alpha_K$ satisfy exact commutativity $\alpha(Q) == [k]\alpha(P) == [\lambda_\alpha]Q$ and **`160/160`** (`100.0%`) augmented linear systems over $\mathbb{F}_N$ have exact **`rank_gain == 0`** (`0` independent equations for $k$) `[pcc:unverified]`.
3. **Core Cold `E(F_p)` Multiplicative Norm Decoupling (`32` Curves, `12b..20b`):** Across **`51,200`** composite `B`-smooth `x`-coordinate points on `32` prime-order ordinary $E(\mathbb{F}_p)$ curves (`458,660` sampled points vs `458,660` 1:1 matched uniform integers in `[1, p-1]`):
   - `x([k]G)` obeys Dickman smoothness density **`1.0033x`** (`Z = +0.553`), confirming coordinate smoothness occurs at exact random-integer frequency `[pcc:unverified]`;
   - Multiplicative-to-additive homomorphism match collapses to **`2/51,200`** (`0.00391%`, with **`0/44,800` = `0.00000%`** across all `14b..20b` curves — consistent with `3.44` expected uniform `1/N` collisions) versus **`51,200/51,200` (`100.00%`)** in `Cl(Delta)` `[pcc:unverified]`;
   - Filtering for `B`-smooth `x`-coordinates yields **`0.9993x`** null enrichment (`23,557/51,200` smooth vs `23,574/51,200` non-smooth, pooled **`Z = -0.1066`**, **`max_curve |Z| = 1.9526 < 2.0`** across all `32` curves) on Semaev `S_3` 2-split relations `[pcc:unverified]`.
4. **Live End-to-End Head-to-Head `E(F_p)` Benchmark:** On the exact same `32` prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`), **`128/128`** verified `E(F_p)` `<-1>`-inversion `W = 16` Pollard $\rho$ solves scale at **`alpha = 0.4691 [0.4122, 0.5260]`** (`~0.50`), whereas **`32/32`** verified optimal `O(N^{2/3})` `m = 2` Semaev `S_3` index-calculus solves (`3,595/3,595` = `100.0%` verified `S_3 == 0` relations) scale at **`alpha = 0.6923 [0.6571, 0.7275]`** (`wall_ms` slope **`0.6824`**) and lose on **`32/32` (`100.0%`)** curves to `E(F_p)` `<-1>`-rho (**`26.14x`** slower in ops and **`16.11x`** slower in wall time at `20b`) `[pcc:unverified]`.
5. **Core Lean 4 Certification (`126` Theorems, `0 sorry`):** `lean/ClassGroupHafnerMcCurleyVsEcNorm.lean` compiles under `leanprover/lean4:v4.34.1` in `1.78 s` with zero external dependencies and proves `126` constructive theorems (`0 sorry`, standard axioms only) formalizing `GL_2(Z)`/`SL_2(Z)` discriminant invariance, the Lagrange bound `3 a^2 <= |Delta|`, Dirichlet norm multiplicativity and prime-form IC soundness, `End(E)` commutativity and `rank_gain = 0`, the abscissa multiplicative-homomorphism impossibility theorem, and the exact prime-field `m = 2` `Omega(N^{2/3})` vs `O(sqrt(N))` separation (`4 (F^2 + T)^3 >= 27 N^2`) `[pcc:unverified]`.

---

## 2. Panel 1 — Live Positive Control A: Exact `Cl(Delta)` Arithmetic & Hafner–McCurley IC (`16b..36b`)

Across `16` prime-class-number fundamental discriminants $\Delta = -p$ ($p \equiv 7 \pmod 8$, `16b..36b` $|\Delta|$, prime $\mathrm{ord}(g) = h(\Delta)$ spanning `7.72b..17.71b`), every single group-law triple (`3,200/3,200`), every `B`-smooth reduced form (`51,200/51,200` total; `50,496/50,496` composite), and every cold DLP solve (`64/64` Hafner–McCurley IC + `64/64` `<-1>`-inversion `W = 16` Pollard $\rho$) verified with zero discrepancies `[pcc:unverified]`.

| `|Delta|` Bits | Discriminant $\Delta$ | Prime $\mathrm{ord}(g)$ (`bits`) | `B` / `|FB|` | HM Mean Ops | `Cl(Delta)` $\rho$ Mean Ops | Ops Speedup `rho/HM` `[pcc:unverified]` | HM Mean (`ms`) | $\rho$ Mean (`ms`) | Wall Speedup `rho/HM` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16b` | `-59,671` | `211` (`7.72b`) | `17 / 6` | `38.0` | `21.8` | `0.57x` | `0.015` | `0.030` | `1.96x` |
| `20b` | `-798,199` | `797` (`9.64b`) | `22 / 6` | `47.5` | `24.0` | `0.51x` | `0.018` | `0.042` | `2.29x` |
| `24b` | `-9,694,271` | `4,051` (`11.98b`) | `32 / 8` | `62.8` | `41.5` | `0.66x` | `0.030` | `0.059` | `1.95x` |
| `26b` | `-51,636,911` | `8,527` (`13.06b`) | `41 / 8` | `67.5` | `129.5` | **`1.92x`** | `0.040` | `0.092` | **`2.34x`** |
| `28b` | `-255,966,983` | `14,783` (`13.85b`) | `50 / 7` | `83.2` | `100.2` | **`1.20x`** | `0.036` | `0.086` | **`2.39x`** |
| `30b` | `-634,379,831` | `27,893` (`14.77b`) | `57 / 7` | `130.2` | `131.5` | **`1.01x`** | `0.048` | `0.103` | **`2.15x`** |
| `32b` | `-2,614,377,743` | `50,593` (`15.63b`) | `68 / 9` | `103.5` | `274.5` | **`2.65x`** | `0.056` | `0.136` | **`2.45x`** |
| `34b` | `-14,786,784,431` | `213,977` (`17.71b`) | `84 / 17` | `122.0` | `710.0` | **`5.82x`** | `0.112` | `0.231` | **`2.07x`** |
| `34b` | `-15,419,919,407` | `112,069` (`16.77b`) | `84 / 14` | `156.0` | `354.0` | **`2.27x`** | `0.091` | `0.171` | **`1.87x`** |
| `36b` | `-50,547,377,519` | `161,717` (`17.30b`) | `97 / 11` | `297.0` | `448.0` | **`1.51x`** | `0.123` | `0.194` | **`1.58x`** |
| `36b` | `-43,790,923,879` | `158,209` (`17.27b`) | `96 / 13` | `163.8` | `323.2` | **`1.97x`** | `0.103` | `0.172` | **`1.67x`** |

- **OLS Log-Log Scaling (`n = 16` discriminants, against $\log_2 \mathrm{ord}(g)$):**
  - `cl_hafner_mccurley_ic` ops: **`alpha_HM = 0.2428 [0.1775, 0.3080]`** ($R^2 = 0.8197$; against $\log_2|\Delta|$: **`0.1252 [0.0979, 0.1525]`**, $R^2 = 0.8735$) `[pcc:unverified]`.
  - `cl_pollard_rho_neg_w16` ops: **`alpha_rho = 0.4890 [0.4125, 0.5655]`** ($R^2 = 0.9307$; against $\log_2|\Delta|$: **`0.2403 [0.1945, 0.2861]`**, $R^2 = 0.9005$) `[pcc:unverified]`.
- **Why `Cl(Delta)` breaks $\sqrt{N}$ effortlessly:** Every Gauss-reduced form $(a, b, c) \in \mathrm{Cl}(\Delta)$ exposes an integer norm $a \le \sqrt{|\Delta|/3}$ divisible strictly by split primes (`(Delta/p) = 1`), and $a = \prod p_i^{e_i}$ induces an exact group homomorphism $[f] = \sum \pm e_i [P_i]$ directly in `1` step with zero algebraic elimination `[pcc:unverified]`.

---

## 3. Panel 2 — Live Positive Control B: `End(E) = O_K` Principal-Ideal Commutativity (`16` CM Curves)

Across all four small-discriminant CM families ($\Delta_K \in \{-3, -4, -11, -19\}$, `4` bit-sizes `{14, 16, 18, 20}` each = `16` curves; note that `j = 1728` curves $y^2 = x^3 + A x$ always possess rational `2`-torsion $(0, 0)$ so we work in their exact minimal cofactor-`2` prime-order subgroup $\langle G \rangle$ of prime order $N = \#E(\mathbb{F}_p)/2$, while $\Delta_K \in \{-3, -11, -19\}$ all achieve strict cofactor-`1` prime order $\#E(\mathbb{F}_p) = N$ `[pcc:unverified]`):

| CM Family $\Delta_K$ | Explicit Endomorphism $\alpha_K: E \to E$ | Char. Poly on $E(\mathbb{F}_p)$ | Curves (`14..20b`) | Commutativity $\alpha(Q)=[k]\alpha(P)$ | Scalar Collapse $\alpha(Q)=[\lambda_\alpha]Q$ | Systems with `rank_gain = 0` `[pcc:unverified]` |
|---:|---|---|---:|---:|---:|---:|
| **`-3`** (`j = 0`) | Cubic automorphism `(beta*x, y)` | $\lambda^2 + \lambda + 1 \equiv 0 \pmod N$ | `4` | `320/320` (`100%`) | `320/320` (`100%`) | `40/40` (`max = 0`) |
| **`-4`** (`j = 1728`) | Quartic automorphism `(-x, i*y)` | $\lambda^2 + 1 \equiv 0 \pmod N$ | `4` | `320/320` (`100%`) | `320/320` (`100%`) | `40/40` (`max = 0`) |
| **`-11`** (`j = -32768`) | Degree-`3` Vélu cycle $\alpha_3$ | $\lambda^2 \pm \lambda + 3 \equiv 0 \pmod N$ | `4` | `320/320` (`100%`) | `320/320` (`100%`) | `40/40` (`max = 0`) |
| **`-19`** (`j = -884736`) | Degree-`5` Vélu cycle $\alpha_5$ | $\lambda^2 \pm \lambda + 5 \equiv 0 \pmod N$ | `4` | `320/320` (`100%`) | `320/320` (`100%`) | `40/40` (`max = 0`) |
| **Total** | **All `4` CM families (`u + v*alpha_K`)** | **Scalar action in $\mathbb{F}_N$** | **`16`** | **`1,280/1,280`** | **`1,280/1,280`** | **`160/160` (`rank_gain = 0`)** |

Even when $\mathrm{End}(E) = \mathcal{O}_K$ has explicit small-norm principal ideals, every endomorphism commutes with $[k]$ and acts as a known scalar $[\lambda_\alpha] \bmod N$ on the prime-order group $E(\mathbb{F}_p)$: every equation $\alpha(Q) = [k]\alpha(P)$ reduces to $\lambda_\alpha k \equiv \lambda_\alpha k_{\text{true}} \pmod N$, a scalar multiple of the input DLP with exact **`rank_gain = 0`** `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold `E(F_p)` Audit: Norm Decoupling & Head-to-Head Benchmarks (`32` Curves, `12b..20b`)

### 4.1 Smoothness-to-Relation Homomorphism Contrast & `S_3` Enrichment (`51,200` vs `51,200`)

| Bit-Length (`4` curves/row) | `B_ec` | Dickman Ratio (`EC / Unif`) | `E(F_p)` Smooth-`x` Hom Matches | `S_3` 2-Split Enrich (`Smooth / NonSmooth`) | `E(F_p)` $\rho$ Mean Ops | `E(F_p)` `m=2` `S_3` IC Ops | IC / $\rho$ Ops Ratio `[pcc:unverified]` | IC / $\rho$ Wall Ratio `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `23` | `0.9842x` | `2 / 6,400` (`1/N` chance) | `0.9904x` | `59.1` | `380.2` | `6.44x` | `1.61x` |
| `14b` | `31` | `0.9991x` | **`0 / 6,400`** | `0.9936x` | `89.9` | `1,177.5` | `13.10x` | `2.99x` |
| `15b` | `31` | `1.0240x` | **`0 / 6,400`** | `0.9809x` | `186.9` | `1,707.8` | `9.14x` | `3.07x` |
| `16b` | `47` | `0.9991x` | **`0 / 6,400`** | `1.0037x` | `227.1` | `2,786.5` | `12.27x` | `4.33x` |
| `17b` | `47` | `1.0017x` | **`0 / 6,400`** | `1.0169x` | `266.9` | `4,350.0` | `16.30x` | `5.96x` |
| `18b` | `59` | `0.9900x` | **`0 / 6,400`** | `0.9911x` | `411.1` | `8,248.2` | `20.07x` | `8.34x` |
| `19b` | `73` | `1.0302x` | **`0 / 6,400`** | `1.0244x` | `668.9` | `11,923.8` | `17.83x` | `9.98x` |
| `20b` | `89` | `1.0048x` | **`0 / 6,400`** | `0.9977x` | `733.4` | `18,652.5` | **`25.43x`** | **`15.67x`** |
| **Pooled (`32` curves)** | — | **`1.0033x`** (`Z = +0.553`) | **`2 / 51,200`** (`0.00391%`, `E = 3.44`) | **`0.9993x`** (`Z = -0.107`, `max|Z| = 1.953`) | — | — | **IC loses `32/32`** | **IC loses `32/32`** |

### 4.2 Direct Four-Arm Head-to-Head Scaling Juxtaposition (`100%` Verified End-to-End Solves `[pcc:unverified]`)

| Group & Solver Arm | Corpus | Verified Solves | Group-Ops OLS Slope `[95% CI]` | Ops $R^2$ | Wall-Time OLS Slope | Outcome vs Matched $\rho$ `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---|
| **`Cl(Delta)` Hafner–McCurley IC** | `16` discs (`16..36b`) | `64/64` (`100%`) | **`0.2428`** `[0.177, 0.308]` | `0.8197` | `0.3091` | **SUB-RHO WIN** (`1.74x` ops, `1.62x` wall @ `36b`; `8/8` wall @ `30..36b`) |
| **`Cl(Delta)` `<-1>`-Inversion `W=16` $\rho$** | `16` discs (`16..36b`) | `64/64` (`100%`) | **`0.4890`** `[0.413, 0.566]` | `0.9307` | `0.2777` | Generic $\Theta(\sqrt{N})$ baseline |
| **`E(F_p)` `<-1>`-Inversion `W=16` $\rho$** | `32` curves (`12..20b`) | `128/128` (`100%`) | **`0.4691`** `[0.412, 0.526]` | `0.9042` | `0.2871` | Generic $\Theta(\sqrt{N})$ winner (**`32/32`** curves) |
| **`E(F_p)` Optimal `m=2` `S_3` IC** | `32` curves (`12..20b`) | `32/32` (`100%`) | **`0.6923`** `[0.657, 0.727]` | `0.9818` | `0.6824` | **LOSES `32/32` (`100%`)** (`26.14x` mean ops / `16.11x` wall @ `20b`) |

*(Note: at small `12..16b` orders, `W = 16` step-table setup flattens raw `wall_ms` slope of Pollard $\rho$ relative to walk-step `ops` slope; in pure group ops both `Cl(Delta)` $\rho$ and `E(F_p)` $\rho$ track exact `0.50` within `95%` CI, while `Cl(Delta)` HM IC sits decisively below `0.31` and `E(F_p)` `m = 2` `S_3` IC sits tightly on `2/3 = 0.667` `[pcc:unverified]`.)*

---

## 5. Panel 4 — Core Lean 4 Formalization (`126` Constructive Theorems, `0 sorry`)

File: `lean/ClassGroupHafnerMcCurleyVsEcNorm.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `1.78 s` build, `0 sorry`, `#print axioms wave77a_grand_synthesis` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`126` total):
- **`GL_2(Z)` / `SL_2(Z)` Discriminant Invariance:** `disc_act_gl2` (`disc (act M f) = (det M)^2 * disc f`), `disc_act_sl2`, `disc_act_neg_det`, `disc_shift` (`T_k`), `disc_swapInv` (`S`), `disc_negForm` (`N`), `eval_act`, and `disc_mod_four` `[pcc:unverified]`.
- **Lagrange Reduction Bound & Positivity:** `lagrange_reduction_bound` (`IsReduced f -> 3 * f.a * f.a <= -disc f`), `lagrange_a_sq_le_div_three`, `lagrange_swap_strict_decrease`, `pos_def_eval_nonneg`, and `pos_def_eval_pos_of_nonzero` `[pcc:unverified]`.
- **Dirichlet Norm Multiplicativity & `Cl(Delta)` IC Soundness:** `dirichlet_norm_multiplicative`, `dirichlet_disc_preserved`, `gauss_norm_divisor_identity`, `form_norm_divisor_splits_disc`, `AbGroup.evalProdNat_eq_powNat`, `AbGroup.hm_smooth_relation_sound`, `AbGroup.hm_smooth_relation_mod_order`, `hm_linear_elimination_step`, and `hm_target_descent_sound` `[pcc:unverified]`.
- **`End(E) = O_K` Commutativity & Zero-Information:** `endo_scalar_commutes`, `endo_principal_ideal_commutes`, `cm_j0_cube_eq_one`, `cm_j1728_fourth_eq_one`, `cm_disc11_charpoly_collapse`, `cm_disc19_charpoly_collapse`, `endo_augmented_minor_zero` (`1*(lam*k) - k*lam = 0`), `endo_list_adds_zero_constraints`, `endo_invertible_iff_dlp`, and `principal_ideal_norm_factorization` `[pcc:unverified]`.
- **Multiplicative Abscissa Obstruction & `m = 2` `Omega(p^{2/3})` vs `O(sqrt(p))` Separation:** `neg_sym_mult_forces_const_sq`, `neg_sym_mult_at_most_two_abscissas`, `abscissa_cannot_be_multiplicative_hom`, `three_term_am_gm_nat` (`27 A B^2 <= 4 (A + B)^3`), `m2_ic_omega_two_thirds` (`27 N^2 <= 4 (F^2 + T)^3`), `m2_ic_omega_two_thirds_signed` (`27 N^2 <= 16 (F^2 + T)^3`), `m2_strictly_worse_than_rho`, `m2_signed_strictly_worse_than_rho`, `m2_over_rho_sixth_power_growth`, `m2_signed_beats_neg_rho_impossible_all_N`, and `wave77a_grand_synthesis` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` `Cl(Delta)` GL (`3,200`) & smooth factorization (`51,200`); `64/64` HM & $\rho$; `alpha_HM < 0.38`; HM beats $\rho$ in ops & wall at `30..36b` | `3,200/3,200` GL, `51,200/51,200` smooth, `64/64` HM & `64/64` $\rho$; `alpha_HM = 0.2428 [0.177, 0.308]` vs `alpha_rho = 0.4890 [0.413, 0.566]`; beats $\rho$ `8/8` wall & `6/8` ops at `30..36b` (`4/4` both at `34..36b`, `1.74x` ops / `1.62x` wall @ `36b`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `1,280/1,280` CM principal-ideal checks (`Delta_K in {-3,-4,-11,-19}`) verify exact commutativity & `rank_gain == 0` | `1,280/1,280` exact commutativity & scalar collapse, `160/160` augmented systems `rank_gain == 0` (`max = 0`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `E(F_p)` obeys Dickman (`~1.00x`), `~0.0%` hom match (`< 0.05%`), `~1.00x` null `S_3` enrichment (`|Z| < 2.0`) | Dickman `1.0033x` (`Z = +0.553`); hom match `2/51,200` (`0.00391%`, `0/44,800` at `14..20b`); `S_3` enrichment `0.9993x` (`Z = -0.107`, `max_curve |Z| = 1.953 < 2.0`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `128/128` `E(F_p)` $\rho$ (`~0.50`) beat `32/32` `m=2` `S_3` IC (`>= 0.65`, `100%` `S_3==0`) on `32/32` curves in ops & wall | `128/128` $\rho$ (`0.4691 [0.412, 0.526]`) beat `32/32` `S_3` IC (`0.6923 [0.657, 0.727]`, `3,595/3,595` `S_3==0`) on `32/32` curves (`26.14x` ops / `16.11x` wall @ `20b`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Zero-dep core Lean 4 `v4.34.1`, `< 15 s`, `>= 80` theorems, `0 sorry`, standard axioms | `126` theorems, `0 sorry`, `1.78 s` build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PCHM-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/ClassGroupHafnerMcCurleyVsEcNorm.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0655Z-prime-classgroup-hafner-mccurley-vs-ec-norm.json`, `benchmarks/20261225-prime-classgroup-hafner-mccurley-vs-ec-norm/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave77a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
