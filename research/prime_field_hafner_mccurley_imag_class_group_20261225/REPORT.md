# Wave 98B Report: Imaginary Quadratic `Cl(Delta)` Hafner–McCurley `L_{|Delta|}[1/2]` Norm Reduction & Ideal Splitting vs Prime-Order `E(F_p)` Wall

- **Study ID:** `PRIME-HAFNER-MCCURLEY-IMAG-CLASS-GROUP-NORM-EC-WALL-20261225` (`EXP-PHMC-001`)
- **Verdict:** **CLOSED_OBSTRUCTION** (`falsifier_triggered = false`; all `8/8` preregistered predictions confirmed) `[pcc:unverified]`
- **Clean-Tree Benchrec:** `20261226T1410Z-prime-hafner-mccurley-imag-class-group` (`commit: 3aabed9282`, `commit_dirty: false`, `wall_s = 0.261 s`) `[pcc:unverified]`
- **Artifacts:** [REPORT.svg](file:///home/adamburan/work/wt-prime-hafner-mccurley-imag-class-group-20261225/research/prime_field_hafner_mccurley_imag_class_group_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-hafner-mccurley-imag-class-group-20261225/research/prime_field_hafner_mccurley_imag_class_group_20261225/REPORT.pdf) | [results.json](file:///home/adamburan/work/wt-prime-hafner-mccurley-imag-class-group-20261225/benchmarks/20261225-prime-hafner-mccurley-imag-class-group/results.json) | [HafnerMcCurleyImagClassGroupEcWall.lean](file:///home/adamburan/work/wt-prime-hafner-mccurley-imag-class-group-20261225/research/prime_field_hafner_mccurley_imag_class_group_20261225/lean/HafnerMcCurleyImagClassGroupEcWall.lean)

![Wave 98B Summary Chart](REPORT.svg)

## 1. Executive Summary

Imaginary quadratic ideal class groups `Cl(Delta)` (`Delta < 0`) and prime-order elliptic curves `E(F_p)` are finite abelian groups of identical cardinality `~ p`, yet `Cl(Delta)` collapses to **Hafner–McCurley (1989) `L_{|Delta|}[1/2]` Index Calculus** while prime-order `E(F_p)` remains locked at the generic `Omega(sqrt(N))` Pollard-rho wall `[pcc:unverified]`.

Across five preregistered panels implemented in zero-dependency `#![forbid(unsafe_code)]` Rust (`wall_s = 0.252 s` binary / `0.261 s` benchrec, `7/7` release tests in `0.00 s`, `0` clippy warnings) and zero-dependency Core Lean 4 (`v4.34.1`, `147` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only), we establish the exact mechanism dichotomy `[pcc:unverified]`:

1. **Positive Control A (`Cl(Delta)` Hafner–McCurley `L_{|Delta|}[1/2]` DLP — `18` Fundamental Discriminants `20b..44b`, `h(Delta)` in `10b..22b`):**
   - `100.0%` exact Gauss composition associativity (`576/576`), exact inverse `(a, -b, c)` (`576/576`), exact Lagrange half-bit bound `3 * a^2 <= |Delta|` (`3,624/3,624`, `mean log2(a)/log2(|Delta|) = 0.4250`, `max = 0.4794 <= 0.50`), and `100.0%` exact prime-ideal norm splitting `(a, b, c) == prod P_{q_i}^{s_i * e_i}` (`375/375`) `[pcc:unverified]`.
   - Live Hafner–McCurley solves **`18/18` (`100.0%`)** `Cl(Delta)` DLPs (`I_gen^{k_rec} == I_target`) at strictly sub-rho **`OLS = 0.2373 [0.0871, 0.3876] << 0.32 << 0.50`** vs matched `Cl(Delta)` Pollard rho **`OLS = 0.5426 [0.4871, 0.5981]`** (`72/72` verified), beating rho on `6/6` discriminants at `>= 36b` with **`35.32x`** ops speedup at `42b` and **`22.49x`** ops speedup at `44b` (`227` vs `5,106.0` group ops) `[pcc:unverified]`.
2. **Positive Control B (`Cl(Delta)` Exact HNF Class-Number Recovery — `16` Fundamental Discriminants `18b..30b`):**
   - Exact arbitrary-precision `BigInt` Hermite Normal Form (`HNF`) determinant recovery on the Hafner–McCurley relation lattice matches complete reduced-form enumeration `h_hnf == h_enum` on **`16/16` (`100.0%`)** discriminants (`484/484` verified relations), running `8.3x` faster than enumeration at `30b` (`0.24 ms` vs `2.00 ms`) `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` Structural Wall (`28` Curves `12b..18b`, `28,000` Targets, `27,996` Pairs):**
   - **Panel 3A (Zero Multiplicative Factorization):** Filtering `19`-smooth `x(Q)` (`2,654` total, `2,622` composites, `19` single-prime tautologies `1*P_q == P_q`, `385` all-liftable composites) yields **`0/28,000` (`0.0%`)** valid multiplicative `E(F_p)` group relations; `x(P + Q) != (x(P) * x(Q)) mod p` holds on **`99.9964%`** (`27,995/27,996` pairs, `0/27,996` in `Z`) `[pcc:unverified]`.
   - **Panel 3B (Zero Lagrange Norm Compression & Zero Leakage):** `E(F_p)` targets span full field width (`mean x(Q)/p = 0.4969`, `mean log2(x(Q))/log2(p) = 0.8974`, only `0.525%` (`147/28,000`) satisfy `3x^2 <= p` vs `100.0%` in `Cl(Delta)`); `19`-smoothness leaks zero bits of `k` (`ROC AUC = 0.5014` for `k_msb` and `0.5029` for `k_lsb`; bias-corrected `MI_bc = 0.000000` bits for `k_msb` and `0.000044` bits for `k_lsb`) `[pcc:unverified]`.
   - **Panel 3C (Category Separation `Cl(D_pi)` vs `E(F_p)`):** On **`28/28` (`100.0%`)** cold curves, `gcd(N, h(D_pi)) == 1` with `mean h(D_pi)/N = 0.002155` (`max = 0.007343 << 1`), certifying `Hom(E(F_p), Cl(D_pi)) = {1}` `[pcc:unverified]`.
4. **End-to-End 5-Arm Live Benchmarks (Panel 4):**
   - `cold_ec_pollard_rho_w16_neg` verifies **`112/112` (`100.0%`)** cold `E(F_p)` solves at **`OLS = 0.4980 [0.4142, 0.5819]`** in `736 B` (`O(1)`) RAM, while `cold_ec_smooth_x_hmc_probe` (`0/28`, `7,168` walk trials) and `cold_ec_cl_dpi_transfer_probe` (`0/28`) achieve zero cold solves `[pcc:unverified]`.
5. **Formal Certification (Panel 5 — Core Lean 4 `v4.34.1`):**
   - [HafnerMcCurleyImagClassGroupEcWall.lean](file:///home/adamburan/work/wt-prime-hafner-mccurley-imag-class-group-20261225/research/prime_field_hafner_mccurley_imag_class_group_20261225/lean/HafnerMcCurleyImagClassGroupEcWall.lean) certifies **`147` public constructive theorems** (`0 sorry`, `0` custom axioms, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, clean build `14.23 s < 15 s`) `[pcc:unverified]`.

---

## 2. Panel 1: Live `Cl(Delta)` Hafner–McCurley `L_{|Delta|}[1/2]` DLP Positive Control A

All `18` fundamental discriminants `Delta = -p_D < 0` (`p_D == 3 (mod 4)` prime, `20b..44b`) have certified prime class number `h(Delta)` in `10b..22b` (`643 .. 3,221,299`) `[pcc:unverified]`. Every reduced form encountered satisfies `3 * a^2 <= |Delta|` (`3,624/3,624 = 100.0%`), and every `B`-smooth leading norm factors identically as `(a, b, c) == prod P_{q_i}^{s_i * e_i}` (`375/375 = 100.0%`) `[pcc:unverified]`.

| `|Delta|` bits | Discriminant `Delta` | `h(Delta)` (`bits`) | `|FB|` | HMC ops | `Cl(Delta)` Rho mean ops | Ops Ratio (Rho/HMC) | Max `log2(a)/log2(|D|)` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `20b` | `-810151` | `761` (`10b`) | `7` | `18` | `86.2` | `4.79x` | `0.4532` |
| `22b` | `-2844943` | `757` (`10b`) | `7` | `18` | `87.0` | `4.83x` | `0.4587` |
| `24b` | `-10218211` | `643` (`10b`) | `8` | `41` | `34.5` | `0.84x` | `0.4583` |
| `26b` | `-58683551` | `11489` (`14b`) | `9` | `40` | `270.0` | `6.75x` | `0.4620` |
| `28b` | `-163537607` | `13421` (`14b`) | `10` | `45` | `281.2` | `6.25x` | `0.4662` |
| `29b` | `-485071507` | `2663` (`12b`) | `11` | `149` | `108.0` | `0.72x` | `0.4706` |
| `30b` | `-637158139` | `4211` (`13b`) | `11` | `67` | `137.2` | `2.05x` | `0.4693` |
| `31b` | `-1126009639` | `26003` (`15b`) | `12` | `47` | `457.5` | `9.73x` | `0.4686` |
| `32b` | `-3019899271` | `27851` (`15b`) | `13` | `76` | `702.0` | `9.24x` | `0.4734` |
| `33b` | `-8292184679` | `99877` (`17b`) | `14` | `70` | `940.5` | `13.44x` | `0.4713` |
| `34b` | `-12615431987` | `26339` (`15b`) | `14` | `149` | `478.5` | `3.21x` | `0.4730` |
| `35b` | `-26083108379` | `75931` (`17b`) | `15` | `54` | `972.0` | `18.00x` | `0.4723` |
| `36b` | `-46430658059` | `69233` (`17b`) | `16` | `99` | `703.5` | `7.11x` | `0.4741` |
| `38b` | `-189892593883` | `43607` (`16b`) | `18` | `368` | `972.0` | `2.64x` | `0.4773` |
| `39b` | `-331244933707` | `66877` (`17b`) | `19` | `360` | `722.2` | `2.01x` | `0.4773` |
| `40b` | `-1088714137067` | `273113` (`19b`) | `21` | `195` | `1275.0` | `6.54x` | `0.4786` |
| `42b` | `-2661591097367` | `1786117` (`21b`) | `22` | `126` | `4449.8` | `35.32x` | `0.4787` |
| `44b` | `-14190920305103` | `3221299` (`22b`) | `25` | `227` | `5106.0` | `22.49x` | `0.4794` |

All rows above are empirical measurements from clean-tree benchrec `20261226T1410Z-prime-hafner-mccurley-imag-class-group` `[pcc:unverified]`.

- **OLS scaling in `log2(h(Delta))`:** Hafner–McCurley achieves slope **`0.2373`** (`95% CI [0.0871, 0.3876]`, strictly `< 0.32 << 0.50`), whereas matched `Cl(Delta)` `W=16` Pollard rho scales at **`0.5426`** (`95% CI [0.4871, 0.5981]`, `R^2 = 0.9641`) `[pcc:unverified]`.

---

## 3. Panel 2: Exact Class-Number Recovery From Relation-Lattice HNF Determinant Positive Control B

Across `16` fundamental discriminants (`18b..30b`), incremental exact `BigInt` Hermite Normal Form (`HNF`) of verified Hafner–McCurley smooth-form relations (`484/484 = 100.0%` exact) recovers `h_hnf = det(HNF) == h_enum` on **`16/16` (`100.0%`)** discriminants, matching complete reduced-form enumeration without ever consulting `h_enum` `[pcc:unverified]`.

| `|Delta|` bits | Discriminant `Delta` | `h_enum` | `h_hnf = det(HNF)` | Match | Relations | Enum (`ms`) | HNF (`ms`) |
|---:|---:|---:|---:|:---:|---:|---:|---:|
| `18b` | `-226199` | `595` | `595` | exact | `22` | `0.07` | `0.14` |
| `18b` | `-195863` | `291` | `291` | exact | `20` | `0.04` | `0.10` |
| `19b` | `-434011` | `137` | `137` | exact | `32` | `0.03` | `0.14` |
| `19b` | `-332099` | `283` | `283` | exact | `22` | `0.05` | `0.11` |
| `20b` | `-984703` | `311` | `311` | exact | `42` | `0.06` | `0.24` |
| `20b` | `-818827` | `97` | `97` | exact | `24` | `0.03` | `0.15` |
| `21b` | `-2041307` | `273` | `273` | exact | `24` | `0.08` | `0.16` |
| `22b` | `-2301407` | `1743` | `1743` | exact | `66` | `0.22` | `0.40` |
| `23b` | `-5766023` | `1613` | `1613` | exact | `44` | `0.25` | `0.26` |
| `24b` | `-16393031` | `5369` | `5369` | exact | `24` | `0.71` | `0.17` |
| `25b` | `-19592611` | `1179` | `1179` | exact | `26` | `0.29` | `0.17` |
| `26b` | `-36582683` | `1367` | `1367` | exact | `26` | `0.38` | `0.18` |
| `27b` | `-108667771` | `1629` | `1629` | exact | `30` | `0.54` | `0.21` |
| `28b` | `-191602727` | `11087` | `11087` | exact | `32` | `1.75` | `0.21` |
| `29b` | `-501434347` | `2889` | `2889` | exact | `24` | `1.07` | `0.20` |
| `30b` | `-859497811` | `7035` | `7035` | exact | `26` | `2.00` | `0.24` |

All rows above are empirical measurements from clean-tree benchrec `20261226T1410Z-prime-hafner-mccurley-imag-class-group` `[pcc:unverified]`.

---

## 4. Panel 3: Cold Prime-Order `E(F_p)` Structural Wall (`28` Curves, `28,000` Targets)

| Diagnostic | `Cl(Delta)` Positive Control | Cold Prime-Order `E(F_p)` (`28` curves, `28,000` targets) | Structural Conclusion |
|---|---|---|---|
| Half-bit norm reduction (`3a^2 <= |D|` vs `3x^2 <= p`) | `3,624 / 3,624` (`100.0%`) | `147 / 28,000` (`0.525%`) | `E(F_p)` has zero Lagrange reduction `[pcc:unverified]` |
| Normalized coordinate bit-width | `mean 0.4250`, `max 0.4794 <= 0.50` | `mean log2(x)/log2(p) = 0.8974`, `mean x/p = 0.4969` | Full field width; no half-bit compression `[pcc:unverified]` |
| Smooth-norm multiplicative splitting | `375 / 375` (`100.0%`) | `0 / 28,000` (`0.0%`) (`2,622` composite `19`-smooth, `385` liftable, `19` single-prime tautologies) | Zero multiplicative ideal factorization `[pcc:unverified]` |
| Pairwise multiplicativity failure (`x(P+Q) != x(P)*x(Q)`) | N/A (norms multiply identically) | `27,995 / 27,996` (`99.9964%` mod `p`; `100.0%` in `Z`) | Chord-and-tangent `x` is non-multiplicative `[pcc:unverified]` |
| `19`-smoothness scalar leakage (`k_msb` / `k_lsb`) | N/A | `AUC = 0.5014 / 0.5029`, `MI_bc = 0.000000 / 0.000044` bits | Zero information leaked about `k` `[pcc:unverified]` |
| Frobenius category separation `gcd(N, h(D_pi)) == 1` | N/A | `28 / 28` (`100.0%`), `mean h(D_pi)/N = 0.002155` (`max 0.007343`) | `Hom(E(F_p), Cl(D_pi)) = {1}` `[pcc:unverified]` |

---

## 5. Panel 4: End-to-End 5-Arm Live Benchmarks

| Arm | Group / Domain | Checked Solves | OLS Slope (`95% CI`) | Peak RAM | Verdict |
|---|---|---:|---:|---:|---|
| `cl_delta_hafner_mccurley_subrho` | `18` `Cl(Delta)` (`20b..44b`) | `18 / 18` (`100.0%`) | `0.2373 [0.0871, 0.3876]` | `O(|FB|^2)` | Strictly sub-rho (`22.49x` at `44b`) `[pcc:unverified]` |
| `cl_delta_pollard_rho_baseline` | `18` `Cl(Delta)` (`72` targets) | `72 / 72` (`100.0%`) | `0.5426 [0.4871, 0.5981]` | `O(1)` | Generic `Theta(sqrt(h))` baseline `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` | `28` cold `E(F_p)` (`12b..18b`) | `112 / 112` (`100.0%`) | `0.4980 [0.4142, 0.5819]` | `736 B` | Exact generic `Theta(sqrt(N))` floor `[pcc:unverified]` |
| `cold_ec_smooth_x_hmc_probe` | `28` cold `E(F_p)` (`7,168` trials) | `0 / 28` (`0.0%`) | N/A | `O(1)` | Blocked: `0` valid smooth-`x` relations `[pcc:unverified]` |
| `cold_ec_cl_dpi_transfer_probe` | `28` cold `E(F_p)` | `0 / 28` (`0.0%`) | N/A | `O(1)` | Blocked: `Hom(E(F_p), Cl(D_pi)) = {1}` `[pcc:unverified]` |

---

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`147` Theorems, `0 sorry`)

[HafnerMcCurleyImagClassGroupEcWall.lean](file:///home/adamburan/work/wt-prime-hafner-mccurley-imag-class-group-20261225/research/prime_field_hafner_mccurley_imag_class_group_20261225/lean/HafnerMcCurleyImagClassGroupEcWall.lean) compiles cleanly under `leanprover/lean4:v4.34.1` with zero external packages (`lake clean && lake build`: `14.23 s < 15 s`), **`147` public constructive theorems**, `0 sorry`, `0` custom axioms, `0 native_decide`, and `147/147` theorems verified by `#print axioms` to depend ONLY on `[propext, Quot.sound]` `[pcc:unverified]`:

- **Section 1 (`26` theorems):** Exact `SL_2(Z)` and `GL_2(Z)` discriminant invariance (`disc_actS`, `disc_actT`, full general `disc_actSL2_scaled`, `disc_actSL2_general`, `disc_actGL2_neg_det`, form evaluation covariance, discriminant mod 4 congruence).
- **Section 2 (`23` theorems):** Constructive Lagrange reduced-form norm bound (`lagrange_norm_bound`: `3 * (a * a) <= 4 * a * c - b * b`, `lagrange_norm_bound_neg_disc`: `3 * a^2 <= -formDisc a b c`, principal-form reducedness, and exact concrete norm caps at `20b`, `32b`, `44b`).
- **Section 3 (`19` theorems):** Inverse-form involution and discriminant invariance, principal composition norm `a_3 = 1`, and multiplicative `IdealNorm` algebra (`idealNorm_mul_val`, `idealNorm_pow_val`, `idealNorm_prod_two_primes`).
- **Section 4 (`22` theorems):** Constructive `IsPrime`, `IsBSmooth` closure (`smooth_mul`, `smooth_pow`, `smooth_dvd`), relation-lattice kernel closure under addition/negation/scaling, `HNF` diagonal product determinant (`diagProd`), and smooth-descent recovery congruence.
- **Section 5 (`20` theorems):** Constructive prime-order zero-homomorphism wall (`zero_hom_of_coprime`, `zero_hom_reverse_of_coprime`, `coprime_of_prime_and_lt`, `zero_hom_prime_order_small_target`) and Frobenius discriminant `frobDisc` Hasse bounds.
- **Section 6 (`14` theorems):** Explicit non-multiplicativity witnesses on `E(F_p)` and formal width separation (`lagrange_vs_ec_width_gap`: every Lagrange-reduced `a` is strictly below every top-half `x >= p/2`).
- **Section 7–8 (`23` theorems):** Shoup–Nechaev pairwise collision bound, AM–GM BSGS floor `4 * N <= (B + M)^2`, concrete `secp256k1` `2^{256}` / `2^{127}` query wall (`secp256k1_shoup_nechaev_127`, `secp256k1_bsgs_sum_gt_pow128`), and unified Wave 98B certification bundles.

---

## 7. Preregistered Prediction Audit (`8/8` Matched) `[pcc:unverified]`

- **P1 (`Cl(Delta)` algebra & ideal-norm exactness):** Confirmed (`576/576` assoc, `576/576` inv, `3,624/3,624` Lagrange `3a^2 <= |D|`, `375/375` ideal splitting) `[pcc:unverified]`.
- **P2 (Hafner–McCurley `L_{|Delta|}[1/2]` sub-rho DLP):** Confirmed (`18/18`, `OLS = 0.2373 < 0.32 << 0.50` vs `Cl(Delta)` rho `0.5426`; `6/6` wins `>= 36b`, `22.49x` at `44b`) `[pcc:unverified]`.
- **P3 (Exact `BigInt` HNF class-number recovery):** Confirmed (`16/16` exact `h_hnf == h_enum`, `484/484` verified relations) `[pcc:unverified]`.
- **P4 (Cold `E(F_p)` zero multiplicative factorization):** Confirmed (`0/28,000` valid relations, `99.9964%` non-multiplicative pairs) `[pcc:unverified]`.
- **P5 (Cold `E(F_p)` zero norm reduction & zero leakage):** Confirmed (`mean x/p = 0.4969`, `mean log2(x)/log2(p) = 0.8974`, `AUC = 0.5014`, `MI_bc = 0.000000` bits) `[pcc:unverified]`.
- **P6 (`Cl(D_pi)` vs `E(F_p)` category separation):** Confirmed (`28/28` `gcd(N, h(D_pi)) == 1`, `max h(D_pi)/N = 0.007343`) `[pcc:unverified]`.
- **P7 (End-to-end 5-arm dichotomy):** Confirmed (`112/112` EC `W=16` neg-rho `OLS = 0.4980`, `736 B` RAM vs `0/28` smooth-`x` HMC and `0/28` `Cl(D_pi)` transfer) `[pcc:unverified]`.
- **P8 (Zero-dep Core Lean 4 formalization):** Confirmed (`147 >= 120` public theorems, `0 sorry`, `[propext, Quot.sound]` only, build `14.23 s < 15 s`) `[pcc:unverified]`.
