# Wave 106C Report: Prime-Field `E(F_p)` Hecke Operators `T_ell` & Modular Correspondence Tate-Isogeny and Scalar-Commutativity Wall (`PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225`)

- **Study ID:** `PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225` (`EXP-PHEC-001`)
- **Branch:** `research/prime-hecke-operators-modular-correspondence-ec-20261225` (based on `e5fb390e21`)
- **Bench Record:** `benchmarks/records/20261226T1712Z-prime-hecke-operators-modular-correspondence-ec.json` (`commit_dirty: false`, `wall_s: 0.689 s`, raw `benchmarks/20261225-prime-hecke-operators-modular-correspondence-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `native/src/main.rs`; `5/5` release unit tests in `0.01 s`, `0` clippy warnings under `-D warnings`) + pure Core Lean 4 (`lean/HeckeOperatorsModularCorrespondenceEcWall.lean`, `leanprover/lean4:v4.34.1`, `188` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `#print axioms` strictly within `[propext, Quot.sound]`, `2.25 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 106C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction (`Tate-Isogeny & Scalar-Commutativity Wall`) on prime-order `E(F_p)` ECDLP with `100.0%` verified positive controls across modular cusp forms, supersingular Brandt matrices, geometric Vélu duality, and CM `6`-orbit Pollard $\rho$ `[pcc:unverified]`.**

1. **Panel 1 (Positive Control A — Modular Forms $S_2(\Gamma_0(M))$ & Supersingular Brandt Matrices $B(\ell)$):** Across `12` classical Cremona curves (`11a1..37a1`), exact Frobenius trace computation ($p \le 97$) and multiplicative $q$-expansion assembly verify **`2,100 / 2,100`** (`100.0%`) Hecke eigenform equations $T_\ell(f_E) = a_\ell(E) f_E$, **`6,660 / 6,660`** (`100.0%`) Hecke commutativity identities $T_{\ell_1} T_{\ell_2}(f_E) = T_{\ell_2} T_{\ell_1}(f_E)$, and **`282 / 282`** (`100.0%`) Ramanujan–Petersson bounds $a_p(E)^2 \le 4p$. Across `12` supersingular primes (`37..107`), exact $\mathbb{F}_{p^2}$ Vélu $2$- and $3$-isogeny graph enumeration verifies **`12 / 12`** exact Eichler–Deuring mass $\sum_i 1/|\operatorname{Aut}(E_i)| = (p-1)/24$, **`12 / 12`** exact row-sums (`3` for $B(2)$, `4` for $B(3)$), **`12 / 12`** weighted detailed-balance symmetry, and **`12 / 12`** exact Brandt commutativity $B(2) B(3) = B(3) B(2)$ `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Geometric Vélu $\hat{\phi} \circ \phi = [\ell]$ & CM `6`-Orbit Constant-Factor Speedup):** Across `24` ordinary curves (`12..18b`, $\ell \in \{2, 3, 5\}$), exact Kohel–Vélu isogenies and rescaled duals verify **`2,400 / 2,400`** (`100.0%`) group homomorphism, **`2,400 / 2,400`** (`100.0%`) exact dual composition $\hat{\phi}(\phi(P)) = [\ell] P$, and **`24 / 24`** exact order preservation. On `12` prime-order $j = 0$ curves (`12..18b`, $p \equiv 1 \pmod 3$), the cubic automorphism $\psi(x, y) = (\omega x, y)$ verifies **`1,200 / 1,200`** exact $\psi([k]G) = [\lambda k]G$ checks, and live `W = 16` Pollard $\rho$ verifies **`96 / 96`** solves in each of three modes (raw, negation-only, `6`-orbit CM+negation) with constant-factor geometric speedup **`2.431x`** over raw (theory $\sqrt{6} = 2.449\times$) and **`1.752x`** over negation-only (theory $\sqrt{3} = 1.732\times$), while preserving parallel $\Omega(\sqrt{N})$ scaling across all three modes (OLS slopes **`0.531`**, **`0.537`**, **`0.475`**) `[pcc:unverified]`.
3. **Panel 3A & 3B (Cold Prime-Order `E(F_p)` Geometric Hecke Wall & `3`-Hop Chain Invariance — `28` Cold Curves `12..18b`, `28,000` Targets):** Across `28` cold ordinary prime-order curves admitting rational Elkies $\ell$-isogenies ($\ell \in \{3, 5, 7, 11\}$: `8` at $\ell=3$, `11` at $\ell=5$, `6` at $\ell=7$, `3` at $\ell=11$), exact Kohel–Vélu evaluation verifies **`28,000 / 28,000`** (`100.0%`) $\phi([k]G) = [k]\phi(G)$, **`28,000 / 28,000`** (`100.0%`) $\hat{\phi}(\phi(P)) = [\ell] P$, **`28,000 / 28,000`** (`100.0%`) geometric Hecke scalar collapse $T_\ell^{\mathrm{rat}}(P) = [c_\ell \cdot \ell] P$, and **`28 / 28`** exact prime-order preservation (`0 / 28` lose prime order). Coordinate/trace probes find **`0 / 28`** leaking curves (`ROC-AUC(LSB(k))` mean **`0.4999`** on $\phi(Q)$ and **`0.5027`** on $T_\ell^{\mathrm{rat}}(Q)$, `MI_bc` mean **`0.00316`** and **`0.00372`** bits, `max |Z| = 2.728 < 3.5`) and **`0 / 28`** sub-rho Hecke solves. Non-backtracking `3`-hop rational isogeny chains (`84` hops total) verify **`28,000 / 28,000`** homomorphism and **`84 / 84`** hop order preservation, with zero $B$-smoothness enrichment (**`0.2471`** on $E_0$ vs **`0.2458`** on $E_3$, `Welch Z = -0.313`, `pooled Z = -0.363`, **`0 / 28`** enriched) and zero `LSB(k)` gain (**`0.5023`** vs **`0.4933`**, `Welch Z = -1.587`, **`0 / 28`** leaking) `[pcc:unverified]`.
4. **Panel 4 (E2E Head-to-Head `W = 16` Negation Pollard $\rho$ on $E_0$ vs $E_1$):** Across **`112`** targets (`28` curves $\times$ `4` targets), `W = 16` negation-folded Pollard $\rho$ verifies **`112 / 112`** exact `[k_rec]G == Q` solves on $E_0$ and **`112 / 112`** matching solves on Hecke-isogenous $E_1$ (`112 / 112` identical recovered scalars), operates in strictly $O(1)$ working memory (**`800 B < 1 KiB`**), exhibits $\Omega(\sqrt{N})$ scaling on both curves (OLS **`0.461`** on $E_0$ vs **`0.500`** on $E_1$), and shows statistically indistinguishable step counts ($S_\rho$: **`1.539`** vs **`1.577`**, **`Welch Z = +0.310`**) vs **`0 / 28`** cold Hecke solves `[pcc:unverified]`.
5. **Panel 5 (Pure Core Lean 4 Formalization — `188` Theorems, `0 sorry`):** `lean/HeckeOperatorsModularCorrespondenceEcWall.lean` proves **`188`** public constructive theorems under `leanprover/lean4:v4.34.1` (`2.25 s`, `[propext, Quot.sound]` only), certifying Hecke commutativity $T_{\ell_1} T_{\ell_2} = T_{\ell_2} T_{\ell_1}$, Brandt matrix row-sums and Eichler–Deuring mass, Tate coprime-isogeny DLP/order equivalence, scalar-commutativity bijection invariance (exact zero smoothness/parity delta), finite orbit $\Omega(\sqrt{N/r})$ lower bounds, and concrete `secp256k1` theorems proving $j = 0$, $r = 6$, $\log_2(\sqrt{6}) < 2$ bits, and strictly **`> 2^126`** remaining Pollard $\rho$ steps `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Modular Form Hecke Operators & Supersingular Brandt Matrices

### 2.1 Panel 1A: `12` Classical Cremona Curves $E/\mathbb{Q}$ (`11a1..37a1`, $p \le 97$, $n \le 60$) `[pcc:unverified]`

| Metric | Exact Verification `[pcc:unverified]` | Scope |
|---|---:|---|
| Hecke eigenform $T_\ell(f_E)(n) = a_\ell a_n$ | **`2,100 / 2,100` (`100.0%`)** | `12` curves, good $\ell \in \{2, 3, 5, 7\}$, $n = 1 \dots 60$ |
| Hecke commutativity $(T_{\ell_1} T_{\ell_2} f_E)(n) = (T_{\ell_2} T_{\ell_1} f_E)(n)$ | **`6,660 / 6,660` (`100.0%`)** | `12` curves, all good pairs $(\ell_1, \ell_2)$, $n = 1 \dots 60$ |
| Ramanujan–Petersson bound $a_p(E)^2 \le 4p$ | **`282 / 282` (`100.0%`)** | All good primes $p \le 97$ across all `12` curves |

### 2.2 Panel 1B: `12` Supersingular Primes (`37..107`) — Brandt Matrices $B(2), B(3)$ `[pcc:unverified]`

| Prime `p` | `#SS(F_{p^2})` | Mass $\times 24$ (exact $p-1$) | $B(2)$ Row-Sum `3` | $B(3)$ Row-Sum `4` | Detailed Balance | $B(2)B(3)=B(3)B(2)$ |
|---:|---:|---:|:---:|:---:|:---:|:---:|
| `37` | `3` | `36 / 36` | exact | exact | exact | exact |
| `43` | `4` | `42 / 42` | exact | exact | exact | exact |
| `47` | `5` | `46 / 46` | exact | exact | exact | exact |
| `53` | `5` | `52 / 52` | exact | exact | exact | exact |
| `59` | `6` | `58 / 58` | exact | exact | exact | exact |
| `67` | `6` | `66 / 66` | exact | exact | exact | exact |
| `71` | `7` | `70 / 70` | exact | exact | exact | exact |
| `79` | `7` | `78 / 78` | exact | exact | exact | exact |
| `83` | `8` | `82 / 82` | exact | exact | exact | exact |
| `89` | `8` | `88 / 88` | exact | exact | exact | exact |
| `101` | `9` | `100 / 100` | exact | exact | exact | exact |
| `107` | `10` | `106 / 106` | exact | exact | exact | exact |
| **Total (`12/12`)** | `3..10` | **`12 / 12` (`100.0%`)** | **`12 / 12`** | **`12 / 12`** | **`12 / 12`** | **`12 / 12`** |

---

## 3. Panel 2 — Positive Control B: Geometric Vélu Duality & CM `6`-Orbit Rho

- **Panel 2A (`24` Ordinary Curves `12..18b`, `8` each for $\ell \in \{2, 3, 5\}$, `100` points/curve):** Exact Kohel–Vélu isogeny $\phi: E \to E'$ and rescaled dual $\hat{\phi}: E' \to E$ verify **`2,400 / 2,400`** (`100.0%`) group homomorphism $\phi(P+Q)=\phi(P)+\phi(Q)$, **`2,400 / 2,400`** (`100.0%`) dual identity $\hat{\phi}(\phi(P)) = [\ell]P$, and **`24 / 24`** exact order preservation `#E'(F_p) = #E(F_p)` `[pcc:unverified]`.
- **Panel 2B (`12` Prime-Order $j = 0$ Curves `12..18b`, $p \equiv 1 \pmod 3$, `8` Targets/Curve = `96` Live Solves/Mode):** Exact cubic CM check $\psi([k]G) = [\lambda k]G$ verifies **`1,200 / 1,200`** (`100.0%`) `[pcc:unverified]`:

| Rho Mode | Orbit Size `r` | Verified Solves `[pcc:unverified]` | Geom. Speedup vs Mode `[pcc:unverified]` | Theory $\sqrt{r_{\text{six}}/r}$ | OLS Step Slope `[95% CI]` (`R^2`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| **Raw `W = 16` Rho** | `1` | **`96 / 96`** | `1.000x` (`2.431x` slower than `6`-orbit) | `2.449x` ($\sqrt{6}$) | `0.531 [0.471, 0.590]` (`0.968`) |
| **Negation `W = 16` Rho** | `2` | **`96 / 96`** | `1.387x` (`1.752x` slower than `6`-orbit) | `1.732x` ($\sqrt{3}$) | `0.537 [0.480, 0.594]` (`0.972`) |
| **CM + Negation `6`-Orbit Rho** | `6` | **`96 / 96`** | **`2.431x`** vs raw / **`1.752x`** vs neg | `2.449x` / `1.732x` | **`0.475 [0.397, 0.552]`** (`0.935`) |

All three modes preserve exact $\Omega(\sqrt{N})$ slope (`~0.50`), demonstrating that CM automorphism orbits deliver strictly an $O(1)$ constant-factor shift ($\le \sqrt{6} \approx 2.45\times$) and never sub-rho complexity `[pcc:unverified]`.

---

## 4. Panels 3A, 3B & 4 — Cold Prime-Order `E(F_p)` Wall & E2E Head-to-Head Benchmark

### 4.1 Panel 3A (`28` Cold Prime-Order Curves `12..18b`, `28,000` Targets) `[pcc:unverified]`

- **Elkies Degree Mix:** $\ell = 3$ (`8` curves), $\ell = 5$ (`11` curves), $\ell = 7$ (`6` curves), $\ell = 11$ (`3` curves); rational $\ell$-isogeny multiplicity $c_\ell \in \{1, 2, 4\}$ (`12`, `15`, `1` curves respectively) `[pcc:unverified]`.
- **Algebraic Wall Verification:** **`28,000 / 28,000`** exact $\phi([k]G) = [k]\phi(G)$, **`28,000 / 28,000`** exact $\hat{\phi}(\phi(P)) = [\ell]P$, **`28,000 / 28,000`** exact $T_\ell^{\mathrm{rat}}(P) = [c_\ell \cdot \ell]P$, and **`28 / 28`** exact order invariance (`0 / 28` lose prime order) `[pcc:unverified]`.
- **Statistical Leakage Probe:** Mean `ROC-AUC(LSB(k))` = **`0.4999`** on $x(\phi(Q))$ (`Stouffer Z = -0.017`) and **`0.5027`** on $x(T_\ell^{\mathrm{rat}}(Q))$ (`Stouffer Z = +0.775`); mean Miller–Madow `MI_bc` = **`0.00316`** bits ($\phi$) and **`0.00372`** bits ($T_\ell^{\mathrm{rat}}$); worst-case per-curve statistic across all `28` curves and `4` probes `max |Z| = 2.728 < 3.5`; **`0 / 28`** leaking curves and **`0 / 28`** sub-rho Hecke solves `[pcc:unverified]`.

### 4.2 Panel 3B (`3`-Hop Rational Isogeny Chains, `28` Cold Curves, `84` Hops, `28,000` Targets) `[pcc:unverified]`

- **Chain Homomorphism & Order Invariance:** **`28,000 / 28,000`** exact $\Phi_3([k]G) = [k]\Phi_3(G)$ and **`84 / 84`** exact order preservation across all `3` hops (`hop_ell`: `8` at $\ell=5$, `13` at $\ell=7$, `7` at $\ell=11$) `[pcc:unverified]`.
- **Smoothness & Coordinate Invariance:** $B$-smoothness fraction of $x(\Phi_3(Q))$ ($B = \max(5, \lfloor\sqrt{p}/2\rfloor)$) is **`0.2458`** on $E_3$ vs **`0.2471`** on $E_0$ (**`Welch Z = -0.313`**, **`pooled Z = -0.363`**, `max |Z| = 2.932`, **`0 / 28`** enriched curves). `LSB(k)` `ROC-AUC` is **`0.4933`** on $E_3$ vs **`0.5023`** on $E_0$ (**`Welch Z = -1.587`**, `max |Z| = 2.084`, **`0 / 28`** leaking curves) `[pcc:unverified]`.

### 4.3 Panel 4 (E2E `W = 16` Negation Pollard $\rho$ on $E_0$ vs Hecke-Isogenous $E_1$, `112` Targets) `[pcc:unverified]`

| Curve / Solver | Verified Solves `[pcc:unverified]` | Working RAM | Mean $S_\rho = \text{steps}/\sqrt{N}$ `[pcc:unverified]` | OLS Step Slope `[95% CI]` (`R^2`) `[pcc:unverified]` | Welch `Z` (`E_1 - E_0`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| **Original $E_0(\mathbb{F}_p)$ (`W = 16` Neg Rho)** | **`112 / 112`** | **`800 B`** | **`1.539`** | `0.461 [0.380, 0.542]` (`0.827`) | — |
| **Isogenous $E_1(\mathbb{F}_p) = \phi(E_0)(\mathbb{F}_p)$** | **`112 / 112`** (`112/112` exact $k$) | **`800 B`** | **`1.577`** | `0.500 [0.422, 0.577]` (`0.860`) | **`+0.310`** (null) |
| **Cold Hecke / Modular Correspondence Solver** | **`0 / 28`** curves | — | — | — | Obstructed |

---

## 5. Panel 5 — Pure Core Lean 4 Formalization (`188` Theorems, `0 sorry`)

File: `lean/HeckeOperatorsModularCorrespondenceEcWall.lean` (`leanprover/lean4:v4.34.1`, NO Mathlib, `188` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `#print axioms` verified strictly within `[propext, Quot.sound]`, clean `lake build` in `2.25 s`) `[pcc:unverified]`.

Key machine-checked theorem families (`188` total):
1. **Hecke Algebra & Commutativity (`32` theorems):** `heckeOp_linear_comb`, `hecke_eigenform_iff`, `hecke_eigenform_prime_sq`, `hecke_eigenform_prime_cube`, `hecke_eigenform_iter_two`, general coprime commutativity `heckeOp_comm_coprime`, concrete `heckeOp_comm_2_3`..`heckeOp_comm_5_7`, and Ramanujan–Petersson bounds `[pcc:unverified]`.
2. **Brandt Matrix Algebra & Eichler–Deuring Mass (`32` theorems):** `matMul_assoc`, `rowSum_matMul_const`, `brandt_b2_b3_rowSum_eq_12`, `detailedBalance_add`, `detailedBalance_unit_weights_symm`, general congruence theorems `eichler_deuring_mod12_eq1/5/7/11`, and exact mass theorems for all `12` Panel 1B primes (`37..107`) `[pcc:unverified]`.
3. **Tate Isogeny Order- & DLP-Preservation (`30` theorems):** `hom_dlp_forward`, `hom_three_hop_dlp`, `coprime_isogeny_injective`, `coprime_isogeny_dlp_iff` ($\phi(Q)=[k]\phi(G) \iff Q=[k]G$), `coprime_isogeny_order_exact`, `dual_comp_three_hops`, `multihop_three_dlp_iff`, and `tate_isogeny_prime_order_preserved` `[pcc:unverified]`.
4. **Scalar-Commutativity & Zero-Information Wall (`35` theorems):** `geomHeckeSum_eq_scalar`, `geomHeckeFull_eq_scalar`, `geomHeckeSum_comm_secret_k`, `geomHeckeSum_zero_eigenvalue_separation`, `scalarEndo_isBijOn`, double-counting `bijection_preserves_sum`, `scalarEndo_preserves_countPred`, `hecke_cannot_extract_k_parity`, `hecke_cannot_boost_smoothness`, and `hecke_zero_smoothness_delta` `[pcc:unverified]`.
5. **Finite Automorphism / CM Orbit $\Omega(\sqrt{N/r})$ Lower Bounds (`28` theorems):** `orbit_count_lower_bound`, `birthday_orbit_lower_bound`, `orbit_bit_loss_bounded`, `orbit_never_quarter_root`, `orbit_never_cube_root`, `cm_eigenvalue_cube_eq_one`, `cm_orbit_r6_lt_two_bits`, and `cm_orbit_wall_constant_factor` `[pcc:unverified]`.
6. **Concrete `secp256k1` Bounds & Master Synthesis (`31` theorems):** `secp256k1_p_formula`, `secp256k1_j_invariant_zero`, `secp256k1_p_mod_3_eq_1`, `secp256k1_n_mod_3_eq_1`, `secp256k1_n_coprime_2/3/5/7/11`, exact cyclotomic `secp256k1_beta_cyclotomic` & `secp256k1_lambda_cyclotomic`, `secp256k1_orbit_r6_bound_gt_2_pow_252`, `secp256k1_remaining_rho_steps_gt_2_pow_126` (`∀ s, secp256k1_n <= s*s*6 -> 2^126 < s`), `secp256k1_hecke_bijection_wall`, and master synthesis `wave106c_hecke_modular_correspondence_ec_wall` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result `[pcc:unverified]` | Verdict |
|---|---|---|---|
| **P1** | `100%` Panel 1A eigen/comm/Ramanujan + `12/12` Panel 1B Brandt mass/rows/DB/comm | `2,100/2,100` eigen, `6,660/6,660` comm, `282/282` Ramanujan; `12/12` mass, rows, DB, `B(2)B(3)=B(3)B(2)` | **Confirmed** `[pcc:unverified]` |
| **P2** | `2,400/2,400` Vélu hom/dual, `24/24` order; `1,200/1,200` CM, `96/96` solves, `O(1)` speedup & `OLS` `[0.44, 0.56]` | `2,400/2,400` hom/dual, `24/24` order; `1,200/1,200` CM, `96/96x3` solves, `2.431x` raw / `1.752x` neg, OLS `0.531/0.537/0.475` | **Confirmed** `[pcc:unverified]` |
| **P3** | `28,000/28,000` hom/dual/Hecke-scalar, `28/28` order, `0/28` leak (`max |Z| < 3.5`), `0/28` solves | `28,000/28,000` hom/dual/Hecke-scalar, `28/28` order, AUC `0.4999/0.5027`, `MI_bc <= 0.00372`, `max |Z| = 2.728`, `0/28` leak/solves | **Confirmed** `[pcc:unverified]` |
| **P4** | `28,000/28,000` `3`-hop hom, `84/84` order, `|Welch Z| < 3.0`, `0/28` enriched/leaking | `28,000/28,000` hom, `84/84` order, smooth `0.2471 vs 0.2458` (`Welch Z = -0.313`), AUC `0.5023 vs 0.4933` (`Welch Z = -1.587`), `0/28` | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` solves on `E_0` and `E_1`, `< 1 KiB` RAM, OLS `[0.44, 0.56]`, `|Welch Z| < 2.5` | `112/112` on `E_0` & `E_1` (`112/112` exact match), `800 B` RAM, OLS `0.461` vs `0.500`, `Welch Z = +0.310` | **Confirmed** `[pcc:unverified]` |
| **P6** | Pure Core Lean 4 `v4.34.1`, `>= 165` theorems, `0 sorry`, `[propext, Quot.sound]`, `< 15 s` | **`188`** public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `2.25 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PHEC-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/HeckeOperatorsModularCorrespondenceEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1712Z-prime-hecke-operators-modular-correspondence-ec.json`, `benchmarks/20261225-prime-hecke-operators-modular-correspondence-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave106c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
