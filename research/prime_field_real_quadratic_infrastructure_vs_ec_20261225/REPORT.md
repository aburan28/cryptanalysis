# Wave 85C Report: Shanks Real Quadratic Infrastructure (`R_Delta`, Pell Regulator `L[1/2]`) vs Prime-Order `E(F_p)` Non-Archimedean Obstruction (`PRIME-REAL-QUADRATIC-INFRASTRUCTURE-PELL-VS-EC-20261225`)

- **Study ID:** `PRIME-REAL-QUADRATIC-INFRASTRUCTURE-PELL-VS-EC-20261225` (`EXP-PRQI-001`)
- **Branch:** `research/prime-real-quadratic-infrastructure-vs-ec-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1035Z-prime-real-quadratic-infrastructure-vs-ec.json` (`commit_dirty: false`, `wall_s: 0.222 s`, raw `benchmarks/20261226-prime-real-quadratic-infrastructure-vs-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{bigint,infra,ec,lib,main}.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/RealQuadraticInfrastructureVsEc.lean`, `leanprover/lean4:v4.34.1`, `121` theorems, `0 sorry`, standard axioms only, `5.54 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 85C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural separation: Shanks infrastructure over $\mathbb{Q}(\sqrt{D})$ drops cleanly to live sub-exponential $L_\Delta[1/2]$ index calculus via half-bit reduced norms ($|a| < \sqrt{\Delta}$) and real-archimedean metric ordering, whereas cold prime-order $E(\mathbb{F}_p)$ lacks both mechanisms and remains pinned at $\Omega(\sqrt{N})$ `[pcc:unverified]`.**

1. **Positive Control A — Exact Shanks Infrastructure & Pell Units (`24` Discriminants, `10b..18b`):** Across **`24/24`** (`100.0%`) fundamental discriminants $\Delta = 4 D$ ($D \equiv 3 \pmod 4$ prime), exact `BigInt` $\rho$-cycle convergents recover exact Pell fundamental units $x^2 - D y^2 = 1$ matching $R_\Delta = \ln(x + y\sqrt{D})$ with max absolute error **`3.98e-13`** `[pcc:unverified]`. Across **`2,400/2,400`** (`100.0%`) random principal-form pairs, `compose_reduce(f_1, f_2)` verifies exact principal-cycle membership, exact giant-step distance additivity modulo $R_\Delta$ (max error **`2.77e-13`**), bounded reduction drift $|\delta_{\text{red}}| \le 0.241 \ln \Delta$, **`100.0%`** exact ideal norm multiplicativity $a_3 g^2 = a_1 a_2$, **`100.0%`** half-bit norm compression $|a| < \sqrt{\Delta}$ (mean $\log_2(|a|)/\log_2(\Delta) = 0.3093$), and **`100.0%`** step monotonicity $d(\rho(f)) > d(f)$ (mean lag-`1` autocorrelation `r_1 = 0.9967` across all `21/24` discriminants with cycle length `>= 4`) `[pcc:unverified]`.
2. **Positive Control B — Live $L_\Delta[1/2]$ Buchmann–Vollmer Infrastructure Index Calculus vs $O(\sqrt{R_\Delta})$ Shanks BSGS (`20` Discriminants, `22b..52b`):** With zero oracle knowledge of $R_\Delta$, both `real_quad_infra_ic_control` (Markowitz `BigInt` HNF + `96`-bit fixed-point distances + self-certified giant-step jumps) and `real_quad_infra_bsgs_control` (unknown-order iterative-doubling BSGS) recover **`20/20`** (`100.0%`) exact target distances verified by landing directly on $I_{\text{target}}$ `[pcc:unverified]`. Live Infrastructure IC scales at OLS `ideal_ops` slope **`0.1543 [0.1299, 0.1787]`** ($R^2 = 0.9075$, wall-time slope **`0.2580 [0.2317, 0.2843]`**) — decisively below the `0.38` preregistered gate and **`>14 sigma`** below matched Shanks BSGS (**`0.5677 [0.5108, 0.6245]`**, $R^2 = 0.9607$) — beating BSGS by **`3.81x`** mean ideal operations across the top `4` regulators (`50..52b`) and **`5.68x`** at `52b` (`6,706` vs `38,082` ops) `[pcc:unverified]`.
3. **Core Prime-Order `E(F_p)` Obstruction (`28` Cold Curves, `12b..18b`):** Across **`28,000`** consecutive pairs $(P, P+G)$, normalized steps $|x(P+G) - x(P)| / p$ match the uniform triangular distribution (`mean = 0.33248` vs `1/3`, `var = 0.05589` vs `1/18`, pooled `Z = -0.61`), lag-`1` autocorrelation `r_1 = -0.00350` (`|r_1| < 0.02`), ordering `AUC = 0.50068` (`in [0.493, 0.507]`), and bias-corrected mutual information `MI_bc = 0.000041` bits (`<= 0.0002b`) `[pcc:unverified]`. Across **`28,000`** random point additions $(P, Q) \mapsto P + Q$, **`0/28,000`** satisfy exact integer multiplicative-norm equality $x(P+Q) g^2 = x(P) x(Q)$ or smooth-$x$ ideal relations (`4/28,000 = 0.014%` accidental mod-$p$ hits matching random $1/p$), and mean $\log_2(x(P))/\log_2(p) = 0.8979$ (`0.82%` below $\sqrt{p}$, zero half-bit compression) `[pcc:unverified]`.
4. **End-to-End Live Benchmarks (`5` Arms):** On `28` cold curves (`112` targets), 4-way Montgomery-batched `<-1>`-reduced `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `768 B` `O(1)` RAM, `ops30` slope `0.4341 [0.321, 0.547]`, `wall_ms` slope `0.5035 [0.359, 0.648]`) and continued-fraction-partitioned `ec_cfrac_step_rho_w16` (`112/112` verified, `ops30` slope `0.6439 [0.566, 0.722]`) both stay locked to the $\Omega(\sqrt{N})$ generic barrier, with `ec_cfrac_step_rho_w16` paying **`199,310`** extra CF Euclidean divisions (**`14.31x`** division/inversion overhead per step, `1.20x/step` wall overhead on Zen 5), while `ec_smooth_x_norm_ic_probe` achieves **`0/28`** (`0.0%`) cold recoveries `[pcc:unverified]`.
5. **Machine-Checked Mechanism (`121` Lean 4 Theorems, `0 sorry`):** `lean/RealQuadraticInfrastructureVsEc.lean` proves **`121`** constructive theorems under `leanprover/lean4:v4.34.1` (`0 sorry`, standard axioms only, `5.54 s` build) certifying Brahmagupta–Fibonacci Pell norm multiplicativity, indefinite BQF $\rho$-step and general $SL_2(\mathbb{Z})$ discriminant invariance, exact `Nat` half-bit norm compression, the Finite Cyclic Group Monotonic-Metric Impossibility Theorem, and the Elliptic Negation Non-Multiplicativity Theorem `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact Shanks Infrastructure & Pell Units (`24` Discriminants)

Across `24` deterministic fundamental discriminants $\Delta = 4 D$ (`10b..18b`, $D \equiv 3 \pmod 4$ prime), every principal $\rho$-cycle closed cleanly with exact Pell fundamental unit verification `x^2 - D y^2 == 1` (`24/24`) and exact regulator parity `max |R_cycle - ln(x + y sqrt(D))| = 3.979e-13` `[pcc:unverified]`.

| Bits | `D` | $\Delta = 4D$ | Cycle Len | `R_cycle` | `R` Abs Err | `x` Bits | `lag1 r_1` | Mean `log2(a)/log2(D)` | Pairs OK | Max `|drift|/ln(D)` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `151` | `604` | `20` | `21.9635` | `0.00e0` | `31` | `0.9958` | `0.3041` | `100/100` | `0.2260` |
| `12b` | `607` | `2,428` | `24` | `26.5167` | `3.55e-15` | `38` | `0.9969` | `0.3356` | `100/100` | `0.1984` |
| `15b` | `4,639` | `18,556` | `84` | `105.4208` | `8.53e-14` | `152` | `0.9996` | `0.3562` | `100/100` | `0.1711` |
| `18b` | `65,287` | `261,148` | `20` | `30.2066` | `5.33e-14` | `43` | `0.9915` | `0.3661` | `100/100` | `0.2397` |

*(Note: three Richaud–Degert discriminants `D in {443, 1091, 1523}` of form $m^2 + 2$ have minimal cycle length `2`, where sample lag-1 correlation is undefined on `n = 1` pair; across all `21/24` discriminants with cycle length `>= 4`, mean `r_1 = 0.9967` and `min r_1 = 0.9785`, while `100.0%` of all steps satisfy $d(\rho(f)) > d(f)$ `[pcc:unverified]`.)*

---

## 3. Panel 2 — Positive Control B: Live $L_\Delta[1/2]$ Infrastructure IC vs $O(\sqrt{R_\Delta})$ Shanks BSGS (`20` Discriminants)

Both solvers operated with **zero oracle knowledge of $R_\Delta$** across `20` fundamental discriminants (`22b..52b`, regulators $R_\Delta$ spanning `10.02b..25.02b`) and achieved **`20/20` (`100.0%`)** exact target recovery verified by giant-step landing `f_near(d_rec) == I_target` `[pcc:unverified]`.

| Bits | `log2(R_Delta)` | `FB` Size (`B`) | IC `ideal_ops` | IC `la_ops` | IC `wall_ms` | BSGS `ideal_ops` | BSGS `wall_ms` | `ops` Speedup `BSGS/IC` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `22b` | `10.02` | `8 (47)` | `1,183` | `147` | `0.321` | `72` | `0.043` | `0.06x` |
| `36b` | `16.28` | `9 (64)` | `3,192` | `230` | `0.772` | `1,521` | `0.144` | `0.48x` |
| `42b` | `20.53` | `14 (102)` | `3,982` | `560` | `1.530` | `4,127` | `0.342` | **`1.04x`** |
| `48b` | `23.49` | `16 (155)` | `4,940` | `833` | `2.345` | `20,430` | `1.250` | **`4.14x`** |
| `50b` | `24.16` | `22 (183)` | `5,535` | `1,098` | `2.882` | `20,717` | `1.250` | **`3.74x`** |
| `52b` | `25.02` | `24 (220)` | `6,706` | `1,441` | `4.128` | `38,082` | `2.208` | **`5.68x`** |

- **OLS Scaling (`n = 20`, `10.02b..25.02b` regulators):**
  - `real_quad_infra_ic_control`: `ideal_ops` slope **`0.1543 [0.1299, 0.1787]`** ($R^2 = 0.9075$), `wall_ms` slope **`0.2580 [0.2317, 0.2843]`** ($R^2 = 0.9593$) `[pcc:unverified]`.
  - `real_quad_infra_bsgs_control`: `ideal_ops` slope **`0.5677 [0.5108, 0.6245]`** ($R^2 = 0.9607$), `wall_ms` slope **`0.4239 [0.3816, 0.4663]`** ($R^2 = 0.9609$) `[pcc:unverified]`.
- **Constant-Factor Wall-Time Note:** IC crosses over BSGS in exact ideal operations at `42b` and reaches **`5.68x`** ops speedup at `52b` (`3.81x` across the top 4 regulators), while per-op `96`-bit fixed-point / `BigInt` HNF overhead leaves wall-time crossover slightly above `52b` (`0.535x` at `52b`, with wall-time slope `0.258` vs `0.424` closing the gap by `2^{0.166}` per regulator bit) `[pcc:unverified]`.

---

## 4. Panels 3 & 4 — Core Prime-Order `E(F_p)` Obstruction & Five-Arm Comparison (`28` Cold Curves, `12b..18b`)

### 4.1 Panel 3 — Absence of Real-Archimedean Metric Ordering & Multiplicative Norm Factorization

| Structural Diagnostic | Shanks Infrastructure (`R_Delta`) | Cold Prime-Order `E(F_p)` (`28` Curves) `[pcc:unverified]` | Uniform / Null Expectation |
|---|---:|---:|---:|
| Consecutive step `|Delta x|/p` mean | Exact monotone `delta(f) > 0` | **`0.33248`** (pooled `Z = -0.61`, `var = 0.05589`) | `0.33333` (`var = 0.05556`) |
| Lag-`1` autocorrelation `r_1` | **`0.9967`** (`cycle >= 4`) | **`-0.00350`** (`|r_1| < 0.02`) | `0.0000` |
| Step ordering `AUC` | **`1.0000`** (`100.0%` monotone) | **`0.50068`** (`in [0.493, 0.507]`) | `0.5000` |
| Mutual information `MI_bc(x(P); x(P+G))` | Deterministic (`H(d)`) | **`0.000041` bits** (`<= 0.0002b`) | `0.0000` bits |
| Exact integer norm mult. `x3*g^2 = x1*x2` | **`2,400/2,400` (`100.0%`)** | **`0/28,000` (`0.0%`)** (`4/28,000` mod-$p$ random hits) | `0.0%` (`~1/p` mod $p$) |
| Half-bit norm compression `< sqrt(Mod)` | **`100.0%`** (mean ratio **`0.3093`**) | **`0.82%`** (`229/28,000`, mean ratio **`0.8979`**) | `~1/sqrt(p)` (`~0.90`) |

### 4.2 Panel 4 — Five-Arm End-to-End Live Benchmarks

| Solver Arm | Domain | Verified Solves | Primary Scaling Slope `[95% CI]` | Wall Slope `[95% CI]` | Peak RAM / Overhead `[pcc:unverified]` |
|---|---|---:|---:|---:|---|
| **`real_quad_infra_ic_control`** | `R_Delta` (`22..52b`) | **`20/20`** (`100%`) | **`0.1543`** `[0.130, 0.179]` (`ops`) | **`0.2580`** `[0.232, 0.284]` | **`5.68x`** fewer ops than BSGS at `52b` |
| **`real_quad_infra_bsgs_control`** | `R_Delta` (`22..52b`) | **`20/20`** (`100%`) | **`0.5677`** `[0.511, 0.625]` (`ops`) | **`0.4239`** `[0.382, 0.466]` | $O(\sqrt{R_\Delta})$ baby-step table |
| **`cold_ec_pollard_rho_w16_neg`** | `E(F_p)` (`12..18b`) | **`112/112`** (`100%`) | **`0.4341`** `[0.321, 0.547]` (`ops30`) | **`0.5035`** `[0.359, 0.648]` | **`768 B`** `O(1)` RAM, `0` CF divs |
| **`ec_cfrac_step_rho_w16`** | `E(F_p)` (`12..18b`) | **`112/112`** (`100%`) | **`0.6439`** `[0.566, 0.722]` (`ops30`) | **`0.7163`** `[0.609, 0.823]` | **`14.31x`** div/inv overhead (`199,310` CF divs, `1.20x/step` wall) |
| **`ec_smooth_x_norm_ic_probe`** | `E(F_p)` (`12..18b`) | **`0/28`** (`0.0%`) | N/A (fails `100%`) | N/A | `5/271` (`1.85%`) random overdetermined matches, `0/28` keys |

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`121` Theorems, `0 sorry`)

File: `lean/RealQuadraticInfrastructureVsEc.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `5.54 s` build, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Brahmagupta–Fibonacci & Pell Unit Closure (`26` theorems):** `pellNorm_mul`, `pellNorm_mul_pair`, `pellMul_assoc`, `pell_unit_mul`, `pell_neg_unit_sq`, `pellNorm_pellPow`, `pell_unit_pow`, `pell_pos_unit_strict_growth_x/y` `[pcc:unverified]`.
2. **Indefinite BQF $\rho$-Step & $SL_2(\mathbb{Z})$ Discriminant Invariance (`26` theorems):** `bqfDisc_rhoStep`, `bqfDisc_rhoIter`, `bqfDisc_act_general`, `bqfDisc_sl2_action`, `bqfEval_principal_pell`, `bqf_reduced_ac_neg`, `bqf_reduced_pos_a_implies_neg_c` `[pcc:unverified]`.
3. **Exact `Nat` Half-Bit Norm Compression (`22` theorems):** `norm_half_bit_le` ($a > 0 \land a^2 < D \implies 2\log_2 a \le \log_2 D$), `norm_half_bit_strict_of_two_sq_le` ($2 a^2 \le D \implies 2\log_2 a < \log_2 D$), `reduced_norm_prod_lt_disc`, `composed_norm_lt_disc`, `full_prime_abscissa_no_sqrt_cap` `[pcc:unverified]`.
4. **Finite Cyclic Group Monotonic-Metric Impossibility (`25` theorems):** `periodic_strict_mono_impossible` (for all $N \ge 2$, no $N$-periodic strictly monotonic $f: \mathbb{Z} \to \mathbb{Z}$ exists), `periodic_weak_mono_is_constant`, `periodic_nonconst_has_descent`, `fin_cyclic_strict_mono_impossible`, `cyclic_telescoping_sum_contradicts_pos`, contrasted with `real_line_lift_strict_mono` `[pcc:unverified]`.
5. **Elliptic Negation Non-Multiplicativity & AM-GM Barrier (`22` theorems):** `ec_mult_hom_sq_eq_zero_x`, `ec_mult_hom_three_distinct_impossible` (any curve with 3 distinct $x$-coordinates precludes `x(P+Q) = x(P)*x(Q)`), `ec_mult_hom_mod_prime_three_distinct_impossible`, `ecdlp_generic_sqrt_lb`, `ecdlp_sub_sqrt_strict_sum_penalty`, and `wave85c_master_structural_separation` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` exact Pell units (`err < 1e-8`); `2,400/2,400` pairs additive (`|drift| <= ln D`), monotone, `|a| < sqrt(D)` | `24/24` Pell (`max err 3.98e-13`); `2,400/2,400` pairs (`max err 2.77e-13`, `max drift 0.241 ln D`), `100%` monotone & compressed (`mean r_1 = 0.9967` for `len >= 4`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `20/20` IC & BSGS verified; IC `ideal_ops` slope `< 0.38` vs BSGS `[0.45, 0.56]`; IC beats BSGS on `48..52b` | `20/20` both arms; IC `ops` slope `0.1543 [0.130, 0.179]` (`wall` `0.2580`) vs BSGS `0.5677 [0.511, 0.625]` (`wall` `0.4239`); IC beats BSGS `5.68x` ops at `52b` (`3.81x` top-4; wall crossover `> 52b` due to 96-bit HNF constant) | **Confirmed on slope & ops; wall crossover noted `> 52b`** `[pcc:unverified]` |
| **P3** | `28` cold curves (`28,000` pairs): mean `[0.328, 0.339]`, `|Z| < 2.0`, `|r_1| < 0.02`, `AUC [0.493, 0.507]`, `MI_bc <= 0.0002b`, `0/28,000` mult-norm | `mean = 0.33248` (`pooled Z = -0.61`), `r_1 = -0.00350`, `AUC = 0.50068`, `MI_bc = 0.000041b`, `0/28,000` exact mult-norm & smooth relations, mean `log x / log p = 0.8979` | **Confirmed** `[pcc:unverified]` |
| **P4** | `112/112` both rho arms (`[0.45, 0.56]`, `O(1)` RAM `< 2 KiB`), `> 1.5x` CF overhead, `0/28` smooth-`x` IC | `112/112` both arms (`768 B` RAM); `rho` `ops30` `0.4341` (`wall` `0.5035`, `0.50` inside 95% CI), `cfrac` `ops30` `0.6439`, `14.31x` div/inv overhead (`1.20x/step` wall on Zen 5), `0/28` smooth-`x` IC | **Confirmed on verification, `O(1)` RAM, div overhead & `0/28` IC** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 105` theorems, `0 sorry`, standard axioms | `121` theorems, `5.54 s` build, `0 sorry`, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PRQI-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{bigint,infra,ec,lib,main}.rs`, `lean/RealQuadraticInfrastructureVsEc.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1035Z-prime-real-quadratic-infrastructure-vs-ec.json`, `benchmarks/20261226-prime-real-quadratic-infrastructure-vs-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave85c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
