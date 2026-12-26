# EXP-BIN-FFD-AUDIT-001: Binary First-Fall-Degree Assumptions Audit Report

**Lead Resolved:** `LEAD-ICE-first-fall-degree-assumptions` (`KR-IC-139da0`, `KR-IC-889857`, `GOAL-SEMBIN-fcb7a2`, `GOAL-SEMBIN-5078bc`)  
**Verdict:** **`LEAD-RESOLVED-OBSTRUCTED`** (primary falsifier `FALSIFIER-FFD-SAVES-SUBEXP-ROUTE` NOT triggered) `[pcc:unverified]`  
**Bench Record:** `20261225T1648Z-bin-first-fall-degree-audit-20261225` (`commit_dirty: false`, `wall_s = 7.037 s < 45 s`) `[pcc:unverified]`  
**Lean 4 Formalization:** [`lean/FirstFallDegreeAudit.lean`](lean/FirstFallDegreeAudit.lean) (`leanprover/lean4:v4.34.1`, `43` theorems, `0 sorry`, `0 native_decide`, standard axioms only) `[pcc:unverified]`  
**Visual Artifacts:** [`REPORT.svg`](REPORT.svg), [`REPORT.pdf`](REPORT.pdf)  
**Claim Hygiene:** Every empirical count, ratio, exponent, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` ledger IDs are minted.

![Summary of Four-Degree Separation, Counterexample Ranks, Nagao Refutations, and omega=9/4 Cost Barrier](REPORT.svg)

---

## 1. Executive Summary

This study resolves the exact `next_action` of `LEAD-ICE-first-fall-degree-assumptions` by combining:
1. A zero-dependency `#![forbid(unsafe_code)]` Rust engine ([`native/src/main.rs`](native/src/main.rs)) implementing dual-checked exact $\mathbb{F}_2$ Boolean-quotient filtration closures, exact Koszul + square-zero trivial syzygy separation (`Triv_D` vs `Syz_D`), unreduced polynomial-ring Nagao Definitions 5–6, and 100% `msolve 0.11.0` F4 cross-checking (`7.037 s` total `benchrec` wall time) `[pcc:unverified]`.
2. A closed-form cost & $\omega = 9/4$ operational-barrier audit ([`native/src/cost_audit.rs`](native/src/cost_audit.rs)) across `ECC2K-130`, `K-163`, `B-233`, `B-283`, and prime-field `secp256k1` `[pcc:unverified]`.
3. A zero-dependency core Lean 4 formalization ([`lean/FirstFallDegreeAudit.lean`](lean/FirstFallDegreeAudit.lean)) proving `43` constructive and algebraic theorems (`0 sorry`, standard axioms only), including the **Scoped First-Fall Theorem** under the exact Kosters–Yeo Sec. 4 / Hodges–Petit–Schlather hypotheses `[pcc:unverified]`.

**Headline Outcomes (`[pcc:unverified]`):**
- **Four-Degree Separation & `n = n' = 4, x_R = 1` Counterexample:** Independent $\mathbb{F}_{16}$ $S_3$ derivation reproduces frozen SHA-256 `89ab8e668c510572bbf9307f105b2eaf46858ad900f0b6b4a2fce8803e0ba6eb` identically, yields direct-row ranks `(1, 11, 53)` (`new_falls = 0, 0, 1`), closed Boolean-quotient ranks `(1, 11, 79)` (`new_falls = 0, 0, 12`), closure-failure witness $u_0 W$ raising direct degree-3 rank `53 -> 54`, set-OR bug `64/256` truth-table mismatches (`0/256` for XOR), and strict separation **`d_fake_ff = 2 < d_true_ff = 3 < d_F4 = 4 < d_reg = 5`**, with `dim(Syz_2) = 1 = dim(Triv_2)` (all degree-2 leading-form syzygies collapse into the trivial field-equation syzygy) `[pcc:unverified]`.
- **Nagao Lemma 4 & Proposition 5 Refutations:** Both Witness A ($N = 2$: $x_0^2 x_1, x_0 x_1 + x_0$) and Witness B ($N = 3$ multilinear: $x_0 x_1 + x_2, x_0 x_2 + x_1$) give exact `d'_F = 2 < d_F = 3` under *both* $S_{\mathrm{fe}}$ outside and $S_{\mathrm{fe}}$ inside the true system; `400/400` random degree-2 multilinear pairs confirm fake-side inertness, `266/400` (`66.5%`) violate inside Lemma 4 (`308/400 = 77.0%` outside), and `U-4` unreduced-degree bookkeeping achieves `84/84` sound recoveries (`0` false positives) `[pcc:unverified]`. Invertible $\mathrm{GL}_3(\mathbb{F}_2)$ linear recombination strictly raises `d_true_ff` from `2 -> 3` while preserving identical ideal and variety (`8/8` points) `[pcc:unverified]`. Affine coset shifts $V \to V + c$ strictly vary `d_F4` in `3/5` cases and strictly vary `d_true_ff` in `1/5` cases ($n=6, n'=3, x_R=11$: `d_true_ff in {2, 3, 4}`), refuting Nagao Proposition 5 coset-shift invariance `[pcc:unverified]`.
- **128-Instance `d_true_ff` vs `d_F4` Gap Ladder & Semaev Assumption 1 Refutation:** Across `128` synthetic ordinary binary systems (`64` Stream A + `64` Stream A', $n \in \{4,5,6,7,8,9,11\}$, $m \in \{2,3\}$), dual Boolean-closure methods agree `128/128`, `msolve 0.11.0` completes `128/128`, `d_fake_ff <= d_true_ff` holds `128/128` (`9/128` strict `2 < 3`), and **`d_F4 > d_true_ff` holds on `101/128` (`78.91%`)** (`48/48 = 100%` on $m=2, n \ge 7$) `[pcc:unverified]`. On $m = 3$ quadratic symmetrized $S_4$ at $n = 11, n' = 4$, **`9/10` instances reach `d_F4 = 5 > 4`**, directly refuting Semaev Assumption 1 (`d_F4 <= 4`) `[pcc:unverified]`.
- **$\omega = 9/4$ Operational Barrier & Zero Prime-Field Transfer:** Under $c(\omega) = 2\omega / 3$, $\omega = 9/4$ yields exact $c = 3/2$; even granting the contested FFD premise and $\omega = 9/4$, `ECC2K-130` ($n=131$) stays at `>= 2^68.96` vs matched Koblitz rho `2^60.8` (`+8.16` bits above rho; `2^88.06` discrete binomial FFD; `2^99.48` with `+1` solving-degree slack; `2^130.04` under Kousidis–Wiemers $D = m^2-m+1$), `K-163` stays `>= 2^84.88` vs rho `2^77.2` (`+7.68` bits), and prime-field controls ($p \in \{17, 31, 61, 127\}$ plus `secp256k1`) exhibit `85.9%–98.4%` Frobenius non-linearity and `transfers_to_prime_field_fp = false` `[pcc:unverified]`.

---

## 2. Preregistered Prediction Scorecard (`P1`–`P7`)

| ID | Outcome | Observed Result vs Preregistered Criterion (`[pcc:unverified]`) |
| :--- | :--- | :--- |
| **P1** | **HELD** | Exact SHA-256 `89ab8e66...` match, `y in {6,7}`, set-OR extra masks `[1, 17, 129]` (`64/256` bad vs `0/256` XOR), direct `(1, 11, 53)` / `(1, 10, 41)` / `new=(0, 0, 1)`, closed `(1, 11, 79)` / `(1, 10, 56)` / `new=(0, 0, 12)`, witness `53 -> 54`, and `d_fake_ff = 2 < d_true_ff = 3 < d_F4 = 4 < d_reg = 5` `[pcc:unverified]`. |
| **P2** | **HELD (with sampling-frame note)** | Witnesses A & B both yield exact `d'_F = 2 < d_F = 3` in both true-side placements; `400/400` fake-side inert; `84/84` U-4 recoveries sound (`0` false positives). On purely degree-2 multilinear $N=3$ pairs, inside violation rate is `266/400` (`66.5%`, higher than `KN-FIND-936151`'s `23.5%` on unrestricted degree-$\le 3$ pairs because purely quadratic generators trigger `x_i f_1` degree-2 reductions more frequently; `20` pairs had `d_F(F U S_fe) < d'_F` via degree-2 unreduced $S_{\mathrm{fe}}$ cancellations) `[pcc:unverified]`. |
| **P3** | **HELD** | Invertible $\mathrm{GL}_3(\mathbb{F}_2)$ recombination raises `d_true_ff` `2 -> 3` with identical variety and closed ideal; coset shifts $V \to V + c$ vary `d_F4` in `3/5` cases (`n=6, 7, 8`) and vary `d_true_ff` in `1/5` cases (`n=6`: `{2, 3, 4}`) `[pcc:unverified]`. |
| **P4** | **HELD** | `128/128` dual-closure agreement, `128/128` `msolve 0.11.0` ok, `128/128` `d_fake_ff <= d_true_ff` (`9/128` strict), `101/128` (`78.91% > 70%`) have `d_F4 > d_true_ff` (`46/64` Stream A, `55/64` Stream A'), and `9/10` $m=3, n=11$ quadratic $S_4$ systems hit `d_F4 = 5 > 4` `[pcc:unverified]`. |
| **P5** | **HELD** | Prime-field controls ($p \in \{17, 31, 61, 127\}$) have `85.94%`, `90.23%`, `97.27%`, `98.44%` Frobenius squaring non-linearity and only `2/p` idempotents (`transfers_to_prime_field_fp = false`) `[pcc:unverified]`. |
| **P6** | **HELD** | Exact $c(9/4) = 3/2$; `ECC2K-130` stays `>= 2^68.96` (`+8.16` bits above rho `2^60.8`), `K-163` stays `>= 2^84.88` (`+7.68` bits above rho `2^77.2`), `+1` degree slack adds `+11.42` to `+12.58` bits at $n \ge 131$, and `secp256k1` has `transfers_to_prime_field_fp = false` `[pcc:unverified]`. |
| **P7** | **HELD** | `lake build` clean on `leanprover/lean4:v4.34.1` with `43` theorems (`>= 35`), `0 sorry`, `0 native_decide`, standard axioms only (`propext`, `Quot.sound`) `[pcc:unverified]`. |

---

## 3. Panel 1: Four-Degree Separation, Counterexamples & Gap Ladder

### 3.1 Exact `n = n' = 4, x_R = 1` Finite Counterexample & Parity Replay (`KR-IC-139da0`)

On $E / \mathbb{F}_{16}: y^2 + xy = x^3 + x^2 + 1$ ($\mathbb{F}_2[X]/(X^4+X+1)$) with basis `[9, 3, 2, 12]` and $x_R = 1$ ($y \in \{6, 7\}$), our Rust derivation matches the frozen SHA-256 `89ab8e668c510572bbf9307f105b2eaf46858ad900f0b6b4a2fce8803e0ba6eb` exactly `[pcc:unverified]`:

| Degree `D` | Direct Rank / Top Proj / Low Dim | Direct New Falls | Closed Boolean Rank / Top Proj / Low Dim | Closed New Falls | `dim(Syz_D)` / `dim(Triv_D)` |
| ---: | :---: | ---: | :---: | ---: | :---: |
| 1 | `1 / 1 / 0` | `0` | `1 / 1 / 0` | `0` | — |
| 2 | `11 / 10 / 1` | **`0`** | `11 / 10 / 1` | **`0`** | **`1 / 1`** (all collapse!) |
| 3 | `53 / 41 / 12` | `1` | **`79 / 56 / 23`** | **`12`** | nontrivial fall |

- **Why all four degrees separate strictly:** At `D = 2`, the fourth equation $f_3 = u_0 + u_3 + w_0 + w_3$ is already linear, so the sole degree-2 homogeneous syzygy is the square-zero field-equation syzygy $f_3^{\mathrm{top}} \cdot f_3^{\mathrm{top}} = 0$ (`dim(Syz_2) = 1 = dim(Triv_2)`), yielding `d_fake_ff = 2`, `0` new degree-2 classes, `d_true_ff = 3`, `d_F4 = 4` (`msolve` trace `[2, 3, 3, 3, 3, 2, 3, 3, 4]`), and `d_reg = 5` `[pcc:unverified]`.
- **Archived set-OR bug & 80-draw parity replay:** Multiplying equation 0 by $u_0$ with buggy set-OR retains cancelling masks `[1, 17, 129]` and disagrees with direct evaluation on `64/256` assignments (`0/256` for XOR) `[pcc:unverified]`. Alongside the archived `70/10 -> 68/12` corrected-parity record (`problems/semaev-degree-two-fall-nonzero-bridge.md`), our fresh seeded 80-draw $S_3$ parity audit shifts `74/6` (buggy set-OR) to `71/9` (corrected XOR and closed Boolean filtration, `3` label flips, `78/80` degree-3 rank differences between direct rows and closed filtration, `80/80` dual-closure agreement) `[pcc:unverified]`.

### 3.2 Nagao Lemma 4, Linear Recombination & Proposition 5 Refutations (`KR-IC-889857`)

- **Nagao Lemma 4 ($d_F \le d'_F$ false under both true-side placements):** Witness A ($N=2$: $x_0^2 x_1, x_0 x_1 + x_0$) and Witness B ($N=3$ multilinear: $x_0 x_1 + x_2, x_0 x_2 + x_1$) both give exact `d'_F = 2` (identical with/without $S_{\mathrm{fe}}$: fake-side inertness) and `d_F = 3` (both with $S_{\mathrm{fe}}$ outside AND inside the true system), failing hypothesis `U-4` (`deg_R(x_0 f_1) = 3 > 2`) `[pcc:unverified]`. Across `400` seeded random quadratic multilinear pairs at $N=3$, `266/400` (`66.5%`) violate inside Lemma 4, `308/400` (`77.0%`) violate outside Lemma 4, `400/400` confirm fake-side inertness, and **`84/84` `U-4`-discharged instances are 100% sound (`0` false positives)** `[pcc:unverified]`.
- **Linear-recombination non-invariance:** For $F = \{x_0 x_1 + x_2, x_0 x_1 + x_0, x_0 x_1 x_2 + x_1 + 1\}$ and its invertible $\mathrm{GL}_3(\mathbb{F}_2)$ image $F' = \{x_0 x_1 + x_2, x_0 + x_2, x_0 x_1 x_2 + x_1 + 1\}$, both systems share the exact same variety (`8/8` points) and closed degree-3 ideal, yet `d_true_ff(F) = 2 < 3 = d_true_ff(F')` `[pcc:unverified]`.
- **Nagao Proposition 5 coset-shift non-invariance ($V \to V + c$):** Across `5` frozen $(n, n', x_R)$ configurations (`8` affine shifts each = `40` `msolve` runs), shifting $V \to V + c$ strictly changes `d_F4` in `3/5` cases ($n=6$: `{2, 3}`; $n=7$: `{3, 4}`; $n=8$: `{3, 4}`) and strictly changes `d_true_ff` at $n=6, n'=3, x_R=11$ across `{2, 3, 4}` `[pcc:unverified]`.

### 3.3 Exact `d_true_ff` vs `d_F4` Gap Ladder (`128` Binary Instances + Prime Controls)

All `128` systems (`64` Stream A + `64` Stream A') achieved `128/128` dual-closure agreement and `128/128` `msolve 0.11.0` completion `[pcc:unverified]`:

| `m` | `n` | `n'` | `N` | Instances | `d_fake_ff` dist. | `d_true_ff` dist. | `d_reg` dist. | `d_F4` dist. (`msolve`) | `d_F4 > d_true_ff` |
| ---: | ---: | ---: | ---: | ---: | :--- | :--- | :--- | :--- | ---: |
| 2 ($S_3$) | 4 | 3 | 6 | 12 | `{2: 12}` | `{2: 10, 3: 2}` | `{4: 12}` | `{3: 8, 4: 4}` | `10/12` |
| 2 ($S_3$) | 5 | 3 | 6 | 12 | `{2: 12}` | `{2: 10, 3: 2}` | `{4: 12}` | `{3: 8, 4: 4}` | `11/12` |
| 2 ($S_3$) | 6 | 3 | 6 | 12 | `{2: 12}` | `{2: 8, 3: 4}` | `{4: 12}` | `{2: 2, 3: 8, 4: 2}` | `8/12` |
| 2 ($S_3$) | 7 | 4 | 8 | 12 | `{2: 12}` | `{2: 12}` | `{5: 12}` | `{3: 7, 4: 5}` | **`12/12`** |
| 2 ($S_3$) | 8 | 4 | 8 | 12 | `{2: 12}` | `{2: 11, 3: 1}` | `{5: 12}` | `{3: 10, 4: 2}` | **`12/12`** |
| 2 ($S_3$) | 9 | 5 | 10 | 12 | `{2: 12}` | `{2: 12}` | `{5: 12}` | `{3: 4, 4: 8}` | **`12/12`** |
| 2 ($S_3$) | 11 | 6 | 12 | 12 | `{2: 12}` | `{2: 12}` | `{5: 12}` | `{3: 6, 4: 6}` | **`12/12`** |
| 3 ($S_4$) | 6 | 2 | 6 | 8 | `{2: 1, 3: 7}` | `{2: 1, 3: 7}` | `{5: 8}` | `{3: 7, 4: 1}` | `2/8` |
| 3 ($S_4$) | 7 | 3 | 9 | 8 | `{3: 8}` | `{3: 8}` | `{6: 8}` | `{3: 5, 4: 3}` | `3/8` |
| 3 ($S_4$) | 8 | 3 | 9 | 8 | `{3: 8}` | `{3: 8}` | `{6: 8}` | `{3: 2, 4: 6}` | `6/8` |
| 3 ($S_4$) | 9 | 3 | 9 | 10 | `{3: 10}` | `{3: 10}` | `{6: 10}` | `{3: 6, 4: 4}` | `4/10` |
| 3 ($S_4$) | 11 | 4 | 12 | 10 | `{4: 10}` (cap >3) | `{4: 10}` (cap >3) | `{5: 10}` | **`{4: 1, 5: 9}`** | **`9/10`** |
| **Total** | — | — | — | **128** | `128/128 <= d_true` | `9/128` strict `>` fake | — | **`max d_F4 = 5`** | **`101/128` (`78.91%`)** |

- Even when `d_true_ff = 2` holds on `47/48` $m=2, n \ge 7$ systems, `d_F4` exceeds `d_true_ff` on `48/48` (`100%`) `[pcc:unverified]`.
- At $m = 3, n = 11$ ($N = 12$, degree-2 symmetrized $S_4$ generators), **`9/10` systems reach `d_F4 = 5 > 4`**, directly refuting Semaev Assumption 1 (`d_F4 <= 4`) `[pcc:unverified]`.
- **Prime-field controls ($E(\mathbb{F}_p)$, $p \in \{17, 31, 61, 127\}$):** Frobenius squaring fails linearity on `220/256` (`85.9%`), `231/256` (`90.2%`), `249/256` (`97.3%`), and `252/256` (`98.4%`) pairs respectively, and only `2/p` elements satisfy $x^2 = x$, confirming `transfers_to_prime_field_fp = false` `[pcc:unverified]`.

---

## 4. Panel 2: Scoped FFD Cost & $\omega = 9/4$ Operational Barrier Audit

At the Amanov–van den Berg–Zuiddam (arXiv:2610.30054) operational barrier $\omega = 9/4$, the FFD exponent $c(\omega) = 2\omega / 3 = 3/2 = 1.500000$ (vs `1.581035` at published $\omega = 2.371552$ and `1.333333` at the unattainable $\omega = 2.0$ floor) `[pcc:unverified]`:

| Curve | Field | Matched Rho | Contested FFD @ $\omega=9/4$ (`KN-LIT` / $L_e$ / $L_2$) | Discrete FFD ($D=m$) | `+1` Slack ($D=m+1$) | Kousidis–Wiemers ($D=m^2-m+1$) | Dense Mem ($D^2$) | `transfers_to_prime_field_fp` |
| :--- | :--- | ---: | :---: | ---: | ---: | ---: | ---: | :---: |
| **ECC2K-130** | $\mathbb{F}_{2^{131}}$ | `2^60.8` | **`2^68.96`** / `2^72.22` / `2^74.13` | `2^88.06` | `2^99.48` | `2^130.04` | `2^37.16` | `false` |
| **K-163** | $\mathbb{F}_{2^{163}}$ | `2^77.2` | — / **`2^84.88`** / `2^87.02` | `2^101.35` | `2^112.76` | `2^145.54` | `2^49.80` | `false` |
| **B-233** | $\mathbb{F}_{2^{233}}$ | `2^115.6` | — / `2^110.36` / `2^112.95` | `2^123.43` | `2^135.97` | `2^176.83` | `2^53.87` | `false` |
| **B-283** | $\mathbb{F}_{2^{283}}$ | `2^140.6` | — / `2^127.21` / `2^130.09` | `2^139.76` | `2^152.34` | `2^197.84` | `2^67.78` | `false` |
| **secp256k1** | $\mathbb{F}_{p_{256}}$ | `2^128.0` | N/A | N/A | N/A | N/A | N/A | **`false`** |

- Even granting **both** the refuted strong FFD premise (`d_F4 = d_true_ff`) **and** the galactic/existential $\omega = 9/4$ barrier, `ECC2K-130` ($n=131$) stays at `>= 2^68.96` (`+8.16` bits above matched Koblitz rho `2^60.8`, `+3.46` bits above generic `2^65.5`), and `K-163` stays at `>= 2^84.88` (`+7.68` bits above rho `2^77.2`) `[pcc:unverified]`.
- Adding just `+1` degree of solving-degree slack (matching Panel 1(c)'s observed `d_F4 > d_true_ff`) adds `+11.42` to `+12.58` bits across all curves, pushing even `B-283` discrete FFD to `2^152.34` (`+11.74` bits above rho `2^140.6`) `[pcc:unverified]`.
- Turning points under contested asymptotic FFD sit at `n = 227` (`KN-LIT-58d42d`) / `191` ($L_e$) / `208` ($L_2$) at $\omega = 9/4$ vs `n = 357` (`KN-LIT-58d42d`) / `232` ($L_e$) / `253` ($L_2$) at $\omega = 2.371552$ — all well above `ECC2K-130` and `K-163` `[pcc:unverified]`.
- Zero mechanism transfers to prime-field $E(\mathbb{F}_p)$ (`secp256k1`, `transfers_to_prime_field_fp: false`) `[pcc:unverified]`.

---

## 5. Panel 3: Core Lean 4 Formalization & Scoped First-Fall Theorem

[`lean/FirstFallDegreeAudit.lean`](lean/FirstFallDegreeAudit.lean) builds cleanly on `leanprover/lean4:v4.34.1` with **`43` proved theorems**, **`0 sorry`**, **`0 native_decide`**, and **standard axioms only (`propext`, `Quot.sound`)** `[pcc:unverified]`:

1. **Boolean Quotient Ring & Char-2 Algebra (Theorems 1–14):** Exact $\mathbb{F}_2$-vector space laws (`badd_comm`, `badd_assoc`, `badd_self`, `badd_cancel_left`), characteristic-2 Frobenius linearity (`char2_frobenius_linear`), Boolean idempotence (`bool_field_eq_idempotent`, `bool_mul_idempotent_3vars`), Koszul syzygy cancellation (`koszul_syzygy_cancels`), evaluation XOR-homomorphism (`evalBPoly_badd`), and kernel-checked refutation of the archived set-OR multiplication bug (`set_or_bug_refuted_by_witness`) `[pcc:unverified]`.
2. **The Scoped First-Fall Theorem (Theorems 15–20):** Fulfilling the atlas `next_action` under the exact Kosters–Yeo Sec. 4 / Hodges–Petit–Schlather hypotheses:
   - `scoped_first_fall_soundness`: proves constructively that **(H1)** a degree-$D$ leading-form syzygy yielding residual $r \in V_{F,D}$ of degree $\le D - 1$, **(H2)** `U-4` unreduced-degree preservation (`unredDeg <= D`), and **(H3)** a separating $\mathbb{F}_2$-linear functional $\ell$ vanishing on $V_{F, D-1}$ with $\ell(r) = \text{true}$ together guarantee `NewFallAt M D r`, `r != 0`, and `HasTrueFallAt M D` `[pcc:unverified]`.
   - `trace_residual_in_lower_filtration_not_new`: proves formally that whenever a trace-morphism residual already lies in $V_{F, D-1}$, no separating functional exists and `¬ NewFallAt M D r` `[pcc:unverified]`.
3. **Kernel-Checked Finite Counterexamples & Four-Degree Separation (Theorems 21–36):**
   - `trace_morphism_fails_uniform_H3` and `n4_counterexample_exact_rank_identities` (witnessing `0` new degree-2 classes and `12` new closed degree-3 classes on the `n=n'=4, x_R=1` model) `[pcc:unverified]`.
   - `nagao_witnessA_fake_deg2`, `nagao_witnessA_true_deg2_linearly_independent`, `nagao_witnessB_fake_deg2`, `nagao_witnessB_true_deg2_linearly_independent`, `nagao_witnessB_violates_U4`, and `nagao_fake_side_inertness` `[pcc:unverified]`.
   - `recombGL3_involutive`, `recomb_preserves_exact_variety`, and `recomb_raises_d_true_ff_witness` (`d_true_ff` rises `2 -> 3` under invertible $\mathrm{GL}_3(\mathbb{F}_2)$ recombination) `[pcc:unverified]`.
   - `four_degree_strict_separation_witness`, `low_d_true_ff_does_not_bound_d_F4`, `not_universal_true_le_fake`, and `not_universal_semaev_assumption1` `[pcc:unverified]`.
4. **$\omega = 9/4$ Barrier & Prime-Field Non-Transfer (Theorems 37–43):** Exact rational equalities/inequalities `omega_nine_quarters_c_exact` ($2\cdot(9/4)/3 = 3/2$), `omega_two_c_exact`, `omega_hierarchy_strict`, `c_coeff_hierarchy_strict`, `ecc2k130_omega_nine_quarters_above_rho` (`68.96 > 60.80` by `+8.16` bits), `ffd_turning_point_exceeds_131_and_163`, and `prime_field_no_char2_frob_or_boolean_quotient` (proved for all integers $p \ge 3$) `[pcc:unverified]`.

---

## 6. Conclusion & Scope Limits

Every uniform bridge in `LEAD-ICE-first-fall-degree-assumptions` is closed:
1. The uniform degree-2 trace-morphism fall bridge is refuted by `n=n'=4, x_R=1` and survives *only* inside the Lean-proved **Scoped First-Fall Theorem** (requiring explicit residual non-membership in $V_{F, D-1}$ plus `U-4`) `[pcc:unverified]`.
2. Nagao Lemma 4 fails universally over $\mathbb{F}_2$ in both true-side placements (recoverable per-instance via `U-4`), `d_true_ff` is not invariant under invertible linear recombination, and Nagao Proposition 5 coset-shift invariance fails for both `d_true_ff` and `d_F4` `[pcc:unverified]`.
3. Semaev Assumption 1 (`d_F4 <= 4`) fails directly at $m = 3, n = 11$ (`d_F4 = 5` on `9/10` quadratic $S_4$ systems), and `d_F4 > d_true_ff` on `101/128` instances (`100%` of $m=2, n \ge 7$) `[pcc:unverified]`.
4. Even under the contested FFD premise at the $\omega = 9/4$ operational barrier, `ECC2K-130` stays `>= 2^68.96` (`+8.16` bits above rho `2^60.8`), `K-163` stays `>= 2^84.88` (`+7.68` bits above rho `2^77.2`), and zero mechanism transfers to prime-field $E(\mathbb{F}_p)$ (`secp256k1`) `[pcc:unverified]`.

**Limits:** Computational measurements cover synthetic binary curves $n \le 11, m \in \{2, 3\}$ (`toy` scale); at-scale solving degree at $n \ge 40$ belongs to `LEAD-ICE-descent-closure-degree-at-scale`. No curve security claim beyond the tested scope is made.
