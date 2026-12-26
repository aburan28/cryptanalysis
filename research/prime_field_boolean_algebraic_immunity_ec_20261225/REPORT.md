# Wave 89A Report: Boolean Algebraic Immunity (`AI(f)`), Courtois–Meier `F_2`-Annihilator Attacks, Reed–Muller ANF, & Walsh Nonlinearity vs Prime-Order `E(F_p)` Discrete-Log Bit Functions (`PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225`)

- **Study ID:** `PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225` (`EXP-PAIB-001`)
- **Branch:** `research/prime-boolean-algebraic-immunity-ec-20261225`
- **Benchrec Record:** [20261226T1118Z-prime-boolean-algebraic-immunity-ec.json](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/benchmarks/records/20261226T1118Z-prime-boolean-algebraic-immunity-ec.json) (`commit_dirty: false`, wall time `0.603 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/benchmarks/20261225-prime-boolean-algebraic-immunity-ec/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/research/prime_field_boolean_algebraic_immunity_ec_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/research/prime_field_boolean_algebraic_immunity_ec_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [BooleanAlgebraicImmunityEcWall.lean](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/research/prime_field_boolean_algebraic_immunity_ec_20261225/lean/BooleanAlgebraicImmunityEcWall.lean) (`147` public theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard core axioms only `[pcc:unverified]`)
- **Otto Audit:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/research/prime_field_boolean_algebraic_immunity_ec_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, `V0-certificate` `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` IDs minted; every empirical count, ratio, exponent, and finding carries `[pcc:unverified]`.

---

## 1. Executive Summary

We establish a **decisive, end-to-end negative obstruction** against Courtois–Meier `F_2`-annihilator (`f * g = 0` / `(1 + f) * g = 0`) algebraic attacks on prime-order elliptic curve discrete-log bit maps `(x(Q), y_sign) |-> LSB(k)` and `x(Q) |-> MSB(k_x)`, calibrated against two live `100.0%` positive controls and machine-checked in `147` zero-dependency core Lean 4 theorems `[pcc:unverified]`:

1. **Panel 1 (Positive Control A — Exact Zero-Dep `F_2` `AI(f)`, ANF, `NL(f)`, & Live Courtois–Meier Attack `[pcc:unverified]`):** Across `24` planted Boolean functions (`n in {8, 9, 10}`), our bit-packed `F_2` Gaussian-elimination solver achieves **`24/24` (`100.0%`)** exact `AI(f)` detection and **`24/24`** full-domain annihilator witness confirmation (`f(x) * g(x) == 0` across all `2^n` inputs), with `24/24` Möbius involution checks and `0` `i128` Parseval errors (`0.334 ms` mean runtime `[pcc:unverified]`). Crucially, all `8/8` quadratic-annihilated functions exhibit high ANF degree (`7..10`) and high Walsh nonlinearity (`52..256`), yet Courtois–Meier shatters `8/8` at exact `AI = 2` `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Even-Order `2 | #E(F_p)` Kummer `LSB(k)` Collapse `[pcc:unverified]`):** Across `16` even-order curves (`9b..12b`, `#E(F_p) = 2*N`, explicit rational `2`-torsion root `r`), the Kummer `2`-descent quadratic character `((x(Q) - r) / p) == (-1)^k` extracts **`16,000/16,000` (`100.0%`)** exact `LSB(k)` bits (`AUC = 1.0000`, `MI_bc = 0.999955` bits `[pcc:unverified]`).
3. **Panel 3A (Exhaustive `7b..10b` Prime-Order `E(F_p)` Algebraic Immunity & ANF Saturation `[pcc:unverified]`):** Across all `16` prime-order curves (`4` per bit-size `7b..10b`, `N in [109, 997]`), **`16/16` (`100.0%`)** saturate maximal support-restricted algebraic immunity matching `16` matched random Boolean functions on the exact same support `S` (`0` degree-`1` or degree-`2` annihilators across all `n >= 8`, and `0` across all `16/16` curves for `f_LSB(x, y_sign)`), **`16/16` (`100.0%`)** reach maximal Reed–Muller ANF degree (`deg_ANF(f_LSB) >= n` and `deg_ANF(f_MSB) >= n - 1`), and Walsh nonlinearity matches random functions (`mean |Z| = 0.908` for `f_LSB`, `0.836` for `f_MSB`, both `<< 2.0`, `0` Parseval errors `[pcc:unverified]`).
4. **Panel 3B (`12b..18b` Cold Out-of-Sample Annihilator Generalization Test — `14,000` Held-Out Targets `[pcc:unverified]`):** Across `28` cold prime-order curves (`500` train / `500` strictly `x`-disjoint held-out cold targets per curve), bounded-degree `d <= 2` (full bits) and `d <= 3` (top `8` bits) annihilator probes find **`0/28`** generalizing annihilators, mean pooled cold `AUC = 0.5016` (`0.5076`, `0.4966`, `0.5018`, `0.5006`; `max MI_bc = 0.000066 <= 0.0002` bits), whereas `28/28` matched planted `AI = 2` controls on the exact same curve points recover **`14,000/14,000` (`100.0%`)** held-out bits (`AUC = 1.0000`, `MI_bc = 0.999946` bits `[pcc:unverified]`).
5. **Panel 4 (End-to-End Live Benchmarks — `W = 16` Pollard $\rho$ vs Courtois–Meier LA Floor `[pcc:unverified]`):** Matched `W = 16` negation-map Pollard $\rho$ solves **`112/112` (`100.0%`)** `[k_rec]G == Q` checked targets across the `28` cold curves in `720 B` (`O(1)`) RAM at OLS slope **`0.573`** (`1,014` mean ops at `18b`), strictly beating both `cold_ec_deg2_annihilator_probe` (`0/28` recoveries) and `cold_ec_courtois_meier_la_floor` (`C(n, floor(n/2))^2`, OLS slope **`1.916`**; full `D(n, floor(n/2))^2`, OLS slope **`1.996`**) on **`28/28`** curves — by **`2.33e6x`** already at `18b` and by **`2^{375.35}x`** on `secp256k1` (`2^{503.35}` vs `2^{128.00}` `[pcc:unverified]`).
6. **Panel 5 (Core Lean 4 Formalization `[pcc:unverified]`):** [BooleanAlgebraicImmunityEcWall.lean](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/research/prime_field_boolean_algebraic_immunity_ec_20261225/lean/BooleanAlgebraicImmunityEcWall.lean) compiles in `7.73 s` under `leanprover/lean4:v4.34.1` with zero external dependencies, **`147` public theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`.

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` planted `AI(f)` exact (`8` affine `AI=1, NL=0`, `8` quad `AI=2`, `8` high-`AI`), `24/24` witnesses, `0` Möbius/Parseval errors | `24/24` exact `AI(f)`, `24/24` witnesses checked on all `2^n` inputs, `24/24` Möbius checks, `0` Parseval errors (`0.334 ms` mean) | **Supported `[pcc:unverified]`** |
| **P2** | `16/16` even-order curves (`16,000` points): `100.0%` Kummer `LSB(k)`, `AUC = 1.0000`, `MI_bc = 1.0000` | `16,000/16,000` (`100.0%`) exact hits, `AUC = 1.0000`, `MI_bc = 0.999955` bits (`1.0000` raw minus finite-sample correction) | **Supported `[pcc:unverified]`** |
| **P3** | `16/16` `7b..10b` curves saturate maximal `AI` (`0` deg-`1/2` on `n >= 8`), `deg_ANF >= n - 1`, `|Z_NL| < 2.0` | `16/16` max `AI`, `0` deg-`1/2` annihilators on all `n >= 8`, `16/16` `deg_ANF >= n - 1`, `mean |Z_NL| = 0.908 / 0.836` | **Supported `[pcc:unverified]`** |
| **P4** | `0/28` cold generalizing annihilators, `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002`, vs `28/28` planted `AI=2` (`100%`) | `0/28` cold gen; mean `AUC = 0.5016` (`d2_msb = 0.4966`, `d3_lsb = 0.5018`, `d3_msb = 0.5006`, `d2_lsb = 0.5076` `+1.55 sigma` null); `max MI_bc = 0.000066`; `28/28` (`14,000/14,000`) ctrl `AUC = 1.0000` | **Supported (minor `+1.55 sigma` null tail on `d2_lsb`) `[pcc:unverified]`** |
| **P5** | `112/112` `W=16` Pollard $\rho$ (`OLS in [0.42, 0.58]`, `O(1)` RAM) dominates CM LA (`OLS in [1.75, 2.05]`) on `28/28` curves | `112/112` checked (`720 B` RAM, `OLS = 0.573`) beats CM LA (`OLS = 1.916`, full `1.996`) on `28/28` curves (`2.33e6x` at `18b`); `0/28` cold deg-`2` recoveries | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` build | **`147` public theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, `7.73 s` build | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1 & Panel 2: Positive Control Calibration

| Control Family | Count | Domain / Bit-Size | Measured `AI(f)` | `deg_ANF` Range | Walsh `NL(f)` / `AUC` | Exact Detection / Recovery |
|---|---:|---|---|---|---|---|
| `affine_ai1` (Panel 1) | 8 | `n in {8, 9, 10}` | `1` (`8/8`) | `1..1` | `NL = 0` (`8/8`) | `8/8` (`100.0%` witnesses) |
| `quadratic_annihilated_ai2` (Panel 1) | 8 | `n in {8, 9, 10}` | `2` (`8/8`) | `7..10` (high!) | `NL = 52..256` | `8/8` (`100.0%` deg-`2` witnesses) |
| `majority_high_ai` (Panel 1) | 4 | `n in {8, 9, 10}` | `4, 4, 5, 5` (`ceil(n/2)`) | `8..8` | `NL = 93..386` | `4/4` (`100.0%` witnesses) |
| `random_high_ai` (Panel 1) | 4 | `n in {8, 9, 10}` | `4, 4, 4, 5` (`floor/ceil`) | `7..9` | `NL = 102..464` | `4/4` (`100.0%` witnesses) |
| `even_order_kummer_lsb` (Panel 2) | 16 curves | `9b..12b` (`16,000` pts) | `1` Legendre symbol | — | `AUC = 1.0000`, `MI_bc = 1.0000` | `16,000/16,000` (`100.0%`) |

*All table metrics `[pcc:unverified]`. Panel 1 demonstrates why Reed–Muller ANF degree alone does not guarantee algebraic resistance (`quadratic_annihilated_ai2` has `deg_ANF` up to `10` yet falls to exact `AI = 2` Gaussian elimination in `< 0.4 ms`), while Panel 2 confirms `LSB(k)` collapses algebraically whenever `2 | #E(F_p)` `[pcc:unverified]`.*

---

## 4. Panel 3A & Panel 3B: Cold Prime-Order `E(F_p)` Algebraic Immunity Wall

### 4.1 Exhaustive `7b..10b` Prime-Order Curves (`16` Curves, `N in [109, 997]`)

| Bits `n` | Curve Orders `N` | `AI(f_LSB)` (`S_{xy}`) | `AI(f_MSB)` (`S_x`) | `deg-1/2` Ann (`n >= 8`) | `deg_ANF(f_LSB)` | `deg_ANF(f_MSB)` | Mean `Z_NL` (`LSB` / `MSB`) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 7b | `109, 113, 109, 127` | `3, 3, 3, 3` | `2, 2, 2, 2` | — (`0` on `f_LSB`) | `7, 7, 7, 8` | `6, 7, 6, 6` | `-0.33` / `-0.02` |
| 8b | `257, 251, 229, 229` | `3, 3, 3, 3` | `3, 3, 3, 3` | **`0`** | `8, 9, 8, 8` | `8, 8, 7, 7` | `-0.22` / `-0.15` |
| 9b | `509, 503, 521, 499` | `4, 4, 4, 4` | `3, 3, 3, 3` | **`0`** | `9, 10, 9, 10` | `8, 8, 9, 9` | `+1.18` / `+0.77` |
| 10b | `929, 971, 971, 997` | `4, 4, 4, 4` | `4, 4, 4, 4` | **`0`** | `10, 11, 11, 10` | `10, 10, 10, 9` | `+0.32` / `+0.26` |

*All table metrics `[pcc:unverified]`. At `7b` (`N = 109..127`), `|S_1| = 27..31` approaches `D(7, 2) = 29`, so matched random Boolean functions on `S_x` also have mode `AI = 2` (`2.00..2.44`); across all `12/12` curves with `n >= 8`, both `f_LSB` and `f_MSB` exhibit strictly `0` degree-`1` or degree-`2` annihilators `[pcc:unverified]`.*

### 4.2 Cold `12b..18b` Out-of-Sample Generalization (`28` Curves, `14,000` Held-Out Targets)

| Probe Arm | Curves | Held-Out Targets | Generalizing Annihilators | Pooled ROC `AUC` | Pooled `MI_bc` (bits) |
|---|---:|---:|---:|---:|---:|
| `cold_ec_deg2_lsb` (full `n+1` bits, `D <= 191`) | 28 | 14,000 | **`0/28`** | `0.5076` (`+1.55 sigma` null) | `0.000066` |
| `cold_ec_deg2_msb` (full `n` bits, `D <= 172`) | 28 | 14,000 | **`0/28`** | `0.4966` | `0.000000` |
| `cold_ec_deg3_top8_lsb` (top `8` bits, `D = 93`) | 28 | 14,000 | **`0/28`** | `0.5018` | `0.000000` |
| `cold_ec_deg3_top8_msb` (top `8` bits, `D = 93`) | 28 | 14,000 | **`0/28`** | `0.5006` | `0.000000` |
| **`planted_ai2_control`** (exact same `28` curves) | **28** | **14,000** | **`28/28` (`100.0%`)** | **`1.0000`** | **`0.999946`** |

*All table metrics `[pcc:unverified]`. Strictly `x`-disjoint train/test splits prevent `{P, -P}` leakage across `f_MSB(x)` `[pcc:unverified]`.*

---

## 5. Panel 4: Live Benchmarks (`W = 16` Pollard $\rho$ vs Courtois–Meier `F_2` LA Floor)

| Bits `n` | Mean $N$ | `pollard_rho_w16_neg` Ops (`S`, Checked) | `rho` RAM | Central `C(n, n/2)` | CM LA Floor `C(n, n/2)^2` | Full Basis `D(n, n/2)^2` | Ratio `CM LA / rho` | Cold `deg-2` Recov |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 3,872 | 88.7 (`1.43`, 16/16) | 720 B | 924 | `8.54e5` | `6.30e6` | `9,627x` | `0/4` |
| 13b | 7,711 | 135.3 (`1.54`, 16/16) | 720 B | 1,716 | `2.94e6` | `1.68e7` | `21,762x` | `0/4` |
| 14b | 15,018 | 177.5 (`1.45`, 16/16) | 720 B | 3,432 | `1.18e7` | `9.82e7` | `66,358x` | `0/4` |
| 15b | 31,370 | 299.5 (`1.69`, 16/16) | 720 B | 6,435 | `4.14e7` | `2.68e8` | `138,261x` | `0/4` |
| 16b | 60,819 | 475.3 (`1.93`, 16/16) | 720 B | 12,870 | `1.66e8` | `1.54e9` | `348,480x` | `0/4` |
| 17b | 121,843 | 540.5 (`1.55`, 16/16) | 720 B | 24,310 | `5.91e8` | `4.29e9` | `1,093,388x` | `0/4` |
| **18b** | **241,378** | **1,014.1 (`2.07`, 16/16)** | **720 B** | **48,620** | **`2.36e9`** | **`2.41e10`** | **`2,330,979x`** | **`0/4`** |
| **OLS Slope** | — | **`0.573` (`112/112`)** | **`O(1)`** | — | **`1.916`** | **`1.996`** | **Beats on `28/28`** | **`0/28`** |
| **`secp256k1`** | $2^{256}$ | `128.00` bits ($\sqrt{N}$) | `O(1)` | $2^{251.67}$ | **`503.35` bits** | **`510.00` bits** | **`+375.35` bits gap** | — |

*All table metrics `[pcc:unverified]`. Even an idealized quadratic-time sparse `F_2` solver on only the degree-`floor(n/2)` block `C(n, floor(n/2))^2` is exponentially dominated by `O(sqrt(N))` Pollard $\rho$ `[pcc:unverified]`.*

---

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`147` Public Theorems, `0 sorry`)

File: [BooleanAlgebraicImmunityEcWall.lean](file:///home/adamburan/work/wt-prime-boolean-algebraic-immunity-ec-20261225/research/prime_field_boolean_algebraic_immunity_ec_20261225/lean/BooleanAlgebraicImmunityEcWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `7.73 s`, `#print axioms` restricted to `[propext, Classical.choice, Quot.sound]` `[pcc:unverified]`):

1. **`F_2` Annihilator Algebra & Support Partition (`50` theorems):** `f2Mul_f2Not_self`, `annihilator_closed_under_xor`, `annihilator_closed_under_mul`, `annihilator_iff_vanishes_on_supp`, `nonzero_cannot_annihilate_both`, `suppF2_partition` (`|supp(f)| + |supp(!f)| = 2^n`), `min_suppF2_le_half` (`min(|supp(f)|, |supp(!f)|) <= 2^{n-1}`), `balanced_suppF2_exact`, `suppF2_annihilator_sum_le`.
2. **Binomial Sum, Symmetry, & Courtois–Meier Upper Bound (`28` theorems):** `choose_symm` (`C(n, n - k) = C(n, k)`), `choose_sum_eq_pow` (`sum_{k=0}^n C(n, k) = 2^n`), `courtois_meier_double_sum_even` (`2 * D(2m, m) = 2^{2m} + C(2m, m)`), `courtois_meier_monomial_dim_exceeds_half` (`2^{n-1} < D(n, ceil(n/2))`), and `courtois_meier_ai_upper_bound_gap` (`min(|supp(f)|, |supp(!f)|) < D(n, ceil(n/2))`, proving `AI(f) <= ceil(n/2)` for every Boolean function).
3. **Central Binomial Exponential Lower Bound & Pollard-$\rho$ Dominance (`28` theorems):** `choose_absorption`, `choose_le_central_even`, **`central_binomial_lower_bound`** (`4^m <= (2*m + 1) * C(2*m, m)` for all `m`), `courtois_meier_la_quad_lower_bound` (`16^m <= (2*m + 1)^2 * C(2*m, m)^2`), `courtois_meier_la_cubic_lower_bound`, `courtois_meier_full_basis_quad_bound`, **`pollard_rho_exponentially_dominates_cm_la`** (`4^m * 2^m < C(2*m, m)^2` for all `m >= 9`), and **`cm_la_strictly_worse_than_rho_all_m_ge_2`** (`2^m < C(2*m, m)^2` for all `m >= 2`).
4. **Odd-Order `x`-Coordinate `LSB(k)` Ambiguity & Even-Order Kummer Contrast (`41` theorems):** `odd_order_neg_parity_flip` (`(N - k) % 2 != k % 2`), **`odd_order_x_only_lsb_impossible`**, `odd_order_conjugate_pair_exact_half_error` (exact `50%` error on every `{k, N - k}` pair), `even_order_neg_parity_preserved` (`(N - k) % 2 = k % 2`), `kummerCharIter_true_eq_lsb`, `lsbWithYSign_annihilator_splits`, `canonical_k_neg_invariant`, and affine/Hamming nonlinearity bounds (`walsh_nonlinearity_zero_for_affine`, `hammingDistOn_triangle`).

---

## 7. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_boolean_algebraic_immunity_ec_20261225/EXP-PAIB-001.yaml
(cd research/prime_field_boolean_algebraic_immunity_ec_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release)
(cd research/prime_field_boolean_algebraic_immunity_ec_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_boolean_algebraic_immunity_ec_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_boolean_algebraic_immunity_ec_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base origin/main
```
