# Wave 65B Report: Prime-Field `E(F_p)` Maurer–Wolf Auxiliary-Curve `CDH => DLP` Polynomial-Time Reduction vs Cold Coordinate `DDH`/`CDH` Indistinguishability Barrier (`PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225` (`EXP-PMWC-001`)
- **Branch:** `research/prime-maurer-wolf-cdh-ddh-barrier-20261225` (based on `e02d4cd259`)
- **Bench Record:** `benchmarks/records/20261226T0241Z-prime-maurer-wolf-cdh-ddh-barrier.json` (`commit_dirty: false`, `wall_s: 2.953 s`, raw `benchmarks/20261225-prime-maurer-wolf-cdh-ddh-barrier/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `native/src/oracle.rs`, `native/src/maurer_wolf.rs`, `native/src/weak_ddh.rs`, `native/src/cold_ddh.rs`; `7/7` release tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/MaurerWolfCdhDdhBarrier.lean`, `leanprover/lean4:v4.34.1`, `89` constructive theorems, `0 sorry`, standard axioms only, `9.80 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, AUC, Z-score, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 65B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed complete separation between active-oracle / weak-curve collapses and the cold prime-order `E(F_p)` `DDH`/`CDH` indistinguishability barrier `[pcc:unverified]`.**

1. **Positive Control 1A — Live Maurer–Wolf `CDH => DLP` Polynomial-Time Solver (`16` Prime-Order Curves `14..24b`, `64` Verified Solves):** Using a strictly encapsulated opaque `CDH` oracle (which never receives any target secret) and genuine cyclic $B$-smooth auxiliary curves $E_{\text{aux}}(\mathbb{F}_N): Y^2 = X^3 - 3X + b_{\text{aux}}$ ($q_{\max} \le B = \lfloor 0.5 b^2 \rfloor$ on **`16/16`** curves), our live Maurer–Wolf solver executes implicit $\mathbb{F}_N$ addition, `CDH` multiplication, Fermat inversion $\tilde{u}^{N-2}$, implicit Legendre & Tonelli–Shanks square root, implicit Jacobian $a = -3$ arithmetic, Montgomery batch inversion, and product-tree Pohlig–Hellman to recover **`64/64` (`100.0%`)** exact discrete logarithms (`[k_rec]G == Q`) `[pcc:unverified]`. Its `CDH`-query count scales polylogarithmically at OLS power-law slope **`0.1322 [0.1124, 0.1520]`** ($\log$-$\log\log N$ polylog fit $R^2 = 0.9643$) versus **`0.5285 [0.4839, 0.5731]`** ($R^2 = 0.9788$) for matched cold $W = 16$ Pollard $\rho$ (`64/64` verified), crossing below Pollard $\rho$ at `19b` and beating Pollard $\rho$ by **`4.29x`** (`1,477.6` vs `6,333.9`) at `24b` `[pcc:unverified]`.
2. **Positive Control 1B — Live Weak-Curve `DDH` Distinguishing (`24` Curves `14..20b`, `12,288` Triples):** On **`12`** supersingular $k = 2$ curves (`3,072` real + `3,072` random triples), the reduced Tate pairing $e_N(A, \phi(B)) \stackrel{?}{=} e_N(G, \phi(C))$ achieves **`100.0%`** true positives, **`0.0%`** false positives, exact **`DDH` advantage = `1.0000`**, and **`AUC = 1.0000`** `[pcc:unverified]`. On **`12`** cyclic even-order $2 \mid \#E$ curves (`768/768` exact $\delta_2$ homomorphism checks, `3,072` real + `3,072` random triples), the Kummer $2$-descent parity distinguisher achieves **`100.0%`** true positives, **`49.35%`** (`1,516/3,072`) false positives, **`DDH` advantage = `0.5065`**, and **`AUC = 0.7533`** ($Z = +56.14$) `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` Coordinate-Only `DDH` & Approximate-`CDH` Audit (`32` Curves `12..20b`, `65,536` Triples):** Across **`32,768`** real DDH triples and **`32,768`** random triples, **`0/8`** coordinate, algebraic, or statistical distinguishers exceed chance: every pooled ROC AUC lies strictly inside **`[0.4981, 0.5035]`** (within `[0.49, 0.51]`), **`max |pooled Z| = 1.516 < 2.0`**, and out-of-sample degree-`<= 2` approximate-`CDH` regression yields held-out **`R^2 = -0.0289`** and **`49.79%`** MSB prediction accuracy `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Core Lean 4 `v4.34.1`):** `lean/MaurerWolfCdhDdhBarrier.lean` proves **`89`** constructive theorems (`0 sorry`, standard axioms only) certifying the Maurer–Wolf implicit ring isomorphism and Fermat inversion, Pohlig–Hellman CRT existence/uniqueness and complexity bound, the Schwartz–Zippel generic-group $O(q^2/N)$ `DDH`/`CDH` lower bound, and both weak-curve positive controls `[pcc:unverified]`.

---

## 2. Panel 1 — Live Maurer–Wolf `CDH => DLP` Solver & Auxiliary Smoothness Census (`14..24b`)

Across `16` synthetic prime-order curves (`14..24b`, `4` cold targets per curve = `64` solves), both Maurer–Wolf (with `OpaqueCdhOracle`) and matched cold $W = 16$ Pollard $\rho$ achieved **`64/64` (`100.0%`)** exact `[k_rec]G == Q` verification `[pcc:unverified]`. The independent `64`-curve-per-$N$ smoothness census (`1,024` auxiliary curves) recorded **`205/1,024` (`20.02%`)** $B$-smooth auxiliary curves overall (`33.6%` at `14b`, `12.5%` at `20b`, `7.81%` at `24b`) `[pcc:unverified]`.

| Bits | Prime `p` | Order `N` | `E_aux` `b_aux` | `#E_aux(F_N)` | `q_max / B` | Census Smooth | Mean `CDH` Queries `[pcc:unverified]` | Mean `W=16` Rho Steps `[pcc:unverified]` | Ratio `Rho / CDH` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `14b` | `9,787` | `9,643` | `3` | `9,462` | `83 / 98` | `17/64` (`26.6%`) | `533.0` | `152.3` | `0.29x` |
| `14b` | `14,591` | `14,519` | `6` | `14,484` | `71 / 98` | `26/64` (`40.6%`) | `614.3` | `196.8` | `0.32x` |
| `16b` | `34,019` | `33,809` | `1` | `33,835` | `101 / 128` | `26/64` (`40.6%`) | `776.8` | `286.3` | `0.37x` |
| `16b` | `64,381` | `64,217` | `5` | `64,320` | `67 / 128` | `11/64` (`17.2%`) | `855.5` | `427.3` | `0.50x` |
| `18b` | `240,677` | `241,141` | `20` | `240,800` | `43 / 162` | `11/64` (`17.2%`) | `1,044.8` | `804.0` | `0.77x` |
| `19b` | `283,817` | `284,807` | `5` | `283,920` | `13 / 180` | `10/64` (`15.6%`) | `1,106.5` | `1,196.3` | **`1.08x`** |
| `20b` | `977,609` | `977,681` | `1` | `977,647` | `61 / 200` | `6/64` (`9.4%`) | `1,166.5` | `3,263.0` | **`2.80x`** |
| `22b` | `3,917,489` | `3,918,539` | `29` | `3,918,720` | `157 / 242` | `8/64` (`12.5%`) | `1,402.8` | `4,164.3` | **`2.97x`** |
| `24b` | `10,990,901` | `10,991,653` | `40` | `10,993,087` | `193 / 288` | `5/64` (`7.8%`) | `1,420.8` | `6,239.8` | **`4.39x`** |
| `24b` | `12,257,093` | `12,254,213` | `12` | `12,253,176` | `53 / 288` | `5/64` (`7.8%`) | `1,534.5` | `6,428.0` | **`4.19x`** |

- **Scaling Separation (`n = 16` curves, `64` solves per arm):**
  - `maurer_wolf_cdh_queries`: OLS power-law slope **`0.1322 [0.1124, 0.1520]`** ($R^2 = 0.9362$), with polylogarithmic $\log_2(\mathrm{CDH})$ vs $\log_2(\log_2 N)$ fit reaching **$R^2 = 0.9643$** (`~O(log^c N)`) `[pcc:unverified]`.
  - `pollard_rho_w16_steps`: OLS power-law slope **`0.5285 [0.4839, 0.5731]`** ($R^2 = 0.9788$, matching $\Theta(N^{1/2})$) `[pcc:unverified]`.
  - At `24b`, Maurer–Wolf requires **`1,477.6`** mean `CDH` queries versus **`6,333.9`** Pollard $\rho$ steps (**`4.29x`** fewer queries), demonstrating live polynomial-vs-square-root separation once an exact `CDH` oracle is available `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control 1B: Weak-Curve `DDH` Distinguishing (`24` Curves `14..20b`)

| Weak-Curve Family | Curves (`14..20b`) | Structural Checks | Real DDH TP | Random FP | `DDH` Advantage `[pcc:unverified]` | Pooled ROC AUC `[pcc:unverified]` |
|---|---:|---|---:|---:|---:|---:|
| **Supersingular `k = 2` Tate Pairing** | `12` | `12/12` bilinearity & non-degeneracy | `3,072 / 3,072` (`100.0%`) | `0 / 3,072` (`0.00%`) | **`1.0000`** | **`1.0000`** |
| **Even-Order `2 \| #E` Kummer `2`-Descent** | `12` | `768/768` (`100%`) $\delta_2$ homomorphisms | `3,072 / 3,072` (`100.0%`) | `1,516 / 3,072` (`49.35%`) | **`0.5065`** | **`0.7533`** (`Z = +56.14`) |

Both positive controls confirm that our DDH harness immediately detects genuine algebraic leakage whenever either a low-degree bilinear pairing or a nontrivial cofactor homomorphism exists `[pcc:unverified]`.

---

## 4. Panel 3 — Cold Prime-Order `E(F_p)` Coordinate-Only `DDH` & Approx-`CDH` Audit (`32` Curves, `65,536` Triples)

Across `32` ordinary prime-order curves (`12..20b`, `1,024` real DDH + `1,024` random triples per curve = `32,768` vs `32,768` triples), **`0/8`** coordinate, algebraic, or machine-learned distinguishers exceed chance (`d6` and `d7` evaluated strictly out-of-sample on `16,384` vs `16,384` held-out triples) `[pcc:unverified]`:

| ID | Distinguisher | Eval Triples (`Real / Rand`) | Real Mean | Rand Mean | Pooled ROC AUC `[pcc:unverified]` | Pooled Welch `Z` `[pcc:unverified]` | Null Gate (`[0.49,0.51]`, `\|Z\|<2`) |
|---|---|---:|---:|---:|---:|---:|---|
| `d1_norm_x_prod` | Normalized $x(A)x(B)x(C)/p^3$ | `32,768 / 32,768` | `0.124906` | `0.126213` | `0.4987` | `-1.140` | Pass |
| `d2_legendre_prod` | Legendre product $(x_A\|p)(x_B\|p)(x_C\|p)$ | `32,768 / 32,768` | `-0.008514` | `-0.005676` | `0.4993` | `-0.363` | Pass |
| `d3_semaev_s3_stat` | Semaev $S_3(x_A, x_B, x_C)/p$ residue | `32,768 / 32,768` | `0.502598` | `0.502338` | `0.5003` | `+0.115` | Pass |
| `d4_add_sub_prox` | Circular proximity to $x(A \pm B)$ | `32,768 / 32,768` | `0.332675` | `0.330304` | `0.5035` | `+1.291` | Pass |
| `d5_lsb_xor_parity` | $\mathrm{LSB}(x_A) \oplus \mathrm{LSB}(x_B) \oplus \mathrm{LSB}(x_C)$ | `32,768 / 32,768` | `0.504150` | `0.498230` | `0.5030` | `+1.516` | Pass |
| `d6_mi_8x8` | `8x8` MI out-of-sample LLR | `16,384 / 16,384` | `+0.002357` | `-0.002289` | `0.5023` | `+0.882` | Pass |
| `d7_deg2_ridge` | Degree-`<= 2` (`28`-feat) OOS ridge | `16,384 / 16,384` | `-0.001295` | `+0.000467` | `0.4981` | `-0.957` | Pass |
| `d8_secant_det_leg` | `3`-pt secant det Legendre symbol | `32,768 / 32,768` | `+0.003571` | `+0.007690` | `0.4990` | `-0.527` | Pass |

- **Secondary Statistics (`[pcc:unverified]`):** Semaev $S_3$ quadratic-residue indicator $(S_3 \mid p)$ gives `AUC = 0.4994` (`Z = -0.293`); raw `8x8` plug-in mutual information is `0.03582` bits (DDH) vs `0.03351` bits (random), matching the finite-sample plug-in null bias $\frac{7 \times 7}{2 \cdot 1024 \ln 2} = 0.03452$ bits; out-of-sample degree-`<= 2` approximate-`CDH` regression predicting $x(C)/p$ from `(x_A, y_A, x_B, y_B)` yields held-out **`R^2 = -0.0289`** and **`49.79%`** MSB prediction accuracy `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Lean 4 Formalization (`89` Theorems, `0 sorry`)

File: `lean/MaurerWolfCdhDdhBarrier.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `9.80 s` clean build, `#print axioms` strictly within standard axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Constructive Fermat's Little Theorem & Implicit Field Isomorphism (`maurer_wolf_implicit_ring_iso`, `maurer_wolf_implicit_fermat_inv`, `maurer_wolf_implicit_inv_unique`, `maurer_wolf_implicit_legendre_qr`, `maurer_wolf_implicit_sqrt_mod4_eq3`, `maurer_wolf_shift_recovery`):** Proves `u |-> [u]G` is a ring isomorphism from $\mathbb{F}_N$ onto $(G, +, \mathrm{cdh})$, proves Fermat's Little Theorem from the binomial theorem mod $p$, proves $\mathrm{cdh}([u]G, \mathrm{impPow}([u]G, N-2)) = [1]G$, and verifies exact implicit square-root and shift recovery `[pcc:unverified]`.
2. **Smooth-Order Pohlig–Hellman CRT Reconstruction (`extGcd_spec`, `crt_unique_list`, `crt_exists_list`, `pohlig_hellman_prime_power_unique`, `pohlig_hellman_factor_count_pow2_bound`, `pohlig_hellman_bsgs_sum_bound`, `maurer_wolf_end_to_end_soundness`):** Proves constructive Bézout CRT existence & uniqueness over arbitrary pairwise-coprime smooth factor lists, prime-power digit uniqueness, logarithmic factor-count and $O(\sum \sqrt{q_i})$ complexity bounds, and end-to-end Maurer–Wolf recovery soundness `[pcc:unverified]`.
3. **Generic-Group `DDH`/`CDH` Lower Bound (`linear_eq_at_most_one_root_mod_prime`, `ddh_exact_triple_count`, `schwartz_zippel_ddh_linear_c_bound`, `schwartz_zippel_deg2_bilinear_bound`, `ggm_ddh_advantage_bound`, `ggm_cdh_advantage_bound`, `ggm_constant_adv_requires_sqrt_queries`, `ggm_half_adv_quad_bound`):** Proves exact degree-`<= 2` Schwartz–Zippel root bounds over $\mathbb{F}_N$, the $\binom{q}{2} \cdot 2 N^2 \le q^2 N^2$ generic-group union bound (advantage $\le q^2 / N$), and the mandatory $q \ge \lfloor \sqrt{N / C} \rfloor$ ($\Omega(\sqrt{N})$) query lower bound for both `DDH` and `CDH` `[pcc:unverified]`.
4. **Weak-Curve Positive Controls & Prime-Order Obstruction (`pairing_ddh_iff`, `even_order_two_descent_hom`, `parity_ddh_advantage_exact_half`, `parity_ddh_auc_exact_three_quarters`, `prime_order_no_two_descent`):** Proves exact bilinear-pairing DDH equivalence, exact `50%` advantage and `AUC = 3/4` for even-order parity `2`-descent, and the absence of any nontrivial $\{\pm 1\}$ homomorphism on odd prime-order curves `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P4`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `64/64` MW & rho verified; `16/16` $B$-smooth `E_aux`; `CDH` slope `< 0.25` vs rho `[0.44, 0.56]`; MW beats rho at `22..24b` | `64/64` MW & `64/64` rho verified; `16/16` $B$-smooth; `CDH` slope `0.1322 [0.112, 0.152]` (polylog $R^2 = 0.9643$) vs rho `0.5285 [0.484, 0.573]`; MW `4.29x` fewer queries at `24b` | **Confirmed** `[pcc:unverified]` |
| **P2** | `k = 2` Tate pairing `AUC = 1.000` (`100%` adv); `2 \| #E` `2`-descent `AUC in [0.735, 0.765]` (`~50%` adv) | `k = 2` Tate pairing `AUC = 1.0000` (`100.0%` adv, `0/3,072` FP); `2 \| #E` `2`-descent `AUC = 0.7533` (`50.65%` adv, `768/768` hom) | **Confirmed** `[pcc:unverified]` |
| **P3** | `0/8` cold distinguishers exceed chance (`AUC in [0.49, 0.51]`, `max \|Z\| < 2.0`); approx-`CDH` $R^2 \le 0.005$ | `0/8` exceed chance across `65,536` triples (`AUC in [0.4981, 0.5035]`, `max \|Z\| = 1.516`); approx-`CDH` held-out $R^2 = -0.0289$, MSB `49.79%` | **Confirmed** `[pcc:unverified]` |
| **P4** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s` build, standard axioms | `89` constructive theorems, `0 sorry`, `9.80 s` clean build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PMWC-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{lib,oracle,maurer_wolf,weak_ddh,cold_ddh,main}.rs`, `lean/MaurerWolfCdhDdhBarrier.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0241Z-prime-maurer-wolf-cdh-ddh-barrier.json`, `benchmarks/20261225-prime-maurer-wolf-cdh-ddh-barrier/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave65b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
