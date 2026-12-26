# Wave 56A Report: Real-Quadratic Function-Field Infrastructure & Continued-Fraction Expansion (`Y^2 = D_4(X)`) on Prime-Order `E(F_p)` (`PRIME-REAL-INFRASTRUCTURE-CF-20261225`)

- **Study ID:** `PRIME-REAL-INFRASTRUCTURE-CF-20261225` (`EXP-PRICF-001`)
- **Branch:** `research/prime-real-infrastructure-cf-20261225`
- **Benchrec Record:** [20261225T2043Z-prime-real-infrastructure-cf.json](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/benchmarks/records/20261225T2043Z-prime-real-infrastructure-cf.json) (`commit_dirty: false`, wall time `0.298 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/benchmarks/20261225-prime-real-infrastructure-cf/results.json) (`sha256: 2bc7d4c9cd335aa0d2d7b69a354ddf696ffeba39a47e7ed2d9e9153e264c5336` `[pcc:unverified]`)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/research/prime_field_real_infrastructure_cf_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/research/prime_field_real_infrastructure_cf_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [RealInfrastructureCfBarrier.lean](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/research/prime_field_real_infrastructure_cf_20261225/lean/RealInfrastructureCfBarrier.lean) (`67` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard core axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/research/prime_field_real_infrastructure_cf_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Transferring prime-order $E(\mathbb{F}_p)$ ECDLP to its birationally equivalent **real-quadratic quartic model** $C_4 : Y^2 = D_4(X)$ (`deg D_4 = 4`, monic, square-free, two rational points at infinity $\infty_+, \infty_-$) and running Shanks–Stein–Scheidler **continued-fraction (CF) infrastructure** yields a **clean, decisive negative result** for sub-$\sqrt{N}$ prime-field ECDLP across all three panels, sharply contrasted against a calibrated genus-$3$ hyperelliptic positive control `[pcc:unverified]`:

1. **Panel 1 — Exact Birational Quartic Model, Regulator Rigidity & `g = 1` Irreducibility (`24` Prime-Order Curves, `10..18b` `[pcc:unverified]`):**
   - **100.0% Exact Birational Isomorphism:** Across all `24` curves (`10..18b`, mixing `generic` and `j = 0` prime-order curves), all `12,000 / 12,000` forward and inverse round-trip evaluations between $E : y^2 = x^3 + A x + B$ and $C_4 : Y^2 = X^4 - 6 x_G X^2 - 8 y_G X - (3 x_G^2 + 4 A)$ match identically (`0` mismatches `[pcc:unverified]`).
   - **Exact Regulator Rigidity (`R_CF == N`):** On all `12 / 12` exhaustive `10..14b` curves, the Artin–Stein CF expansion closes at exact period $\ell = N - 1$ with exact fundamental regulator $R_{\text{CF}} = \sum_{i=1}^{N-1} \deg(a_i) = N$ (`100.0%` match, zero regulator compression `[pcc:unverified]`). On all `12 / 12` bounded `15..18b` curves, exact giant-step infrastructure order checks confirm $\mathrm{ord}_{C_4}(D_\infty) = N$ (`[pcc:unverified]`).
   - **Exact `g = 1` Degree-1 Irreducibility Obstruction:** Across **`117,056`** reduced principal ideals `(Q_i, P_i)` visited along CF walks on all `24` curves, `117,056 / 117,056` (`100.0%`) satisfy $\deg(Q_i) \le 1$ and **`0`** (`0.00%`) admit a nontrivial multi-factor splitting into smaller-degree prime ideals — every nontrivial reduced ideal is *already* a single linear prime `(X - X_i)` corresponding to a single curve point `[k]G` (`[pcc:unverified]`).
   - **Partial-Quotient Distribution & Uniformity:** Across the `12` exhaustive cycles (`57,056` steps), `57,044` steps (`99.9790%`) have $\deg(a_i) = 1$, `12` closing steps (`0.0210%`, exactly $1/(N-1)$ per curve) have $\deg(a_i) = 2$, and `0` have $\deg(a_i) \ge 3$; mean `16`-bin root uniformity $\chi^2 = 13.32$ (`df = 15`, consistent with uniform $\mathbb{F}_p$ elements `[pcc:unverified]`).

2. **Panel 2 — Calibrated `g = 3` Positive Control (`Y^2 = D_8(X)`) vs Matched E2E Solves (`12..18b` `[pcc:unverified]`):**
   - **Positive Control (`g = 3` Real-Quadratic Hyperelliptic Function Fields):** Running the **identical** zero-dep Artin–Stein CF engine on `16` genus-$3$ curves $Y^2 = D_8(X)$ over $p \in \{31, 61, 101, 251\}$ (`32,000` reduced ideals total) produces $\deg(Q_i) = 3$ on `31,457 / 32,000` (`98.30%`) steps, $\Pr[\deg(a_i) \ge 2] = 1.70\%$ (tracking $1/p$ per prime: `3.71%` at `p=31` down to `0.31%` at `p=251`), and **`4,710 / 32,000` (`14.72%`, reaching `16.51%` vs theoretical `16.47%` at `p = 251`)** reduced ideals splitting completely into `3` distinct verified $\mathbb{F}_p$-rational degree-$1$ factor-base primes (`4,710 / 4,710` reconstructed and checked against $Y^2 = D_8(X)$ `[pcc:unverified]`) — confirming genuine Enge–Gaudry real-quadratic index-calculus relation harvesting at $g = 3$ in stark contrast to **`0.00%`** at $g = 1$ (`[pcc:unverified]`).
   - **Matched Scalar-Blind E2E Solves (`16` curves `12..18b`, `384 / 384` checked `[k_rec]G == Q`, `0` restarts `[pcc:unverified]`):**
     - All three arms scale with $\Theta(\sqrt{N})$ OLS log-log `ops30` exponents: `cf_infrastructure_bsgs = 0.460` (`R^2 = 0.957`), `cf_infrastructure_rho = 0.491` (`R^2 = 0.938`), and `weierstrass_rho = 0.454` (`R^2 = 0.906`) (`[pcc:unverified]`).
     - Because `C_4` infrastructure is algebraically isomorphic to Weierstrass $E(\mathbb{F}_p)$ (`1161.5` vs `1162.8` mean steps at `18b`), polynomial ideal composition + Stein reduction adds pure arithmetic overhead: **`186.3 ops30/step`** vs **`33.0 ops30/step`** (`5.65x` per step), making `cf_infrastructure_rho` **`5.96x`** slower in `ops30`, **`23.30x`** more expensive in `fmul`, and **`18.15x`** slower in wall time than matched `weierstrass_rho` (`[pcc:unverified]`). `cf_infrastructure_bsgs` remains **`1.85x`** slower in `ops30` overall (`1.93x` across `16..18b`, `4.87x` slower in wall time at `18b`) while also consuming $O(\sqrt{N})$ memory (`[pcc:unverified]`).

3. **Panel 3 — Core Lean 4 Formalization (`67` Theorems, `0 sorry` `[pcc:unverified]`):**
   - [RealInfrastructureCfBarrier.lean](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/research/prime_field_real_infrastructure_cf_20261225/lean/RealInfrastructureCfBarrier.lean) compiles with zero external dependencies under `leanprover/lean4:v4.34.1` in `2.88 s`, certifying **`67` theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `12,000/12,000` birational checks, `12/12` exh `R_CF == N` & `L == N-1`, `12/12` bnd `ord == N` | `12,000/12,000` (`100.0%`), `12/12` exact `R_CF == N` & `L == N-1`, `12/12` exact `ord == N` | **Supported `[pcc:unverified]`** |
| **P2** | Across `> 100,000` $g=1$ reduced ideals, `100.0%` have `deg(Q_i) <= 1` and `0` multi-factor splits | `117,056 / 117,056` (`100.0%`) have `deg(Q_i) <= 1`, `0` (`0.00%`) multi-factor splits | **Supported `[pcc:unverified]`** |
| **P3** | Exhaustive `Pr[deg a_i = 1] = (N-2)/(N-1)`, `Pr[deg a_i = 2] = 1/(N-1)`, `Pr[>= 3] = 0`, uniform roots | `57,044/57,056` (`99.979%`) `deg=1`, `12/57,056` (`0.021%`) `deg=2`, `0` `deg>=3`, mean $\chi^2_{15} = 13.32$ | **Supported `[pcc:unverified]`** |
| **P4** | `g=3` positive control (`32,000` ideals) complete `3`-linear split rate in `[0.12, 0.21]` (`~1/6`) | `4,710 / 32,000` (`14.72%`, rising `13.75% -> 16.51%` as $p: 31 \to 251$), `100%` root-checked | **Supported (calibrated) `[pcc:unverified]`** |
| **P5** | `384/384` E2E solves, all OLS `ops30` exps in `[0.42, 0.58]`, `infra_rho/weier_rho > 2.0x`, `bsgs > weier` at `16..18b` | `384/384` checked (`0` restarts), exps `0.460 / 0.491 / 0.454`, `infra_rho = 5.96x`, `bsgs = 1.93x` (`16..18b`) | **Supported `[pcc:unverified]`** |
| **P6** | Zero-dep Lean 4 v4.34.1 builds `< 5 s` with `>= 35` theorems, `0 sorry`, standard axioms | Builds in `2.88 s`, **`67` theorems**, `0 sorry`, `[propext, Classical.choice, Quot.sound]` only | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Exact Birational Quartic `Y^2 = D_4(X)` & CF Walk (`24` Curves, `10..18b`)

| Bits | Mode | Curves | Birational Passed | Reduced Ideals (`g=1`) | `R_CF == N` / `ord == N` | `deg(Q) <= 1` | Multi-Splits | `Pr[deg a_i = 1]` | `Pr[deg a_i = 2]` | Mean $\chi^2_{15}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10b | exhaustive | 2 | 1000/1000 | 1,738 | 2/2 | 100.0% | 0 | 0.998849 | 0.001151 | 17.23 |
| 11b | exhaustive | 2 | 1000/1000 | 3,142 | 2/2 | 100.0% | 0 | 0.999363 | 0.000637 | 15.71 |
| 12b | exhaustive | 3 | 1500/1500 | 10,258 | 3/3 | 100.0% | 0 | 0.999708 | 0.000292 | 8.89 |
| 13b | exhaustive | 3 | 1500/1500 | 21,826 | 3/3 | 100.0% | 0 | 0.999863 | 0.000137 | 13.85 |
| 14b | exhaustive | 2 | 1000/1000 | 20,092 | 2/2 | 100.0% | 0 | 0.999900 | 0.000100 | 15.67 |
| 15b | bounded_5k | 3 | 1500/1500 | 15,000 | 3/3 | 100.0% | 0 | 1.000000 | 0.000000 | 8.26 |
| 16b | bounded_5k | 3 | 1500/1500 | 15,000 | 3/3 | 100.0% | 0 | 1.000000 | 0.000000 | 13.92 |
| 17b | bounded_5k | 3 | 1500/1500 | 15,000 | 3/3 | 100.0% | 0 | 1.000000 | 0.000000 | 15.19 |
| 18b | bounded_5k | 3 | 1500/1500 | 15,000 | 3/3 | 100.0% | 0 | 1.000000 | 0.000000 | 14.06 |
| **Total** | **24 curves** | **24** | **12,000/12,000** | **117,056** | **24/24** | **100.0%** | **0** | **0.999790 (exh)** | **0.000210 (exh)** | **13.32** |

*All table metrics `[pcc:unverified]`.*

### Why $g = 1$ Real-Quadratic CF Infrastructure Cannot Harvest Smooth Relations
In any real-quadratic function field $K = \mathbb{F}_p(X)(\sqrt{D(X)})$ of genus $g$ ($\deg D = 2g + 2$), every reduced principal ideal $\mathfrak{a}_i = [Q_i(X), P_i(X)]$ along the Artin–Stein CF expansion satisfies $\deg(Q_i) \le g$ and $\deg(a_i) + \deg(Q_i) = g + 1$. For an elliptic curve ($g = 1$, $\deg D_4 = 4$), every nontrivial reduced ideal has $\deg(Q_i) = 1$, i.e. $Q_i(X) = X - X_i$, which is **automatically irreducible** over $\mathbb{F}_p$ and represents a single point $[(i + 1)]G \in E(\mathbb{F}_p)$ `[pcc:unverified]`. Because a degree-$1$ polynomial admits zero factorizations into smaller-degree primes, no multi-factor relation matrix can ever form (`0 / 117,056` splits `[pcc:unverified]`). Moreover, because $N = |E(\mathbb{F}_p)|$ is prime and $D_\infty = [\infty_- - \infty_+] \leftrightarrow G \ne \mathcal{O}$, Lagrange's theorem forces $R_{\text{CF}} = \mathrm{ord}(D_\infty) = N$ identically, barring regulator compression `[pcc:unverified]`.

---

## 4. Panel 2: `g = 3` Hyperelliptic Positive Control & Matched E2E Solves

### 4.1 Positive Control (`g = 3` Real-Quadratic `Y^2 = D_8(X)`, `16` Curves, `32,000` Ideals `[pcc:unverified]`)

| Base Prime $p$ | Curves | Ideals | `deg(Q)=3` Fraction | `Pr[deg a_i = 1]` | `Pr[deg a_i >= 2]` | Theoretical $1/p$ | Complete `3`-Linear Splits | Observed Rate | Theoretical $\frac{p(p-1)(p-2)}{6p^3}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 4 | 8,000 | 96.29% | 96.29% | 3.71% | 3.23% | 1,100 / 8,000 | **13.75%** | 15.09% |
| 61 | 4 | 8,000 | 98.30% | 98.30% | 1.70% | 1.64% | 1,235 / 8,000 | **15.44%** | 15.86% |
| 101 | 4 | 8,000 | 98.94% | 98.94% | 1.06% | 0.99% | 1,054 / 8,000 | **13.18%** | 16.17% |
| 251 | 4 | 8,000 | 99.69% | 99.69% | 0.31% | 0.40% | 1,321 / 8,000 | **16.51%** | 16.47% |
| **Total (`g=3`)** | **16** | **32,000** | **98.30%** | **98.30%** | **1.70%** | — | **4,710 / 32,000** | **14.72%** | **~16.67% asymp.** |
| *Contrast (`g=1`)* | *24* | *117,056* | *0.00%* | *99.98% (exh)* | *0.02% (exh)* | — | *0 / 117,056* | ***0.00%*** | *0.00% exact* |

### 4.2 Matched Scalar-Blind E2E Solves (`16` Curves `12..18b`, `8` Targets/Curve = `384 / 384` Checked `[pcc:unverified]`)

| Bits | Curves | Mean $N$ | `cf_bsgs` Steps | `cf_bsgs` `ops30` | `cf_rho` Steps | `cf_rho` `ops30` | `weier_rho` Steps | `weier_rho` `ops30` | `cf_rho / weier` (`ops30`) | `cf_bsgs / weier` (`ops30`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 2 | 3,345 | 94.8 | 9,208 | 167.2 | 31,095 | 166.8 | 5,447 | 5.71x | 1.69x |
| 13b | 2 | 7,743 | 131.8 | 11,814 | 232.3 | 43,209 | 213.5 | 7,060 | 6.12x | 1.67x |
| 14b | 2 | 10,047 | 158.4 | 15,100 | 199.2 | 37,013 | 267.6 | 8,844 | 4.19x | 1.71x |
| 15b | 3 | 19,222 | 212.0 | 19,603 | 329.7 | 61,419 | 297.8 | 9,841 | 6.24x | 1.99x |
| 16b | 3 | 52,758 | 344.7 | 31,462 | 465.8 | 86,922 | 436.6 | 14,421 | 6.03x | 2.18x |
| 17b | 2 | 97,197 | 447.2 | 38,922 | 832.7 | 155,430 | 695.6 | 22,968 | 6.77x | 1.69x |
| 18b | 2 | 194,503 | 658.0 | 60,185 | 1,161.5 | 217,015 | 1,162.8 | 38,385 | 5.65x | 1.57x |

- **OLS Log-Log Exponents (`12..18b` `[pcc:unverified]`):**
  - `cf_infrastructure_bsgs`: `ops30` exp `= 0.460` (`R^2 = 0.957`), `fmul` exp `= 0.460`
  - `cf_infrastructure_rho`: `ops30` exp `= 0.491` (`R^2 = 0.938`), `fmul` exp `= 0.489`
  - `weierstrass_rho`: `ops30` exp `= 0.454` (`R^2 = 0.906`), `fmul` exp `= 0.449`
- **Aggregate Overhead vs `weierstrass_rho` (`[pcc:unverified]`):**
  - `cf_infrastructure_rho`: **`5.96x`** in `ops30`, **`23.30x`** in `fmul`, **`18.15x`** in wall time (`186.3` vs `33.0 ops30/step`).
  - `cf_infrastructure_bsgs`: **`1.85x`** in `ops30` overall (`1.93x` across `16..18b`, `4.87x` in wall time at `18b`) plus $O(\sqrt{N})$ baby-step memory.

---

## 5. Panel 3: Zero-Dependency Core Lean 4 Formalization (`67` Theorems, `0 sorry`)

File: [RealInfrastructureCfBarrier.lean](file:///home/adamburan/work/wt-prime-real-infrastructure-cf-20261225/research/prime_field_real_infrastructure_cf_20261225/lean/RealInfrastructureCfBarrier.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `2.88 s`, `#print axioms` checked to standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Constructive Field & Polynomial Degree Additivity (`27` theorems):** `CommField` laws (`field_mul_ne_zero`, `field_eq_of_mul_cancel_left`, `field_neg_add`, ...), Cauchy convolution leading term `mulCoeff_lead`, exact degree additivity `poly_mul_deg`, unique linear root `poly_linear_unique_root`, linear-product degree `poly_linear_product_deg`.
- **`g = 1` Irreducibility Barrier vs `g >= 2` Splitting (`9` theorems):** `deg_sum_eq_one_dichotomy`, `genus1_degree1_irreducible`, `genus1_no_nontrivial_factorization`, `prod_ge1_factors_deg_ge_count`, `genus1_reduced_ideal_at_most_one_factor`, `genus_ge2_nat_split`, `genus_ge2_poly_splits`, `genus3_triple_linear_product_deg`, `genus3_splits_into_nontrivial_factors`.
- **CF Degree Conservation & Period-Regulator Identity (`9` theorems):** `cf_deg_conservation`, `cf_partial_quotient_deg_ge_one`, `genus1_cf_deg_dichotomy`, `genus1_cf_deg1_iff`, `genus1_cf_deg2_iff`, `genus1_cf_no_deg_ge3`, `genus1_regulator_from_period`, `genus1_period_eq_N_sub_one_iff`, `genus1_period_degree_counts`.
- **Birational Algebra, Group-Order & Prime-Order Regulator Rigidity (`12` theorems):** `birational_inverse_x_identity`, `birational_inverse_y_identity`, `involution_involutive`, `point_plus_involution_eq_G`, `weierstrass_diff_squares_factor`, finite pigeonhole `fin_le_of_injective`, bijection invariance `fin_card_eq_of_bijection`, `prime_order_regulator_eq_N`, `prime_order_no_regulator_compression`, `prime_order_cf_period_eq_N_sub_one`, `prime_order_regulator_ratio_one`.
- **Exact $\Omega(\sqrt{N})$ Infrastructure Birthday / BSGS Floor & Cost Dominance (`10` theorems):** `am_gm_nat_sq`, `bsgs_covering_sq_lower_bound`, `bsgs_work_ge_two_sqrt`, `birthday_pairs_le_half_sq`, `birthday_collision_sq_floor`, `birthday_steps_ge_sqrt`, `infra_step_cost_dominance`, `ops30_monotone`, `infra_total_ops30_dominance`.

---

## 6. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_real_infrastructure_cf_20261225/EXP-PRICF-001.yaml
(cd research/prime_field_real_infrastructure_cf_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release)
(cd research/prime_field_real_infrastructure_cf_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_real_infrastructure_cf_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_real_infrastructure_cf_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base 90d8b167a9
```
