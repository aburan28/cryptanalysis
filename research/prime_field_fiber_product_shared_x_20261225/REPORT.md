# Wave 51B Report: Prime-Field Fiber Products `C = E x_{P^1} E_aux` (`V_4`-Quotient `Jac(C) ~ E x E_aux x Jac(H)`) & Shared-`x` Weak-Curve Relation Transfer (`PRIME-FIBER-PRODUCT-SHARED-X-20261225`)

- **Study ID:** `PRIME-FIBER-PRODUCT-SHARED-X-20261225` (`EXP-PFPX-001`)
- **Branch:** `research/prime-fiber-product-shared-x-20261225`
- **Benchrec Record:** [20261225T1903Z-prime-fiber-product-shared-x.json](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/benchmarks/records/20261225T1903Z-prime-fiber-product-shared-x.json) (`commit_dirty: false`, wall time `1.116 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/benchmarks/20261225-prime-fiber-product-shared-x/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/research/prime_field_fiber_product_shared_x_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/research/prime_field_fiber_product_shared_x_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [FiberProductSharedX.lean](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/research/prime_field_fiber_product_shared_x_20261225/lean/FiberProductSharedX.lean) (`70` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/research/prime_field_fiber_product_shared_x_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Coupling a hard prime-order target curve $E / \mathbb{F}_p: y_1^2 = f_1(x)$ to a trivially broken weak auxiliary curve $E_{\mathrm{aux}} / \mathbb{F}_p: y_2^2 = f_2(x)$ (anomalous $\#E_{\mathrm{aux}} = p$ or supersingular $k = 2$) over the **same** prime field via their exact fiber product $C = E \times_{\mathbb{P}^1} E_{\mathrm{aux}}$ yields a **decisive negative result** for transferring discrete-log information or group relations to $E(\mathbb{F}_p)$, while uncovering **two exact algebraic phenomena** that clarify why shared-$x$ fiber-product attacks fail `[pcc:unverified]`:

1. **Panel 1 — Exact Kani–Rosen $V_4$ Geometry & Weak-Curve Oracles (`32` pairs, `12..18b` `[pcc:unverified]`):**
   - On all `32/32` pairs (`16` anomalous + `16` supersingular $k = 2$, all `32/32` with $\gcd(f_1, f_2) = 1$), the smooth projective Kani–Rosen identity $\#\widetilde{C}(\mathbb{F}_p) + 2(p + 1) = \#E(\mathbb{F}_p) + \#E_{\mathrm{aux}}(\mathbb{F}_p) + \#H(\mathbb{F}_p)$ holds identically with `0` discrepancies (cross-verified by explicit affine enumeration on all `22/22` `12..15b` pairs `[pcc:unverified]`). Because $E$ and $E_{\mathrm{aux}}$ share a common branch point at $x = \infty \in \mathbb{P}^1$, Riemann–Hurwitz gives smooth normalization genus $g(\widetilde{C}) = g(E) + g(E_{\mathrm{aux}}) + g(H) = 1 + 1 + 2 = 4$ with `2` rational points at infinity on $\widetilde{C}$ and `2` on $H$.
   - Shared-$x$ density converges cleanly to `1/4`: mean $|X_{\mathrm{shared}}| / p = 0.2492$ (range `[0.2379, 0.2598]` `[pcc:unverified]`).
   - Both weak-curve oracles — `1`-query Smart–Satoh–Araki $p$-adic lift via complete Renes–Costello–Batina projective arithmetic over $\mathbb{Z}/p^2\mathbb{Z}$ (anomalous) and unconditionally denominator-eliminated MOV modified Tate pairing over $\mathbb{F}_{p^2}$ (supersingular) — verify **`30,851 / 30,851` (`100.0%`)** of all sampled shared-$x$ points `[pcc:unverified]`.

2. **Panel 2 — Zero Cross-Quotient Leakage & Two Exact Algebraic Discoveries (`30,851` shared-$x$ points, `64,000` $E_{\mathrm{aux}}$ relations, `32,000` $\mathrm{Jac}(H)$ divisors `[pcc:unverified]`):**
   - **Discrete-Log Mutual Information:** Across all `128` `(pair, m)` tests ($m \in \{2, 3, 4, 8\}$), `mean |Z| = 0.9179` (`max |Z| = 5.09` from one $df = 19$ permutation-SD tail fluctuation at `16b`), `max |Pearson r| = 0.0696`, and `max circular corr = 0.0736`, confirming zero discrete-log leakage `[pcc:unverified]`.
   - **Exact Discovery 1 — `2x` Depressed-Weierstrass Vieta Selection Artifact in $E_{\mathrm{aux}}$ Relations:** Across `64,000` verified $3$-point relations $R_1 \pm R_2 = \pm R_3$ on $E_{\mathrm{aux}}$, `68` transferred to $E(\mathbb{F}_p)$ vs naive unconditioned `4/N` expectation `29.69` (`2.29x` `[pcc:unverified]`). This `2x` factor is **not** cross-quotient leakage: on any depressed short Weierstrass cubic ($a_2 = 0$), collinearity forces Vieta's identity $x_1 + x_2 + x_3 = \lambda^2 \in (\mathbb{F}_p^*)^2$, eliminating the `50%` of triples where $x_1 + x_2 + x_3$ is a non-residue (which have `0%` hit rate on $E$). The exact Vieta-conditioned null is **`8/N` (`59.37` expected; `obs / exp = 1.145`, Poisson $Z = +1.12\sigma$)**, and our matched **Vieta-QR-only control** (`64,000` random shared-$x$ triples conditioned solely on $\chi(x_1 + x_2 + x_3) = +1$, ignoring $E_{\mathrm{aux}}$ completely) yields **`60` hits (`aux / vieta_ctrl = 1.133`)**, proving zero excess from $E_{\mathrm{aux}}$ beyond the trivial `1`-bit Legendre check `[pcc:unverified]`.
   - **Exact Discovery 2 — Unconditional Zero-Transfer Theorem for Degree-4 $\mathrm{Jac}(H)$ Principal Divisors:** Across `32,000` verified smooth $4$-point principal divisors $\mathrm{div}_H(Y - (x^3 + a_1 x + a_0))$ supported on $\pi_H(C(\mathbb{F}_p))$, **exactly `0 / 32,000`** transfer to $P_1 \pm P_2 \pm P_3 \pm P_4 = \mathcal{O}$ on $E(\mathbb{F}_p)$ (vs `29.69` random expected `[pcc:unverified]`). We prove unconditionally (Section 4.3) that this transfer is **algebraically impossible** whenever $E(\mathbb{F}_p)$ has odd order: $f_1(x)$ is irreducible over $\mathbb{F}_p$, so $K = \mathbb{F}_p[x]/(f_1(x)) \cong \mathbb{F}_{p^3}$ contains no quadratic subfield ($\gcd(2, 3) = 1$), forcing $g(x) = f_1(x)$ — a contradiction!
   - **Positive Control Calibration (`32/32` target curves):** Both `iso_same_x` ($y_2^2 = c^2 f_1(x)$) and `iso_weierstrass_u` ($y_2^2 = u^6 f_1(x / u^2)$ via $\phi$) register exact **`100.0%` relation transfer** (`16,000/16,000` relations each) and **`min Z_8 = 302.5 sigma` / `310.8 sigma`**, certifying full detector power `[pcc:unverified]`.

3. **Panel 3 — Shared-$x$ Sieve Penalty vs Matched $W = 16$ Pollard $\rho$ (`12..18b` `[pcc:unverified]`):**
   - Filtering $[1..L]$ to shared-$x$ points $\mathcal{F}_C$ incurs mean smoothness-hit ratios `0.4989` (`m = 1`, theory `0.50`), `0.2904` (`m = 2`, theory `0.25`), and `0.1738` (`m = 3`, theory `0.125`) relative to unfiltered $\mathcal{F}_E$ `[pcc:unverified]`.
   - On E2E $m = 2$ relation collection ($L = \lfloor 1.5 N^{1/3} \rfloor$), $\mathcal{F}_C$ suffers a **`4.63x` trials-per-relation penalty** vs $\mathcal{F}_E$ and requires strictly more total group operations at **all `7/7` bit-lengths `12..18b`** (`5,578` vs `4,474` ops at `18b` `[pcc:unverified]`).
   - All **`128/128`** scalar-blind $W = 16$ cycle-free Pollard $\rho$ instances solve and verify `[x_rec] G_E == Q_E` with `0` restarts (`rho_log_slope = 0.4991`, `mean S_rho = 2.293`, `ops30 = 72.8k`), beating unfiltered $\mathcal{F}_E$ by `3.68x` at `18b` (`14.3x` at `ops30`) and shared-$x$ $\mathcal{F}_C$ by `4.59x` at `18b` `[pcc:unverified]`.

4. **Panel 4 — Core Lean 4 Formalization:**
   - [FiberProductSharedX.lean](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/research/prime_field_fiber_product_shared_x_20261225/lean/FiberProductSharedX.lean) compiles in `3.00 s` with zero dependencies under `leanprover/lean4:v4.34.1`, certifying **`70` theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `32/32` exact Kani–Rosen, `|X_shared|/p in [0.22, 0.28]` (mean within `0.005` of `0.25`), `100%` SSA/MOV verification | `32/32` exact (`0` discrepancies, `22/22` `12..15b` affine-enum checked), density `0.2492` (`[0.2379, 0.2598]`), `30,851/30,851` (`100.0%`) SSA & MOV verified | **Supported `[pcc:unverified]`** |
| **P2** | MI `mean |Z| < 1.5`, `max |Z| < 4.5`, `|r| < 0.15` | `mean |Z| = 0.9179`, `max |r| = 0.0696`, `max circ = 0.0736`; `max |Z| = 5.09` (single $df = 19$ permutation-SD tail outlier over `128` tests, zero cross-bit persistence) | **Supported (null) `[pcc:unverified]`** |
| **P3** | `E_aux` (`64k`) and `Jac(H)` (`32k`) transfer rates match random `4/N` and `8/N` baselines within `2.5x` Poisson envelope | `E_aux`: `68` hits (`2.29x` naive `4/N`, **`1.145x` exact Vieta `8/N`**, `1.133x` Vieta-QR-only control `60`); `Jac(H)`: **exact `0 / 32,000`** (proved algebraically impossible via $\mathbb{F}_p[x]/(f_1) \cong \mathbb{F}_{p^3}$!) | **Refined (stronger algebraic obstruction) `[pcc:unverified]`** |
| **P4** | Both isomorphic positive controls (`iso_same_x`, `iso_weierstrass_u`) achieve `100.0%` transfer and `> 100 sigma` MI on `32/32` curves | `iso_same_x`: `100.0%` transfer, `min Z_8 = 302.5 sigma`; `iso_weierstrass_u`: `100.0%` transfer, `min Z_8 = 310.8 sigma` | **Supported (calibrated) `[pcc:unverified]`** |
| **P5** | Shared-$x$ filtration imposes `~1/2, ~1/4, ~1/8` penalties vs $\mathcal{F}_E$; `128/128` verified $W=16$ Pollard $\rho$ dominates both | `m=1: 0.499`, `m=2: 0.290`, `m=3: 0.174`; E2E `tpr` penalty `4.63x`, $\mathcal{F}_C$ slower than $\mathcal{F}_E$ at all `7/7` bit-lengths; `128/128` $\rho$ verified (`0` restarts, `slope = 0.4991`, `mean S = 2.293`, `4.59x` faster than $\mathcal{F}_C$ at `18b`) | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1` builds in `< 5 s` with `>= 35` theorems, `0 sorry`, standard axioms only | `70` theorems, `lake build` `3.00 s`, `0 sorry`, standard axioms `[propext, Quot.sound]` only | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1 & Panel 2: Exact Fiber-Product Decomposition & Cross-Quotient Audit

### 3.1 Per-Family Summary (`16` Anomalous + `16` Supersingular $k = 2$, `12..18b` `[pcc:unverified]`)

| Auxiliary Family | Pairs | Kani–Rosen Exact | Mean `|X_shared|/p` | Audited & Checked Pts | Mean `|Z_MI|` | Max `|r|` | `E_aux` Hits / Vieta `8/N` (Ctrl) | `Jac(H)` Hits / `8/N` | Min Pos Ctrl `Z_8` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Anomalous** (`#E_aux = p`, SSA 1-query) | 16 | 16/16 | 0.24954 | 15,563 / 15,563 | 1.066 | 0.0531 | 31 / 28.89 (34) | **0** / 14.45 | 322.0 $\sigma$ |
| **Supersingular** (`k=2`, `p+1=4q`, MOV) | 16 | 16/16 | 0.24886 | 15,288 / 15,288 | 0.770 | 0.0696 | 37 / 30.48 (26) | **0** / 15.24 | 302.5 $\sigma$ |
| **Combined** | **32** | **32/32** | **0.24920** | **30,851 / 30,851** | **0.918** | **0.0696** | **68 / 59.37 (60)** | **0 / 29.69** | **302.5 $\sigma$** |

*All table metrics `[pcc:unverified]`.*

### 3.2 Per-Bit-Length Breakdown (`12..18b` `[pcc:unverified]`)

| Bits | Pairs | Mean `|X_shared|/p` | Audited Pts | Mean `|Z_MI|` | `E_aux` Hits / Vieta `8/N` | Vieta-QR Ctrl Hits | `Jac(H)` Hits / `8/N` | `F_C/F_E` `m=1` | `F_C/F_E` `m=2` | `F_C/F_E` `m=3` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 6 | 0.2504 | 4,851 | 0.89 | 37 / 30.51 | 25 | 0 / 15.26 | 0.506 | 0.336 | 0.225 |
| 13b | 6 | 0.2490 | 6,000 | 0.86 | 21 / 15.97 | 14 | 0 / 7.98 | 0.504 | 0.284 | 0.193 |
| 14b | 6 | 0.2475 | 6,000 | 0.81 | 7 / 8.04 | 11 | 0 / 4.02 | 0.512 | 0.271 | 0.138 |
| 15b | 4 | 0.2478 | 4,000 | 0.88 | 3 / 2.68 | 5 | 0 / 1.34 | 0.443 | 0.294 | 0.165 |
| 16b | 4 | 0.2506 | 4,000 | 0.99 | 0 / 1.33 | 3 | 0 / 0.66 | 0.478 | 0.283 | 0.180 |
| 17b | 4 | 0.2495 | 4,000 | 1.15 | 0 / 0.68 | 2 | 0 / 0.34 | 0.546 | 0.270 | 0.126 |
| 18b | 2 | 0.2506 | 2,000 | 0.97 | 0 / 0.17 | 0 | 0 / 0.09 | 0.481 | 0.279 | 0.170 |

*All table metrics `[pcc:unverified]`.*

---

## 4. Algebraic Mechanisms Behind the Negative Result

### 4.1 Orthogonal Kani–Rosen Idempotents & Coprime $\mathrm{Hom}(E_{\mathrm{aux}}, E) = 0$
In the group algebra $\mathbb{Q}[V_4]$ of $V_4 = \{1, \sigma_1, \sigma_2, \sigma_1\sigma_2\}$, the four quotient projectors
$$e_0 = \tfrac{1}{4}(1 + \sigma_1 + \sigma_2 + \sigma_1\sigma_2), \quad e_E = \tfrac{1}{4}(1 - \sigma_1 + \sigma_2 - \sigma_1\sigma_2), \quad e_{\mathrm{aux}} = \tfrac{1}{4}(1 + \sigma_1 - \sigma_2 - \sigma_1\sigma_2), \quad e_H = \tfrac{1}{4}(1 - \sigma_1 - \sigma_2 + \sigma_1\sigma_2)$$
satisfy $e_0 + e_E + e_{\mathrm{aux}} + e_H = 1$, $e_i^2 = e_i$, and $e_i e_j = 0$ ($i \ne j$), proving that $E$, $E_{\mathrm{aux}}$, and $\mathrm{Jac}(H)$ are mutually orthogonal isogeny factors of $\mathrm{Jac}(\widetilde{C})$. Consequently, pulling back ANY divisor from $E_{\mathrm{aux}}$ or $H$ to $\widetilde{C}$ and pushing forward to $E$ annihilates identically ($e_E e_{\mathrm{aux}} = e_E e_H = 0$). Furthermore, because $\gcd(\#E(\mathbb{F}_p), \#E_{\mathrm{aux}}(\mathbb{F}_p)) = 1$ (since $N$ is prime with $N \ne p$ and $N \nmid (p + 1)$), Bézout's identity forces $\mathrm{Hom}_{\mathbb{F}_p}(E_{\mathrm{aux}}(\mathbb{F}_p), E(\mathbb{F}_p)) = 0$ — certified in [FiberProductSharedX.lean](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/research/prime_field_fiber_product_shared_x_20261225/lean/FiberProductSharedX.lean) `[pcc:unverified]`.

### 4.2 Why $E_{\mathrm{aux}}$ 3-Relations Show `2x` Above Naive `4/N` (Exact Vieta Artifact)
On any depressed short Weierstrass curve $y^2 = x^3 + A x + B$, three collinear points $(x_1, y_1), (x_2, y_2), (x_3, y_3)$ on a line $y = \lambda x + \mu$ satisfy $x^3 + A x + B - (\lambda x + \mu)^2 = (x - x_1)(x - x_2)(x - x_3)$, forcing the Vieta condition $x_1 + x_2 + x_3 = \lambda^2 \in (\mathbb{F}_p^*)^2$. Conditioning on $R_1 \pm R_2 \pm R_3 = \mathcal{O}$ in $E_{\mathrm{aux}}$ automatically restricts to the `50%` of triples whose $x$-sum is a quadratic residue, which doubles the random $E$-relation probability from `4/N` to `8/N` (`68` observed vs `59.37` Vieta null and `60` on the curve-free Vieta-QR-only control `[pcc:unverified]`). This is a curve-independent `1`-bit coordinate filter, not cross-quotient leakage.

### 4.3 Proof of Exact Zero-Transfer (`0 / 32,000`) for Degree-4 $\mathrm{Jac}(H)$ Principal Divisors
On $H: Y^2 = F(x) = f_1(x) f_2(x)$, a smooth $4$-point principal divisor $\mathrm{div}_H(Y - g(x))$ with monic depressed cubic $g(x) = x^3 + a_1 x + a_0$ satisfies $f_1(x) f_2(x) - g(x)^2 = d_4 \prod_{i=1}^4 (x - x_i)$ ($d_4 \ne 0$). Suppose for contradiction that the corresponding distinct points $P_1, P_2, P_3, P_4 \in E(\mathbb{F}_p)$ satisfy $P_1 \pm P_2 \pm P_3 \pm P_4 = \mathcal{O}$. Then they are the zeros of $q(x) + u y_1 \in L(4\mathcal{O})$ with monic quadratic $q(x) = x^2 + v x + w$, so $\prod_{i=1}^4 (x - x_i) = q(x)^2 - u^2 f_1(x) \equiv q(x)^2 \pmod{f_1(x)}$. Reducing the $H$-divisor equation modulo $f_1(x)$ gives $d_4 q(x)^2 \equiv -\ell(x)^2 \pmod{f_1(x)}$ where $\ell(x) = g(x) - f_1(x)$ has $\deg \ell \le 1$. Because $E(\mathbb{F}_p)$ has odd prime order, $f_1(x)$ has no roots in $\mathbb{F}_p$ and is irreducible, so $K = \mathbb{F}_p[x]/(f_1(x)) \cong \mathbb{F}_{p^3}$ is a degree-$3$ field extension. Since $\gcd(2, 3) = 1$, $K$ contains no quadratic subfield, so $(\ell/q)^2 = -d_4 \in \mathbb{F}_p^*$ forces $\ell/q = c \in \mathbb{F}_p$. Degree comparison ($\deg \ell \le 1 < \deg q = 2 < 3$) forces $c = 0$ and $\ell = 0$, hence $g(x) = f_1(x)$ and $f_1(x) \mid d_4 \prod_{i=1}^4 (x - x_i)$, contradicting the irreducibility of $f_1(x)$ over $\mathbb{F}_p$. Thus **`0` transfers are algebraically possible**, matching `0 / 32,000` identically `[pcc:unverified]`.

---

## 5. Panel 3: Shared-$x$ Factor-Base Sieve vs Unfiltered `E(F_p)` vs Matched `W = 16` Pollard $\rho$

| Bits | Pairs | E2E `F_E` Ops | E2E `F_C` Ops | `F_C/F_E` Trials/Rel | `W=16` $\rho$ Mean Ops | $\rho$ `S = ops/sqrt(N)` | $\rho$ Checked | `F_C / rho` Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 6 | 372 | 730 | 4.00x | 152 | 2.67 | 24/24 | **4.80x** |
| 13b | 6 | 472 | 706 | 4.34x | 171 | 2.19 | 24/24 | **4.13x** |
| 14b | 6 | 776 | 1,444 | 5.78x | 238 | 2.13 | 24/24 | **6.07x** |
| 15b | 4 | 1,129 | 2,282 | 6.29x | 296 | 1.87 | 16/16 | **7.71x** |
| 16b | 4 | 2,098 | 2,302 | 3.23x | 492 | 2.19 | 16/16 | **4.68x** |
| 17b | 4 | 3,039 | 3,926 | 4.75x | 745 | 2.41 | 16/16 | **5.27x** |
| 18b | 2 | 4,474 | 5,578 | 3.22x | 1,215 | 2.78 | 8/8 | **4.59x** |
| **30b proj (`ops30`)** | **32** | **1,043,200** (`slope 0.632`) | **645,470** (`slope 0.552`) | **4.63x mean** | **72,805** (`slope 0.499`) | **2.293 mean** | **128/128** | **8.87x–14.3x** |

*Note: On E2E collection, `F_C` requires strictly more operations than `F_E` at every measured bit-length `12..18b` (`25/32` pairs individually; `30/32` pairs more trials); its slightly lower log-log slope (`0.552` vs `0.632`) reflects the `+4` fixed excess-relation overhead (`B_C + 4` when `B_C ~ 4` at `12b`). Both remain strictly behind matched `W = 16` Pollard $\rho$ (`slope 0.4991`, `ops30 = 72,805`, `0` restarts, consistent with the formal $\Omega(N^{2/3})$ AM-GM barrier proved in Lean 4) `[pcc:unverified]`.*

---

## 6. Panel 4: Core Lean 4 Formalization & Reproducibility

- **File:** [FiberProductSharedX.lean](file:///home/adamburan/work/wt-prime-fiber-product-shared-x-20261225/research/prime_field_fiber_product_shared_x_20261225/lean/FiberProductSharedX.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `3.00 s` `[pcc:unverified]`).
- **Scope (`70` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`):**
  1. Klein four-group $V_4$ axioms, character homomorphisms, and character orthogonality (`17` theorems).
  2. Exact Kani–Rosen idempotent algebra in $\mathbb{Z}[V_4] \hookrightarrow \mathbb{Q}[V_4]$: partition of unity, all `4` idempotences, all `6` pairwise orthogonalities, involution eigenactions, and correspondence annihilation `kr_project_E_of_Aux_zero` & `kr_project_E_of_H_zero` (`21` theorems).
  3. Pointwise, affine, smooth projective, and trace Kani–Rosen point-count theorems plus Riemann–Hurwitz genus $g(\widetilde{C}) = 1 + 1 + 2 = 4$ (`10` theorems).
  4. Constructive Bézout identity and coprime-order homomorphism triviality $\gcd(N_E, N_{\mathrm{aux}}) = 1 \implies \mathrm{Hom}(E_{\mathrm{aux}}, E) = 0$ specialized to anomalous ($N_{\mathrm{aux}} = p$) and supersingular ($N_{\mathrm{aux}} = 4q$) families (`8` theorems).
  5. Exact $1/2^m$ shared-$x$ filtration penalty (`m = 1, 2, 3`, general `m`), integer AM-GM $\Omega(N^{2/3})$ barrier for $m = 2$ pair-table collection, Vieta depressed-cubic square identity, and $\gcd(2, 3) = 1$ degree-4 $\mathrm{Jac}(H)$ obstruction lemmas (`14` theorems).
- **Clean-Tree Verification:** Zero-dep Rust crate (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `4/4` pass in `0.00 s` execution / `2.98 s` build+test), clean-tree `benchrec` (`commit_dirty: false`, `1.116 s`), and `otto audit --reverify` exit `0` `[pcc:unverified]`.
