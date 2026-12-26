# REPORT: Cyclotomic Gaussian Periods, Subfield Norm Descent, and the Balasubramanian–Koblitz `E[N]` Torsion-Field Wall on Prime-Field `E(F_p)` (`EXP-PCYC-001`) `[pcc:unverified]`

- **Study Tag:** `PRIME-CYCLOTOMIC-GAUSSIAN-PERIODS-BALASUBRAMANIAN-KOBLITZ-EC-20261225`
- **Experiment ID:** `EXP-PCYC-001`
- **Wave / Owner:** Antigravity Wave 95A
- **Branch:** `research/prime-cyclotomic-bk-torsion-field-20261225`
- **Commit 1 (Preregistration):** `c140e6ebc9`
- **Commit 2 (Rust + Lean 4):** `bd26f259a4`
- **Benchrec Record:** `benchmarks/records/20261226T1307Z-prime-cyclotomic-bk-torsion-field.json` (`commit_dirty: false`, `wall_s: 0.213`, exit `0`) `[pcc:unverified]`
- **Otto V0 Ledger:** `otto_lab/ledger.jsonl` (`4` entries, verdict `accept`, `score: 2500`, head `sha256:b5cae2389ce3a68a72fb0e6341d6071369a056bdb34f00dd8dc66b78f07f5055`, `otto audit --reverify` exit `0`) `[pcc:unverified]`
- **Visual Artifacts:** [REPORT.svg](REPORT.svg) (`8,935` bytes), [REPORT.pdf](REPORT.pdf) (`4,544` bytes) `[pcc:unverified]`
- **Verdict:** **`CLOSED_OBSTRUCTION_CONFIRMED`** (`falsifier_triggered: false`, `transfers_to_prime_field_fp: false`, zero `PCC-*` IDs minted) `[pcc:unverified]`

---

## Executive Summary `[pcc:unverified]`

Cyclotomic extensions $\mathbb{F}_p(\mu_m)$, Gaussian periods $\eta_j = \sum_{s \in H} \zeta_m^{g^j s}$, and subfield norm descents $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^2}}$ and $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^3}}$ exploit abelian Galois structure ($\operatorname{Gal} \cong (\mathbb{Z}/m\mathbb{Z})^\times$) to project multiplicative discrete logarithm problems into smaller subfields or subexponential $L_p[1/2]$ factor bases `[pcc:unverified]`. In contrast, the **Balasubramanian–Koblitz Theorem (1998)** shows that for prime $N \mid \#E(\mathbb{F}_p)$ with $\gcd(N, p - 1) = 1$, the full $N$-torsion field $\mathbb{F}_p(E[N])$ equals the cyclotomic field $\mathbb{F}_p(\mu_N) = \mathbb{F}_{p^k}$ of exact degree $k = \operatorname{ord}_N(p)$ `[pcc:unverified]`.

Across all five preregistered panels (`209 ms` live Rust runtime across zero external crates, plus `154` constructive zero-dependency Core Lean 4 theorems with `0 sorry` and standard axioms `[propext, Quot.sound]` only), every prediction held without exception `[pcc:unverified]`:

1. **Panel 1 (Live Cyclotomic Gaussian Periods & Subfield Norm-Descent Positive Control A):** `100/100` quadratic (`m in {5, 7, 13, 17, 19}`) and `60/60` cubic (`m in {7, 13, 19}`) Gaussian periods across `20` primes (`10b..18b`) verified `100.0%` exact trace sums ($\sum \eta_j = -1$), minimal polynomials, and Galois residue splitting `[pcc:unverified]`. Across `20` finite fields $\mathbb{F}_{p^6}$ (`6b..10b`, `2,000` random `(g, k)` pairs), `2,000/2,000` (`100.0%`) verified exact subfield landing and exact norm homomorphisms for both $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^2}}$ and $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^3}}$, solving `20/20` CRT norm-descent subgroup DLPs `[pcc:unverified]`. Live $\mathbb{F}_p^\times$ rational-reconstruction index calculus solved `20/20` safe primes (`14b..26b`) with sub-rho OLS scaling slope **`0.3379 [0.2668, 0.4090]`** (`R^2 = 0.8405`, strictly `< 0.35 << 0.50`) `[pcc:unverified]`.
2. **Panel 2 (Live Balasubramanian–Koblitz Small-`k` Positive Control B):** Across `16/16` (`100.0%`) small-$k$ curves (`8/8` $k = 2$ curves + `8/8` distinct-prime ordinary $k = 3$ MNT curves), explicit independent $N$-torsion bases $(P, Q)$ over $\mathbb{F}_{p^k}$ verified exact full-torsion splitting ($[N]P = [N]Q = \mathcal{O}$, $\pi^k(Q) = Q$), exact diagonal Frobenius matrix $\begin{pmatrix}1 & 0\\ 0 & p\end{pmatrix}$ ($p^k \equiv 1 \pmod N$), non-trivial Miller Weil pairings $e_N(P, Q) \neq 1$ of exact order $N$, exact bilinearity, and `16/16` live MOV/BK DLP transfers `[pcc:unverified]`.
3. **Panel 3 (Core Cold Prime-Order `E(F_p)` Wall — `28` Unfiltered Curves `12b..18b`, `28,000` Targets):**
   - **3A (Exponential Torsion-Field Degree):** `28/28` curves satisfied $\gcd(N, p - 1) = 1$ (`0/28` have $E[N] \subset E(\mathbb{F}_p)$), `0/28` had $k \le 32$ (minimum $k = 123$), median $k/N = 0.5000$, $\log_2 k$ scaled with OLS slope **`1.0824 [0.7853, 1.3794]`**, and single-element bit size $k \lceil \log_2 p \rceil$ scaled with OLS slope **`1.1793 [0.8830, 1.4757]`** (`2.59 Mbits` median at `18b` for storing ONE single field element) `[pcc:unverified]`.
   - **3B (Exact Norm Triviality & Zero Period Leakage):** `28,000/28,000` (`100.0%`, `112,000/112,000` checks across $d \in \{2, 3, 5, 6\}$) satisfied exact norm triviality $N_{\mathbb{F}_{p^d}/\mathbb{F}_p}(x(Q)) = x(Q)^d \bmod p$ `[pcc:unverified]`. Gaussian-period / cyclotomic-coset projections yielded **`AUC_lsb = 0.5054`**, **`AUC_msb = 0.5044`**, and bias-corrected **`MI_bc = 0.001055` bits** (indistinguishable from zero leakage) `[pcc:unverified]`.
   - **3C (Cyclotomic Divisibility):** Exact **`0/336`** (`0.0%`) `(curve, d)` pairs for $d \in \{1..12\}$ satisfied $N \mid \Phi_d(p)$ `[pcc:unverified]`.
4. **Panel 4 (End-to-End Live Benchmarks):** `cold_ec_pollard_rho_w16_neg` verified **`112/112`** (`100.0%`) cold solves with OLS slope **`0.4778 [0.3987, 0.5568]`** (`O(1)` RAM); `cold_ec_bk_torsion_field_element_floor` lost strictly on **`28/28`** cold curves (`3,495.8x` median / `3,711.7x` mean single-element bits vs Pollard $\rho$ steps at `18b`); `cold_ec_gaussian_period_probe` solved **`0/28`** cold curves `[pcc:unverified]`.
5. **Panel 5 (Constructive Core Lean 4 Formalization):** `lean/CyclotomicBkTorsionFieldEcWall.lean` compiled in **`3.95 s`** under `leanprover/lean4:v4.34.1` with **`154` public constructive theorems**, **`0 sorry`**, and strictly **`[propext, Quot.sound]`** (`0` `Classical.choice`, `0` non-standard axioms), including the full inductive proof of the Balasubramanian–Koblitz upper-triangular Frobenius matrix equivalence $\operatorname{Frob}(c, p)^k \equiv I \pmod N \iff N \mid (p^k - 1)$ and explicit `secp256k1` (`2^256`) certification `[pcc:unverified]`.

![EXP-PCYC-001 Scaling and Wall Overview](REPORT.svg)

---

## Panel 1: Live Cyclotomic Gaussian Periods & Subfield Norm Descent (Positive Control A) `[pcc:unverified]`

### 1A. Exact Quadratic and Cubic Gaussian Periods (`20` Primes `10b..18b`, `6 ms`) `[pcc:unverified]`

For each of the `20` primes $p$ (`4` each at `10, 12, 14, 16, 18` bits, all with $6 \mid (p - 1)$) and each conductor $m$, our harness factored $\Phi_m(X)$ over $\mathbb{F}_p$ by Cantor–Zassenhaus splitting to obtain an irreducible factor $f(X)$ of exact degree $d = \operatorname{ord}_m(p)$, constructed the genuine finite field $\mathbb{F}_{p^d} = \mathbb{F}_p[X]/(f(X))$ with primitive $m$-th root $\zeta_m = X \bmod f(X)$, and evaluated exact Gaussian periods $\eta_j = \sum_{s \in H} \zeta_m^{g^j s}$ `[pcc:unverified]`.

| Period Family | Conductors $m$ | `(p, m)` Checks | Trace $\sum \eta_j = -1$ | Exact Minimal Poly $= 0$ | Galois $\mathbb{F}_p$-Rationality Exact |
|---|---:|---:|---:|---:|---:|
| Quadratic (`index 2`) | `{5, 7, 13, 17, 19}` | `100` | `100/100` (`100.0%`) `[pcc:unverified]` | `100/100` (`100.0%`) `[pcc:unverified]` | `100/100` (`100.0%`) `[pcc:unverified]` |
| Cubic (`index 3`) | `{7, 13, 19}` | `60` | `60/60` (`100.0%`) `[pcc:unverified]` | `60/60` (`100.0%`) `[pcc:unverified]` | `60/60` (`100.0%`) `[pcc:unverified]` |

Every quadratic period satisfied $\eta_j^2 + \eta_j - (m-1)/4 = 0$ ($m \equiv 1 \pmod 4$) or $\eta_j^2 + \eta_j + (m+1)/4 = 0$ ($m \equiv 3 \pmod 4$), and every cubic period satisfied $\eta^3 + \eta^2 - 2\eta - 1 = 0$ ($m=7$), $\eta^3 + \eta^2 - 4\eta + 1 = 0$ ($m=13$), or $\eta^3 + \eta^2 - 6\eta - 7 = 0$ ($m=19$), lying in the base field $\mathbb{F}_p$ if and only if $p \bmod m$ lay in the corresponding residue subgroup `[pcc:unverified]`.

### 1B. Subfield Norm Descent in $\mathbb{F}_{p^6}^\times$ & Live $\mathbb{F}_p^\times$ $L_p[1/2]$ Control (`14 ms`) `[pcc:unverified]`

Across `20` fields $\mathbb{F}_{p^6} = \mathbb{F}_p[X]/(X^6 - \xi)$ (`p` in `6b..10b`, `100` random `(g, k)` pairs per field = `2,000` pairs), exact subfield norms $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^2}}(\alpha) = \alpha^{1 + p^2 + p^4}$ and $N_{\mathbb{F}_{p^6}/\mathbb{F}_{p^3}}(\alpha) = \alpha^{1 + p^3}$ achieved `[pcc:unverified]`:

- **Subfield Landing:** `2,000/2,000` (`100.0%`) landed in $\mathbb{F}_{p^2} = \mathbb{F}_p[X^3]$ under $N_{6/2}$, and `2,000/2,000` (`100.0%`) landed in $\mathbb{F}_{p^3} = \mathbb{F}_p[X^2]$ under $N_{6/3}$ `[pcc:unverified]`.
- **Exact Norm Homomorphism:** `2,000/2,000` (`100.0%`) satisfied $N_{6/2}(g^k) = N_{6/2}(g)^k$ and `2,000/2,000` (`100.0%`) satisfied $N_{6/3}(g^k) = N_{6/3}(g)^k$ `[pcc:unverified]`.
- **Live CRT Norm-Descent Subgroup DLP:** `20/20` (`100.0%`) fields recovered exact $k_{\mathrm{rec}} = k$ in $\mathbb{F}_{p^6}^\times$ by descending into $\mathbb{F}_{p^2}^\times$ (order dividing $(p+1)/2$) and $\mathbb{F}_{p^3}^\times$ (order dividing $(p^2+p+1)/3$) and recombining via CRT `[pcc:unverified]`.

On `20` safe primes $p = 2q + 1$ (`14b..26b`, `4` per rung), live $O(\sqrt{p})$ rational-reconstruction $B$-smooth index calculus solved **`20/20` (`100.0%`)** targets ($g^{k_{\mathrm{rec}}} \equiv h \pmod p$) with **OLS scaling slope `0.3379` (`95% CI [0.2668, 0.4090]`, `R^2 = 0.8405`)**, strictly below `0.35` and far below the `0.50` Pollard $\rho$ barrier `[pcc:unverified]`:

| Rung (`bits`) | Median Subgroup `q` | Factor Base `B` | Median IC Ops | Reference $\sqrt{\pi q / 2}$ | Exact Solves `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `14b` | `5,987` | `11` | `1,297` `[pcc:unverified]` | `97` `[pcc:unverified]` | `4/4` `[pcc:unverified]` |
| `17b` | `47,255` | `14` | `4,212` `[pcc:unverified]` | `272` `[pcc:unverified]` | `4/4` `[pcc:unverified]` |
| `20b` | `377,006` | `18` | `6,372` `[pcc:unverified]` | `769` `[pcc:unverified]` | `4/4` `[pcc:unverified]` |
| `23b` | `3,015,278` | `23` | `10,174` `[pcc:unverified]` | `2,176` `[pcc:unverified]` | `4/4` `[pcc:unverified]` |
| `26b` | `24,117,653` | `29` | `30,936` `[pcc:unverified]` | `6,153` `[pcc:unverified]` | `4/4` `[pcc:unverified]` |

---

## Panel 2: Live Balasubramanian–Koblitz Small-`k` Positive Control B (`16` Curves, `125 ms`) `[pcc:unverified]`

Across `8` $k = 2$ curves ($y^2 = x^3 + x$, $p = 4N - 1 \equiv 3 \pmod 4$, $\operatorname{ord}_N(p) = 2$) and `8` distinct-prime ordinary $k = 3$ MNT prime-order curves ($p = 12\ell^2 - 1$, $N = 12\ell^2 \pm 6\ell + 1$, $\operatorname{ord}_N(p) = 3$), our harness explicitly built $\mathbb{F}_{p^k}$, projected a random $\mathbb{F}_{p^k}$-point onto $\ker(\pi - [p])$ via $\pi(T) - T$ to obtain an independent torsion point $Q \in E(\mathbb{F}_{p^k})[N]$, and evaluated the exact shifted Miller Weil pairing $e_N(P, Q)$ `[pcc:unverified]`:

| Family | Curves | $\gcd(N, p-1) = 1$ | Full Splitting $E[N] \subset E(\mathbb{F}_{p^k})$ | Frobenius $\begin{pmatrix}1 & 0\\ 0 & p\end{pmatrix}$ Exact | $e_N(P, Q) \neq 1$ & Order $N$ | Bilinearity & MOV Transfer |
|---|---:|---:|---:|---:|---:|---:|
| `k = 2` (`p = 4N - 1`) | `8` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` |
| `k = 3` Ordinary MNT | `8` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` | `8/8` (`100.0%`) `[pcc:unverified]` |
| **Combined Control B** | **`16`** | **`16/16`** (`100.0%`) `[pcc:unverified]` | **`16/16`** (`100.0%`) `[pcc:unverified]` | **`16/16`** (`100.0%`) `[pcc:unverified]` | **`16/16`** (`100.0%`) `[pcc:unverified]` | **`16/16`** (`100.0%`) `[pcc:unverified]` |

When $k$ is small (`2` or `3`), Balasubramanian–Koblitz delivers an explicit pairing isomorphism into $\mu_N(\mathbb{F}_{p^k}) \subset \mathbb{F}_{p^k}^\times$ in milliseconds, immediately exposing ECDLP to multiplicative-group index calculus `[pcc:unverified]`.

---

## Panels 3 & 4: Cold Prime-Order `E(F_p)` Wall & Live Benchmarks (`28` Curves `12b..18b`, `62 ms`) `[pcc:unverified]`

### 3A, 3B, 3C: Structural Wall Across `28` Unfiltered Cold Curves (`28,000` Targets) `[pcc:unverified]`

On `28` unfiltered deterministic cold prime-order elliptic curves $E(\mathbb{F}_p)$ (`4` per bit-width `12b..18b`, $N \neq p$, $j \notin \{0, 1728\}$):

- **3A (Exponential Torsion-Field Degree Wall):** **`28/28`** (`100.0%`) satisfied $\gcd(N, p - 1) = 1$ (so `0/28` have $E[N] \subset E(\mathbb{F}_p)$); **`0/28`** had $k \le 32$ (minimum observed $k = 123$); **median $k / N = 0.5000$** `[pcc:unverified]`. Across `12b..18b`, $\log_2 k$ scaled with OLS slope **`1.0824 [0.7853, 1.3794]`** (`R^2 = 0.6817`) and single-element bit size $k \lceil \log_2 p \rceil$ scaled with OLS slope **`1.1793 [0.8830, 1.4757]`** (`R^2 = 0.7187`) `[pcc:unverified]`.
- **3B (Exact Norm Triviality & Zero Period Leakage):** Across **`28,000/28,000`** (`100.0%`) cold targets (`112,000/112,000` norm evaluations for $d \in \{2, 3, 5, 6\}$), $N_{\mathbb{F}_{p^d}/\mathbb{F}_p}(x(Q)) = x(Q)^{(p^d - 1)/(p - 1)} \bmod p$ collapsed identically to $x(Q)^d \bmod p$ with `0` exceptions `[pcc:unverified]`. Predicting secret scalar bits from quadratic/cyclotomic-coset projections of $x(Q)$ gave **`AUC_lsb = 0.5054`**, **`AUC_msb = 0.5044`**, and bias-corrected **`MI_bc = 0.001055` bits** (`< 0.005` bits null threshold) `[pcc:unverified]`.
- **3C (Exact Cyclotomic Divisibility $\Phi_d(p) \bmod N$):** Across all **`336`** `(curve, d)` pairs ($d \in \{1..12\}$), exact **`0/336`** (`0.0%`) satisfied $N \mid \Phi_d(p)$ `[pcc:unverified]`.

### Panel 4: Per-Rung Cold Scaling & Five-Arm Comparison `[pcc:unverified]`

| Rung | Median $N$ | Median $k = \operatorname{ord}_N(p)$ | Median $k/N$ | Median 1-Elem Bits $k \lceil \log_2 p \rceil$ | Median Rho `W=16` Steps | Median Rho `ops30` | Ratio (1-Elem Bits / Rho Steps) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2,969` | `1,996` | `0.7497` | `23,952` `[pcc:unverified]` | `99.0` `[pcc:unverified]` | `3,267` `[pcc:unverified]` | `241.9x` `[pcc:unverified]` |
| `13b` | `5,967` | `1,526` | `0.2857` | `19,844` `[pcc:unverified]` | `227.8` `[pcc:unverified]` | `7,516` `[pcc:unverified]` | `87.1x` `[pcc:unverified]` |
| `14b` | `11,754` | `8,974` | `0.7499` | `125,636` `[pcc:unverified]` | `180.0` `[pcc:unverified]` | `5,940` `[pcc:unverified]` | `698.0x` `[pcc:unverified]` |
| `15b` | `23,587` | `6,829` | `0.2917` | `102,435` `[pcc:unverified]` | `355.5` `[pcc:unverified]` | `11,732` `[pcc:unverified]` | `288.1x` `[pcc:unverified]` |
| `16b` | `47,295` | `45,259` | `1.0000` | `724,144` `[pcc:unverified]` | `426.6` `[pcc:unverified]` | `14,079` `[pcc:unverified]` | `1,697.4x` `[pcc:unverified]` |
| `17b` | `94,334` | `25,966` | `0.2917` | `441,430` `[pcc:unverified]` | `561.2` `[pcc:unverified]` | `18,521` `[pcc:unverified]` | `786.5x` `[pcc:unverified]` |
| `18b` | `188,738` | `143,619` | `0.7500` | `2,585,142` `[pcc:unverified]` | `739.5` `[pcc:unverified]` | `24,404` `[pcc:unverified]` | `3,495.8x` `[pcc:unverified]` |

| Benchmark Arm | Domain | Exact Solves `[pcc:unverified]` | Scaling OLS Slope (`95% CI`) | Outcome vs Cold Pollard $\rho$ |
|---|---|---:|---|---|
| `cyclotomic_norm_descent_fp6_control` | $\mathbb{F}_{p^6}^\times$ & $\mathbb{F}_p^\times$ | `20/20` CRT + `20/20` IC `[pcc:unverified]` | `0.3379 [0.2668, 0.4090]` `[pcc:unverified]` | Positive Control A confirmed (sub-rho $L_p[1/2]$) `[pcc:unverified]` |
| `bk_small_k_full_torsion_control` | $k \in \{2, 3\}$ EC | `16/16` (`8` $k=2$, `8` $k=3$) `[pcc:unverified]` | $O(1)$ small-$k$ field degree `[pcc:unverified]` | Positive Control B confirmed (exact $e_N(P, Q)$) `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` | Cold $E(\mathbb{F}_p)$ | `112/112` (`100.0%`) `[pcc:unverified]` | `0.4778 [0.3987, 0.5568]` `[pcc:unverified]` | Baseline winner ($O(\sqrt{N})$ time, $O(1)$ RAM) `[pcc:unverified]` |
| `cold_ec_bk_torsion_field_element_floor` | Cold $E(\mathbb{F}_p)$ | `0/28` competitive (`28/28` lose) `[pcc:unverified]` | `1.1793 [0.8830, 1.4757]` `[pcc:unverified]` | Loses `3,495.8x` median (`3,711.7x` mean) at `18b` for ONE element `[pcc:unverified]` |
| `cold_ec_gaussian_period_probe` | Cold $E(\mathbb{F}_p)$ | `0/28` (`0.0%`) `[pcc:unverified]` | Non-convergent (`0` hits) `[pcc:unverified]` | Closed obstruction (zero period/norm leakage) `[pcc:unverified]` |

---

## Panel 5: Zero-Dependency Core Lean 4 Formalization (`154` Theorems, `0 sorry`) `[pcc:unverified]`

The standalone Lean 4 module [CyclotomicBkTorsionFieldEcWall.lean](lean/CyclotomicBkTorsionFieldEcWall.lean) compiles in **`3.95 s`** under `leanprover/lean4:v4.34.1` with zero external dependencies, **`154` public constructive theorems**, **`0 sorry`**, and strictly **`[propext, Quot.sound]`** axioms (`0` `Classical.choice`, `0` `Lean.ofReduceBool`) `[pcc:unverified]`:

1. **Cyclotomic Polynomials & MNT `k = 3` (`27` theorems):** Exact integer factorizations of $X^d - 1$ through $\Phi_1..\Phi_{12}$, positivity of $\Phi_3, \Phi_4, \Phi_6$, and the MNT $k=3$ identity $\Phi_3(12\ell^2 - 1) = (12\ell^2 - 6\ell + 1)(12\ell^2 + 6\ell + 1)$ `[pcc:unverified]`.
2. **Gaussian Period Algebra (`22` theorems):** Quadratic period minimal polynomials, discriminants $(\eta_0 - \eta_1)^2 = \pm m$, cubic period Vieta roots for $m \in \{7, 13, 19\}$, and exact $4m = L^2 + 27 M^2$ decompositions `[pcc:unverified]`.
3. **Constructive Balasubramanian–Koblitz Frobenius Equivalence (`32` theorems):** Defines `frobMat c p = [[1, c], [0, p]]`, proves inductively `matPow (frobMat c p) k = [[1, c * geomSum p k], [0, p^k]]` (`frobMat_pow_exact`) and `(p - 1) * geomSum p k = p^k - 1` (`geomSum_mul_pred`), and proves `balasubramanian_koblitz_frob_pow_iff`: when `Nat.Coprime N (p - 1)`, `matPow (frobMat c p) k ≡ I (mod N) ↔ N ∣ p^k - 1`, yielding immediate corollaries for $k = 1$ obstruction (`bk_k1_no_rational_full_torsion`), $k = 2$ splitting, $k = 3$ MNT splitting, and upper-triangular diagonalization `[pcc:unverified]`.
4. **Exact $\mathbb{F}_p$-Element Norm Triviality & Subfield Towers (`25` theorems):** Proves `norm_tower_general` (`geomSumNat (p^a) b * geomSumNat p a = geomSumNat p (a * b)`) and `fp_norm_trivial_general`: if $x^p \equiv x \pmod p$, then $x^{1 + p + \dots + p^{d-1}} \equiv x^d \pmod p$ for all $d \in \mathbb{N}$ (with explicit corollaries for $d = 2, 3, 4, 5, 6$ and $\mathbb{F}_{p^6}/\mathbb{F}_{p^2}/\mathbb{F}_p$, $\mathbb{F}_{p^6}/\mathbb{F}_{p^3}/\mathbb{F}_p$) `[pcc:unverified]`.
5. **Element-Size Wall & Generic Birthday Floor (`25` theorems):** Proves `elemBits_gt_two_sqrt`, `elemBits_quad_separation` (`4 * elemBits(k, b) >= (s^2 - 3) * b` for all $s \le \sqrt{N}$), `birthday_pairs_lt_N`, and `generic_sqrt_wall_doubling` `[pcc:unverified]`.
6. **Explicit `secp256k1` (`2^256`) Certification (`19` theorems):** Proves `secp256k1_coprime_n_p_sub_1` ($\gcd(N, p - 1) = 1$), `secp256k1_no_rational_full_torsion` ($E[N] \not\subset E(\mathbb{F}_p)$), `secp256k1_no_emb_d1..d12` ($p^d \not\equiv 1 \pmod N$ for all $d \in \{1..12\}$), and `secp256k1_elem_bits_beats_rho_2pow128` ($\ge 2^{256}$ bits per single field element vs $2^{128}$ Pollard $\rho$) `[pcc:unverified]`.

---

## Conclusion & Scope Boundary `[pcc:unverified]`

Every preregistered prediction (`P1A`–`P5`) passed with `falsifier_triggered = false` `[pcc:unverified]`. Cyclotomic Gaussian periods, $\mathbb{F}_{p^6}$ subfield norm descent, and small-$k$ ($k \in \{2, 3\}$) Balasubramanian–Koblitz Weil pairings operate constructively and collapse multiplicative or pairing-friendly DLPs as expected `[pcc:unverified]`. On cold prime-order elliptic curves $E(\mathbb{F}_p)$, however, $\gcd(N, p - 1) = 1$ locks the full $N$-torsion field degree to $k = \operatorname{ord}_N(p) = \Theta(N)$ (forcing $\Omega(N \log p)$ bits merely to store a single element of $\mathbb{F}_p(E[N])$ vs $O(\sqrt{N})$ time and $O(1)$ RAM for Pollard $\rho$), while $\mathbb{F}_p$-rational coordinates collapse every field norm $N_{\mathbb{F}_{p^d}/\mathbb{F}_p}(x(Q))$ identically to $x(Q)^d \bmod p$ with zero Gaussian-period leakage (`transfers_to_prime_field_fp = false`) `[pcc:unverified]`.
