# Protocol: Chained $S_3$ ANF Writability, Frobenius-Even Compression Check, and Memory-Charged Block-Wiedemann Crossover (`EXP-ICPERF-WRITABILITY-001`)

**Lead:** `LEAD-ICP-icperf-writability-boundary` (`EV-ICPERF-784b25`, `H-ICPERF-7d24fd`, `H-ICPERF-23397f`, `H-ICPERF-d9daf6`)
**Scope:** Prime-degree binary elliptic curves over $\mathbb{F}_{2^n}$ ($E: y^2 + x y = x^3 + a x^2 + b$, $b \neq 0$, ordinary/Koblitz). `transfers_to_prime_field_fp: false`.
**Status:** Frozen prior to implementation and measurement (Commit 1).

---

## 1. Research Objective

Resolve the exact open `revisit_when` of `LEAD-ICP-icperf-writability-boundary`:

> *"n >= 409, or a representation (e.g. chained S_3 at m = 5, 6, ~2^31-2^33 monomials) whose written size plus solve fits under the rho budget with memory charged."*

Specifically, this protocol executes three tightly linked panels:

1. **Panel 1 — Exact Live ANF Construction, Closed-Form Verification, & Frobenius-Even Compression Check (`n in {13, 17, 23, 29, 37, 43}`, `m in {3, 4, 5, 6}`):**
   - Explicitly construct the Weil-descended Boolean ANF over $\mathbb{F}_2[x]/(x^2 - x)$ for **chained $S_3$** ($t = m - 2$ intermediate full-field variables $Z_1, \dots, Z_{m-2} \in \mathbb{F}_{2^n}$, total Boolean variables $N_{\text{chain}} = m l + (m - 2) n$, $(m - 1) n$ Boolean equations of degree $\le 3$) under BOTH **linear chain** and **balanced tree** topologies across all 24 $(n, m)$ cells $\times$ 3 deterministic seeds (144 builds), measuring exact distinct nonzero Boolean monomials, exact total written equation terms, written CSR bytes, sparsity ratios, and streaming memory high-water mark, and verifying `100%` exact agreement (`0` discrepancy) with closed-form combinatorial identities `[pcc:unverified]`.
   - Explicitly construct the Weil-descended Boolean ANF for **unchained symmetric $S_{m+1}$** ($m \in \{2, 3, 4, 5\}$, via exact characteristic-2 Sylvester resultants and Fast Möbius Transform over $\mathbb{F}_2^{m l}$) on `EV-ICPERF-784b25` calibration cells and prime-degree toy cells (`n in {13, 17, 23, 29, 37, 43}`), directly verifying the Boolean degree law $d_{\text{Bool}} = m \cdot \min(m - 1, l)$ and ANF density `[pcc:unverified]`.
   - Explicitly test the **Frobenius-even squaring bijection** ($u_i = e_i^2$, which halved polynomial degree over non-Boolean composite towers $\mathbb{F}_{2^k}[e]$ in `#3482`) on EVERY live Boolean ANF cell (both chained $S_3$ and unchained $S_{m+1}$), plus a calibrated **positive control** over non-Boolean $\mathbb{F}_{2^4}[e_1, e_2]$ (without $e_i^2 = e_i$), proving and empirically verifying that $x_j^2 = x_j$ in $\mathbb{F}_2[x]/(x^2 - x)$ renders Frobenius squaring support-preserving and degree-invariant (`0%` degree drop, `0%` monomial compression) on prime-degree binary Weil descent `[pcc:unverified]`.

2. **Panel 2 — Full Deployed-Curve Writability & Memory-Charged Block-Wiedemann Ladder (`n in {113, 127, 131, 163, 233, 283, 409, 571}`, `m in {3, 4, 5, 6}`):**
   - Replicate the exact `EV-ICPERF-784b25` unchained baseline across all 8 standardized binary degrees ($n \in \{113, 127, 131, 163, 233, 283, 409, 571\}$, plus SECG $n = 239$ cross-check), computing exact Frobenius-stable subspace orbit reductions $R(n, l)$ from first-principles $\operatorname{ord}_n(2)$ and matching `EV-ICPERF-784b25` unchained ANF-minus-rho margins (`+24.2b` at `113`, `+25.6b` at `127` $m=4$ / `+24.5b` $m=3$, `+40.8b` at `131`, `+37.4b` at `163`, `+6.3b` at `233`, `+18.8b` at `283`, `-4.9b` at `409`, `-38.5b` / `-49.7b` at `571`) `[pcc:unverified]`.
   - Price **chained $S_3$** ($m \in \{3, 4, 5, 6\}$, both linear chain and optimal tree, reporting distinct monomials, total written terms, and naive dense degree-3 bound) against **unchained $S_{m+1}$** under BOTH:
     - **(i) Write-only ANF size vs per-decomposition rho budget** (`M0` time-only, `M1` 2D mesh AT, `M2` `TxM`), AND
     - **(ii) Full written ANF + Macaulay / Block-Wiedemann solve cost** under `M0` (time-only $T$), `M1` (2D mesh area-time $T \cdot \sqrt{\text{Mem}}$), and `M2` (`TxM` full memory-charged $T \cdot \text{Mem}$), using BOTH:
       - Exact Bardet–Faugère–Salvy Boolean semi-regular solving degree $D_{\text{reg}}$ from the power series $H_{\text{Bool}}(z) = (1+z)^N / \prod_i (1 + z^{d_i})$, AND
       - Assumption-free XL combinatorial row-count minimum degree $D_{\text{XL-min}}$ (least $D$ where total Macaulay rows can cover non-linear monomials), AND
       - Optimistic linearization floor $D = d_{\text{in}}$ (for unchained $S_{m+1}$) and required solver exponent $c_{\text{req}} = \log_2(\text{budget}) / N$.
   - Sweep prime extension degrees $n \in [113, 2503]$ to pin the exact integer crossover $n^*$ (or establish $n^* = \infty$) under `M0`, `M1`, and `M2` for unchained write-only, unchained optimistic linearization, chained $S_3$ write-only, and chained $S_3$ full Macaulay/Block-Wiedemann solve, and formally verify `transfers_to_prime_field_fp: false`.

3. **Panel 3 — Core Lean 4 Formalization (`lean/BinIcperfWritability.lean`):**
   - Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only: `propext`, `Quot.sound`, `Classical.choice` or pure constructive).
   - Prove `>= 32` theorems covering:
     - Boolean idempotence $x^2 = x$ over $\mathbb{F}_2$ (`frob_F2 = id`), monomial-support invariance under squaring, and contrast with non-Boolean degree halving (`#3482` separation);
     - Exact chained $S_3$ variable inflation $N_{\text{chain}}(m, n, l) = m l + (m - 2) n > m l = N_{\text{unchain}}(m, l)$ for all $m \ge 3, n \ge 1$;
     - Exact closed-form chained $S_3$ link and chain monomial formulas ($M_3(d_1, d_2, d_3) = d_1 d_2 d_3 + d_1 d_2 + d_1 d_3 + d_2 d_3 + 1$, $M_2(d_1, d_2) = (d_1 + 1)(d_2 + 1)$, disjointness across tree links);
     - Binomial monotonicity and Macaulay column lower bounds $M(N, D) \ge \binom{N}{D}$ formalizing the writability-vs-solve-dimension tradeoff;
     - Exact integer/rational crossover inequalities and forced-arity bounds under `M0` ($2 l < n/2$), `M1` ($5 l < n$), and `M2` ($6 l < n$) across standardized binary degrees $n \in \{131, 163, 233, 283, 409, 571\}$.

---

## 2. Exact Mathematical Specifications

### 2.1 Semaev $S_3$ and Chained $S_3$ Topologies
For ordinary binary curves $E/\mathbb{F}_{2^n}: y^2 + x y = x^3 + a x^2 + b$ ($b \neq 0$):
$$S_3(U, V, W) = U^2 V^2 + U^2 W^2 + V^2 W^2 + U V W + b.$$
For a 3-variable link with $\mathbb{F}_2$-linear forms $U, V, W$ of dimensions $(d_1, d_2, d_3)$ over $\mathbb{F}_{2^n}$:
- Every basis product $\alpha_i \beta_j \gamma_k \neq 0$ and $\alpha_i^2 \beta_j^2 \neq 0$ in the field $\mathbb{F}_{2^n}$.
- No degree-1 terms or within-block quadratic terms occur.
- Exact distinct nonzero Boolean monomials:
  $$M_3(d_1, d_2, d_3) = d_1 d_2 d_3 + d_1 d_2 + d_1 d_3 + d_2 d_3 + 1.$$
For a 2-variable terminal link $S_3(U, V, x_P)$ ($x_P \neq 0$):
- Cross-term $u_i v_j$ has $\mathbb{F}_{2^n}$-coefficient $\alpha_i \beta_j (\alpha_i \beta_j + x_P)$, which vanishes iff $\alpha_i \beta_j = x_P$.
- Let $c_{\text{hit}} = |\{(i, j) : \alpha_i \beta_j = x_P\}|$. Then exact distinct nonzero Boolean monomials:
  $$M_2(d_1, d_2; c_{\text{hit}}) = (d_1 + 1)(d_2 + 1) - c_{\text{hit}}.$$
Since links in any tree decomposition share at most one variable block and only the terminal link contains linear monomials, all non-constant monomials across distinct links are pairwise disjoint, while all $m - 1$ links share the constant monomial `1`:
- **Linear chain ($m \ge 3$):** one $(l, l, n)$ link, $(m - 3)$ links of shape $(n, l, n)$, and one terminal $(n, l, 0)$ link:
  $$M_{\text{lin}}(m, n, l; c_{\text{hit}}) = 1 + (l^2 n + l^2 + 2 l n) + (m - 3)(n^2 l + n^2 + 2 n l) + (n l + n + l - c_{\text{hit}}).$$
- **Balanced tree:**
  - $m = 3$: identical to linear chain: $(l,l,n)$ + $(n,l,0)$.
  - $m = 4$: two $(l,l,n)$ links + one terminal $(n,n,0)$ link.
  - $m = 5$: two $(l,l,n)$ links + one $(n,l,n)$ link + one terminal $(n,n,0)$ link.
  - $m = 6$: two $(l,l,n)$ links + two $(n,l,n)$ links + one terminal $(n,n,0)$ link (strictly fewer monomials than any topology containing an $(n,n,n)$ link when $2 l < n$).

### 2.2 Three-Metric Cost Model (`M0`, `M1`, `M2`)
Let $n$ be a prime extension degree, with Koblitz Pollard rho cost matching `EV-ICPERF-784b25`:
$$\log_2 T_{\rho}(n) = \frac{1}{2} \log_2 \left(\frac{\pi \cdot 2^{n-1}}{4 n}\right) = \frac{n - 3}{2} + \frac{1}{2}\log_2\left(\frac{\pi}{n}\right).$$
Pollard rho with distinguished points requires $O(1)$ per-walker state ($\text{Mem}_{\rho} = 1$ unit in single-walker `M0`/`M1`/`M2`), so $\text{Cost}_{M0,\rho} = \text{Cost}_{M1,\rho} = \text{Cost}_{M2,\rho} = T_{\rho}(n)$.

For index calculus with factor-base dimension $l$, Frobenius orbit reduction $R(n, l) \in \{1, R_{\text{frob}}(n, l)\}$ (computed exactly from $\operatorname{ord}_n(2)$), reduced factor-base size $D_{\text{FB}} = 2^l / R(n, l)$, and expected decomposition attempts $A = D_{\text{FB}} \cdot \max(1, m! \cdot 2^{n - m l})$:
- **Outer sparse linear algebra (Block-Wiedemann on $D_{\text{FB}} \times D_{\text{FB}}$ matrix of row weight $m$, memory $\text{Mem}_{\text{LA}} = D_{\text{FB}}$):**
  - `M0` (time-only): $C_{\text{LA}, M0} = m \cdot D_{\text{FB}}^2$ (exact match with `EV-ICPERF-784b25`).
  - `M1` (2D mesh AT, $T \sqrt{\text{Mem}}$): $C_{\text{LA}, M1} = m \cdot D_{\text{FB}}^{2.5}$.
  - `M2` (`TxM`, $T \cdot \text{Mem}$): $C_{\text{LA}, M2} = m \cdot D_{\text{FB}}^3$.
- **Per-decomposition remaining budget under metric $M_k$:**
  $$B_{M_k}(n, m, l) = \frac{T_{\rho}(n) - C_{\text{LA}, M_k}}{A} \quad (\text{valid when } C_{\text{LA}, M_k} < T_{\rho}(n)).$$
  For each $(n, m, M_k)$, we optimize $l \in [1, n]$ to maximize $\log_2 B_{M_k}(n, m, l)$.
- **Inner per-decomposition costs:**
  - **Write-only ANF charge:** $W = M_{\text{ANF}}$ distinct monomials (also reporting $T_{\text{ANF}}$ total written equation terms), charged as $W$ (`M0` / streaming `M1`/`M2` outer-LA-only) and $W^{1.5}$ (`M1` materialized), $W^2$ (`M2` materialized).
  - **Macaulay / Block-Wiedemann solve charge at degree $D$:**
    Column dimension $C(N, D) = \sum_{k=0}^{D} \binom{N}{k}$; minimum working vector memory $\text{Mem}_{\text{solve}} \ge C(N, D)$ bits; optimistic sparse Block-Wiedemann time $T_{\text{BW}} \ge C(N, D)^2$ (plus realistic $3 w \cdot C(N, D)^2$).
    - `M0`: $C(N, D)^2$
    - `M1`: $C(N, D)^{2.5}$
    - `M2`: $C(N, D)^3$
    Evaluated at BOTH exact Boolean semi-regular degree $D_{\text{reg}}$ AND assumption-free XL row-count floor $D_{\text{XL-min}}$.

---

## 3. Controls, Gates, and Invalidation Rules

1. **Calibration Control (`CAL-EV784`):** Exact reproduction of `EV-ICPERF-784b25` (`budget_table.json`) across all 8 curves $n \in \{113, 127, 131, 163, 233, 283, 409, 571\}$ (max discrepancy `< 0.01` bits) AND exact reproduction of `EV-ICPERF-784b25` (`degree_law.json`) on `(8,2,4), (12,2,6), (9,3,3), (12,3,4), (15,3,5), (8,4,2), (12,4,3)` (`0` degree discrepancy, exact `25` and `49` monomials at $m=2$). Any discrepancy invalidates Panel 2.
2. **Combinatorial Exactness Control (`CAL-ANF`):** Live Rust chained $S_3$ distinct monomial count must match closed-form $M_{\text{chain}}(m, n, l; c_{\text{hit}})$ with `0` discrepancy on 144/144 builds.
3. **Frobenius Positive Control (`POS-FROB-3482`):** Non-Boolean even-exponent polynomial ring $\mathbb{F}_{2^4}[e_1, e_2]$ under $u_i = e_i^2$ must exhibit exact `2.0x` algebraic degree reduction (`4 -> 2`, `8 -> 4`, `16 -> 8`), validating detector sensitivity before claiming `1.0x` (`0` drop) on prime-degree Boolean ANF.
4. **Deterministic Replay Control:** Re-running the Rust binary with frozen `SEEDS.json` produces byte-identical JSONL outputs (excluding wall-time metadata).
5. **Runtime & Safety Cap:** Zero-dependency `#![forbid(unsafe_code)]` Rust, strict bounded loop caps, total `benchrec` wall time `< 45 s` (target `< 20 s`). No deployed-curve attack or discrete-log solve is attempted; standardized binary degrees enter strictly as cost-model parameters.
