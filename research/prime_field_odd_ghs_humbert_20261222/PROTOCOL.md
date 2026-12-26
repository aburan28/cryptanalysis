# PROTOCOL — ODD-GHS-AND-HUMBERT-G5-20261222

- **Experiment ID:** `ODD-GHS-AND-HUMBERT-G5-20261222`
- **Leads tested:** `LEAD-TRF-odd-prime-ghs-cover-floor` and `LEAD-TRF-quartic-genus5-humbert-cover`
- **Directory:** `research/prime_field_odd_ghs_humbert_20261222/`
- **Branch:** `research/prime-odd-ghs-humbert-20261222`
- **Status:** Frozen before implementation (Commit 1). Do not modify after Commit 1.

## 1. Scientific Question

1. **`LEAD-TRF-odd-prime-ghs-cover-floor`:** For ordinary elliptic curves $E/\mathbb{F}_{q^n}$ with $q$ odd and prime extension degree $n \in \{3, 5\}$, what are the exact odd-characteristic Riemann–Hurwitz genus floors $g(C)$ of Artin–Schreier-free Kummer / GHS pullback covers $C \to E$ stratified by $j$-invariant Galois orbit size and $2$-torsion splitting type over $\mathbb{F}_{q^n}$ (`(1,1,1)`, `(1,2)`, `(3)`)? How does the Gaudry index-calculus exponent $E_{\mathrm{IC}}(g, n) = 2 - 2/g$ compare to native Pollard rho's $n/2$ (crossover condition $4(g - 1) < ng$), and what is the density of curves admitting a low-genus cover ($g \le 3$ at $n = 3$ or $g \le 5$ at $n = 5$)?
2. **`LEAD-TRF-quartic-genus5-humbert-cover`:** On elliptic curves $E/\mathbb{F}_{q^4}$ for $q \in \{7, 11, 13, 17, 19\}$, construct explicit $V_4$-quotient (twisted-Humbert / bielliptic) genus-5 covers $C: y_1^2 = f_1(x),\; y_2^2 = f_2(x)$ over $\mathbb{F}_q$ with $\deg f_1 = \deg f_2 = 4$ and disjoint separable roots, verify the exact Kani–Rosen trace identity $a_1(C) = a_1(C_1) + a_1(C_2) + a_1(C_3)$ over $\mathbb{F}_q$, and measure:
   - exact factor-base size $\#C(\mathbb{F}_q)$ and quotient counts,
   - smooth relation / decomposition rate into $\mathbb{F}_q$-rational points (with $g = 5$ vs genus-3 quotient $C_3$),
   - exact cold $\mathbb{F}_q$ multiplications (`FPM`) for cover IC vs native $\mathbb{F}_{q^4}$ `S_3` relation evaluation and `cyclefree_pollard_rho` on the prime-order subgroup of $E(\mathbb{F}_{q^4})$.

## 2. Exact Mathematical Definitions

### 2.1 Odd-characteristic Riemann–Hurwitz cover genus
For a tame separable degree-$d$ cover $C \to E$ of an elliptic curve ($g_0 = 1$) with total ramification degree $r = \sum_P (e_P - 1)$:
$$2g(C) - 2 = d(2g_0 - 2) + r = r \implies g(C) = 1 + \frac{r}{2}.$$

For an elementary abelian $2$-extension (Kummer pullback) of $\mathbb{P}^1$ of degree $2^k$ ($k \ge 1$) with branch locus $\mathcal{B} \subset \mathbb{P}^1(\overline{\mathbb{F}_q})$ where every branch point has inertia order $2$:
$$g(C) = 1 + 2^{k-2}(|\mathcal{B}| - 4).$$

For a single elliptic curve $E: y^2 = f(x)$ ($\deg f = 3$) over $\mathbb{F}_{q^n}$, we compute the minimum branch-locus size $|\mathcal{B}| = |\bigcup_{i=0}^{n-1} \sigma^i(\{\psi^{-1}(r_1), \psi^{-1}(r_2), \psi^{-1}(r_3), \psi^{-1}(\infty)\})|$ attainable under $\mathrm{PGL}_2(\mathbb{F}_{q^n})$ alignment of the $\mathbb{F}_{q^n}$-rational $2$-torsion branch points to $\mathbb{F}_q$-rational points $\{0, 1, \infty\}$:
- `2-torsion (1,1,1)`: Legendre form aligns 3 branch points to $\{0, 1, \infty\}$, leaving 1 moving point $\lambda \in \mathbb{F}_{q^n}$, orbit size $m \in \{1, n\}$, so $|\mathcal{B}| = 3 + m$.
- `2-torsion (1,2)`: aligns 2 rational branch points to $\{0, \infty\}$, leaving a quadratic pair over $\mathbb{F}_{q^n}$, so $|\mathcal{B}| = 2 + 2n$ for generic orbit.
- `2-torsion (3)`: aligns $\infty$ only, leaving 3 cubic-conjugate roots over $\mathbb{F}_{q^n}$, so $|\mathcal{B}| = 1 + 3n$ for generic orbit.

For each curve we report:
- `g_kummer_full`: $1 + 2^{n-2}(|\mathcal{B}| - 4)$ (full degree-$2^n$ Galois closure over $\mathbb{P}^1$),
- `g_quad_norm`: genus of the single quadratic cover $y^2 = \prod_{i=0}^{n-1} \sigma^i(f(x))$ or its reduced odd-multiplicity part over $\mathbb{F}_q$ (with $\mathbb{F}_q$-rational factors removed where applicable),
- `g_min_ghs_floor`: minimal genus of any nontrivial quotient cover dominating $E$.
- Effective exponent $E_{\mathrm{IC}}(g, n) = 2 - 2/g$ vs Pollard rho exponent $n/2$.
- Crossover predicate: $4(g - 1) < ng$.

### 2.2 Twisted-Humbert $V_4$-quotient genus-5 cover over $\mathbb{F}_{q^4}$
For each $q \in \{7, 11, 13, 17, 19\}$:
- Sample ordinary curves $E/\mathbb{F}_{q^4}$ with prime-degree-$4$ $j$-orbit (not defined over $\mathbb{F}_{q^2}$).
- Construct explicit $V_4$-covers $C: y_1^2 = f_1(x),\; y_2^2 = f_2(x)$ over $\mathbb{F}_q$ with separable degree-4 polynomials $f_1, f_2 \in \mathbb{F}_q[x]$ having disjoint roots ($\gcd(f_1, f_2) = 1$, $\mathrm{disc}(f_1) \neq 0$, $\mathrm{disc}(f_2) \neq 0$).
- Quotients: $C_1: y_1^2 = f_1(x)$ ($g=1$), $C_2: y_2^2 = f_2(x)$ ($g=1$), $C_3: y_3^2 = f_1(x)f_2(x)$ ($g=3$).
- Verify exact Kani–Rosen trace identity: $a_1(C) = a_1(C_1) + a_1(C_2) + a_1(C_3)$ where $a_1(X) = (q+1) - \#X(\mathbb{F}_q)$ and $g(C) = g(C_1) + g(C_2) + g(C_3) = 5$.
- Measure factor-base size $\#C(\mathbb{F}_q)$, exact relation yield over sampled $\mathbb{F}_q$-rational tuples / splitting tests, and exact cold `FPM` ($\mathbb{F}_q$ multiplications) for:
  1. `cover_ic_g5_fpm`: instrumented cold $\mathbb{F}_q$ multiplications for relation collection (to collect $\#C(\mathbb{F}_q) + 1$ relations) plus Wiedemann/Lanczos sparse linear algebra cost model ($2 \cdot (2g) \cdot |FB|^2$) on the genus-5 cover.
  2. `native_s3_fq4_fpm`: instrumented cold $\mathbb{F}_q$ multiplications for native $\mathbb{F}_{q^4}$ $S_3$ relation checks scaled by expected relation count.
  3. `pollard_rho_fq4_fpm`: actual cold $\mathbb{F}_q$ multiplications of `cyclefree_pollard_rho` (distinguished-point / Brent cycle-free rho with exact step instrumentation) solving discrete log in the largest prime-order subgroup of $E(\mathbb{F}_{q^4})$.

## 3. Experimental Grids & Controls

- **Part A (GHS Genus Floor):**
  - $n = 3$: $q \in \{7, 11, 13, 17, 19, 23, 29, 31\}$, `120` random ordinary curves per $q$ (`960` total).
  - $n = 5$: $q \in \{7, 11, 13, 17\}$, `100` random ordinary curves per $q$ (`400` total).
- **Part B (Twisted-Humbert $g=5$ over $\mathbb{F}_{q^4}$):**
  - $q \in \{7, 11, 13, 17, 19\}$, `16` curves / $V_4$-covers per $q$ (`80` total).
  - `cyclefree_pollard_rho` executed directly on a nontrivial prime-order subgroup of $E(\mathbb{F}_{q^4})$ (or exact instrumented trials where $r$ fits comfortably within benchmark budget; for $q \in \{7, 11, 13, 17, 19\}$, $q^4 \le 130321$, so $\sqrt{r} \le 361$ — every single prime-order ECDLP instance is **solved to completion with exact recovered scalar $k$ verification**!).
- **Controls:**
  1. **Planted admissible-cover positive control:** explicit subfield/split curve ($j \in \mathbb{F}_q$, $|\mathcal{B}| = 4$, $g = 1$) and explicit bielliptic genus-2 cover over $\mathbb{F}_q$ verifying exact trace identity and low-genus detection.
  2. **A/A replicate control:** repeat Part B at $q = 13$ with two independent seeds from `SEEDS.json` to confirm no systematic bias in `FPM` ratios.

## 4. Pre-registered Falsifier

The experiment **falsifies** the transfer-lead null (i.e., demonstrates an actionable sub-rho route) if and only if **at least one** of the following holds:
1. A general ordinary curve $E/\mathbb{F}_{q^n}$ ($n = 3$ or $n = 5$, non-special $j$ with Galois orbit size $n$) admits a low-genus GHS cover ($g \le 3$ at $n = 3$ or $g \le 5$ at $n = 5$) with `> 50%` curve density **AND** cold cover IC beats `cyclefree_pollard_rho` in $\mathbb{F}_q$ `FPM` at $q \ge 13$; OR
2. The twisted Humbert genus-5 cover beats `cyclefree_pollard_rho` in cold $\mathbb{F}_q$ `FPM` over $\mathbb{F}_{q^4}$ at $q \ge 13$.

Otherwise, both leads are recorded as **negative / genus-floor obstructed** for general ordinary curves at the tested parameters.
