# Protocol: BIN-ECC2K-TORELLI-CARRIER-N11-N13-20261225

Date: 2026-12-25
Branch: `research/bin-ecc2k-torelli-carrier-n11-n13-20261225`
Directory: `research/bin_ecc2k_torelli_carrier_n11_n13_20261225/`
Atlas Lead: `LEAD-ICB-ecc2k130-jacobian-carrier` ("ECC2K-130 via a Jacobian carrying the trace-zero abelian variety A (Torelli rarity heuristic)")
Ledger References: `H-FROB-f3d248`, `IDEA-20261002-8f26ce`, `KR-IC-a4dd54`, `KR-IC-5ea2f8`
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question

For binary Koblitz curves $E_a / \mathbb{F}_2 : y^2 + x y = x^3 + a x^2 + 1$ ($a \in \{0, 1\}$), the Weil restriction $W_{a,n} = \mathrm{Res}_{\mathbb{F}_{2^n}/\mathbb{F}_2}(E_a)$ splits up to isogeny as $E_a \times A_{a,n}$, where the trace-zero abelian variety $A_{a,n}$ has dimension $d = n - 1$. For ECC2K-130 ($n = 131$, $d = 130$), if $A_{a, 131}$ were isogenous to a factor of an evaluable Jacobian $J_C$ of genus $g \in [130, 300]$, index calculus on $J_C$ would drop below Pollard rho. The prior toy ladder (`10-torelli-toy`) tested only $n = 5$ (faithful, low power, `0` carriers) and $n = 7$ (unfaithful because $\mathrm{ord}_7(2) = 3 < 6$, where `1,536` genus-7 hyperelliptic carriers of mass `0.5` exist for each sign via Weil-restriction / GHS magic-number-4 structure that $n = 131$ lacks).

`LEAD-ICB-ecc2k130-jacobian-carrier` (`disposition: open_next_step`) specifies the exact discriminating experiment: run the **first faithful higher prime rungs $n = 11$ ($\dim A = 10$, $g \in \{10, 11, 12\}$) and $n = 13$ ($\dim A = 12$, $g \in \{12, 13, 14\}$)** over $\mathbb{F}_2$, where $2$ is a primitive root modulo $n$ ($\mathrm{ord}_{11}(2) = 10 = 11 - 1$, $\mathrm{ord}_{13}(2) = 12 = 13 - 1$, matching $\mathrm{ord}_{131}(2) = 130 = 131 - 1$) so $A_{a,n}$ is geometrically simple over $\mathbb{F}_2$ with no intermediate subfield Weil-restriction structure.

This study executes four coupled panels:
1. **Panel 1 — Calibration Controls (`n = 5` & `n = 7` Exhaustive Reproduction, Random-Sampler Recovery, Planted Divisibility, and Early-Exit Equivalence Audit).**
2. **Panel 2 — Faithful Prime Rungs `n = 11` (`g = 10..12`) and `n = 13` (`g = 12..14`) High-Throughput Hyperelliptic Census over $\mathbb{F}_2$.**
3. **Panel 3 — Non-Hyperelliptic Smooth Trigonal / $C_{3, m}$ Family Census at `g = 10..12` over $\mathbb{F}_2$.**
4. **Panel 4 — Core Zero-Dependency Lean 4 Formalization (`lean/Ecc2kTorelliCarrier.lean`, `leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only).**

## 2. Exact Target Weil Polynomials & Analytic Obstruction

- **Koblitz Frobenius traces over $\mathbb{F}_2$:**
  - $E_0 : y^2 + x y = x^3 + 1$ has $\#E_0(\mathbb{F}_2) = 4$, trace $t_0 = -1$, $L_{E_0}(T) = 1 + T + 2 T^2$.
  - $E_1 : y^2 + x y = x^3 + x^2 + 1$ has $\#E_1(\mathbb{F}_2) = 2$, trace $t_1 = +1$, $L_{E_1}(T) = 1 - T + 2 T^2$.
- **Lucas trace sequence:** $L_0 = 2$, $L_1 = t_a$, $L_{k+2} = t_a L_{k+1} - 2 L_k$, giving:
  - $n = 5$: $L_5(E_0) = -11$, $L_5(E_1) = +11$.
  - $n = 7$: $L_7(E_0) = +13$, $L_7(E_1) = -13$.
  - $n = 11$: $L_{11}(E_0) = -67$, $L_{11}(E_1) = +67$.
  - $n = 13$: $L_{13}(E_0) = +181$, $L_{13}(E_1) = -181$.
- **Weil restriction & trace-zero $L$-polynomials:**
  - $L_{W,a,n}(T) = 1 - L_n T^n + 2^n T^{2n}$,
  - $L_{A,a,n}(T) = L_{W,a,n}(T) / (1 - t_a T + 2 T^2) \in \mathbb{Z}[T]$ of degree $2(n - 1)$ with constant term $1$ and leading term $2^{n-1}$.
  - A smooth curve $C / \mathbb{F}_2$ of genus $g \ge n - 1$ carries $A_{a,n}$ iff $L_{A,a,n}(T) \mid L_C(T)$ in $\mathbb{Z}[T]$ (equivalently $P_{A,a,n}(T) \mid P_C(T)$ for the monic reciprocal characteristic polynomials).
- **Exact power sums for $1 \le k < n$:** Because $S_k(W_{a,n}) = 0$ for $n \nmid k$, the Frobenius power sums of $A_{a,n}$ satisfy $S_k(A_{a,n}) = -L_k(E_a)$ for all $1 \le k < n$, so any exact-genus ($g = n - 1$) Jacobian carrying $A_{a,n}$ must satisfy $\#C(\mathbb{F}_{2^k}) = 2^k + 1 + L_k(E_a)$ for all $k = 1, \dots, n - 1$.
  - In particular, for $a = 1$ ($E_1$) and every $n \ge 3$, $N_1(A_{1,n}) = 4$ and $N_2(A_{1,n}) = 2 < 4$, yielding $(N_2 - N_1)/2 = -1 < 0$ degree-2 places: **$A_{1,n}$ is provably non-Jacobian at exact genus $g = n - 1$ for every $n \ge 3$** (including $n = 11, 13, 131$), whereas excess genus $g \ge n$ remains algebraically unobstructed (e.g., $W_{1,7} = A_{1,7} \times E_1$ has $N_1 = 3, N_2 = 5$ and occurs at $g = 7$).

## 3. Panel 1 — Calibration Controls & Instrument Verification

1. **Exact exhaustive hyperelliptic enumeration (`hyp4`, `hyp5`, `hyp6`, `hyp7`):**
   - Enumerates all reduced weighted-projective smooth hyperelliptic models $y^2 + h(x) y = f(x)$ ($\deg h \le g + 1$, $\deg f \le 2g + 2$, exact gcd smoothness at finite places and $\infty$, reduced modulo $y \mapsto y + e(x)$ so each representative carries weight $2^{g+1}$) for $g \in \{4, 5, 6, 7\}$.
   - Uses Frobenius-orbit Artin–Schreier trace tables over all irreducible places of degree $d \le g$ to compute exact $N_1, \dots, N_g$, Newton–Girard $L_C(T)$, and exact $\mathbb{Z}[T]$ divisibility against $L_{A,a,5}$ and $L_{A,a,7}$.
   - Must reproduce exact smooth-model totals (`49,152`, `393,216`, `3,145,728`, `25,165,824`), `0` carriers of $A_{a,5}$ across `g = 4..7`, `0` carriers of $A_{a,7}$ at `g = 6`, and **exact `1,536` carriers each of $A_{0,7}$ and $A_{1,7}$ at `g = 7`** (mass `0.5` each, all realizing $W_{a,7}$).
2. **Random-sampler positive control (`hyp7`, `262,144` smooth curves):**
   - Independently samples `262,144` uniform random smooth genus-7 hyperelliptic models $(h, f)$ and tests $L_{A,a,7} \mid L_C$, verifying empirical recovery of real $A_{0,7}$ and $A_{1,7}$ carriers (`>= 5` hits per sign; expected `16.0` at $p = 1,536 / 25,165,824 = 2^{-14}$).
3. **Planted divisibility & early-exit false-negative audit:**
   - Unit tests check exact $\mathbb{Z}[T]$ divisibility on planted products $L_{A,a,n}(T) \cdot Q(T)$ (`100%` detection) and single-coefficient perturbations (`0%` false positives), plus direct brute-force $\mathbb{F}_{2^{g+1}}$ point-count cross-checks on random hyperelliptic and trigonal curves.
   - Early-exit equivalence audit runs **both** the exact-genus early-exit screener and full un-pruned $k = 1..g$ Newton–Girard $L_C(T)$ construction on `10,000` random smooth hyperelliptic curves at `g = 10` (`n = 11`) and `10,000` at `g = 12` (`n = 13`) (plus all `262,144` random `g = 7` curves against $W_{a,7}$), verifying `0.00%` false-negative rate and `100%` parity.

## 4. Panel 2 — Faithful Prime Rungs `n = 11` and `n = 13` Hyperelliptic Census

- **Exact-genus high-throughput early-exit census (`g = dim A`):**
  - Arms: `(n=11, a=0, g=10)`, `(n=11, a=1, g=10)`, `(n=13, a=0, g=12)`, `(n=13, a=1, g=12)`.
  - Sample size: **`2,000,000`** independent uniform random smooth hyperelliptic curves $(h, f)$ per `(a, n)` arm (`8,000,000` total curves).
  - Exact early-exit criterion: evaluate $N_1(C), N_2(C), \dots, N_g(C)$ sequentially using precomputed irreducible-place tables over $\mathbb{F}_{2^d}$ and exit immediately on the first $k$ with $N_k(C) \ne N_k(A_{a,n})$; any curve surviving through $k = g$ builds the full $L_C(T)$ and verifies $L_C(T) == L_{A,a,n}(T)$.
  - Records stage survival counts $s_1, \dots, s_g$, exact hit count, exact Clopper–Pearson 95% upper density bound $p_{\text{upper}} = 1 - 0.05^{1/N}$, and Torelli / hyperelliptic codimension comparison ($2^{-(g-2)(g-3)/2}$ vs $2^{-(g-1)(g-2)/2}$).
- **Excess-genus full exact $L_C(T)$ divisibility census (`g = dim A + 1` and `g = dim A + 2`):**
  - Arms: `(n=11, g=11)`, `(n=11, g=12)`, `(n=13, g=13)`, `(n=13, g=14)` for each sign `a in {0, 1}` (`8` arms).
  - Sample size: **`50,000`** independent uniform random smooth hyperelliptic curves per `(a, n, g)` arm (`400,000` total curves).
  - Full un-pruned $k = 1..g$ Artin–Schreier point counts, full Newton–Girard $L_C(T)$ construction (verifying `100%` integer coefficients), and exact $\mathbb{Z}[T]$ divisibility check $L_{A,a,n}(T) \mid L_C(T)$.

## 5. Panel 3 — Non-Hyperelliptic Smooth Trigonal / $C_{3, m}$ Family Census (`g = 10..12`)

To test beyond the hyperelliptic locus (since every smooth trigonal curve of genus $g \ge 3$ is provably non-hyperelliptic by Castelnuovo–Severi $(2-1)(3-1) = 2 < g$), we sample **`50,000`** independent uniform random smooth non-hyperelliptic curves at each of `g = 10, 11, 12` (`150,000` total curves) with full un-pruned $k = 1..g$ exact cubic-fiber point counting and exact $\mathbb{Z}[T]$ divisibility:
1. **`g = 10` ($C_{3, 11}$):** $y^3 + p(x) y^2 + q(x) y + r(x) = 0$ with $\deg p \le 3$, $\deg q \le 7$, $r$ monic of degree $11$; exact smoothness criterion $\gcd(pq + r, (q')^2 q + (p'q + r')^2) = 1$ in $\mathbb{F}_2[x]$; smooth at $\infty$ with 1 rational place; tested against $A_{0,11}$ and $A_{1,11}$.
2. **`g = 11` (Hirzebruch $\mathbb{F}_3$-trigonal, $C \sim 3 C_0 + 11 F$):** $s_0(x) y^3 + s_1(x) y^2 + s_2(x) y + s_3(x) = 0$ with $s_0$ monic of degree $2$, $\deg s_1 \le 5$, $\deg s_2 \le 8$, $\deg s_3 \le 11$; exact 4-chart smoothness check on $\mathbb{F}_3$; tested against $A_{0,11}$ and $A_{1,11}$.
3. **`g = 12` ($C_{3, 13}$):** $y^3 + p(x) y^2 + q(x) y + r(x) = 0$ with $\deg p \le 4$, $\deg q \le 8$, $r$ monic of degree $13$; exact smoothness criterion $\gcd(pq + r, (q')^2 q + (p'q + r')^2) = 1$; tested against $A_{0,11}, A_{1,11}$ (excess $+2$) and $A_{0,13}, A_{1,13}$ (exact genus).

All cubic fibers $y^3 + b y^2 + c y + d = 0$ over $\mathbb{F}_{2^d}$ ($d \le 12$) are classified exactly via precomputed depressed-cubic lookup tables `cubic_type[d][C]`, and `100%` of sampled curves must produce valid integer Newton–Girard $L$-polynomials.

## 6. Pre-registered Numeric Falsifier (`FALSIFIER-FAITHFUL-RUNG-CARRIER-FOUND`)

The Torelli rarity / closure conclusion for `LEAD-ICB-ecc2k130-jacobian-carrier` is **falsified** (`falsifier_triggered = true`, reopening constructive carrier search toward $n = 131$) if **any** verified smooth curve $C / \mathbb{F}_2$ in Panel 2 or Panel 3 at a faithful prime rung ($n = 11$, $g \in \{10, 11, 12\}$ or $n = 13$, $g \in \{12, 13, 14\}$) satisfies $L_{A,a,n}(T) \mid L_C(T)$ in $\mathbb{Z}[T]$ (and passes independent brute-force $\mathbb{F}_{2^{g+1}}$ point-count confirmation), while all Panel 1 calibration controls pass.

Invalidation conditions:
- Panel 1 exhaustive `hyp7` fails to find exact `1,536` carriers per sign for $A_{a,7}$, or random-sampler `hyp7` finds `< 5` hits for either sign.
- Early-exit equivalence audit reports any false negative (`> 0`).
- Any sampled smooth curve in Panel 2 or Panel 3 produces a non-integer Newton–Girard $L$-polynomial.
- Lean 4 formalization has `< 24` theorems, any `sorry`, or any non-standard axiom.
- Total wall-clock runtime exceeds `40 s`.

## 7. Lean 4 Formalization Scope (`lean/Ecc2kTorelliCarrier.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) formally proving:
1. Exact Koblitz Lucas trace recurrence `L_{k+2} = t_a L_{k+1} - 2 L_k`, sign-parity symmetry, and exact $\mathbb{Z}[T]$ factorization `(1 - t_a T + 2 T^2) * L_{A,a,n}(T) = 1 - L_n T^n + 2^n T^{2n}` for all `a in {0, 1}` and `n in {5, 7, 11, 13}`, exact constant/linear/leading coefficients, explicit splitting of $L_{A,a,7}(T)$ into two degree-6 factors, and the exact $E_1$ genus-$n-1$ place-count obstruction ($N_2(A_{1,n}) = 2 < 4 = N_1(A_{1,n})$).
2. Exact multiplicative orders: $\mathrm{ord}_5(2) = 4$, $\mathrm{ord}_7(2) = 3 < 6$ (unfaithful), $\mathrm{ord}_{11}(2) = 10$, $\mathrm{ord}_{13}(2) = 12$, and $\mathrm{ord}_{131}(2) = 130$ (primitive roots at the faithful rungs and ECC2K-130).
3. Exact Torelli moduli gap $\dim \mathcal{A}_g - \dim \mathcal{M}_g = (g - 2)(g - 3)/2$ (`28` at $g = 10$, `45` at $g = 12$, `66` at $g = 14$, **`8,128`** at $g = 130$), hyperelliptic moduli gap $\dim \mathcal{A}_g - \dim \mathcal{H}_g = (g - 1)(g - 2)/2$ (`36` at $g = 10$, `55` at $g = 12$, `78` at $g = 14$, **`8,256`** at $g = 130$), strict monotonicity, and Castelnuovo–Severi trigonal/hyperelliptic disjointness for $g \ge 10$.
