# Protocol: Prime-Field `E(F_p)` Same-Field Higher-Genus (`g = 2, 3`) Covers & Prym Embeddings — Live Cantor–Mumford Index Calculus vs the `2 - 2/g >= 1 > 1/2` Dimension-Blowup Paradox (`PRIME-SAMEFIELD-HIGHERGENUS-PRYM-CANTOR-20261225`)

- **Study ID:** `PRIME-SAMEFIELD-HIGHERGENUS-PRYM-CANTOR-20261225`
- **Expspec ID:** `EXP-PSHG-001`
- **Branch:** `research/prime-samefield-highergenus-prym-cantor-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only).

## 1. Research Questions

Over extension fields $\mathbb{F}_{q^n}$ ($n \ge 2$), Weil descent (GHS) can map $E(\mathbb{F}_{q^n})$ into a genus-$g$ Jacobian $\operatorname{Jac}(C_g)(\mathbb{F}_q)$ over the *smaller* base field $\mathbb{F}_q$, achieving Gaudry–Thériault–Thomé–Diem (GTTD) index-calculus complexity $\tilde{O}(q^{2 - 2/g})$, which beats $O(q^{n/2})$ Pollard $\rho$ whenever $2 - 2/g < n/2$. We test directly—both empirically via live Cantor–Mumford index calculus and formally in Lean 4—whether **any** same-field ($\mathbb{F}_p$, $n = 1$) higher-genus ($g = 2, 3$) or Prym cover $\pi : C_g \to E$ can transfer a prime-order $E(\mathbb{F}_p)$ DLP into $\operatorname{Jac}(C_g)(\mathbb{F}_p)$ with better-than-$\sqrt{p}$ smoothness or runtime:

- **Q1 (Positive Control — Live $g = 3$ Cantor–Mumford IC Beating $\operatorname{Jac}(C_3)$ Pollard $\rho$):** Does our zero-dependency Rust GTTD double-large-prime Cantor–Mumford index calculus engine (exact odd-degree $g = 3$ Cantor composition/reduction, algebraic cubic splitting, signed-graph cycle extraction, and sparse Wiedemann LA) verify `100.0%` Jacobian group axioms (`4,200/4,200` pairs) and `42/42` exact `[k_rec]D_1 == D_2` solves across `14` prime-order $\operatorname{Jac}(C_3)(\mathbb{F}_p)$ curves (`p` in `5..9b`, `|Jac|` in `15..25b`), scaling strictly below `0.50` in $|\operatorname{Jac}| \sim p^3$ (matching theoretical $4/9 = 0.444$) and overtaking $\operatorname{Jac}(C_3)$ Pollard $\rho$ `[pcc:unverified]`?
- **Q2 (Same-Field $\mathbb{F}_p$ Bielliptic Genus-3 Cover $\pi_2 : C_3 \to E$):** For explicit $\mathbb{F}_p$-rational degree-2 bielliptic covers $\pi_2 : C_3 \to E$ ($\operatorname{Jac}(C_3) \sim E \times \operatorname{Jac}(H_2)$) across `16` prime-order $E(\mathbb{F}_p)$ curves (`10..16b`), does the exact pullback $\pi_2^*$ verify `100.0%` (`4,096/4,096`) homomorphism parity, do pure pullbacks yield `0` non-tautological relations while Prym-randomized pullbacks $\pi_2^*(P) + D_{\text{Prym}}$ obey exact `(|B|/p)^3 / 6` smoothness (`65,536` trials, `|Z| < 2.0`), and does transferred $g = 3$ GTTD IC diverge as $\Omega(p^{4/3})$ vs $O(p^{1/2})$ direct $E(\mathbb{F}_p)$ Pollard $\rho$ (`48/48` + `48/48` + `16/16` verified solves) `[pcc:unverified]`?
- **Q3 (Same-Field $\mathbb{F}_p$ Explicit $(3,3)$-Split Genus-2 Kuhn Cover $\pi_3 : C_2 \to E$):** For explicit $\mathbb{F}_p$-rational degree-3 Kuhn covers $\pi_3 : C_2 \to E$ ($\operatorname{Jac}(C_2) \sim E \times E'$) across `16` prime-order $E(\mathbb{F}_p)$ curves (`10..16b`), does $\pi_3^*$ verify `100.0%` (`4,096/4,096`) homomorphism parity, do randomized pullbacks $\pi_3^*(P) + D_{E'}$ obey exact `(|B|/p)^2 / 2` smoothness (`65,536` trials, `|Z| < 2.0`), and does $g = 2$ GTTD IC scale as $\Omega(p^{1.0})$, losing strictly by $\Omega(p^{+1/2})$ to direct $E(\mathbb{F}_p)$ Pollard $\rho$ across `48/48` verified solves `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):** Can we prove the exact Same-Field Higher-Genus Paradox ($2 - 2/g < g/2 \iff (g-2)^2 > 0$ for all $g \ge 3$, yet $2 - 2/g \ge 1 > 1/2$ for all $g \ge 2$), exact pullback homomorphism/DLP transfer, and the $n = 1$ no-subfield obstruction vs $n \ge 2$ Weil descent in zero-dependency core Lean 4 `v4.34.1` (`>= 55` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Shared Exact Arithmetic Core

All three experimental panels use the same zero-dependency `#![forbid(unsafe_code)]` Rust field, polynomial, elliptic-curve, and Cantor arithmetic engine over $\mathbb{F}_p$ ($p > 3$):
- **Hyperelliptic Curve Model:** Odd-degree monic squarefree $C_g : y^2 = f(x)$ ($\deg f = 2g + 1$, $g \in \{2, 3\}$) with unique reduced Mumford divisors $(u, v)$ ($\deg u \le g$, $u$ monic, $\deg v < \deg u$, $u \mid (v^2 - f)$).
- **Exact Cantor Composition & Reduction:** Full extended-Euclidean composition ($d_1 = \gcd(u_1, u_2)$, $d = \gcd(d_1, v_1 + v_2)$) followed by iterative reduction $u' = \operatorname{monic}((f - v^2)/u)$, $v' = -v \bmod u'$ until $\deg u \le g$, asserting the Mumford divisibility invariant in unit tests.
- **Exact GTTD Double-Large-Prime (2LP) Index Calculus + Sparse Wiedemann LA:**
  - Factor base $\mathcal{B}$ of $m$ conjugate-pair abscissas (size $m \approx c \cdot p^{1 - 1/g}$).
  - Algebraic splitting test (`u` splits completely over $\mathbb{F}_p$: Legendre discriminant for $g = 2$, $x^p \equiv x \pmod u$ + Cantor–Zassenhaus root extraction for $g = 3$).
  - Exact signed-graph large-prime resolver modulo prime order $\ell$ (handling Full, 1LP, and 2LP relations with exact $\pm 1$ path elimination and $\pm 2^{-1} \bmod \ell$ odd-holonomy resolution, capping merged row weight to preserve sparsity).
  - Sparse Wiedemann linear algebra (Krylov sequence $u^T T^k y$, Berlekamp–Massey minimal polynomial over $\mathbb{F}_\ell$, exact kernel extraction) recovering $k_{\text{rec}}$ with mandatory `[k_rec]D_1 == D_2` (or `[k_rec]G == Q`) check.
- **Cost Accounting:** Every solver counts exact `cantor_ops` (or `ec_ops`), `fmul` (field multiplications + squarings), `finv` (field inversions), `ops30 = fmul + 30 * finv`, and wall time (`ms`).

## 3. Panel 1 — Positive Control: Live $g = 3$ $\operatorname{Jac}(C_3)(\mathbb{F}_p)$ IC vs Pollard $\rho$ (`14` Curves, `5..9b`)

- **Corpus (`14` Primes from `SEEDS.json`):** `p in [31, 41, 47, 59, 67, 79, 97, 113, 131, 151, 179, 211, 251, 307]`, so $|\operatorname{Jac}(C_3)(\mathbb{F}_p)| \sim p^3$ spans `15..25b`.
- **Curve Selection:** Deterministically sample irreducible degree-7 monic $f_7(x) \in \mathbb{F}_p[x]$; compute exact $\#\operatorname{Jac}(C_3)(\mathbb{F}_p) = L(1)$ via exact $\#C_3(\mathbb{F}_p)$, $\#C_3(\mathbb{F}_{p^2})$, and BSGS for $c_3 \in [-20 p^{3/2}, 20 p^{3/2}]$; require $L(1) = \ell$ strictly prime (verified by deterministic Miller–Rabin and $[L(1)] D = \mathcal{O}$ on `8` random divisors).
- **Group Axiom Audit:** Verify `300` random divisor triples per curve (`4,200` total) for identity, inverse, commutativity, associativity, scalar multiplication, and $u \mid (v^2 - f)$.
- **Matched DLP Benchmark:** `3` independent scalar-blind targets per curve (`42` total solves) solved by BOTH:
  1. `jac3_gttd_ic`: GTTD 2LP Cantor–Mumford IC ($m = \lceil 0.90 \, p^{2/3} \rceil$, sparse Wiedemann LA mod $\ell$),
  2. `jac3_pollard_rho_w16`: Teske $W = 16$-adding Brent Pollard $\rho$ directly on $\operatorname{Jac}(C_3)(\mathbb{F}_p)$.
- **Primary Analysis:** OLS log-log scaling exponents in $|\operatorname{Jac}|$ (and in $p$) with `95%` CIs on `cantor_ops` and `ops30`, testing $\hat{\alpha}_{\text{IC}}(\operatorname{Jac}) < 0.50$ vs $\hat{\alpha}_\rho(\operatorname{Jac}) \approx 0.50$.

## 4. Panel 2 — Same-Field $\mathbb{F}_p$ Bielliptic Genus-3 Cover $\pi_2 : C_3 \to E$ (`16` Curves, `10..16b`)

- **Corpus:** `16` prime-order short-Weierstrass elliptic curves $E : Y^2 = X^3 + A X + B$ over $\mathbb{F}_p$ across bit-lengths `[10, 10, 11, 11, 12, 12, 13, 13, 14, 14, 15, 15, 15, 16, 16, 16]`, with $N = \#E(\mathbb{F}_p)$ strictly prime.
- **Explicit Bielliptic Cover:** Pick $d \in \mathbb{F}_p^*$ with $4d(4d + A)^2 \ne B^2$ and set:
  $$C_3 : y^2 = f_7(x) = x\Big(x^6 + (A + 3d) x^4 + B x^3 + d(A + 3d) x^2 + d^3\Big).$$
  The involution $\sigma(x, y) = (d/x, d^2 y / x^4)$ defines the degree-2 cover $\pi_2(x, y) = (x + d/x, y/x^2) : C_3 \to E$ with Prym quotient $H_2 : Z^2 = (X^3 + A X + B)(X^2 - 4d)$ ($\operatorname{Jac}(C_3) \sim E \times \operatorname{Jac}(H_2)$ over $\mathbb{F}_p$) and exact Mumford pullback:
  $$\pi_2^*(X_0, Y_0) = \big(x^3 - X_0 x^2 + d x,\; Y_0 x^2\big), \qquad \pi_2^*(\mathcal{O}_E) = (1, 0).$$
- **Measurements:**
  1. **Homomorphism Audit:** `256` random pairs per curve (`4,096` total) verifying $\pi_2^*(P_1 + P_2) == \pi_2^*(P_1) + \pi_2^*(P_2)$ in live $g = 3$ Cantor arithmetic.
  2. **Smoothness Audit (`65,536` trials = `4,096` per curve per regime):** Compare (a) generic $\operatorname{Jac}(C_3)(\mathbb{F}_p)$, (b) pure $\pi_2^*(P)$, and (c) Prym-randomized $\pi_2^*(P) + D_{\text{Prym}}$ (where $D_{\text{Prym}} = D - \sigma^*(D) \in \ker \pi_{2*}$) on full-$\mathbb{F}_p$ 3-linear splitting and `50%`-factor-base (`B_abs = floor(p/4)`) 3-linear splitting; compute binomial Z-scores vs exact finite-field expectations and count non-tautological relations in pure $\pi_2^*(E)$.
  3. **End-to-End Cost Comparison:** Across all `16` curves, run:
     - Direct $W = 16$ Pollard $\rho$ on $E(\mathbb{F}_p)$ (`3` targets/curve = `48` verified solves),
     - Pullback-subgroup $W = 16$ Pollard $\rho$ on $\pi_2^*(E(\mathbb{F}_p)) \subset \operatorname{Jac}(C_3)(\mathbb{F}_p)$ (`3` targets/curve = `48` verified solves),
     - Live transferred GTTD $g = 3$ Cantor–Mumford IC on $\operatorname{Jac}(C_3)(\mathbb{F}_p)$ (mod $N$, using $\pi_2^*(G), \pi_2^*(Q), D_{\text{Prym}}$; `1` target/curve = `16` verified `[k_rec]G == Q` solves), verifying $\Omega(p^{4/3})$ scaling and $\Omega(p^{+5/6})$ divergence against direct $E(\mathbb{F}_p)$ Pollard $\rho$.

## 5. Panel 3 — Same-Field $\mathbb{F}_p$ Explicit $(3,3)$-Split Genus-2 Kuhn Cover $\pi_3 : C_2 \to E$ (`16` Curves, `10..16b`)

- **Corpus:** `16` primes across bit-lengths `[10, 10, 11, 11, 12, 12, 13, 13, 14, 14, 15, 15, 15, 16, 16, 16]`. For each prime, deterministically sample Kuhn parameters $(\alpha, \beta, \gamma) \in \mathbb{F}_p^3$ defining $P(x) = x^3 + \alpha x^2$, $Q(x) = x^2 + \beta x + \gamma$, $S(x) = x^3 + 2\beta x^2 + (3\gamma + \alpha\beta)x + 2\alpha\gamma$, branch cubic $h(X) = \operatorname{charpoly}(P/Q \bmod S)$ giving $E : Y^2 = h(X)$, and exact odd-degree quintic $C_2 : y^2 = f_5(x) = Q(x) \cdot (Q(x)^3 h(P(x)/Q(x)) / S(x)^2)$ ($\operatorname{Jac}(C_2) \sim E \times E'$ over $\mathbb{F}_p$, $N_E = \#E(\mathbb{F}_p)$ strictly prime, $N_E \nmid N_{E'}$ where $N_{E'} = p + 1 + \#C_2(\mathbb{F}_p) - N_E$).
- **Exact Pullback Map:** For $P = (X_0, Y_0) \in E(\mathbb{F}_p)$,
  $$\pi_3^*(X_0, Y_0) = \operatorname{reduce}\!\big(P(x) - X_0 Q(x),\; Y_0 Q(x)^2 S(x)^{-1} \bmod (P - X_0 Q)\big) + (Q(x), 0) \in \operatorname{Jac}(C_2)(\mathbb{F}_p).$$
- **Measurements:**
  1. **Homomorphism Audit:** `256` random pairs per curve (`4,096` total) verifying $\pi_3^*(P_1 + P_2) == \pi_3^*(P_1) + \pi_3^*(P_2)$ in live $g = 2$ Cantor arithmetic, plus $[N_E N_{E'}] D = \mathcal{O}$ verification.
  2. **Smoothness Audit (`65,536` trials = `4,096` per curve per regime):** Compare generic $\operatorname{Jac}(C_2)$ and randomized $\pi_3^*(P) + D_{E'}$ ($D_{E'} = [N_E] D_{\text{rand}} \in E'(\mathbb{F}_p)$) on 2-linear splitting over $\mathbb{F}_p$ (`~1/2`) and `50%` factor base (`~(|B|/p)^2 / 2`, `|Z| < 2.0`).
  3. **End-to-End Cost Comparison (`48/48` verified solves for every solver):** Direct $W = 16$ $E(\mathbb{F}_p)$ Pollard $\rho$, $\pi_3^*(E)$ Pollard $\rho$, and live GTTD $g = 2$ Cantor–Mumford IC (mod $N_E$, $m = \lceil \sqrt{p} \rceil$, sparse Wiedemann LA), verifying $\Omega(p^{1.0})$ scaling and strict $\Omega(p^{+1/2})$ loss against direct $E(\mathbb{F}_p)$ Pollard $\rho$.

## 6. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`>= 55` Theorems, `0 sorry`)

- File: `lean/SameFieldHigherGenusPrym.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `0 sorry`, standard axioms only).
- Formalizes and proves constructively:
  1. **Exact Same-Field Higher-Genus Paradox (`g >= 2`):** Cleared-denominator exact arithmetic for $e_{\text{IC}}(g) = 2 - 2/g$, $e_\rho(\operatorname{Jac}, g) = g/2$, and $e_\rho(E) = 1/2$: proves $e_{\text{IC}}(g) < e_\rho(\operatorname{Jac}, g) \iff (g - 2)^2 > 0$ (strict for all $g \ge 3$), yet $e_{\text{IC}}(g) \ge 1 > 1/2 = e_\rho(E)$ for every $g \ge 2$ (strictly increasing in $g$, bounded in $[1, 2)$, gap $\ge 1/2$ at $g = 2$ and $5/6$ at $g = 3$).
  2. **GTTD Relation-vs-LA Balance & Smoothness Dimension Blowup:** Exact balance $m^{g} = p^{g-1} \implies m^2 = p^{2 - 2/g}$, explicit $g = 2$ ($m = p^{1/2}$, cost $p^1$) and $g = 3$ ($m = p^{2/3}$, cost $p^{4/3}$) instances, and strict dominance over plain no-LP Gaudry ($2g/(g+1)$).
  3. **Exact Pullback Homomorphism & Prym Kernel Projection:** Group homomorphism preservation, injectivity on odd prime-order $E(\mathbb{F}_p)$ when $\gcd(\deg \pi, N) = 1$, exact DLP transfer equivalence, and pushforward cancellation of Prym randomization modulo $N$.
  4. **Same-Field Prime-Degree (`n = 1`) No-Subfield Obstruction vs Extension-Field (`n >= 2`) Weil Descent:** Exact inequality $4(g - 1) < g n$ characterizing when Weil descent over $\mathbb{F}_{q^n}/\mathbb{F}_q$ beats Pollard $\rho$, constructive positive witnesses ($n = 4, g = 3$; $n = 5, g = 4$), and impossibility proof for prime fields $n = 1$ across all $g \ge 2$.

## 7. Invalidating & Censoring Conditions
- Any Jacobian group-axiom failure, any pullback homomorphism mismatch, or any DLP verification failure (`[k_rec]D_1 != D_2` or `[k_rec]G != Q`) invalidates the corresponding panel.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 4.
- Any step exceeding its timeout is recorded censored and never silently dropped.
