# Protocol: Coppersmith's Method & Howgrave-Graham Small-Roots `LLL` Wall on Prime-Order `E(F_p)` (`PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-SMALL-ROOTS-LLL-EC-WALL-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-SMALL-ROOTS-LLL-EC-WALL-20261225`
- **Expspec ID:** `EXP-PCOP-001`
- **Branch:** `research/prime-coppersmith-howgrave-graham-small-roots-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, slope, AUC, MI, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency Core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only), synthetic RSA moduli and synthetic prime-order `E(F_p)` curves only.

## 1. Research Questions

Coppersmith's Method / Howgrave-Graham's Small-Roots Theorem uses `LLL` lattice reduction on shift polynomials $\{M^{m-i} x^j f(x)^i\}$ to find all small roots $|x_0| < M^{1/d - \varepsilon}$ of a monic degree-$d$ modular polynomial $f(x) \equiv 0 \pmod M$ in polynomial time — famously breaking stereotyped $e = 3$ RSA, factoring RSA with $50\%+$ known factor bits, and recovering small roots of bivariate modular equations. We test methodically and prove formally why neither univariate Coppersmith nor bivariate Coppersmith applied to Semaev's 3rd summation polynomial $S_3(x_1, x_2, x_Q) \equiv 0 \pmod p$ yields any sub-$\rho$ ($< O(\sqrt{N})$) shortcut on cold prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Control A — Live Univariate Coppersmith Breaking `e = 3` Stereotyped RSA):** Does our zero-dependency Rust `BigInt` + `LLL` + Howgrave-Graham shift-polynomial solver recover exact low-bit message suffixes $|x_0| < M^{1/3 - 0.08}$ on `24/24` (`100.0%`) synthetic `36..54b` RSA moduli with `24/24` exact Howgrave-Graham norm satisfaction $\|h(xX)\|_2 < M^m / \sqrt{w}$ and polynomial-time scaling (`OLS` in $\log_2 M$ strictly `<< 0.50`, exponentially faster than brute force) `[pcc:unverified]`?
- **Q2 (Positive Control B — Live Partial-Factor RSA & Bivariate Small-Root Recovery):** Does the same zero-dependency Howgrave-Graham `LLL` engine factor `24/24` (`100.0%`) `36..54b` RSA moduli given high bits of $p = p_0 + x_0$ ($|x_0| < M^{1/4 - 0.05}$, `OLS << 0.50`) and recover `24/24` (`100.0%`) planted small-root bivariate congruences $a x + b y + c \equiv 0 \pmod p$ ($|x_0|, |y_0| < p^{1/3}$) `[pcc:unverified]`?
- **Q3 (Panel 3A — Exact Prime-Field `E(F_p)` Univariate Degree Wall & Bivariate `S_3` Threshold-vs-Smoothness Contradiction):**
  1. On `16` small prime-order curves ($p \in [101, 509]$, $N < p$), does exact Lagrange interpolation of $P_{\text{DLP}}(k) \equiv x([k]G) - x(Q) \pmod p$ exhibit degree $d \approx N - 2$, collapsing Coppersmith's root bound $N^{1/d} < 2$ (`0/16` curves yield any nontrivial recoverable root) `[pcc:unverified]`?
  2. On `28` cold prime-order curves (`12..18b`), do live bivariate Howgrave-Graham shift lattices for $S_3(x_1, x_2; x_Q) \equiv 0 \pmod p$ violate the Howgrave-Graham norm bound on `28/28` curves at $B = \lceil p^{1/3} \rceil$ (`0/28` valid short vectors), while at the optimistic threshold $B = \lceil p^{1/4} \rceil$ ($X \cdot Y = p^{1/2}$), exact smoothness density matches $B^2 / (2p) \sim p^{-1/2}$ (`obs/exp ~ 1.0`) and total relation-harvesting work $W_{\text{rel}} = |S| / p_{\text{split}} \sim p / B \ge p^{3/4}$ scales at `OLS >= 0.75 >> 0.50` `[pcc:unverified]`?
- **Q4 (Panel 3B & Panel 4 — Cold Residual Independence & E2E Head-to-Head vs `W = 16` Negation Pollard $\rho$):** Across `28` cold prime-order curves (`12..18b`, `28,000` cold targets $Q = [k]G$), do small-coordinate relations match uniform chance, do LLL-reduced $S_3$ short-vector norms exhibit zero scalar leakage (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`), and does `W = 16` negation Pollard $\rho$ (`112/112` exact solves, `OLS ~ 0.50`, `O(1)` RAM) strictly beat cold `S_3` bivariate Coppersmith on `28/28` cold curves `[pcc:unverified]`?
- **Q5 (Panel 5 — Core Lean 4 Formalization):** Can we formally prove the constructive Howgrave-Graham lemma (with discrete Cauchy–Schwarz), the univariate Coppersmith high-degree collapse theorem, the exact bivariate `S_3` Coppersmith-vs-smoothness contradiction ($W^4 \ge p^3$ and Jochemsz–May $W^6 \ge p^5$), and concrete `secp256k1` (`W >= 2^{192}`, `+64` bits worse than `2^{128}` Pollard $\rho$) certification in zero-dependency Core Lean 4 (`v4.34.1`, `>= 150` public theorems, `0 sorry`, `[propext, Quot.sound]` only) `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Live Univariate Coppersmith (`e = 3` Stereotyped RSA)

- **Corpus (`24` RSA moduli, `36..54b`):** Deterministically generated from `SEEDS.json` (`panel1_rsa_e3_gen`) across bit-lengths `[36, 36, 38, 38, 40, 40, 42, 42, 44, 44, 44, 46, 46, 46, 48, 48, 48, 50, 50, 50, 52, 52, 54, 54]`.
- **Instance construction:** Balanced primes $p, q$ with $M = p q$ of exact bit-length $b$ and $\gcd(3, \varphi(M)) = 1$; random prefix $m_0 \in [M/4, 3M/4]$; secret low-bit suffix $x_0 \in [1, X]$ where $X = \lfloor M^{1/3 - 0.08} \rfloor$; ciphertext $c = (m_0 + x_0)^3 \bmod M$.
- **Solver (`coppersmith_univariate_e3`):**
  - Monic cubic $f(x) = (m_0 + x)^3 - c \bmod M$ ($d = 3$).
  - Howgrave-Graham shift lattice with $m = 3, t = 3$ ($w = d m + t = 12$): $g_{i,j}(x) = M^{m-i} x^j f(x)^i$ ($0 \le i < 3, 0 \le j < 3$) and $h_j(x) = x^j f(x)^3$ ($0 \le j < 3$), scaled by $x \mapsto x X$.
  - Exact `BigInt` basis with `f64` Gram–Schmidt `LLL` reduction ($\delta = 0.99$, exact `BigInt` row updates).
  - Verify exact `BigInt` Howgrave-Graham norm inequality $w \|h(xX)\|_2^2 < M^{2m}$.
  - Unscale $h(x) \in \mathbb{Z}[x]$ and extract all integer roots in $[0, X]$ via deterministic Rolle derivative-bracketed bisection over `BigInt` (`O(deg^2 log X)`).
  - Verify exact recovery $x_{\text{rec}} = x_0$ and $(m_0 + x_{\text{rec}})^3 \equiv c \pmod M$.
  - Record exact `lll_ops`, `wall_ms`, norm ratio $\|h(xX)\|_2 / (M^m / \sqrt{w})$, and compare against brute-force baseline $x_0$ evaluations.

## 3. Panel 2: Positive Control B — Partial-Factor RSA & Bivariate Small-Root Congruences

### 3.1 Partial-Factor RSA (`24` moduli, `36..54b`)
- Balanced RSA moduli $M = p q$ ($p > q$, so $p > \sqrt{M}$ and $\beta \ge 0.5$) from `SEEDS.json` (`panel2_rsa_factor_gen`).
- Known high bits $p_0 = p - x_0$ with unknown $|x_0| < X = \lfloor M^{1/4 - 0.05} \rfloor = \lfloor M^{0.20} \rfloor$.
- Monic linear polynomial $f(x) = x + p_0 \equiv 0 \pmod p$ with Howgrave-Graham shift lattice $m = 5, t = 5$ ($w = 10$): $g_i(x) = M^{m-i} f(x)^i$ ($0 \le i < 5$) and $h_j(x) = x^j f(x)^5$ ($0 \le j < 5$).
- Verify exact Howgrave-Graham norm condition $w \|h(xX)\|_2^2 < p^{2m}$, extract integer root $x_{\text{rec}}$ over $\mathbb{Z}$ via Rolle bisection, recover $p_{\text{rec}} = p_0 + x_{\text{rec}}$ and $q_{\text{rec}} = M / p_{\text{rec}}$, and verify $p_{\text{rec}} \cdot q_{\text{rec}} = M$ (`24/24`).

### 3.2 Bivariate Small-Root Modular Congruences (`24` primes, `36..54b`)
- Primes $p$ across `36..54b` from `SEEDS.json` (`panel2_biv_gen`), random coefficients $a, b \in \mathbb{F}_p^*$, planted small roots $x_0, y_0 \in [1, X]$ with $X = Y = \lfloor p^{1/3} \rfloor$, and $c = -(a x_0 + b y_0) \bmod p$.
- Normalize $f(x, y) = x + u y + v \equiv 0 \pmod p$ ($u = a^{-1} b$, $v = a^{-1} c \bmod p$) and build the 3D Howgrave-Graham lattice $\{(p, 0, 0), (0, 0, p Y), (v, X, u Y)\}$.
- `LLL`-reduce over `BigInt`; verify BOTH shortest basis vectors $b_1, b_2$ satisfy exact Howgrave-Graham norm $3 \|b_i\|_2^2 < p^2$, solve the resulting $2 \times 2$ integer system $h_1(x, y) = h_2(x, y) = 0$ over $\mathbb{Z}$, and verify $(x_{\text{rec}}, y_{\text{rec}}) = (x_0, y_0)$ (`24/24`).

## 4. Panel 3A: Prime-Field `E(F_p)` Univariate Degree Wall & Bivariate `S_3` Contradiction

### 4.1 Univariate `P_{DLP}` Interpolation Degree Wall (`16` Small Curves, `p in [101, 509]`)
- Deterministically sample `16` distinct prime-order curves $E(\mathbb{F}_p)$ with $p \in [101, 509]$ and strictly prime order $N = \#E(\mathbb{F}_p) < p$ (`SEEDS.json`: `panel3a_small_curves`).
- For each curve and cold target $Q = [k_{\text{secret}}]G$, compute the exact Lagrange interpolation polynomial $P_Q(X) \in \mathbb{F}_p[X]$ satisfying $P_Q(k) \equiv x([k]G) - x(Q) \pmod p$ for all $k \in \{1, \dots, N-1\}$.
- Verify `100%` evaluation parity across all $N - 1$ points, record exact degree $d = \deg(P_Q)$, ratio $d / (N - 1)$, and Coppersmith root bounds $N^{1/d}$ and $p^{1/d}$ (expected `< 2` on `16/16` curves — zero nontrivial roots).

### 4.2 Bivariate Semaev `S_3(x_1, x_2, x_Q) == 0 mod p` Coppersmith-vs-Smoothness Wall (`28` Cold Curves, `12..18b`)
- Deterministically sample `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` per bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$, $j \notin \{0, 1728\}$, non-anomalous $N \ne p$, `SEEDS.json`: `panel3_cold_curves`).
- For each curve, form the exact monic bivariate Semaev polynomial $S_3(x_1, x_2; x_Q) \equiv 0 \pmod p$ (9 monomials $\{x_1^a x_2^b : 0 \le a, b \le 2\}$, cross-checked algebraically on random point triples $P_1 + P_2 = Q$).
- Build LIVE `9 x 9` ($m = 1$) and `16 x 16` ($m = 1, t = 1$) bivariate Howgrave-Graham shift lattices at BOTH $B_3 = \lceil p^{1/3} \rceil$ and $B_4 = \lceil p^{1/4} \rceil$, run exact `BigInt` `LLL`, and measure the exact norm ratio $\|b_1\|_2 / (p / \sqrt{w})$ (verifying `0/28` satisfy Howgrave-Graham at $B_3$ and $B_4$).
- At $B_4 = \lceil p^{1/4} \rceil$ (and $B_3 = \lceil p^{1/3} \rceil$), compute BOTH:
  1. Exact curve-wide split density $p_{\text{exact}}(B) = |\{x(P_1 \pm P_2) : x(P_1), x(P_2) \le B\}| / ((N-1)/2)$ vs theoretical $B^2 / (2p)$,
  2. Empirical split counts across `1,000` cold targets per curve (`28,000` total), verifying `obs / exp ~ 1.0`,
  3. Optimistic relation-harvesting work $W_{\text{rel}}(B_4) = |S_{B_4}| / p_{\text{exact}}(B_4) \approx p / B_4 \approx p^{3/4}$ and its OLS log-log slope vs $p$ (expected `>= 0.75 >> 0.50`).

## 5. Panel 3B & Panel 4: Residual Independence & Head-to-Head vs `W = 16` Negation Pollard $\rho$

- **Panel 3B (`28` cold curves, `12..18b`, `28,000` cold targets + `5,600` live `S_3` LLL reductions):**
  - Across `1,000` cold targets $Q = [k]G$ per curve (`28,000` total): verify small-coordinate $x(Q) < p^{1/3}$ rate matches uniform $p^{-2/3}$ (`0/28` significant curves, `max |Z| < 3.5`).
  - Across `200` cold targets per curve (`5,600` total): run live `9 x 9` `LLL` on $S_3(x_1, x_2; x_Q)$ at $B = \lceil p^{1/3} \rceil$, record normalized short-vector norm $r(Q) = \|b_1(Q)\|_2 / (p / 3)$, and test scalar leakage against $k$ via exact Mann–Whitney ROC `AUC` for `MSB(k)`, Miller–Madow bias-corrected `4 x 4` quantile `MI_bc`, and Pearson/Fisher $Z$-score (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`).
- **Panel 4 (Head-to-Head Benchmarks):**
  - Run `W = 16` negation-aware Teske Pollard $\rho$ (`4` deterministic targets/curve = `112` cold solves across `28` curves `12..18b`, `O(1)` RAM `< 2 KiB`, `112/112` exact `[k_rec]G == Q` verification, OLS `ops30` slope `~ 0.50`).
  - Compare directly against Panel 1 (`e = 3` RSA Coppersmith), Panel 2 (partial-factor RSA & bivariate linear Coppersmith), and Panel 3A (`S_3` bivariate Coppersmith at $B = p^{1/3}$ and $B = p^{1/4}$), verifying `W = 16` Pollard $\rho$ dominates cold `S_3` Coppersmith on `28/28` curves.

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- File: `lean/CoppersmithHowgraveGrahamEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 150` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`).
- Certifies: (1) discrete Cauchy–Schwarz & constructive Howgrave-Graham univariate + bivariate zero-over-$\mathbb{Z}$ lemmas, (2) shift-polynomial divisibility & LLL determinant bounds, (3) univariate Coppersmith high-degree collapse ($d \ge \log_2 N \implies X < 2$), (4) exact bivariate `S_3` Coppersmith-vs-smoothness contradiction ($B^4 \le p \land W B \ge p \implies W^4 \ge p^3$; Jochemsz–May $B^6 \le p \implies W^6 \ge p^5$; dichotomy theorem for all $B \in \mathbb{N}$), and (5) concrete `secp256k1` (`W >= 2^{192}`, `+64` bits worse than `2^{128}` Pollard $\rho$) plus `P-256`/`P-384`/`P-521`/`Ed25519` certifications.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 or Panel 2 positive control failing `24/24` exact root/factor recovery or exact `BigInt` Howgrave-Graham norm verification invalidates the engine.
- Any Lagrange interpolation parity error or algebraic $S_3(x_1, x_2, x_Q) \ne 0$ discrepancy on valid point triples invalidates Panel 3A.
- Any Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 5.
- Any step exceeding its timeout is recorded censored and never silently dropped.
