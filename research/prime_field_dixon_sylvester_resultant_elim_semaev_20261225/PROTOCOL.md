# Protocol: Prime-Field `E(F_p)` Sylvester, Bézout, and Dixon Multivariate Resultant Elimination on Semaev Summation Polynomials (`PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225`)

- **Study ID:** `PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225`
- **Expspec ID:** `EXP-PDIX-001`
- **Branch:** `research/prime-dixon-sylvester-resultant-semaev-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, count, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

Index-calculus attacks on elliptic curves over extension fields $\mathbb{F}_{p^n}$ eliminate auxiliary variables from Semaev summation polynomials $S_m(x_1, \dots, x_m) = 0$ restricted to a $d$-dimensional $\mathbb{F}_p$-linear subspace $V \subset \mathbb{F}_{p^n}$ cut out by $n - d$ degree-$1$ linear equations. We methodically test whether exact **Sylvester, Bézout, and Dixon multivariate resultant elimination** of auxiliary variables from Semaev summation polynomials $S_3, S_4, \dots, S_m$ against prime-field factor-base defining polynomials $\Phi_B(x) = \prod_{b \in \mathcal{F}_B}(x - b) \in \mathbb{F}_p[x]$ yields any sub-rho ($< O(\sqrt{N})$) relation-finding or ECDLP algorithm over prime fields $E(\mathbb{F}_p)$:

- **Q1 (Positive Control A — Exact Sylvester & Bézout Elimination):** Do our zero-dependency `#![forbid(unsafe_code)]` Rust Sylvester and Bézout resultant engines over $\mathbb{F}_p[x, y]$ recover `48/48` (`100.0%`) exact common roots on low-degree `(2,2)`, `(3,3)`, `(4,4)` bivariate systems across `16` primes (`12..18b`) with `100%` Sylvester–Bézout polynomial agreement up to scalar and polynomial-time scaling ($\alpha \approx 0.00 \ll 0.50$), plus `100%` exact $x$-coordinate recovery on small-scalar `[2]P = Q` and `[3]P = Q` Semaev $S_3$ systems across `24` curves `[pcc:unverified]`?
- **Q2 (Positive Control B — Exact Dixon Resultant & Semaev $S_4$ Construction):** Does our exact 2-variable Dixon resultant $\det(\Delta(x, y; \alpha, \beta))$ recover `24/24` (`100.0%`) planted parameter roots on low-degree 3-polynomial bivariate systems in $O(1)$ ($\alpha \approx 0.00 \ll 0.50$), and does exact `4x4` Sylvester elimination $S_4(x_1, x_2, x_3, x_4) = \operatorname{Res}_t(S_3(x_1, x_2, t), S_3(x_3, x_4, t))$ vanish on `1,600/1,600` (`100.0%`) true 4-tuples $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$ across `16` prime-order curves (`12..18b`) `[pcc:unverified]`?
- **Q3 (Prime-Field Defining-Polynomial Degree Wall & Smoothness / Work Scaling):**
  - **(3A)** Across `16` small prime-order curves ($p \in [101, 509]$, $B \in [\lceil p^{1/3} \rceil, \lceil p^{1/2} \rceil]$), does prime-field factor-base defining-polynomial minimality ($\deg \Phi_B = B$, full Vandermonde rank) enforce exact Sylvester dimension `2 + B`, exact Bézout dimension `B`, exact $S_3$ eliminant degree `2*B` (`0` degree drops), exact $S_4$ two-step eliminant degree `4*B^2`, and universal `m >= 2` resultant degree $\ge 2^{m-2} B^{m-1} = 2^{m-2} N^{(m-1)/m} \ge 2 N^{2/3} \gg N^{1/2}$ for all $m \ge 3$ `[pcc:unverified]`?
  - **(3B)** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`), do exact $S_3$ ($B = \lceil p^{1/3} \rceil$) and $S_4$ ($B = \lceil p^{1/4} \rceil$) relation yields match random-oracle Poisson expectations (`obs/exp ~ 1.00`, `0/28` anomalous smoothness or degree collapse), with resultant-elimination work scaling as $\Omega(N^{2/3})$ to $\Omega(N)$ ($\alpha \gg 0.50$) `[pcc:unverified]`?
- **Q4 (End-to-End Head-to-Head Benchmark):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`), does cycle-free $W = 16$ negation Pollard $\rho$ (`112/112` exact cold solves, $\alpha \approx 0.50$, $O(1)$ RAM) strictly beat Sylvester/Bézout/Dixon Semaev $S_3$ and $S_4$ relation engines ($\alpha \ge 0.67\text{--}1.00+$) on `28/28` cold curves and by orders of magnitude at `18b` `[pcc:unverified]`?
- **Q5 (Constructive Lean 4 Formalization):** Can we formally prove `>= 140` constructive theorems in zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`) certifying Sylvester/Bézout/Dixon dimensions, Bézout degree product bounds, Semaev recurrence $\deg_i(S_m) = 2^{m-2}$, prime-field factor-base defining-polynomial minimality $\deg(\Phi_B) \ge B$, the universal $m \ge 2$ resultant wall $2^{m-2} B^{m-1}$ and $B^{k-1}$ full-ECDLP cancellation ($\Omega(N)$), and concrete `secp256k1` degree lower bounds ($m = 3 \ge 2^{171.6}$, $m = 4 \ge 2^{194}$, $m = 5 \ge 2^{207.8}$) `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Exact Sylvester & Bézout Resultant Elimination

### 2.1 Exact Arithmetic & Resultant Engines
- Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/`):
  - Univariate $\mathbb{F}_p[x]$ arithmetic (`add`, `sub`, `mul`, `divrem`, `gcd`, `powmod`, Cantor–Zassenhaus root extraction via $\gcd(f, x^p - x)$, Lagrange/Newton interpolation).
  - Bivariate $\mathbb{F}_p[x, y]$ representation and exact evaluation at $x = a \in \mathbb{F}_p$.
  - **Sylvester Resultant** $\operatorname{Res}_y(f, g) \in \mathbb{F}_p[x]$: exact $(m + n) \times (m + n)$ determinant over $\mathbb{F}_p$ evaluated at $D_{\max} + 1$ points ($D_{\max} = n \deg_x f + m \deg_x g$) and interpolated.
  - **Bézout Resultant** $\operatorname{Bez}_y(f, g) \in \mathbb{F}_p[x]$: exact $N \times N$ ($N = \max(m, n)$) Cayley–Bézout quotient determinant of $(f(x, y) g(x, u) - f(x, u) g(x, y)) / (y - u)$ evaluated at $D_{\max} + 1$ points and interpolated.

### 2.2 Panel 1A — `48` Random Bivariate Systems (`12..18b`)
- Corpus: `16` deterministic primes across bit-lengths `{12, 14, 16, 18}` (`4` primes each).
- For each prime, `3` random bivariate polynomial systems $f(x, y) = g(x, y) = 0$ of bidegrees `(2, 2)`, `(3, 3)`, and `(4, 4)` with a planted common root $(x^*, y^*) \in \mathbb{F}_p^2$ (`48` systems total).
- Verify: `48/48` exact Sylvester == Bézout agreement up to nonzero scalar, `48/48` exact recovery of $(x^*, y^*)$ via $\gcd(\operatorname{Res}_y(f, g), x^p - x)$ + fiber $\gcd(f(x_r, y), g(x_r, y))$, `100%` of returned roots satisfy $f = g = 0$, and OLS slope of $\log_2(\text{field ops})$ vs $\log_2(p)$ is $\approx 0.00 \ll 0.50$ `[pcc:unverified]`.

### 2.3 Panel 1B — Small-Scalar Semaev $S_3$ Sylvester Elimination (`24` Curves)
- Corpus: `24` strictly prime-order curves $E(\mathbb{F}_p)$ across `{12, 14, 16, 18}` bits (`6` curves each).
- Exact short-Weierstrass summation polynomial $S_3(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2((x_1 + x_2)(x_1 x_2 + A) + 2B) x_3 + ((x_1 x_2 - A)^2 - 4B(x_1 + x_2))$.
- For each curve, test:
  1. `[2]P = Q`: extract roots of $S_3(x, x, x_Q) = 0$ (degree `4`) and verify exact recovery of $x(P)$.
  2. `[3]P = Q`: eliminate intermediate $t = x([2]P)$ via exact `3x3` Sylvester resultant $\operatorname{Res}_t(S_3(x, x, t), S_3(x, t, x_Q)) \in \mathbb{F}_p[x]$ (degree `9`) + $\gcd(\cdot, x^p - x)$ and verify exact recovery of $x(P)$.
- Verify `24/24` (`100.0%`) exact `[2]P = Q` and `24/24` (`100.0%`) exact `[3]P = Q` recoveries (`48/48` total) `[pcc:unverified]`.

## 3. Panel 2: Positive Control B — Exact Dixon Resultant & Semaev $S_4$ Construction

### 3.1 Panel 2A — Exact 2-Variable Dixon Resultant (`24` Systems)
- Implement exact 2-variable Dixon polynomial $\delta(x, y; \alpha, \beta) = \det M_{3 \times 3}(x, y; \alpha, \beta) / ((x - \alpha)(y - \beta))$ via exact bivariate synthetic division and assemble the exact $(2 d_x d_y) \times (2 d_x d_y)$ Dixon matrix $\Delta(z)$ over $\mathbb{F}_p[z]$.
- Across `24` structured 3-polynomial bivariate systems $f(x, y; z) = g(x, y; z) = h(x, y; z) = 0$ (bidegrees `(1, 1)` $\to 2 \times 2$, `(2, 1)` $\to 4 \times 4$, `(2, 2)` $\to 8 \times 8$ across `12..18b` primes) with planted $(x^*, y^*, z^*) \in \mathbb{F}_p^3$:
  - Compute exact $\det(\Delta(z)) \in \mathbb{F}_p[z]$ via evaluation-interpolation, extract $\mathbb{F}_p$ roots via $\gcd(\det(\Delta(z)), z^p - z)$, verify `24/24` (`100.0%`) exact recovery of $z^*$ and $(x^*, y^*)$, and verify $O(1)$ scaling vs $\log_2(p)$ ($\alpha \approx 0.00 \ll 0.50$) `[pcc:unverified]`.

### 3.2 Panel 2B — Exact Semaev $S_4 = \operatorname{Res}_t(S_3, S_3)$ (`16` Curves, `1,600` True 4-Tuples)
- Construct $S_4(x_1, x_2, x_3, x_4) = \operatorname{Res}_t(S_3(x_1, x_2, t), S_3(x_3, x_4, t))$ via exact `4x4` Sylvester determinant (cross-checked against the closed-form resultant expansion).
- Across `16` strictly prime-order curves (`12..18b`, `4` each at `12, 14, 16, 18` bits), test `100` random true 4-tuples $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$ (`1,600` total) and `100` random false 4-tuples (`1,600` null controls):
  - Verify `1,600/1,600` (`100.0%`) exact vanishing on true 4-tuples, exact Sylvester-vs-closed-form parity, exact partial degree `4` in $x_4$ on `16/16` curves, and random-null vanishing rate $\approx 1/p$ on false 4-tuples `[pcc:unverified]`.

## 4. Panel 3: Prime-Field Factor-Base Degree Blowup (`3A`) & Cold Smoothness / Work Wall (`3B`)

### 4.1 Panel 3A — Exact Defining-Polynomial & Resultant Degree Blowup (`16` Small Curves, $p \in [101, 509]$)
- Select `16` prime-order curves with $p \in [101, 509]$ and factor-base sizes $B \in [\lceil p^{1/3} \rceil, \lceil p^{1/2} \rceil]$ (testing both $B_{\text{cbrt}} = \lceil p^{1/3} \rceil$ and $B_{\text{sqrt}} = \lceil p^{1/2} \rceil$ on all `16` curves).
- Contrast $\mathbb{F}_{p^n}$ Weil-descent linear subspaces (degree-$1$ defining equations) against prime-field $\mathbb{F}_p$ factor bases $\mathcal{F}_B$: verify full Vandermonde rank $B$ (`0` nonzero polynomials of degree $< B$ vanishing on $\mathcal{F}_B$) and minimal defining polynomial $\deg(\Phi_B) = B$.
- Directly compute exact Sylvester (`(2+B) x (2+B)`) and Bézout (`B x B`) resultants $\operatorname{Res}_{x_1}(S_3(x_1, x_2, x_Q), \Phi_B(x_1))$ on all `16` curves: verify exact Sylvester size `2 + B`, exact Bézout size `B`, exact univariate degree `2*B` (`0` degree drops across `16/16` curves), and exact Sylvester–Bézout polynomial agreement `[pcc:unverified]`.
- Directly compute exact $S_4$ two-step resultant $\operatorname{Res}_{x_2}(\operatorname{Res}_{x_1}(S_4(x_1, x_2, x_3, x_Q), \Phi_B(x_1)), \Phi_B(x_2))$ at $B_{\text{cbrt}} = \lceil p^{1/3} \rceil$ on all `16` curves: verify exact univariate degree `4*B^2` ($\ge 4 p^{2/3}$, `0` degree drops on generic non-2-sum targets) `[pcc:unverified]`.
- Tabulate exact Semaev resultant degree blowup for $m \in \{2, 3, 4, 5, 6\}$ ($\deg_i(S_m) = 2^{m-2}$, univariate resultant degree $2^{m-2} B^{m-1} = 2^{m-2} N^{(m-1)/m}$ at $B = N^{1/m}$, including concrete `secp256k1` bit-costs).

### 4.2 Panel 3B — Cold Prime-Order `E(F_p)` Smoothness & Resultant Work Wall (`28` Curves, `12..18b`)
- Corpus: `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` curves per bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$).
- Evaluate exact $S_3$ ($B_3 = \lceil p^{1/3} \rceil$, `512` random targets/curve) and $S_4$ ($B_4 = \lceil p^{1/4} \rceil$, `256` random targets/curve) relation yields against exact random-oracle Poisson expectations:
  - Fixed-sign expectations: $\binom{B_3}{2}/N \approx B_3^2/(2p)$ for $S_3$, $\binom{B_4}{3}/N \approx B_4^3/(6p)$ for $S_4$;
  - Full $x$-only $S_m = 0$ expectations: $4\binom{B_3}{2}/(N-1) \approx 2 B_3^2/p$ for $S_3$, $8\binom{B_4}{3}/(N-1) \approx 4 B_4^3/(3p)$ for $S_4$.
- Verify on `28/28` curves: exact live Sylvester/Bézout resultant degree `2*B_3` (`0` degree drops), `obs/exp ~ 1.00`, `0/28` curves with anomalous smoothness ($|Z| \ge 3.5$ or degree collapse), and exact resultant-elimination work scaling $\Omega(N^{2/3})$ (single-relation $S_3$), $\Omega(N^{3/4})$ (single-relation $S_4$), and $\Omega(N)$ (full $B$-relation resultant degree work), with exact Sylvester determinant cost scaling even steeper ($\alpha \gg 0.50$) `[pcc:unverified]`.

## 5. Panel 4: E2E Head-to-Head Benchmarks (`28` Cold Curves, `12..18b`)

- On all `28` cold prime-order curves (`12..18b`):
  - **Arm A (Baseline):** Cycle-free Teske $W = 16$ negation Pollard $\rho$ (`4` independent cold targets/curve = `112` solves), verifying `[k_rec]P == Q` on `112/112` solves, $O(1)$ RAM, and OLS slope $\alpha_{\rho} \approx 0.50$ `[pcc:unverified]`.
  - **Arm B (`S_3` Sylvester/Bézout Resultant Engine):** Live E2E `S_3` relation-collection + exact $\mathbb{Z}/N\mathbb{Z}$ Gaussian elimination (`28/28` verified solves `[k_rec]P == Q`) paired with live exact Sylvester/Bézout resultant per-target pricing (`targets_used * exact_res_ops` and idealized `targets_used * 2*B_3` resultant-degree work, plus single-relation `S_3` resultant work), verifying OLS $\alpha \ge 0.67\text{--}1.00+$ and loss on `28/28` curves `[pcc:unverified]`.
  - **Arm C (`S_4` Two-Step / Dixon Resultant Engine):** Exact measured `S_4` target yield and exact two-step resultant degree `4*B_4^2` / Dixon work across `28/28` curves, verifying OLS $\alpha \ge 0.75\text{--}1.00+$ and loss on `28/28` curves `[pcc:unverified]`.

## 6. Panel 5: Core Lean 4 Formalization (`>= 140` Theorems, `0 sorry`)

File: `lean/DixonSylvesterResultantSemaevEcWall.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `timeout 120 lake build < 15 s`, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, proving `>= 140` public constructive theorems certifying all algebraic degree, matrix dimension, factor-base minimality, universal `m >= 2` super-rho resultant wall, `B^{k-1}` full-ECDLP cancellation, and `secp256k1` bounds `[pcc:unverified]`.

## 7. Invalidating & Censoring Conditions
- Any Panel 1A common-root recovery failure (`< 48/48`), Sylvester–Bézout mismatch, or Panel 1B `[2]P`/`[3]P` failure (`< 48/48`) invalidates Panel 1.
- Any Panel 2A Dixon recovery failure (`< 24/24`) or Panel 2B `S_4` vanishing failure (`< 1,600/1,600`) invalidates Panel 2.
- Any Panel 3A Vandermonde rank drop, `S_3` degree $\ne 2B$, or `S_4` generic degree $\ne 4B^2$ invalidates Panel 3A.
- Any Panel 4 Pollard $\rho$ (`< 112/112`) or `S_3` E2E (`< 28/28`) solve failing `[k_rec]P == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or non-standard axiom invalidates Panel 5.
- No runs are censored; every curve and target is explicitly reported.
