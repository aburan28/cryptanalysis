# Protocol: Prime-Field `E(F_p)` Algebraic Arithmetization, R1CS/PlonK Circuit Inversion (`msolve` F4), Lange–Winterhof Interpolation Degree & Multilinear Extension (MLE) Barrier (`PRIME-ARITHMETIZATION-R1CS-DEGREE-20261225`)

- **Study ID:** `PRIME-ARITHMETIZATION-R1CS-DEGREE-20261225`
- **Expspec ID:** `EXP-PARD-001`
- **Branch:** `research/prime-arithmetization-r1cs-degree-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

Modern zero-knowledge proof systems (R1CS / Groth16, PlonK, and sumcheck / multilinear-extension IOPs) arithmetize elliptic-curve scalar multiplication `[k]P = Q` over $\mathbb{F}_p$ in $O(b)$ degree-2 constraints ($b = \lceil \log_2 N \rceil$). We test whether this compact arithmetization — or univariate/bivariate polynomial interpolation of $\operatorname{dlog}_P$, or multilinear extensions (MLE / ANF) over $\mathbb{F}_p$ and $\mathbb{F}_2$ — enables sub-$\sqrt{N}$ recovery of an unknown discrete logarithm $k$ on prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Controls & Linear R1CS Verification):** Do our algebraic inversion detectors cleanly recover low-degree secrets on (1A) $r$-round MiMC ($r \in \{2, 3, 4\}$ over $16\text{--}24\text{b}$ primes, degree $3^r \ll \sqrt{p}$) via exact polynomial root-finding and live `msolve` F4, (1B) the singular cuspidal cubic $y^2 = x^3$ via exact degree-$1$ rational interpolation $\psi(x, y) = x / y$, and (1C) verify known-witness $O(b)$ double-and-add R1CS systems (`7b` degree-2 constraints) across $b = 4\text{--}16$ with exact linear scaling $\alpha = 1.00$?
- **Q2 (Exact Lange–Winterhof Interpolation Degree):** Across `28` strictly prime-order curves $E(\mathbb{F}_p)$ (`7..13b`, $h = 1$), do exact univariate interpolating polynomials $f(x([k]P)) = \min(k, N-k) \bmod p$ and $g(x([k]P)) = (k^2 \bmod N) \bmod p$, plus exact bivariate interpolants $h(x, y) = h_0(x) + y h_1(x) = k \bmod p$ and $h_{\text{sq}}(x, y) = h_{\text{sq},0}(x) + y h_{\text{sq},1}(x) = k^2 \bmod p$, saturate the Lange–Winterhof $\Omega(N)$ degree barrier (`~99–100%` of $M - 1 = (N-3)/2$) with random-null monomial density $1 - 1/p$?
- **Q3 (Exact MLE / Sumcheck Möbius Barrier & Live `msolve` F4 R1CS Inversion):**
  - **(3A)** Does the exact $b$-dimensional Möbius transform ($b = 6\text{--}15$) of $T_p(k) = x([k+1]P) \bmod p$ and its $\mathbb{F}_2$ LSB/MSB bits produce maximally dense degree-$b$ multilinear extensions indistinguishable from random permutation nulls (zero low-degree sumcheck compression, in contrast to degree-$1$ affine controls)?
  - **(3B)** When solving the exact degree-2 R1CS double-and-add polynomial system for unknown Boolean scalar bits $k_0, \dots, k_{b-1}$ ($b = 3\text{--}8$, `6` prime-order curves per bit-size) using live `msolve 0.11.0` F4 under a strict per-call timeout, does algebraic R1CS inversion scale exponentially worse ($\alpha_{\text{R1CS}} > 0.50$) than matched cycle-free Pollard $\rho$ and BSGS ($\alpha \approx 0.50$)?
- **Q4 (Constructive Lean 4 Formalization):** Can we formally prove `>= 55` constructive theorems in zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) covering the exact Lange–Winterhof functional-equation degree lower bound, bivariate odd/even symmetry collapse, cuspidal degree-$1$ control, exact $\mathbb{F}_p$ MLE Möbius bijection and degree-$b$ support counting, shifted R1CS exception-freedom and witness completeness, and the Bézout-vs-birthday complexity gap?

## 2. Panel 1: Positive Controls (`1A`, `1B`, `1C`)

### 2.1 Control 1A — Low-Round MiMC Algebraic Attack (`16..24b`, `60` Instances)
- Corpus: `20` deterministic primes across bit-lengths $\{16, 18, 20, 22, 24\}$ (`4` primes each) with $\gcd(3, p - 1) = 1$ (so $x \mapsto x^3$ is a permutation on $\mathbb{F}_p$).
- Cipher: $r$-round MiMC-$p/p$ for $r \in \{2, 3, 4\}$ (`60` instances total): $s_0 = x$, $s_{i+1} = (s_i + k + c_i)^3 \bmod p$ ($i = 0 \dots r-1$, $c_0 = 0$, deterministic $c_i \in \mathbb{F}_p$), output $y = s_r + k \bmod p$.
- Exact algebraic recovery via two independent solvers:
  1. **Univariate polynomial expansion + Cantor–Zassenhaus root-finding** of $E_k(x_1) - y_1 \in \mathbb{F}_p[k]$ (exact degree $3^r \in \{9, 27, 81\}$), disambiguated against a second pair $(x_2, y_2)$ if multiple roots occur.
  2. **Live `msolve 0.11.0` F4 solving** of the exact degree-2 quadratic R1CS system ($t_i = (s_i + k + c_i)^2$, $s_{i+1} = t_i (s_i + k + c_i)$) for the two pairs $(x_1, y_1), (x_2, y_2)$, verifying exact recovery $k_{\text{rec}} = k$ on `100%` of instances and comparing algebraic complexity vs $\sqrt{p}$.

### 2.2 Control 1B — Cuspidal Cubic `y^2 = x^3` Exact Degree-1 Interpolation (`28` Primes)
- On all `28` primes of Panel 2 (`7..13b`), consider $C_{\text{cusp}}^{\text{ns}}(\mathbb{F}_p): y^2 = x^3$ with generator $P = (1, 1)$, so $[k]P = (k^{-2}, k^{-3}) \pmod p$ for $k = 1 \dots p-1$.
- Evaluate exact rational coordinate $u_k = x([k]P)/y([k]P) \bmod p$ and run the identical exact Newton/Lagrange univariate interpolator of $f(u_k) = k \bmod p$ over all $p - 1$ affine points, verifying exact $\deg(f) = 1$ ($f(U) = U$), `100%` exact recovery across all $p - 1$ points, and degree ratio $1 / (p - 2) \to 0$.

### 2.3 Control 1C — Known-Witness `O(b)` Shifted Double-and-Add R1CS Verification (`b = 4..16`)
- Corpus: `13` bit-lengths $b \in \{4, \dots, 16\}$, `4` prime-order curves per bit-length (`52` instances) with prime order $N > 3 \cdot 2^{b-1}$ (`cofactor h = 1`), deterministic generator $P$, and deterministic $b$-bit scalar $k \in \{1, \dots, 2^b - 1\}$.
- Shifted exception-free affine R1CS circuit with public blinding offset $R_0 = [2^{b-1} + 1]P$, precomputed public constants $P_j = [2^j]P = (a_j, b_j)$, and public output $Q' = Q + R_0$. Because $N > 3 \cdot 2^{b-1}$, for every $k \in [0, 2^b - 1]$ and every step $j \in \{0, \dots, b-1\}$, the accumulator $A_j = [r_0 + \sum_{i<j} k_i 2^i]P$ satisfies $x_j \ne a_j$ and $A_j \ne \mathcal{O}$ unconditionally.
- Per-bit degree-2 R1CS constraints (`7` quadratic constraints per bit = exact `7b` constraints):
  1. $k_j \cdot (k_j - 1) = 0$
  2. $z_j \cdot (x_j - a_j) = 1$
  3. $\lambda_j \cdot (x_j - a_j) = y_j - b_j$
  4. $\lambda_j \cdot \lambda_j = u_j + x_j + a_j$
  5. $\lambda_j \cdot (a_j - u_j) = v_j + b_j$
  6. $k_j \cdot (u_j - x_j) = x_{j+1} - x_j$
  7. $k_j \cdot (v_j - y_j) = y_{j+1} - y_j$
- Verify `100%` constraint satisfaction for the known witness on all `52/52` instances and fit OLS log-log slope of constraint count and verification field-op count vs $b$ ($\alpha = 1.00$).

## 3. Panel 2: Exact Lange–Winterhof Univariate & Bivariate Interpolation (`7..13b`, `28` Curves)

- Corpus: `28` strictly prime-order (`h = 1`) curves $E(\mathbb{F}_p)$ across $b \in \{7, 8, 9, 10, 11, 12, 13\}$ (`3` generic + `1` $j = 0$ per bit-length), with $M = (N - 1)/2$ distinct abscissas $x_k = x([k]P)$ ($k = 1 \dots M$).
- Exact Newton divided-difference interpolation in $\mathbb{F}_p[X]$ (verified by exact Horner evaluation on `100%` of points!) for four targets:
  1. $f(x_k) = \min(k, N-k) \bmod p$ (`k = 1..M`).
  2. $g(x_k) = (k^2 \bmod N) \bmod p$ (`k = 1..M`, single-valued on $x([k]P)$ since $(N-k)^2 \equiv k^2 \pmod N$).
  3. Exact bivariate $h(x, y) = h_0(x) + y h_1(x) \equiv k \pmod p$ on all $N - 1$ affine points $[k]P$: decomposed via $h_0(x_k) = (k + (N-k))/2 \equiv N \cdot 2^{-1} \pmod p$ (testing exact odd/even symmetry collapse $\deg(h_0) = 0$) and $h_1(x_k) = (2k - N)/(2 y_k) \bmod p$.
  4. Non-symmetric bivariate $h_{\text{sq}}(x, y) = h_{\text{sq},0}(x) + y h_{\text{sq},1}(x) \equiv k^2 \pmod p$ on all $N - 1$ affine points, where both $h_{\text{sq},0}$ and $h_{\text{sq},1}$ are non-constant.
- Metrics per polynomial: exact degree $d$, ratio $d / (M - 1)$, nonzero monomial fraction vs random null $1 - 1/p$, and exact check against the Lange–Winterhof lower bound $d \ge (N - 1)/8$.

## 4. Panel 3: Exact MLE / Sumcheck Möbius Barrier (`3A`) & Live `msolve` F4 R1CS Inversion (`3B`)

### 4.1 Panel 3A — Exact $\mathbb{F}_p$ & $\mathbb{F}_2$ Multilinear Extension (`b = 6..15`)
- Corpus: `20` strictly prime-order curves (`1` generic + `1` $j = 0$ per $b \in \{6, \dots, 15\}$) with prime order $N > 2^b$.
- Construct exact $2^b$-entry tables on $\{0, 1\}^b$:
  - $T_p(k) = x([k + 1]P) \bmod p \in \mathbb{F}_p$,
  - $T_{\text{lsb}}(k) = (x([k + 1]P) \bmod p) \bmod 2 \in \mathbb{F}_2$,
  - $T_{\text{msb}}(k) = \mathbf{1}[x([k + 1]P) \ge p/2] \in \mathbb{F}_2$,
  - Positive control: affine $T_{\text{lin}}(k) = (a \cdot k + c) \bmod p \in \mathbb{F}_p$.
- Apply exact $b$-dimensional fast Möbius transform ($O(b \cdot 2^b)$), verifying `100%` exact inverse round-trip on all $2^b$ entries.
- Measure exact total degree $d_{\text{MLE},p}, d_{\text{ANF},\text{lsb}}, d_{\text{ANF},\text{msb}}$, top-degree coefficient presence, overall nonzero density, degree-$\ge \lceil b/2 \rceil$ monomial density, and compare against `5` matched random permutation nulls per curve (Z-score and $\chi^2$).

### 4.2 Panel 3B — Live `msolve` F4 R1CS Inversion (`b = 3..8`) vs Matched Rho / BSGS (`b = 3..18`)
- Corpus: `6` prime-order curves ($N > 3 \cdot 2^{b-1}$) per bit-length $b \in \{3, 4, 5, 6, 7, 8\}$ (`36` R1CS inversion instances) plus `6` curves per bit-length $b \in \{9, \dots, 18\}$ (`60` additional baseline instances; `96` total).
- For each $b \in \{3, \dots, 8\}$ instance, emit the exact minimal degree-2 shifted double-and-add R1CS polynomial system over $\mathbb{F}_p$ with Boolean constraints $k_j^2 - k_j = 0$ and public constants $A_0 = R_0$, $A_b = Q + R_0$ substituted (`6b - 5` variables, `6b - 3` equations, uniquely zero-dimensional over $\overline{\mathbb{F}}_p$).
- Invoke live `msolve 0.11.0` (`-t 1 -s 12 -g 2 -v 2`) under strict per-call timeout `1000 ms`, recording exact `solved` vs `timeout_censored` status, wall time, max F4 step degree, max Macaulay matrix dimensions (`rows x cols`) parsed from stderr, and verifying `[k_rec]P == Q` on `100%` of solved instances.
- On the exact same `36` instances (plus `b = 9..18`, `96` total), execute exact BSGS ($O(2^{b/2})$ group ops) and cycle-free Teske $W = 16$ Pollard $\rho$, verifying `[k_rec]P == Q` on `100%` of solves and fitting OLS exponents $\alpha_{\text{R1CS}}$ (wall time & Macaulay matrix size vs $b$) against $\alpha_{\text{BSGS}} \approx 0.50$ and $\alpha_{\rho} \approx 0.50$.

## 5. Panel 4: Zero-Dependency Lean 4 Formalization (`>= 55` Theorems, `0 sorry`)

File: `lean/PrimeArithmetizationR1CS.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `< 15 s`, `0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only (`#print axioms` audited). Proves `>= 55` constructive theorems covering the Lange–Winterhof functional-equation degree lower bound, bivariate odd/even symmetry collapse, cuspidal degree-$1$ control, MiMC degree $3^r$ bound, $\mathbb{F}_p$ multilinear Möbius inversion bijection and degree-$b$ support counting, shifted R1CS exception-freedom and witness completeness, and the Bézout-vs-birthday complexity gap (`[pcc:unverified]`).

## 6. Invalidating & Censoring Conditions
- Any MiMC Control 1A recovery failure (`< 60/60`) or cuspidal Control 1B degree $\ne 1$ invalidates Panel 1.
- Any known-witness R1CS verification failure (`< 52/52`) invalidates Control 1C.
- Any Panel 2 interpolant failing exact evaluation on any affine point `[k]P` invalidates Panel 2.
- Any Panel 3A Möbius round-trip mismatch or linear-control MLE degree $\ne 1$ invalidates Panel 3A.
- Any solved `msolve` R1CS, BSGS, or Pollard $\rho$ instance failing `[k_rec]P == Q` invalidates Panel 3B.
- Any `msolve` call exceeding `1000 ms` is explicitly recorded `timeout_censored` with partial F4 diagnostics (never silently dropped).
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 4.
