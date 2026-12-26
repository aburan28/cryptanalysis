# Protocol: Pollard–Strassen `O(N^{1/4})` Subproduct-Tree FME & Half-GCD vs Prime-Order `E(F_p)` BSGS & `S_3` Batching (`PRIME-POLLARD-STRASSEN-FME-GCD-20261225`)

- **Study ID:** `PRIME-POLLARD-STRASSEN-FME-GCD-20261225`
- **Expspec ID:** `EXP-PSFG-001`
- **Branch:** `research/prime-pollard-strassen-fme-gcd-20261225`
- **Base Commit:** `90d8b167a9`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`), public synthetic semiprimes and synthetic NTT-friendly prime-order curves only.

## 1. Research Questions

Pollard–Strassen factors an integer $N = p q$ in $O(N^{1/4} \log^2 N)$ ring operations using subproduct-tree Fast Multipoint Evaluation (`FME`) and scalar $\gcd$, achieving a full square-root speedup over $O(N^{1/2})$ trial division. We test rigorously why the exact same algebraic machinery (NTT polynomial multiplication, subproduct-tree FME, and Half-GCD) fails to reach $O(N^{1/4})$ on prime-order elliptic-curve discrete logarithms $E(\mathbb{F}_p)$:

- **Q1 (Positive Control — Live $O(N^{1/4} \log^2 N)$ Integer Factoring):** Does our zero-dependency Rust subproduct-tree FME Pollard–Strassen engine recover exact factors on `20/20` balanced synthetic semiprimes (`24..40b`) with empirical OLS log-log scaling exponent in `[0.25, 0.35)` (decisively sub-`0.50`) versus `~0.50` for trial division, beating trial division cleanly on `32..40b` semiprimes `[pcc:unverified]`?
- **Q2 (Prime-Order `E(F_p)` FME / Half-GCD BSGS & `S_3` Batching vs Hash-BSGS & Pollard $\rho$):** On `20` NTT-friendly prime-order $E(\mathbb{F}_p)$ curves (`14..22b`) with verified radix-2 NTT over $\mathbb{F}_p$, how do six exact ECDLP solvers—(1) `fme_bsgs_poly` ($B = \lceil \sqrt{N} \rceil$), (2) `fme_gcd_poly` (NTT subproduct trees + Half-GCD $\gcd(F_B, G_M)$), (3) `hash_bsgs`, (4) `pollard_rho_w16` ($W = 16$ cycle-free walk), (5) `sub_sqrt_fme` ($B = \lceil N^{1/4} \rceil$, $M = \lceil N/B \rceil \approx N^{3/4}$), and (6) `s3_fme_m2` (NTT-batched Semaev $S_3(x_1, x_2, x_Q)$ multipoint evaluation)—compare in exact `fmul`, `ops30`, wall time, memory, and OLS scaling exponents with `95%` CIs `[pcc:unverified]`?
- **Q3 (Machine-Checked Structural Obstruction):** Can we prove the exact AM-GM balance theorem and square-root gap between factoring ($B + M \ge 2 N^{1/4}$) and prime-order ECDLP ($B + M \ge 2 N^{1/2}$), subproduct-tree degree conservation ($\deg(\prod_{j < B}(X - a_j)) = B$), bidirectional GCD root characterization ($\gcd(F_B, G_M) \ne 1 \iff \exists j, i,\, a_j = b_i$), and the sub-$\sqrt{N}$ blowup ($B < \sqrt{N} \implies M > \sqrt{N}$ strictly worsens $B + M$) in zero-dependency core Lean 4 (`v4.34.1`, `>= 35` theorems, `0 sorry`) `[pcc:unverified]`?

## 2. Panel 1: Positive Control — Live Pollard–Strassen Integer Factoring (`24..40b`)

### 2.1 Semiprime Corpus (`20` Balanced Synthetic Semiprimes)
Deterministically sampled from `SEEDS.json` (`panel1_semiprime_gen`) across bit-lengths:
`[24, 24, 26, 26, 28, 28, 30, 30, 32, 32, 34, 34, 36, 36, 38, 38, 39, 39, 40, 40]`.
For each bit-length $b$, sample distinct primes $p < q$ such that:
- $N = p \cdot q$ has exact bit-length $b$ ($2^{b-1} \le N < 2^b$),
- $p \in [0.72 \sqrt{N},\, 0.98 \sqrt{N}]$ (balanced semiprime; avoids trivially small factors while ensuring $q - p > 2 B$).

### 2.2 Solvers Compared on Identical Semiprimes
1. **`pollard_strassen_fme` (`O(N^{1/4} log^2 N)`):**
   - Set $B = \lceil N^{1/4} \rceil$ and $M = \lceil \lfloor \sqrt{N} \rfloor / B \rceil$ (so $B \cdot M \ge \lfloor \sqrt{N} \rfloor$ and $M \approx B \approx N^{1/4}$).
   - Construct $F(X) = \prod_{j=1}^{B} (X + j) \bmod N$ via a balanced product tree using exact polynomial multiplication over $\mathbb{Z}/N\mathbb{Z}$ (schoolbook for small degree, exact 2-prime 59-bit Montgomery NTT + CRT over `u128` for larger degree, verified `100%` against schoolbook multiplication in unit tests).
   - Evaluate $F(i B) \bmod N$ for all $i \in \{0, \dots, M-1\}$ via monic subproduct-tree Fast Multipoint Evaluation (using monic Newton-inversion remainder / Bostan–Lecerf–Schost transposed middle-product FME—zero modular inversions mod composite $N$!), cross-checked against direct Horner evaluation in unit tests.
   - Compute $g_i = \gcd(F(i B) \bmod N, N)$ for $i = 0, \dots, M-1$. On the first $1 < g_i < N$, return $(g_i, N/g_i)$ (if $g_i = N$, scan the block $i B + 1 \dots (i+1)B$ to split $p$ and $q$).
   - Record exact `ring_ops` (modular multiplications / butterfly ops + gcd steps), wall time (`ms`, median of `3` runs for stability), and exact factor verification `p * q == N && 1 < p && p < N`.
2. **`trial_division` (`O(N^{1/2})`):**
   - Standard odd trial division $d = 2, 3, 5, 7, \dots$ up to $\lfloor \sqrt{N} \rfloor$, stopping at first $d \mid N$.
   - Record exact `div_ops` (trial remainder operations), wall time (`ms`, median of `3` runs), and exact factor verification.

### 2.3 Panel 1 Metrics
- Exact factor recovery rate (`20/20` required).
- OLS log-log scaling slope $\hat{\alpha}$ of `ops` vs $N$ (and wall time vs $N$) with `95%` confidence intervals (`t`-distribution / normal approx over `n = 20`) for both `pollard_strassen_fme` and `trial_division`.
- Speedup ratio `trial_division / pollard_strassen_fme` in both `ops` and wall time across `32..40b`.

## 3. Panel 2: Prime-Order `E(F_p)` Subproduct-Tree FME, Half-GCD & `S_3` Batching (`14..22b`)

### 3.1 NTT-Friendly Prime-Order Curve Corpus (`20` Curves)
Deterministically sampled from `SEEDS.json` (`panel2_curve_gen`) across bit-lengths:
`[14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 21, 21, 22, 22, 22]`.
Each curve $E: y^2 = x^3 + A x + B_c$ over $\mathbb{F}_p$ satisfies:
- $p = c \cdot 2^k + 1$ prime with exact bit-length $b$, where $k \ge 10$ for $b \in \{14, 15, 16\}$ and $k \ge 13$ for $b \in \{17, \dots, 22\}$, guaranteeing an exact primitive $2^k$-th root of unity in $\mathbb{F}_p^*$ for native radix-2 NTT polynomial multiplication over $\mathbb{F}_p$ up to degree $2 \lceil \sqrt{N} \rceil$ without CRT lifting.
- $N = \#E(\mathbb{F}_p)$ is strictly prime (verified by exact point counting / Schoof-BSGS order verification and Miller–Rabin primality), with non-singular discriminant $4A^3 + 27 B_c^2 \not\equiv 0 \pmod p$ and $j(E) \notin \{0, 1728\}$.
- Generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ and deterministic scalar-blind target $Q = [k_{\text{secret}}] G$ with $k_{\text{secret}} \in [2, N-2]$.
- Every curve's radix-2 NTT over $\mathbb{F}_p$ is verified `100%` exact against schoolbook multiplication on random polynomials before running solvers.

### 3.2 Shared Field-Operation Cost Model
Every solver uses the exact same counted $\mathbb{F}_p$ field arithmetic and affine short-Weierstrass group law:
- `fmul`: exact count of $\mathbb{F}_p$ multiplications (including squarings, EC additions, NTT butterflies, Newton iterations, Half-GCD products, and $S_3$ evaluations).
- `finv`: exact count of $\mathbb{F}_p$ inversions (EC affine slope inversions, NTT inverse-length scalings, polynomial monic/Euclidean normalizations, $S_3$ denominator inversions).
- `ops30 = fmul + 30 * finv`: standard prime-field $I = 30 M$ cost metric.
- `wall_ms`: measured wall time in milliseconds.
- `peak_bytes`: exact live working-set memory footprint (baby-step / polynomial-tree / hash-table storage in bytes).

### 3.3 Six Exact Verified ECDLP Solvers on Identical `(E, G, Q)` Targets
All six solvers MUST verify `[k_rec] G == Q` (`100%` exact recovery):
1. **`fme_bsgs_poly` ($B = \lceil \sqrt{N} \rceil$, $M = \lceil N / B \rceil$):**
   - Compute baby steps $P_j = [j]G$ for $j = 1, \dots, B$ and giant steps $R_i = Q - [i B]G$ for $i = 0, \dots, M-1$ (handling $R_i = \mathcal{O}$ directly).
   - Build monic baby-step polynomial $F_B(X) = \prod_{j=1}^B (X - x(P_j)) \in \mathbb{F}_p[X]$ via NTT subproduct tree.
   - Build monic subproduct tree on giant-step abscissas $\{x(R_i)\}$ and evaluate $F_B(x(R_i)) \in \mathbb{F}_p$ for all $i$ via NTT FME.
   - On any zero $F_B(x(R_i)) = 0$, match $x(P_j) = x(R_i)$ and check $k_{\text{rec}} = (i B \pm j) \bmod N$.
2. **`fme_gcd_poly` ($B = \lceil \sqrt{N} \rceil$, $M = \lceil N / B \rceil$):**
   - Build BOTH $F_B(X) = \prod_{j=1}^B (X - x(P_j))$ and $G_M(X) = \prod_{i=0}^{M-1} (X - x(R_i))$ via NTT subproduct trees over $\mathbb{F}_p[X]$.
   - Compute $H(X) = \gcd(F_B(X), G_M(X))$ using our zero-dependency **Half-GCD** (`hgcd`) engine over $\mathbb{F}_p[X]$ (using NTT polynomial multiplication and Newton-inversion polynomial division; zero hash tables!).
   - Extract roots of $H(X)$ (directly when $\deg H = 1$, or Cantor–Zassenhaus splitting when $\deg H > 1$), match to $(i, j)$, and verify $[k_{\text{rec}}]G = Q$.
3. **`hash_bsgs` ($B = \lceil \sqrt{N} \rceil$, $M = \lceil N / B \rceil$):**
   - Standard $O(\sqrt{N})$ hash-table BSGS storing $x([j]G) \mapsto j$ for $j = 1, \dots, B$ and probing $x(Q - [i B]G)$ for $i = 0, \dots, M-1$ until collision, verifying $[k_{\text{rec}}]G = Q$.
4. **`pollard_rho_w16` ($W = 16$, $O(1)$ memory):**
   - Teske $W = 16$-adding walk with Brent cycle detection and deterministic restart on degenerate collisions, evaluated on the primary target (and `4` deterministic targets per curve = `80` total verified rho solves for low-variance OLS scaling), verifying $[k_{\text{rec}}]G = Q$ on `100%` of solves.
5. **`sub_sqrt_fme` ($B = \lceil N^{1/4} \rceil$, $M = \lceil N / B \rceil \approx N^{3/4}$):**
   - Tests the direct Pollard–Strassen $B = N^{1/4}$ parameter choice on prime-order ECDLP: builds $F_B(X)$ of degree $B = \lceil N^{1/4} \rceil$ and evaluates $F_B$ at giant steps $Q - [i B]G$ ($i = 0, \dots, M-1$) in batches of size $B$ via NTT FME, empirically demonstrating the $B + N/B \approx N^{3/4} \gg N^{1/2}$ blowup!
6. **`s3_fme_m2` (NTT-batched Semaev $S_3(x_1, x_2, x_Q)$ $m = 2$ Decomposition):**
   - Sample a known-log factor base $\mathcal{F} = \{P_j = [s_j]G : 1 \le j \le B\}$ ($B = \lceil \sqrt{N} \rceil$, distinct abscissas) and build $F_B(X) = \prod_{j=1}^B (X - x(P_j))$ via NTT subproduct tree.
   - For randomized shift trials $t = 0, 1, 2, \dots$ with $Q_t = Q + [t]G$: solve the quadratic Semaev summation polynomial $S_3(x(P_j), X, x(Q_t)) = 0$ for all $j \in \{1, \dots, B\}$ (verifying $S_3(x(P_j), r_\pm, x(Q_t)) = 0$ algebraically!), batch-evaluate $F_B$ at all $2B$ roots $\{r_\pm\}$ via NTT subproduct-tree FME, and on $F_B(r) = 0$ recover $\pm P_j \pm P_l = Q_t$ and $k_{\text{rec}} = (\pm s_j \pm s_l - t) \bmod N$, verifying $[k_{\text{rec}}]G = Q$.

### 3.4 OLS Scaling Analysis
For every solver across the `20` curves (`14..22b`), fit $\log_2(\text{metric}) = \hat{\alpha} \log_2(N) + \hat{\beta}$ via ordinary least squares (OLS) with exact `95%` confidence intervals (`t_{0.975, df=18} = 2.1009`) on `ops30`, `fmul`, and `wall_ms`.

## 4. Panel 3: Zero-Dependency Core Lean 4 Formalization

- File: `lean/PollardStrassenFmeGcd.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 5 s`, `0 sorry`, standard axioms only (`#print axioms` verified).
- Proves `>= 35` constructive/algebraic theorems covering:
  1. Exact AM-GM balance & strict imbalance penalty (`4 B M <= (B + M)^2`, strict when `B != M`),
  2. Factoring divisor bound (`p <= sqrt(N)`), `N^{1/4}` sufficiency (`B = ceil(N^{1/4})` covers `1..=floor(sqrt(N))`), Pollard–Strassen block coverage and `gcd` factor detection,
  3. Prime-order ECDLP lower bound (`B * M >= N -> B + M >= 2 * sqrt(N)`), strict sub-`sqrt(N)` blowup (`B < sqrt(N) -> M > sqrt(N)` and `B + M` strictly exceeds balanced minimum; `B <= N^{1/4} -> M >= N^{3/4}`), and the exact square-root gap theorem between factoring (`W_fact = 2 N^{1/4}`) and prime-order ECDLP (`W_ecdlp >= 2 N^{1/2}`),
  4. Univariate polynomial arithmetic over an arbitrary field `F`, subproduct-tree monicity & exact degree conservation (`deg(prod_{j < B} (X - a_j)) = B`), Factor Theorem (`(X - r) | f <-> eval f r = 0`), FME BSGS soundness/completeness (`eval F_B b = 0 <-> b in baby`), and bidirectional GCD root characterization (`gcd(F_B, G_M) != 1 <-> exists j < B, i < M, a_j = b_i`),
  5. Polylogarithmic overhead and Semaev `S_3` `m = 2` pair-coverage AM-GM barrier.

## 5. Invalidating & Censoring Conditions
- Any Panel 1 semiprime factor recovery failure (`p * q != N` or trivial factor) invalidates Panel 1.
- Any NTT vs schoolbook multiplication discrepancy (over `Z/NZ` or `F_p`) or FME vs Horner discrepancy or Half-GCD vs Euclidean GCD discrepancy invalidates the polynomial engine.
- Any ECDLP solve failing `[k_rec]G == Q` or any `S_3(x_1, r, x_Q) != 0` invalidates Panel 2.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 3.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
