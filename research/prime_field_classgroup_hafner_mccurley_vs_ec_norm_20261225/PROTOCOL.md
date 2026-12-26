# Protocol: Imaginary Quadratic Class Groups `Cl(Delta)` (`L_{|Delta|}[1/2]` Hafner–McCurley Index Calculus) vs Prime-Field Elliptic Curves `E(F_p)` (`PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225`)

- **Study ID:** `PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225`
- **Expspec ID:** `EXP-PCHM-001`
- **Branch:** `research/prime-classgroup-hafner-mccurley-vs-ec-norm-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, count, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `0` clippy warnings under `-D warnings`, `cargo test --release < 2 s`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` constructive `0-sorry` theorems, `lake build < 15 s`).

## 1. Scientific Research Questions

Why do imaginary quadratic ideal class groups $\mathrm{Cl}(\Delta)$ admit genuine subexponential $L_{|\Delta|}[1/2]$ discrete-logarithm index calculus (Hafner–McCurley), whereas prime-order elliptic curves $E(\mathbb{F}_p)$ remain trapped at the generic $\Omega(\sqrt{N})$ Pollard-$\rho$ barrier despite having imaginary quadratic endomorphism rings $\mathrm{End}(E) = \mathcal{O}_K$ of negative discriminant $\Delta_E = t^2 - 4p$?

We audit this contrast across four strictly pre-registered panels:

- **Q1 (Live Positive Control A — Exact `Cl(Delta)` Binary Quadratic Form Arithmetic, Prime-Form Norm Factorization, & Live Sub-Rho Hafner–McCurley IC, `16b..36b` `|Delta|`):**
  Does our zero-dependency exact `i128` binary quadratic form engine achieve `100%` associative/commutative Gauss composition, `100%` exact Lagrange reduction (`|b| <= a <= c`, `3 a^2 <= |Delta|`), `100%` exact reduced-form prime-ideal factorization (`prod P_i^{+-e_i} == f`), and a genuine **live sub-rho scaling win** (`alpha_HM < 0.38 < 0.50 = alpha_rho`) beating matched `Cl(Delta)` `<-1>`-inversion `W = 16` Pollard $\rho$ in **both** group operations AND wall-clock time at upper bit-sizes (`28b..36b`) with `100%` verified `g^{k_rec} == h` `[pcc:unverified]`?
- **Q2 (Live Positive Control B — Exact `End(E) = O_K` Principal-Ideal Commutativity on Prime-Order `E(F_p)`):**
  Across `16` prime-order CM curves spanning four explicit small-discriminant endomorphism rings ($\Delta_K \in \{-3, -4, -11, -19\}$: `j = 0` cubic automorphism $\phi$, `j = 1728` quartic automorphism $\psi$, `j = -32768` degree-`3` Vélu endomorphism $\alpha_3$, and `j = -884736` degree-`5` Vélu endomorphism $\alpha_5$, `14b..20b`), do `100.0%` of principal-ideal endomorphisms $\alpha = u + v \alpha_K \in \mathcal{O}_K$ satisfy exact commutativity $\alpha(Q) == [k]\alpha(P) == [\lambda_\alpha] Q$ with exact linear-system **`rank_gain = 0`** (`0` independent linear equations for $k$) `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field `E(F_p)` Audit — Multiplicative Norm Homomorphism Decoupling & Head-to-Head Benchmarks, `12b..20b`, `32` Prime-Order Curves):**
  1. Comparing **`>= 50,000` `B`-smooth reduced forms in `Cl(Delta)`** against **`>= 50,000` `B`-smooth `x`-coordinate points on `32` prime-order `E(F_p)` curves (`12b..20b`)**: does `Cl(Delta)` exhibit **`100.0%`** exact prime-form multiplicative-to-group match while `E(F_p)` exhibits **`~0.0%`** (consistent with uniform `1/N` chance) despite `x([k]G)` obeying Dickman smoothness density **`~1.00x`** `[pcc:unverified]`?
  2. Does filtering `E(F_p)` points for `B`-smooth `x`-coordinates yield **`~1.00x`** null enrichment (`|Z| < 2`) on Semaev `S_3` 2-split relations compared to non-smooth `x`-coordinates across `32` prime-order curves `[pcc:unverified]`?
  3. In live `100%`-verified end-to-end head-to-end DLP benchmarks, does `Cl(Delta)` Hafner–McCurley IC (`alpha < 0.38`) beat `Cl(Delta)` `<-1>`-rho (`alpha ~ 0.50`) while prime-order `E(F_p)` `m = 2` Semaev `S_3` IC (`alpha >= 0.65..1.00`) loses on **`100%`** (`32/32`) of curves to `E(F_p)` `<-1>`-inversion `W = 16` Pollard $\rho$ (`alpha ~ 0.50`) `[pcc:unverified]`?
- **Q4 (Core Lean 4 `v4.34.1` Formalization):**
  Can we prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 80` theorems, `0 sorry`, `lake build < 15 s`, standard axioms only) exact `SL_2(Z)` binary quadratic form discriminant invariance (`T_k`, `S`, `N`, general `GL_2(Z)`), the exact Lagrange reduction bound (`3 a^2 <= |Delta|`), exact Dirichlet norm multiplicativity and `Cl(Delta)` prime-form factorization soundness, the Endomorphism Commutativity / Zero-Information Theorem (`rank_gain = 0`), and the exact prime-field `m = 2` `Omega(p^{2/3})` vs `O(sqrt(p))` separation theorem `[pcc:unverified]`?

## 2. Panel 1: Live Positive Control A — Exact `Cl(Delta)` Arithmetic & Hafner–McCurley IC (`16b..36b`)

### 2.1 Fundamental Discriminant Corpus (`16` Discriminants, `16b..36b`)
Deterministically sampled from `SEEDS.json` (`panel1_disc_gen`) across bit-lengths:
`[16, 18, 20, 22, 24, 26, 28, 28, 30, 30, 32, 32, 34, 34, 36, 36]`.
For each target bit-length $b$, sample the first prime $p \equiv 7 \pmod 8$ in the deterministic seeded stream with exact bit-length $b$ ($2^{b-1} < p < 2^b$) such that the fundamental discriminant $\Delta = -p \equiv 1 \pmod 8$ has:
- Strictly **prime** class number $q = h(\Delta) = \mathrm{ord}(g)$ (certified by exact BSGS order finding + Miller–Rabin primality + generator verification $g^q = 1, g \neq 1$, plus exhaustive class-group order cross-check on small discriminants),
- $q \ge 2^{\lfloor b/2 \rfloor - 1}$ so $\mathrm{ord}(g)$ scales cleanly across `~9b..21b` as $|\Delta|$ spans `16b..36b`.

### 2.2 Exact Binary Quadratic Form Engine & Verification Gates
- Forms $(a, b, c) \in \mathbb{Z}^3$ (`i128`) with $b^2 - 4 a c = \Delta < 0$, $a > 0$, $\gcd(a, b, c) = 1$.
- **Lagrange Reduction:** iterative $b$-normalization (`-a < b <= a`) and swap `(a, b, c) -> (c, -b, a)` until `|b| <= a <= c` (and `a == c => b >= 0`), enforcing `3 a^2 <= |Delta|`.
- **Dirichlet / Gauss Composition:** exact Bezout reduction `d = gcd(a_1, a_2, (b_1 + b_2)/2)` yielding `a_3 = (a_1/d)(a_2/d)`, exact `b_3`, `c_3 = (b_3^2 - Delta)/(4 a_3)`, followed by Lagrange reduction.
- **Group-Law Audit:** `200` random triples per discriminant (`3,200` triples total) verifying associativity `(f_1 * f_2) * f_3 == f_1 * (f_2 * f_3)`, commutativity `f_1 * f_2 == f_2 * f_1`, identity `f * 1 == f`, inversion `f * f^{-1} == 1`, and discriminant invariance.
- **Prime-Form Norm Factorization Audit:** across all `16` discriminants, harvest `3,200` `B`-smooth reduced forms per discriminant (`51,200` total smooth reduced forms) and verify `100.0%` exact recomposition $\prod_i P_i^{s_i e_i} == f$ in $\mathrm{Cl}(\Delta)$.

### 2.3 Cold End-to-End DLP Solvers (`4` Targets per Discriminant = `64` Matched Pairs)
For each discriminant and each of `4` deterministic scalar-blind targets $h = g^{k_{\text{secret}}}$ ($k_{\text{secret}} \in [2, q-2]$), run TWO fresh cold end-to-end solvers:
1. **`cl_hafner_mccurley_ic` (Live Cold `L_{|Delta|}[1/2]` Index Calculus):**
   - Factor base $\mathcal{F}_B = \{P_p : p \le B,\; (\Delta / p) = 1\}$ with $B$ set deterministically as a function of $|\Delta|$ (pre-registered formula in `SEEDS.json`: $B = \max(17, \lfloor c_B \exp(0.5 \sqrt{\ln|\Delta| \ln\ln|\Delta|}) \rfloor)$).
   - 1-step random walk $f = g^r$ (using a deterministic small step table) testing `f.a` for $B$-smoothness via trial division over $\mathcal{F}_B$; every smooth form is certified via exact prime-form recomposition $\prod P_i^{s_i e_i} == f$.
   - Collect $|\mathcal{F}_B| + 6$ linearly-independent smooth relations, solve the exact sparse/Gaussian linear system modulo prime $q = \mathrm{ord}(g)$ to recover all factor-base logs $x_i = \log_g(P_i)$ (verified `g^{x_i} == P_i`), then harvest one smooth target relation $g^r \cdot h = \prod P_i^{s_i e_i}$ to recover $k_{\text{rec}} = (\sum s_i e_i x_i - r) \bmod q$.
   - Charge **every** group composition (walk setup, walk steps, target search) AND full wall-clock time (including trial division and linear algebra) honestly, and verify $g^{k_{\text{rec}}} == h$.
2. **`cl_pollard_rho_neg_w16` (Matched `Cl(Delta)` `<-1>`-Inversion `W = 16` Pollard $\rho$):**
   - Exact equivalence-class `<-1>`-inversion walk canonicalizing $(a, b, c) \sim (a, -b, c)$ to $b \ge 0$, `W = 16` precomputed step multipliers $S_j = g^{\alpha_j} h^{\beta_j}$, deterministic fruitless-2-cycle squaring escape, Brent cycle detection, verifying $g^{k_{\text{rec}}} == h$ on `100%` of solves.
- Fit OLS log-log exponents $\hat{\alpha}_{\text{HM}}$ and $\hat{\alpha}_\rho$ (against $\log_2(\mathrm{ord}(g))$ and $\log_2|\Delta|$) with `95%` CIs on both group ops and wall-clock time (`ms`).

## 3. Panel 2: Live Positive Control B — Exact `End(E) = O_K` Principal-Ideal Commutativity (`16` CM Curves)

- Sample `16` prime-order CM curves (`4` curves each at `14, 16, 18, 20` bits across `4` CM families):
  1. $\Delta_K = -3$ (`j = 0`, $y^2 = x^3 + B_c$, explicit cubic automorphism $\phi(x, y) = (\beta x, y)$),
  2. $\Delta_K = -4$ (`j = 1728`, $y^2 = x^3 + A x$, explicit quartic automorphism $\psi(x, y) = (-x, i y)$),
  3. $\Delta_K = -11$ (`j = -32768`, explicit degree-`3` Vélu endomorphism $\alpha_3: E \to E$ composed with isomorphism $E' \xrightarrow{\sim} E$),
  4. $\Delta_K = -19$ (`j = -884736`, explicit degree-`5` Vélu endomorphism $\alpha_5: E \to E$ composed with isomorphism $E' \xrightarrow{\sim} E$).
- For each curve, verify the characteristic polynomial of $\alpha_K$ on $E(\mathbb{F}_p)$, extract exact eigenvalue $\lambda_K \in \mathbb{F}_N$, and across `10` random targets $Q = [k]P$ and `8` principal ideals $\alpha = u + v \alpha_K$ (`1,280` total checks):
  - Verify $\alpha(Q) == [k]\alpha(P)$ and $\alpha(Q) == [u + v \lambda_K \bmod N] Q$ (`100.0%`),
  - Construct the augmented linear system over $\mathbb{F}_N$ from `[k]P = Q` and all principal-ideal equations, compute exact matrix rank over $\mathbb{F}_N$, and verify **`rank_gain == 0`** (`100.0%`).

## 4. Panel 3: Core Cold Prime-Field `E(F_p)` Audit (`32` Prime-Order Curves, `12b..20b`)

### 4.1 Prime-Order Ordinary Curve Corpus (`32` Curves)
Deterministically sampled from `SEEDS.json` (`panel3_curve_gen`) across bit-lengths:
`[12, 12, 12, 12, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18, 19, 19, 19, 19, 20, 20, 20, 20]`.
Every curve satisfies: $N = \#E(\mathbb{F}_p)$ strictly prime, $N \neq p$ (non-anomalous), $j(E) \notin \{0, 1728\}$, non-singular discriminant.

### 4.2 Smoothness-to-Relation Homomorphism Contrast (`51,200` `Cl(Delta)` vs `51,200` `E(F_p)`)
- **Dickman Smoothness Density Audit on `E(F_p)`:** Using smoothness bound $B_{\text{ec}}(p)$ (`B` chosen so smooth density is `~10%..25%`), measure the fraction of sampled `E(F_p)` points $P = [r]G$ whose integer-lifted $x$-coordinate $x(P) \in \{1, \dots, p-1\}$ is $B_{\text{ec}}$-smooth vs matched uniform integers in $[1, p-1]$ (`ratio ~ 1.00x`, pooled `|Z| < 2`).
- **Multiplicative-to-Additive Homomorphism Test (`51,200` Smooth-`x` Points):** Across `32` curves (`1,600` smooth-$x$ points/curve = `51,200` points total), map each small prime $q_i \le B_{\text{ec}}$ canonically to a curve point $R_{q_i} \in E(\mathbb{F}_p)$ (its on-curve lift `(q_i, y_{q_i})` when $q_i^3 + A q_i + B_c$ is a quadratic residue, else deterministic hash-to-curve point) and test whether $x(P) = \prod q_i^{e_i}$ implies $P = \sum_i e_i R_{q_i}$ (canonical sign) or $P = \sum_i \pm e_i R_{q_i}$ (any sign vector) — directly contrasted against **`100.0%` (`51,200/51,200`)** exact prime-form factorization in `Cl(Delta)`.
- **`B`-Smooth `x`-Coordinate Enrichment on `S_3` 2-Split Relations:** On each of the `32` curves, define factor base $\mathcal{F}$ of size $F = \lceil 0.55 \sqrt{N} \rceil$ (so 2-split hit probability is `~15%..30%`, providing high statistical power), test `1,600` `B`-smooth-$x$ points vs `1,600` non-smooth-$x$ points per curve (`51,200` vs `51,200` probes) for $m = 2$ splits $P = \pm P_i \pm P_j$ ($P_i, P_j \in \mathcal{F}$), and compute the exact enrichment ratio and two-proportion Z-score (pooled and per-curve).

### 4.3 Live Head-to-Head End-to-End `E(F_p)` DLP Benchmarks (`12b..20b`, `100%` Verified)
On all `32` prime-order curves:
1. **`ec_pollard_rho_neg_w16` (`4` targets/curve = `128` verified solves):** `<-1>`-inversion canonicalizing $(x, y) \sim (x, -y)$ to `y <= p/2`, `W = 16` step table, deterministic fruitless-2-cycle doubling escape, Brent cycle detection, verifying `[k_rec]G == Q`.
2. **`ec_s3_m2_ic` (`1` full cold solve/curve = `32` verified solves):** Optimal `m = 2` Semaev `S_3` Index Calculus with factor base size $F = \lceil N^{1/3} \rceil$, exact pair-table indexing of $\pm P_i \pm P_j$ (`O(N^{2/3})` optimal complexity!), algebraic certification of $S_3(x(P_i), x(P_j), x(R)) == 0$ on `100%` of collected relations, exact Gaussian elimination modulo $N$ recovering all factor-base logs and target scalar $k_{\text{rec}}$, verifying `[k_rec]G == Q`.
- Report OLS log-log scaling slopes (`ops` and `wall_ms`) with `95%` CIs directly juxtaposed alongside Panel 1's `cl_hafner_mccurley_ic` and `cl_pollard_rho_neg_w16`.

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization

- File: `lean/ClassGroupHafnerMcCurleyVsEcNorm.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 80` constructive `0-sorry` theorems, `lake build < 15 s`, standard axioms only).
- Sections: (1) Exact `SL_2(Z)`/`GL_2(Z)` binary quadratic form discriminant invariance (`T_k`, `S`, `N`), (2) Exact Lagrange reduction bound `3 a^2 <= |Delta|` and reduction termination, (3) Exact Dirichlet norm multiplicativity and `Cl(Delta)` prime-form factorization / index-calculus relation soundness, (4) Exact `End(E)` Commutativity & Zero-Information / `rank_gain = 0` Theorem, (5) Multiplicative norm obstruction on `E(F_p)` and exact `m = 2` `Omega(p^{2/3})` vs `O(sqrt(p))` separation (`4 (F^2 + T)^3 >= 27 N^2`).

## 6. Invalidating & Censoring Conditions
- Any failed `Cl(Delta)` group-law check, prime-form factorization mismatch, or DLP verification failure invalidates Panel 1.
- Any CM endomorphism commutativity failure or nonzero `rank_gain` invalidates Panel 2.
- Any `E(F_p)` DLP verification failure or `S_3 != 0` relation mismatch invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
