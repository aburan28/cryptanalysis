# Protocol: Prime-Field Elliptic DLP Interpolation Degree, Monomial Sparsity, Padé Rational Reconstruction & Algebraic Immunity (`PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225`)

- **Study ID:** `PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225`
- **Expspec ID:** `EXP-PIDLWP-001`
- **Branch:** `research/prime-interpolation-degree-lange-winterhof-pade-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, Z-score, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` theorems, `0 sorry`), public synthetic curves and planted algebraic controls only.

## 1. Research Questions

Lange and Winterhof (2002) proved linear lower bounds on the degree of univariate polynomials interpolating the discrete logarithm $f(x([k]G)) = k$ on elliptic curves $E(\mathbb{F}_p)$. A natural cryptanalytic question is whether univariate interpolation, sparse polynomial recovery, Extended-Euclidean **Padé rational reconstruction** $P(x)/Q(x) = k$, or low-degree Boolean annihilators (**algebraic immunity** of $\mathrm{LSB}(k)$ or $\mathrm{MSB}(k)$) expose any exploitable low-degree or sparse algebraic shortcut on cold prime-order elliptic curves $E(\mathbb{F}_p)$ when compared directly against exact low-degree controls and the classical $\mathbb{F}_p^*$ index polynomial.

- **Q1 (Live Positive Control A — Exact Recovery of Low-Degree, Rational, & Sparse Controls):** Do our zero-dependency Rust `F_p[X]` Newton/Lagrange interpolator, Extended-Euclidean Padé rational reconstructor, and exact Vandermonde algebraic-immunity annihilator engine achieve `100%` exact $O(1)$-degree recovery on (i) additive $\mathbb{F}_p$ DLP $x = k g \bmod p$ ($\deg f = 1$, $|\mathrm{supp}(f)| = 1$), (ii) planted low-degree rational maps $y = P(x)/Q(x)$ ($\deg P, \deg Q \le 4$, exact Padé reconstruction from $M \ge 10$ samples giving $O(1)$ per-target solving beating Pollard $\rho$ by $\ge 100\times$–$10{,}000\times$), and (iii) planted $4$-term sparse polynomials ($|\mathrm{supp}(f)| = 4$ out of $M = 128$) `[pcc:unverified]`?
- **Q2 (Live Positive Control B — Classical $\mathbb{F}_p^*$ Index Polynomial vs Full-Curve `E(F_p)` Interpolation):** Across `12` primes $p \in [101, 521]$, does the exact closed-form $\mathbb{F}_p^*$ index polynomial $f(x) = \sum_{j=1}^{p-2} (1 - g^j)^{-1} x^j$ (and equivalently $f_{0..p-2}(x) = -1 - \sum_{j=1}^{p-2} (1 - g^{-j})^{-1} x^j$) match exact Lagrange interpolation coefficient-by-coefficient (`100%`), with exact $\deg = p - 2$ and `100.0%` nonzero density on terms $1 \dots p-2$; and how does this compare to exact full canonical half-curve $E(\mathbb{F}_p)$ interpolation ($M = (N-1)/2$) across `16` prime-order curves (`7b..11b`) `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field `E(F_p)` Audit — Degree, Sparsity, Padé Rational Complexity & Algebraic Immunity):** Across `35` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`), do subset Lagrange interpolation ($M \in \{32, 64, 128, 256, 512\}$ for contiguous $k$, random-subset $k$, $\mathrm{LSB}(k)$, and $\mathrm{MSB}(k)$), EEA Padé rational reconstruction ($M \in \{32, 64, 128, 256\}$), and exact Vandermonde algebraic immunity ($M \in \{64, 128, 256\}$ for $\mathrm{LSB}(k)$ and $\mathrm{MSB}(k)$) exhibit maximal linear complexity ($\deg(f) \ge M - 2$ on $> 99.5\%$, $|\mathrm{supp}(f)|/M \approx 1 - 1/p$ with $\max |Z| < 2$ vs matched uniform-random permutations, $\min(\deg P + \deg Q) \ge M - 2$ on `100%`, and $\mathrm{AI} = \min(|S_0|, |S_1|) \approx M/2$ on `100%`) `[pcc:unverified]`?
- **Q4 (End-to-End Live Solver Comparison):** On `21` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`, `100%` verified $[k_{\mathrm{rec}}]G = Q$), how do cold $\langle -1 \rangle$-negation-map Pollard $\rho$ ($W = 16$, $\alpha \approx 0.50$), `lagrange_interp_solver`, `pade_rational_solver`, and `planted_rational_control` ($O(1)$) compare in exact `fmul`, `ops30`, wall-clock nanoseconds, and OLS log-log scaling exponents `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can we constructively prove in core Lean 4 (`v4.34.1`, `>= 80` theorems, `0 sorry`, standard axioms only, `< 15 s` build) polynomial root-count & Lagrange uniqueness, Padé rational uniqueness & complexity lower bounds, exact algebraic immunity $\mathrm{AI} \ge M/2$ for balanced predicates, and the Lange–Winterhof shift-invariant $\Omega(M)$ degree lower bound for both polynomial and rational ECDLP representations via Weierstrass chord norm parity `[pcc:unverified]`?

## 2. Panel 1: Live Positive Control A — Exact Polynomial, Rational & Sparse Recovery

Deterministically generate `12` prime fields spanning `12b..18b` (`[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 18, 18]` from `SEEDS.json`):

1. **Additive $\mathbb{F}_p$ DLP Control (`12` primes):** Sample nonzero generator $g \in \mathbb{F}_p^*$ and $M = 32$ distinct scalars $k_i \in \mathbb{F}_p$ with $x_i = k_i g \bmod p$. Exact Newton/Lagrange interpolation must recover $f(X) = g^{-1} X$ with exact $\deg(f) = 1$, $|\mathrm{supp}(f)| = 1$, and `100%` exact $O(1)$ recovery ($1$ `fmul`) on `64` unseen targets.
2. **Planted Low-Degree Rational Map Control (`12` primes):** Sample coprime polynomials $P, Q \in \mathbb{F}_p[X]$ with $\deg P, \deg Q \in \{2, 3, 4\}$ ($\deg P + \deg Q \le 8$, monic $Q$). Draw $M = 12$ distinct points $x_i \in \mathbb{F}_p$ with $Q(x_i) \ne 0$ and $y_i = P(x_i)/Q(x_i)$. Exact Extended-Euclidean Padé reconstruction on $(V(X), f(X))$ must recover exact $(P_{\mathrm{rec}}, Q_{\mathrm{rec}})$ with $\deg P_{\mathrm{rec}} + \deg Q_{\mathrm{rec}} = \deg P + \deg Q$, matching $P/Q$ on `100%` of `64` unseen holdout points in $O(1)$ time ($\le 12$ `fmul` + $1$ `finv` per target). Also benchmark one-shot and amortized evaluation speedup against `18b`–`28b` $\sqrt{N}$ Pollard $\rho$ cost.
3. **Planted Sparse $4$-Term Polynomial Control (`12` primes):** Sample $t = 4$ distinct exponents $0 \le e_1 < e_2 < e_3 < e_4 < 128$ with nonzero coefficients $c_j \in \mathbb{F}_p^*$. Exact Newton/Lagrange interpolation on $M = 128$ distinct points must recover exact $|\mathrm{supp}(f)| = 4$ (density `4/128 = 0.03125`) and match `100%` of `32` unseen holdout evaluations.

## 3. Panel 2: Live Positive Control B — Classical $\mathbb{F}_p^*$ Index Polynomial vs Full-Curve `E(F_p)`

1. **Exact $\mathbb{F}_p^*$ Index Polynomial (`12` primes `p in [101, 521]`):** For each prime $p$ and its smallest primitive root $g \in \mathbb{F}_p^*$:
   - Construct the exact closed-form index polynomial $f_{\mathrm{cf}}(X) = \sum_{j=1}^{p-2} (1 - g^j)^{-1} X^j$ interpolating $(g^k, k \bmod p)$ for $k \in \{1, \dots, p-1\}$ (and verify the twin identity $f_{0..p-2}(X) = -1 - \sum_{j=1}^{p-2} (1 - g^{-j})^{-1} X^j$ for $k \in \{0, \dots, p-2\}$).
   - Independently compute $f_{\mathrm{lag}}(X)$ via exact $O((p-1)^2)$ Newton/Lagrange interpolation on all $p - 1$ elements of $\mathbb{F}_p^*$.
   - Verify `100%` coefficient-by-coefficient equality $f_{\mathrm{lag}} = f_{\mathrm{cf}}$, exact $\deg(f) = p - 2$, and exact `100.0%` nonzero density on monomials $X^1 \dots X^{p-2}$.
2. **Full Canonical Half-Curve `E(F_p)` Interpolation (`16` prime-order curves `7b..11b`):**
   - Generate `16` prime-order short-Weierstrass curves $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ ($j \notin \{0, 1728\}$, prime order $N = \#E(\mathbb{F}_p)$) spanning `7b..11b`.
   - Enumerate all $M = (N - 1)/2$ canonical half-curve points $\{(x([k]G), k \bmod p) : 1 \le k \le (N-1)/2\}$ (all $M$ abscissas distinct since $x([k]G) = x([N-k]G)$ is exact 2-to-1 on $E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$).
   - Compute exact full-curve Lagrange interpolation polynomial $f(X)$ and EEA Padé minimal total degree $\min(\deg P + \deg Q)$, comparing $\deg(f)/(M-1)$, $|\mathrm{supp}(f)|/M$, and Padé ratio $(\deg P + \deg Q)/(M-1)$ directly against $\mathbb{F}_p^*$ and matched uniform-random permutations.

## 4. Panel 3: Core Cold Prime-Field `E(F_p)` Audit (`35` Curves, `12b..18b`)

Generate `35` cold prime-order $E(\mathbb{F}_p)$ curves (`5` curves each at `b in {12, 13, 14, 15, 16, 17, 18}`, `j not in {0, 1728}`, verified prime order $N$):

1. **Subset Lagrange Interpolation (`M in {32, 64, 128, 256, 512}`, `175` curve-size pairs):**
   - For every curve and every $M$, evaluate four exact targets plus matched uniform-random permutation null:
     - `k_contig`: contiguous scalar run $k \in \{1, \dots, M\}$ (directly exercising Lange–Winterhof shift invariance),
     - `k_random`: random subset of $M$ distinct scalars in $\{1, \dots, (N-1)/2\}$,
     - `lsb_k`: $\mathrm{LSB}(k) = k \bmod 2$ on the random half-curve subset,
     - `msb_k`: $\mathrm{MSB}(k) = \mathbf{1}[k > (N-1)/4]$ on the random half-curve subset,
     - `rand_null`: uniformly shuffled permutation of the same $y$-values on the exact same $x$-coordinates.
   - Record exact $\deg(f)/(M-1)$, indicator $\deg(f) \ge M - 2$, nonzero monomial density $|\mathrm{supp}(f)|/M$, and exact two-sample Z-scores comparing each `E(F_p)` target against `rand_null`.
2. **Exact EEA Padé Rational Complexity (`M in {32, 64, 128, 256}`, `140` curve-size pairs):**
   - On `k_contig`, `k_random`, and `rand_null` (plus `lsb_k` and `msb_k` at $M = 64$), compute the vanishing polynomial $V(X) = \prod_{i=0}^{M-1} (X - x_i)$ and run exact Extended Euclidean Algorithm on $(V, f)$.
   - Across every EEA convergent $(r_k, t_k)$, verify $t_k(x_i) \ne 0$ and $r_k(x_i) = y_i t_k(x_i)$ for all $i = 0, \dots, M-1$, and record exact $\mathrm{pade\_deg} = \min_k (\deg r_k + \deg t_k)$ over all valid rational interpolants.
   - Check fraction with $\mathrm{pade\_deg} \ge M - 2$ and exact Z-score vs `rand_null`.
3. **Exact Algebraic Immunity of `LSB(k)` & `MSB(k)` (`M in {64, 128, 256}`, `210` curve-predicate-size instances):**
   - Partition $S = S_0 \sqcup S_1$ according to $\mathrm{LSB}(k)$ or $\mathrm{MSB}(k)$.
   - Run exact Vandermonde Gaussian elimination over $\mathbb{F}_p$ at degree $d = \min(|S_0|, |S_1|) - 1$ to certify full column rank (`d + 1`, zero nontrivial annihilator of degree $< \min(|S_0|, |S_1|)$) and verify exact construction of the minimal annihilator $V_{S^*}(X) = \prod_{x \in S^*} (X - x)$ of degree $\mathrm{AI} = \min(|S_0|, |S_1|)$.
   - Report exact $\mathrm{AI}/M$ and verification rate `AI == min(|S_0|, |S_1|)`.

## 5. Panel 4: End-to-End Live Solver Comparison (`21` Curves, `12b..18b`)

On `21` cold prime-order curves (`3` per bit-length `12..18b`, indices in `SEEDS.json`), compare four live solvers under a unified counted $\mathbb{F}_p$ arithmetic engine (`fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ns`) with `100%` exact solution verification:

1. **`rho_neg_w16` ($\langle -1 \rangle$-Negation-Map Pollard $\rho$, $W = 16$, $O(1)$ RAM):** Canonical $y \le (p-1)/2$ negation-map equivalence class with stateless 2-cycle avoidance and Brent cycle detection across `4` deterministic targets per curve (`84` verified $[k_{\mathrm{rec}}]G = Q$ solves).
2. **`lagrange_interp_solver` ($\Omega(N)$ samples + Lagrange probes):** Collects canonical half-curve samples $(x([k]G), k)$ while probing exact Newton/Lagrange interpolation at $M \in \{16, 32, 64, 128, 256\}$ against $x(Q)$ (`[±f_M(x_Q)]G == Q`). When every sub-linear polynomial probe fails, continues sampling until $x([k]G) = x(Q)$, recovering exact $k_{\mathrm{rec}}$ (`[k_rec]G == Q`).
3. **`pade_rational_solver` ($\Omega(N)$ samples + EEA Padé probes):** Same protocol using exact EEA Padé rational reconstruction $(P_M, Q_M)$ at $M \in \{16, 32, 64, 128, 256\}$ (`[±P_M(x_Q)/Q_M(x_Q)]G == Q`), falling back to continued half-curve sampling until $x([k]G) = x(Q)$ (`[k_rec]G == Q`).
4. **`planted_rational_control` ($O(1)$ Padé recovery):** Runs the exact same `pade_rational_solver` on a planted degree $(4, 4)$ rational function over the same prime field $\mathbb{F}_p$, succeeding immediately at $M = 10$ samples and solving subsequent targets in exact $O(1)$ operations (recording both fit-plus-solve and per-target evaluation cost).

Fit OLS $\log_2(\text{metric}) = \hat{\alpha} \log_2(N) + \hat{\beta}$ with `95%` confidence intervals (`t_{0.975, df=19} = 2.0930`) on `fmul`, `ops30`, and `wall_ns`.

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- File: `lean/LangeWinterhofPade.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 80` theorems, `0 sorry`, standard axioms only).
- Formally proves: (1) field and polynomial algebra over arbitrary `FieldOp F`, (2) Factor Theorem, Root-Count Bound, and Lagrange Interpolation Uniqueness, (3) Padé Rational Uniqueness, Cross-Multiplication Annihilation, Boolean Rational Lower Bound, and EEA Degree-Sum Invariant, (4) Exact Algebraic Immunity Lower Bound ($\mathrm{AI} \ge \min(|S_0|, |S_1|) \ge M/2$ for balanced predicates), (5) Lange–Winterhof Shift-Invariant $\Omega(M)$ Degree Lower Bound via cubic Weierstrass chord norm parity (`A^2 - C * B^2 != 0` for `deg C = 3`), and (6) $O(1)$ vs $O(N^{1/2})$ vs $\Omega(N)$ solver separation.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 control recovery failure (`< 100%`) invalidates the polynomial/Padé/annihilator engine.
- Any Panel 2 coefficient mismatch between closed-form $\mathbb{F}_p^*$ index polynomial and Lagrange interpolation invalidates Panel 2.
- Any Panel 3 algebraic immunity Vandermonde rank discrepancy or Padé verification failure invalidates Panel 3.
- Any Panel 4 solver failing `[k_rec]G == Q` (or holdout match on planted rational control) invalidates Panel 4.
- Any `sorry`, custom axiom, or `native_decide` invalidates the Lean 4 formalization.
