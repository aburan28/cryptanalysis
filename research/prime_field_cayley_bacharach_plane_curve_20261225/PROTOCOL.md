# Protocol: Projective Plane-Curve Interpolation (`d = 1, 2, 3`), Cayley–Bacharach Rigidity, & `Omega(p)` / Semaev `S_3` Reduction on Prime-Field `E(F_p)` (`PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225`)

- **Study ID:** `PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225`
- **Expspec ID:** `EXP-PPCB-001`
- **Branch:** `research/prime-cayley-bacharach-plane-curve-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, `>= 105` theorems), public synthetic prime-order curves only.

## 1. Core Scientific Question

On a short-Weierstrass elliptic curve $E: y^2 = x^3 + A x + B$ over a prime field $\mathbb{F}_p$, intersecting $E$ with a projective plane curve $C_d(X, Y, Z) = 0$ of degree $d \ge 1$ yields a principal divisor of degree $3d$ summing to $\mathcal{O}$ in $E(\mathbb{F}_p)$:
- **$d = 1$ (Secant Line):** $2$ points $P_1, P_2$ uniquely determine $P_3$ with $P_1 + P_2 + P_3 = \mathcal{O}$.
- **$d = 2$ (Conic):** $5$ points $P_1, \dots, P_5$ uniquely determine a conic via a $5 \times 6$ linear system, yielding $P_6$ with $\sum_{i=1}^6 P_i = \mathcal{O}$.
- **$d = 3$ (Cayley–Bacharach Cubic):** $8$ points $P_1, \dots, P_8$ span a $2$-dimensional pencil of cubics in $\mathbb{P}^2$ ($1$-dimensional modulo $E$, i.e. $8 \times 9$ nullspace in $\mathcal{L}(9\mathcal{O}) = \operatorname{span}\{1, x, x^2, x^3, x^4, y, xy, x^2y, x^3y\}$), all sharing the unique $9$th point $P_9$ with $\sum_{i=1}^9 P_i = \mathcal{O}$.
- **$1$-Parameter Pencils ($3d - 2$ Fixed Points):** Fixing $4$ points ($d = 2$) or $7$ points ($d = 3$) produces a $1$-parameter pencil $C_0 + t C_1 = 0$ intersecting $E$ in $2$ residual points $(P_a(t), P_b(t))$.

We test rigorously across five experimental and formal panels whether higher-degree plane-curve interpolation ($d = 2$ conics, $d = 3$ Cayley–Bacharach cubics, or their $1$-parameter pencils) accelerates index-calculus relation harvesting beyond $O(\sqrt{N})$ on cold prime-order $E(\mathbb{F}_p)$, or whether Bézout / Cayley–Bacharach rigidity locks:
1. the $1$-residual hit rate strictly at $|B| / p$ (forcing $\Omega(p)$ harvest trials, completely independent of $d$ and $|B|$),
2. the $2$-residual pencil hit rate strictly at $(|B|/p)^2 / 2$ via exact algebraic equivalence to Semaev $S_3(x_a, x_b, x_{\text{sum}}) = 0$, and
3. both per-trial interpolation cost ($O(d^3)$) and sparse $\mathbb{F}_N$ linear-algebra row weight ($3d$) + rigid $2$-core fraction strictly increasing with $d$ `[pcc:unverified]`.

## 2. Panel 1 — Positive Control A: Exact Zero-Dep $\mathbb{P}^2$ Plane-Curve Interpolation (`28` Prime-Order Curves `12b..18b`)

### 2.1 Prime-Order Curve Corpus (`28` Curves)
Deterministically sampled from `SEEDS.json` (`panel1_curve_gen`), `4` curves per bit-length across `[12, 13, 14, 15, 16, 17, 18]` bits. Every curve $E: y^2 = x^3 + A x + B$ over prime $\mathbb{F}_p$ satisfies:
- $2^{b-1} \le p < 2^b$ prime,
- $N = \#E(\mathbb{F}_p)$ strictly prime with $N \ne p$ (non-anomalous),
- $4 A^3 + 27 B^2 \not\equiv 0 \pmod p$ and $j(E) \notin \{0, 1728\}$,
- Generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ and cold deterministic scalar-blind target $Q = [k_{\text{secret}}] G$ with $k_{\text{secret}} \in [2, N - 2]$.

### 2.2 Exact Geometric-Algebraic Parity & Cayley–Bacharach Uniqueness
On every curve ($28$ curves total), sample distinct-abscissa affine tuples and execute exact zero-dep $\mathbb{F}_p$ interpolation:
- **`d = 1` Secant Lines (`100`/curve = `2,800` checks):** Given $P_1, P_2$, solve the line $y = m x + c$, extract $P_3$, verify $P_1 + P_2 + P_3 = \mathcal{O}$ (`2,800/2,800`).
- **`d = 2` Conics (`50`/curve = `1,400` checks):** Given $P_1, \dots, P_5$, solve the exact $5 \times 6$ nullspace for $C_2(x, y) = c_0 x^2 + c_1 x y + c_2 y^2 + c_3 x + c_4 y + c_5 = 0$, rewrite modulo $E$ as $U_2(x) + y V_2(x) = 0$, form $R_2(x) = U_2(x)^2 - (x^3 + Ax + B) V_2(x)^2$ ($\deg \le 6$), divide out $\prod_{i=1}^5 (x - x_i)$ with exact zero remainder, extract $P_6$, and verify $C_2(P_6) = 0$ and $\sum_{i=1}^6 P_i = \mathcal{O}$ (`1,400/1,400`).
- **`d = 3` Cayley–Bacharach Cubics (`20`/curve = `560` checks):** Given $P_1, \dots, P_8$, solve BOTH:
  1. the exact $8 \times 9$ nullspace in the quotient basis $\mathcal{L}(9\mathcal{O}) = \{1, x, x^2, x^3, x^4, y, xy, x^2 y, x^3 y\}$ ($U_3(x) + y V_3(x) = 0$, $\deg U_3 \le 4$, $\deg V_3 \le 3$), forming the degree-$9$ resultant $R_3(x) = U_3(x)^2 - (x^3 + Ax + B) V_3(x)^2$, dividing out $\prod_{i=1}^8 (x - x_i)$ with exact zero remainder, extracting $P_9$, and verifying $\sum_{i=1}^9 P_i = \mathcal{O}$ (`560/560`);
  2. the exact $8 \times 10$ nullspace in the full $10$-monomial $\mathbb{P}^2$ cubic basis $\{1, x, y, x^2, xy, y^2, x^3, x^2y, xy^2, y^3\}$ (verifying nullity $= 2$), selecting two linearly independent non-$E$ cubics $C^{(a)}, C^{(b)}$ through $P_1, \dots, P_8$, independently extracting $P_9^{(a)}$ and $P_9^{(b)}$, and verifying **Cayley–Bacharach $9$-Point Uniqueness**: $P_9^{(a)} = P_9^{(b)} = P_9$ and $C^{(a)}(P_9) = C^{(b)}(P_9) = 0$ (`560/560`, `100.0%`).

## 3. Panel 2 — Positive Control B: Dense-FB Geometric IC Solvability (`12` Small Curves `9b..11b`)

Deterministically sample `12` prime-order curves (`4` each at `9, 10, 11` bits, $N \ne p$). Set a dense signed factor base $B = \{P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\} : x(P) \in X_B\}$ containing $G$ and $Q$ with $|B| = 2 M_{\text{fb}} \approx p / 4$. On all `12` curves, harvest full-rank $3$-ary ($d = 1$), $6$-ary ($d = 2$), and $9$-ary ($d = 3$) relation matrices purely via geometric $\mathbb{P}^2$ interpolation and solve the exact $\mathbb{F}_N$ linear system: verify `12/12` (`100.0%`) exact `[k_rec]G == Q` recovery for ALL THREE degrees (`36/36` verified solves).

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Structural Audit (`28` Cold Curves `12b..18b`)

### 4.1 Panel 3A: Degree-Invariant `1`-Residual Hit Rate (`d = 1, 2, 3`)
On each of the `28` cold curves (`12b..18b`), construct a factor base $B$ with $M_{\text{fb}} = \lfloor (N - 1) / 32 \rfloor$ ($|B| = 2 M_{\text{fb}} \approx p / 16$) and run `1,000` random $1$-residual interpolations per curve per degree (`28,000` per degree = `84,000` total trials). Record:
- Exact hit count `P_{3d} in B` vs uniform expectation $\sum_c 1000 \cdot |B_c| / (N_c - 1)$ (and $|B_c| / p_c$), ratio `obs / thy`, and exact binomial $Z$-score for each $d \in \{1, 2, 3\}$.
- Exact per-trial field operation cost (`fmul`, `finv`, `ops30 = fmul + 30 * finv`).

### 4.2 Panel 3B: `2`-Residual Pencil `S_3` Equivalence (`d = 2` Conic Pencil & `d = 3` Cubic Pencil)
On each of the `28` cold curves, construct a factor base $B$ with $M_{\text{fb}} = \lfloor (N - 1) / 12 \rfloor$ ($|B| = 2 M_{\text{fb}} \approx p / 6$, $(|B|/p)^2 / 2 \approx 1/72$). For each degree $d \in \{2, 3\}$, sample `20` random $(3d - 2)$-tuples from $B$ (`4` points for $d = 2$; `7` points for $d = 3$), compute the exact $2$-dimensional nullspace $\{F_0, F_1\}$, and evaluate `100` random pencil parameters $t \in \mathbb{F}_p$ per tuple (`2,000` trials/curve/degree = `56,000`/degree = `112,000` total). Verify:
- `50` split pairs per curve per degree (`2,800/2,800`, `100.0%`) satisfy exact $P_a(t) + P_b(t) = -Q_{\text{fixed}}$ AND exact vanishing of the 3rd Semaev summation polynomial $S_3(x_a(t), x_b(t), x(Q_{\text{fixed}})) = 0$.
- Empirical unconditional $2$-residual hit rate (`splits && P_a(t) in B && P_b(t) in B`) matches exact $S_3$ density $(|B|/p)^2 / 2$ (`obs / thy`, $Z$-score).

### 4.3 Panel 3C: Exact `3d` Row-Weight & `2`-Core LA Penalty
On each of the `28` cold curves, fix a matched column dimension $M_{\text{match}} = 128$ (or $\min(128, M_{\text{fb}})$) and sample `R = round(0.85 * M_match)` geometric relations per degree $d \in \{1, 2, 3\}$. Measure:
- Exact mean nonzero row weight (`~3.0` vs `~6.0` vs `~9.0` nonzeros/row),
- Exact `2`-core column and row survival fractions after iterative singleton peeling (`deg <= 1`), demonstrating the strictly higher rigid `2`-core lock-in and $2\times$/$3\times$ matrix density penalty for $d = 2, 3$.

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves `12b..18b`)

Compare four exact verified ECDLP solvers head-to-head on identical cold `(E, G, Q)` targets using the unified cost model `fmul_eq = ops30 = fmul + 30 * finv` (counting both $\mathbb{F}_p$ harvest/walk ops and exact $\mathbb{F}_N$ linear-algebra ops):
1. **`pollard_rho_w16_neg`:** Memoryless `2`-cycle-free Teske $W = 16$ adding walk with `<-1>` negation equivalence and Brent cycle detection (`28` curves $\times$ `4` seeds = `112/112` verified solves, $O(1)$ working memory `< 2 KiB`).
2. **`line_d1_ic`:** $d = 1$ secant-line geometric relation harvesting ($M_{\text{fb}} = \lceil 1.25 \sqrt{N} \rceil$ so $\binom{|B|}{2}$ supports full rank) + `2`-core pruning + exact $\mathbb{F}_N$ sparse Lanczos / Gaussian elimination (`28/28` verified solves).
3. **`conic_d2_ic`:** $d = 2$ $6$-point conic interpolation harvesting (generously given compact optimal $M_{\text{fb}} = \max(36, \lceil 2.0 N^{1/3} \rceil)$ so LA overhead is minimal) + `2`-core pruning + exact $\mathbb{F}_N$ elimination (`28/28` verified solves).
4. **`cubic_d3_cayley_bacharach_ic`:** $d = 3$ $9$-point Cayley–Bacharach cubic interpolation harvesting (compact optimal $M_{\text{fb}} = \max(36, \lceil 2.0 N^{1/3} \rceil)$) + `2`-core pruning + exact $\mathbb{F}_N$ elimination (`28/28` verified solves).

Fit OLS log-log scaling exponents $\log_2(\text{metric}) = \hat{\alpha} \log_2(N) + \hat{\beta}$ with deterministic `1,000`-resample bootstrap `95%` confidence intervals (`SEEDS.json`) on `fmul_eq` (`ops30`), `fmul`, and `wall_ms`, plus exact pairwise win rates.

## 6. Panel 5 — Core Lean 4 Formalization (`lean/CayleyBacharachPlaneCurveWall.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `< 15 s` build, `>= 105` public theorems, `0 sorry`, standard axioms only (`#print axioms` verified).
- Machine-checks:
  1. Exact Bézout / Riemann–Roch plane-curve dimension identity: `monomialCount d = (d + 1) * (d + 2) / 2`, `monomialCount d - monomialCount (d - 3) = 3 * d` for all $d \ge 3$, exact `U(x) + y V(x)` quotient dimension `3 * d`, and interpolation DOF `3 * d - 1` (`2, 5, 8, 11, ...`),
  2. Exact abstract abelian-group Cayley–Bacharach $3d$-point uniqueness (`S + P = 0 -> S + P' = 0 -> P = P'`), proving the residual point depends solely on the group sum of the $3d - 1$ fixed points,
  3. Exact degree-independent $1$-residual $\Omega(p)$ harvest wall (`B * p / B = p` exact cancellation of $|B|$, strictly $> \sqrt{p}$ for all $p \ge 2$, invariant in $d$),
  4. Exact $2$-residual pencil reduction to Semaev $S_3$ ($P_a + P_b + Q_{\text{fixed}} = \mathcal{O}$) and $B + 2 p^2 / B$ / `3`-term AM-GM barrier,
  5. Exact $3d$ linear-algebra row-density monotonicity (`d1 < d2 -> 3 * d1 < 3 * d2`) and $O(d^3)$ interpolation cost monotonicity.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 geometric-algebraic parity failure (`sum P_i != O`, nonzero polynomial remainder, or Cayley–Bacharach uniqueness failure) invalidates Panel 1.
- Any Panel 2 dense-FB solve or Panel 4 cold ECDLP solve failing `[k_rec]G == Q` invalidates the corresponding panel.
- Any Panel 3B split pair failing $P_a(t) + P_b(t) = -Q_{\text{fixed}}$ or $S_3(x_a, x_b, x_{\text{sum}}) = 0$ invalidates Panel 3B.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
