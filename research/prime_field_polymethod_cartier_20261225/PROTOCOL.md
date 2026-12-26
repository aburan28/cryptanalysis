# Protocol: Prime-Field Polynomial-Method `L(mO)` Splitting, Guth–Katz Incidence Partitioning & Cartier–Manin / Hasse–Witt Differential Audit (`PRIME-POLYMETHOD-CARTIER-20261225`)

- **Study ID:** `PRIME-POLYMETHOD-CARTIER-20261225`
- **Expspec ID:** `EXP-PMCC-001`
- **Branch:** `research/prime-polymethod-cartier-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, count, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We test three untouched prime-field $E(\mathbb{F}_p)$ algebraic-combinatorial and characteristic-$p$ differential mechanisms on public synthetic prime-order curves:

- **Q1 (Polynomial-Method `L(mO)` Weight Trade-Off & Splitting-Locus Density):** On `32` strictly prime-order $E(\mathbb{F}_p)$ curves (`12..18b`), does forced linear interpolation in $L((B+1)\mathcal{O})$ ever yield sparse ($m \ll B$) relations rather than dense weight-$B$ relations with a unique residual zero $R = -(P_1 + \dots + P_B)$, and does the exact small-$m$ ($m \in \{3, 4, 5\}$) complete-splitting density $N_{\text{split}} / |\mathbb{P}(L(m\mathcal{O}))|$ over factor bases $A \subset E(\mathbb{F}_p)$ match the random heuristic $\binom{B}{m} / p^m$ vs a `planted_collinear_bundle` positive control (`> 100x` excess) `[pcc:unverified]`?
- **Q2 (Guth–Katz / Szemerédi–Trotter Incidence Partitioning):** When $A \subset E(\mathbb{F}_p)$ is partitioned by low-degree algebraic curves $Z(g)$ ($\deg g \in \{2, 3, 4\}$), do cell-restricted elliptic sums $P_i +_E P_j$ concentrate inside low-degree algebraic incidence loci $Z(h)$ ($\deg h \in \{2, 3, 4\}$) above a matched random $B$-subset of $E(\mathbb{F}_p)$, in contrast to an algebraic parabolic/cubic/quartic positive control family in $\mathbb{F}_p^2$ (`> 10x` concentration) `[pcc:unverified]`?
- **Q3 (Cartier–Manin / Hasse–Witt Operator & Deuring Supersingular Distance):** Across `48` ordinary curves (`12..18b`, covering `j = 0`, `j = 1728`, and `generic` stratified by small/medium/large $|t_E| / (2\sqrt{p})$) plus `16` supersingular $y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$) positive-control curves, does the exact $O(p)$ recurrence satisfy $A_p(E) \equiv t_E \pmod p$ on `48/48` (`100%`) and $A_p(E) \equiv 0 \pmod p$ on `16/16` (`100%`) supersingular controls; do Cartier–Manin differential pullbacks and point-localized residue invariants along `24,576` scalar-multiplication points $Q = [k]P$ exhibit any mutual information with $k \bmod 2$, $k \bmod 3$, or $k \bmod N$ quantiles beyond permutation null; and does Deuring supersingular distance $|A_p(E)| / (2\sqrt{p})$ correlate with 3-point relation yield or matched $W = 16$ cycle-free Pollard $\rho$ solve steps `[pcc:unverified]`?
- **Q4 (Core Lean 4 Formalization):** Can we formalize the exact interpolation-vs-sparsity dichotomy, projective complete-splitting density bounds, parabolic/cubic/quartic positive-control identities, characteristic-$p$ Frobenius / Cartier $p$-linearity and Hasse–Witt supersingularity characterization, and $\Omega(\sqrt{N})$ birthday-barrier bounds in zero-dependency Lean 4 (`v4.34.1`, `>= 35` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: `L(mO)` Splitting-Locus Density, Forced Interpolation & Guth–Katz Incidence Partitioning (`12..18b`)

### 2.1 Curve Corpus (`32` Strictly Prime-Order Curves)
Deterministic selection from `SEEDS.json` across bit-lengths $b \in \{12, 13, 14, 15, 16, 17, 18\}$ with strictly prime order $N = \#E(\mathbb{F}_p)$ (`cofactor h = 1`):
- `j = 0` (`8` curves): $y^2 = x^3 + B_c$ over $p \equiv 1 \pmod 3$, schedule `[12, 13, 14, 15, 16, 17, 18, 18]`.
- `generic` (`24` curves): $y^2 = x^3 + A_c x + B_c$ ($j \notin \{0, 1728\}$), schedule `4` curves each at `12..15b`, `3` each at `16..17b`, `2` at `18b`.

### 2.2 Sub-panel 1(a): Forced-Interpolation Regime ($m = B + 1$)
For every curve (`32` curves) and factor-base sizes $B \in \{8, 12, 16, 24, 32\}$ (`160` cells):
1. Sample a canonical factor base $A = \{P_1, \dots, P_B\} \subset E(\mathbb{F}_p)$ with pairwise distinct $x$-coordinates ($y(P_i) \le (p-1)/2$).
2. Construct the exact $B \times (B+1)$ evaluation matrix $M_{i, j} = b_j(P_i)$ over $\mathbb{F}_p$ in the canonical Riemann–Roch pole-order basis of $L((B+1)\mathcal{O}) = \operatorname{span}\{1, x, y, x^2, xy, x^3, \dots\}$ where every $f(x, y) = u(x) + y v(x)$ satisfies $\deg u \le \lfloor (B+1)/2 \rfloor$ and $\deg v \le \lfloor (B-2)/2 \rfloor$.
3. Solve $M c = 0$ via exact Gaussian elimination over $\mathbb{F}_p$; record exact $\operatorname{rank}(M)$ and $\dim \ker(M)$ (theoretical Riemann–Roch value: $\operatorname{rank}(M) = B$, $\dim \ker(M) = 1$ unconditionally).
4. Compute the exact norm polynomial $N(x) = u(x)^2 - (x^3 + Ax + B_c) v(x)^2 \in \mathbb{F}_p[x]$ and divide exactly by $Q_A(x) = \prod_{i=1}^B (x - x(P_i))$:
   - Verify remainder is identically `0`.
   - Extract the unique residual root $x_R$ from the linear quotient (or verify $\deg N = B$ when $\sum_{i=1}^B P_i = \mathcal{O}$), solve $y_R = -u(x_R) v(x_R)^{-1} \bmod p$, and verify $R = (x_R, y_R) \in E(\mathbb{F}_p)$, $f(R) = 0$, and exact group-law identity $P_1 +_E \dots +_E P_B +_E R = \mathcal{O}$.
5. Also verify on all `160` cells that lowering the Riemann–Roch degree to $m = B$ yields $\dim \ker = 0$ whenever $\sum_{i=1}^B P_i \ne \mathcal{O}$, and verify on `32` planted zero-sum controls ($P_B = -(P_1 + \dots + P_{B-1})$) that $m = B$ yields $\dim \ker = 1$ with exact degree-$B$ splitting.

### 2.3 Sub-panel 1(b): Small-$m$ Complete-Splitting Locus ($m \in \{3, 4, 5\}$)
For every curve (`32` curves) and $m \in \{3, 4, 5\}$ (`96` natural cells + `96` positive-control cells):
- Factor-base sizes per bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$:
  - $m = 3$: $B_3 = [32, 48, 64, 96, 128, 192, 256]$
  - $m = 4$: $B_4 = [24, 32, 40, 48, 64, 80, 96]$
  - $m = 5$: $B_5 = [20, 24, 28, 32, 40, 48, 56]$
- Exhaustively count $N_{\text{split}}(A, m)$, the exact number of projective functions $[f] \in \mathbb{P}(L(m\mathcal{O}))$ whose zero-divisor splits completely into $m$ distinct points of $A$ (exact Abel–Jacobi meet-in-the-middle over $A$, plus explicit $L(m\mathcal{O})$ kernel reconstruction and exact norm-polynomial divisibility verification on up to `8` splitting witnesses per cell, plus `512` direct random projective samples $[f] \in \mathbb{P}(L(m\mathcal{O}))$ per cell).
- Compute empirical projective splitting density $\hat{\rho} = N_{\text{split}} / |\mathbb{P}(L(m\mathcal{O}))|$ where $|\mathbb{P}(L(m\mathcal{O}))| = (p^m - 1)/(p - 1)$, compare against heuristic $\rho_{\text{pred}} = \binom{B}{m} / p^m$ and exact group-order heuristic $\binom{B}{m} / (N \cdot |\mathbb{P}(L(m\mathcal{O}))|)$, and report both per-curve and pooled Poisson Z-scores.
- **Positive Control (`planted_collinear_bundle`):** Construct the symmetric arithmetic-progression splitting bundle $A_{\text{planted}} = \{\pm[1]P, \pm[2]P, \dots, \pm[B/2]P\} \subset E(\mathbb{F}_p)$ of identical size $B$ on all `32` curves and all $m \in \{3, 4, 5\}$, measuring exact excess $N_{\text{split}}(A_{\text{planted}}, m) / (\binom{B}{m}/N)$ (predicted `> 100x` on every cell).

### 2.4 Sub-panel 1(c): Guth–Katz / Szemerédi–Trotter Incidence Partitioning
Across all `32` curves (`12..18b`) and algebraic degrees $d \in \{2, 3, 4\}$ (`96` cells per factor-base family):
- Compare two factor bases of size $B = 64$ on $E(\mathbb{F}_p)$: structured `interval_x` (first $B$ points in ascending $x$) and `random_x` (uniformly random $B$-subset).
- Partition $A$ by deterministic degree-$d$ algebraic curves $g_d(x, y) \in \mathbb{F}_p[x, y]$ into Legendre-sign cells $C_+ = \{P \in A : \chi_2(g_d(P)) = +1\}$ and $C_- = \{P \in A : \chi_2(g_d(P)) = -1\}$.
- Form the cell-restricted elliptic sumsets $\Sigma_E(C_+)$ and $\Sigma_E(C_-)$ and evaluate incidences $I(\Sigma_E(C), \mathcal{H}_d)$ against `16` structured degree-$d$ algebraic curves $\mathcal{H}_d^{\text{struct}} = \{h_{d, \delta}(x, y) = 0 : 1 \le \delta \le 16\}$ AND `16` random degree-$d$ plane curves $\mathcal{H}_d^{\text{rand}}$, where:
  - $d = 2$: $h_{2, \delta}(X, Y) = 2Y - X^2 - \delta^2$,
  - $d = 3$: $h_{3, \delta}(X, Y) = 4Y - X^3 - 3\delta^2 X$,
  - $d = 4$: $h_{4, \delta}(X, Y) = 8Y - X^4 - 6\delta^2 X^2 - \delta^4$.
- Also measure cell-restricted additive collision energy $E_+(C) = |\{(P_1, P_2, P_3, P_4) \in C^4 : P_1 +_E P_2 = P_3 +_E P_4\}|$ for `interval_x` vs `random_x`.
- **Positive Control (`parabolic_line_incidence_fp2`):** In $\mathbb{F}_p^2$, take $A_{\text{pos}}^{(d)} = \{(t, t^d \bmod p) : 1 \le t \le B\}$ ($B = 64$) with affine vector sums $(x_1 + x_2, y_1 + y_2)$ evaluated against the exact same degree-$d$ family $\mathcal{H}_d^{\text{struct}}$ (`> 10x`, analytically $\approx 2p/B \ge 100\times$ incidence concentration above random expectation!).

## 3. Panel 2: Cartier–Manin / Hasse–Witt Operator & Deuring Supersingular Distance Audit (`12..18b`)

### 3.1 Curve Corpus (`48` Ordinary + `16` Supersingular Control Curves)
- `j = 0` (`12` curves): $y^2 = x^3 + B_c$, $p \equiv 1 \pmod 3$, prime order $N = \#E(\mathbb{F}_p)$ (`h = 1`), `12..18b`.
- `j = 1728` (`12` curves): $y^2 = x^3 + A_c x$, $p \equiv 1 \pmod 4$, minimal cofactor `h = 2` (`#E(F_p) = 2N` with $N$ prime), `12..18b`.
- `generic` (`24` curves): $y^2 = x^3 + A_c x + B_c$, $j \notin \{0, 1728\}$, prime order $N = \#E(\mathbb{F}_p)$ (`h = 1`), `12..18b`, stratified across small ($|t_E|/(2\sqrt{p}) < 0.25$), medium ($[0.25, 0.65]$), and large ($> 0.65$) Frobenius trace.
- **Supersingular Positive Control (`supersingular_j1728`, `16` curves):** $y^2 = x^3 + x$ over primes $p \equiv 3 \pmod 4$ spanning `12..18b`, where $t_E = 0$ and $A_p(E) \equiv 0 \pmod p$ identically.

### 3.2 Exact Hasse–Witt & Cartier–Manin Operator Computations
1. Compute all coefficients $c_0, c_1, \dots, c_{p-1} \in \mathbb{F}_p$ of $(x^3 + Ax + B)^{(p-1)/2} \bmod p$ via the exact $O(p)$ logarithmic-derivative recurrence (with $O(p)$ linear modular inverse table when $B \ne 0$, and exact binomial expansion when $B = 0$):
   $$B n c_n \equiv A(m - n + 1) c_{n-1} + (3m - n + 3) c_{n-3} \pmod p, \qquad m = \frac{p-1}{2}.$$
2. Verify `48/48` (`100.0%`) exact congruence $A_p(E) := c_{p-1} \equiv t_E \pmod p$ on ordinary curves and `16/16` (`100.0%`) $A_p(E) \equiv 0 \pmod p$ on supersingular controls (plus cross-check against closed forms on all CM curves).
3. Extract exact Cartier operator coefficients $\mathcal{C}(x^r \frac{dx}{2y}) = c_{p-1-r} \frac{dx}{2y}$ ($0 \le r \le p - 1$), and evaluate three exact Cartier–Frobenius differential invariants on `512` deterministic scalar-multiplication points $Q_i = [k_i]P$ per curve (`48 * 512 = 24,576` points total!):
   - Full point-localized Cartier residue sum $\Psi_C(Q) = \sum_{j=0}^{p-1} c_j x_Q^j \bmod p$ (exact $x^{p-1}$-coefficient of $\frac{(x - x_Q)^{p-1} f(x)^{(p-1)/2}}{1}$),
   - Low-order Cartier–Manin pullback polynomial $\Phi_C(Q) = \sum_{r=0}^{15} c_{p-1-r} x_Q^r \bmod p$,
   - Frobenius–Cartier tangent-slope ratio $\Lambda_C(Q) = A_p(E) \cdot (3x_Q^2 + A) \cdot (2y_Q)^{-1} \bmod p$.
4. Measure exact empirical mutual information (bits) and `64`-replicate permutation-null $|Z|$ between features of $\{\Psi_C, \Phi_C, \Lambda_C\}$ (Legendre symbol $\chi_2$, LSB $\bmod 2$, and 8-bin quantile) and scalar targets $k \bmod 2$, $k \bmod 3$, and 8-bin $k \bmod N$ quantiles (both per-curve and pooled across all `24,576` points), validated against a `planted_parity_leak` positive control (`> 10 sigma` on every curve).
5. Measure exact Pearson $r$ and Spearman $\rho_S$ correlations (with `1000`-permutation Z-scores) between normalized Deuring supersingular distance $d_{\text{ss}}(E) = |t_E| / (2\sqrt{p})$ and:
   - Exact 3-point relation yield $Y_3(E) = N_3(E) / (\binom{B}{3}/N)$ (at $B = \lfloor 3.2 N^{1/3} \rfloor$),
   - Matched $W = 16$ cycle-free Pollard $\rho$ normalized steps $S_\rho(E) = \overline{\text{ops}} / \sqrt{N}$ (`4` scalar-blind targets per curve, `192` total checked solves) `[pcc:unverified]`.

## 4. Panel 3: Zero-Dependency Lean 4 Formalization

File: `lean/PolynomialMethodCartier.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`#print axioms` verified), `lake build < 5 s`. Proves `>= 35` constructive/algebraic theorems formalizing the interpolation-vs-sparsity dichotomy, complete-splitting locus density bounds, parabolic/cubic/quartic incidence identities, characteristic-$p$ Frobenius / Cartier $p$-linearity and Hasse–Witt supersingularity characterization, and $\Omega(\sqrt{N})$ birthday-barrier preservation `[pcc:unverified]`.

## 5. Invalidating & Censoring Conditions
- Any forced-interpolation residual point failing $P_1 +_E \dots +_E P_B +_E R = \mathcal{O}$ or nonzero polynomial division remainder invalidates Sub-panel 1(a).
- Any `planted_collinear_bundle` cell failing `> 100x` excess or any `parabolic_line_incidence_fp2` cell failing `> 10x` excess invalidates Panel 1 calibration.
- Any ordinary curve failing $A_p(E) \equiv t_E \pmod p$ or any supersingular control failing $A_p(E) \equiv 0 \pmod p$ invalidates Panel 2.
- Any `planted_parity_leak` curve failing `> 10 sigma` MI separation invalidates the MI detector.
- Any Pollard $\rho$ instance failing `[x_rec]P == Q` invalidates the $\rho$ baseline.
- Any `sorry`, custom axiom, or build failure invalidates Panel 3.
