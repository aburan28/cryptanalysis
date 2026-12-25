# PROTOCOL — NON-WEIERSTRASS-SUMMATION-MODELS-20261222

- **ID:** `NON-WEIERSTRASS-SUMMATION-MODELS-20261222`
- **Experiment Spec:** `research/prime_field_non_weierstrass_summation_20261222/experiment.yaml` (`EXP-NON-WEIERSTRASS-SUMMATION-001`)
- **Leads Investigated:** `LEAD-EXO-lattice-query-lower-bound` (`SA-19` Twisted Edwards-$y$ certificate budget `8` vs Weierstrass-$x$ budget `9`) and `LEAD-ICE-curve-presentation-invariance`
- **Branch:** `research/prime-non-weierstrass-sum-20261222`
- **Status:** Frozen (Commit 1). Never modify `PROTOCOL.md`, `PREDICTIONS.md`, or `SEEDS.json` after Commit 1.

## 1. Research Question & Motivation

Nearly every prime-field elliptic-curve index-calculus and lattice small-root study works exclusively in short Weierstrass $x$-coordinates ($Y^2 = X^3 + a_W X + b_W$), where Semaev's 3-point summation polynomial $S_3^W(x_1, x_2, x_3) = 0$ has multidegree $(2, 2, 2)$, total degree $4$, $13$ generic monomials ($10$ at $b_W = 0$), certificate degree sequence $[2, 3, 4]$ of total budget $w = 9$ (2-variable form-lattice small-root reach $\beta^* = 1/9 \approx 0.1111$), and univariate Coppersmith small-root bound $\beta < 1/2 = 0.5000$.

Two open atlas items ask whether changing to a non-Weierstrass birational coordinate presentation over $\mathbb{F}_p$ alters the algebraic or operational barrier:

1. **`LEAD-EXO-lattice-query-lower-bound` (`SA-19`):** `SA-19` reported (without main-session audit or Lean formalization) that Twisted Edwards $y$-coordinates ($a x^2 + y^2 = 1 + d x^2 y^2$) lower the $m = 2$ single-congruence certificate degree sequence from $[2, 3, 4]$ ($w = 9$, reach $1/9 \approx 0.1111$) to $[2, 2, 4]$ ($w = 8$, reach $1/8 = 0.1250$), while leaving degree-4 $E[2]$-eigenfunctions (Jacobi quartic $v$) uncomputed after a 15-minute timeout. Does audited zero-dependency Rust + Lean 4 verification confirm $S_3^{\mathrm{Ed}}(y_1, y_2, y_3)$ achieves certificate budget $w = 8$ ($\beta^* \approx 1/8$) vs Weierstrass/Montgomery $w = 9$ ($\beta^* \approx 1/9$), complete the exact algebraic census across Jacobi quartic $(u, v)$ and Hesse cubic $u = X/Z$, and prove that **no** degree-2 coordinate projection can push 3-point summation multidegree below $(2, 2, 2)$ or univariate/multivariate small-root reach to $\beta \ge 1/2$?
2. **`LEAD-ICE-curve-presentation-invariance`:** On identical blind prime-subgroup ECDLP instances transported across exact birational isomorphisms $E_{\mathrm{Ed}}(\mathbb{F}_p) \leftrightarrow E_{\mathrm{Mont}}(\mathbb{F}_p) \leftrightarrow E_W(\mathbb{F}_p)$ ($4 \mid \#E(\mathbb{F}_p)$, $\#E(\mathbb{F}_p) = 4 r$ with $r$ prime) at $16, 18, 20, 22$ bits (Stream A + Stream A'), does native coordinate `m = 5` `(3+2)` summation-polynomial index calculus (`edwards_m5_ic`, `montgomery_m5_ic`, `weierstrass_m5_ic`) or Howgrave-Graham shift-lattice $S_3^{\mathrm{Ed}}$ root extraction (`edwards_coppersmith_s3`) change anything beyond a bounded constant factor, or beat `cyclefree_pollard_rho` in cold `ops30` and wall-clock `ns/solve`?

## 2. Exact Coordinate Summation Polynomial Census (Panel 1)

We derive and verify over $\mathbb{F}_p$ (and symbolically via exact coefficient polynomial construction in zero-dependency Rust) the irreducible 3-point coordinate summation polynomials $S_3^{\mathcal{M}}(z_1, z_2, z_3) = 0$ for six coordinate projections across five curve models:

1. **Short Weierstrass $x$ ($Y^2 = X^3 + a_W X + b_W$, even $\deg \pi = 2$, pole divisor $2(\mathcal{O})$):**
   $$S_3^W(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2\big((x_1 + x_2)(x_1 x_2 + a_W) + 2 b_W\big) x_3 + (x_1 x_2 - a_W)^2 - 4 b_W (x_1 + x_2)$$
   Evaluated both at generic $a_W, b_W \neq 0$ and at the 4-torsion special locus $b_W = 0$.
2. **Montgomery $x$ ($B v^2 = u^3 + A u^2 + u$, even $\deg \pi = 2$, pole divisor $2(\mathcal{O})$ with 2-torsion at $u = 0$):**
   $$S_3^M(u_1, u_2, u_3) = (u_1 - u_2)^2 u_3^2 - 2\big((u_1 u_2 + 1)(u_1 + u_2) + 2 A u_1 u_2\big) u_3 + (u_1 u_2 - 1)^2$$
3. **Twisted Edwards $y$ ($a x^2 + y^2 = 1 + d x^2 y^2$, even $\deg \pi = 2$, order-4 pole pair $(Q_4) + (-Q_4)$):**
   Eliminating $(x_1, x_2)$ from $y_3 (1 \mp d x_1 x_2 y_1 y_2) = y_1 y_2 \mp a x_1 x_2$ via $x_i^2 = (1 - y_i^2)/(a - d y_i^2)$ and dividing out the extraneous curve-degeneracy factor $(a - d)(a - d y_1^2 y_2^2)$ yields the 9-monomial $T_2$-parity-filtered polynomial:
   $$S_3^{\mathrm{Ed}}(y_1, y_2, y_3) = d\, y_1^2 y_2^2 y_3^2 - d\,(y_1^2 y_2^2 + y_1^2 y_3^2 + y_2^2 y_3^2) + 2(d - a)\, y_1 y_2 y_3 + a\,(y_1^2 + y_2^2 + y_3^2) - a$$
4. **Jacobi Quartic $u$ ($v^2 = e u^4 - 2 d u^2 + 1$, odd $\deg \pi = 2$, $u(-P) = -u(P)$, two 2-torsion poles):**
   Eliminating $(v_1, v_2)$ from $u_1 v_2 + u_2 v_1 + u_3 (1 - e u_1^2 u_2^2) = 0$ and dividing out $(e u_1^2 u_2^2 - 1)^2$ yields:
   $$S_3^{\mathrm{JQ},u}(u_1, u_2, u_3) = e^2 u_1^4 u_2^4 u_3^4 - 2 e u_1^2 u_2^2 u_3^2 (u_1^2 + u_2^2 + u_3^2) + 8 d u_1^2 u_2^2 u_3^2 + u_1^4 + u_2^4 + u_3^4 - 2(u_1^2 u_2^2 + u_1^2 u_3^2 + u_2^2 u_3^2)$$
5. **Jacobi Quartic $v$ ($v^2 = e u^4 - 2 d u^2 + 1$, even $\deg \pi = 4$, $v(-P) = v(P)$):**
   Constructed by exact resultant elimination of $s_1 = u_1^2, s_2 = u_2^2$ from $(v_3 (1 - e s_1 s_2)^2 - (1 + e s_1 s_2) v_1 v_2)^2 - 4 s_1 s_2 (e(s_1 + s_2) - d(1 + e s_1 s_2))^2 = 0$ modulo $e s_i^2 - 2 d s_i + 1 - v_i^2 = 0$ and dividing out the extraneous $(v_1, v_2)$-only factor, yielding multidegree $(8, 8, 8)$.
6. **Hesse Cubic $u = X/Z$ ($X^3 + Y^3 + Z^3 = 3 c X Y Z$, 3-torsion $\deg \pi = 3$, neutral inflection point $\mathcal{O} = (1 : -1 : 0)$):**
   Constructed by exact resultant elimination of $(w_1, w_2, w_3)$ from collinearity $\det[(u_i, w_i, 1)] = 0$ against $u_i^3 + w_i^3 + 1 - 3 c u_i w_i = 0$ and dividing out $((u_1 - u_2)(u_2 - u_3)(u_3 - u_1))^9$, yielding multidegree $(9, 9, 9)$.

For every model we measure:
- Exact multidegree $(\deg_{z_1}, \deg_{z_2}, \deg_{z_3})$, total degree, and nonzero monomial count;
- Exact 2D Newton polygon area $\mathrm{Area}_2$ (and normalized $2!\,\mathrm{Area}_2$) of $(z_1, z_2)$ support and exact 3D Newton polytope volume $\mathrm{Vol}_3$ (and normalized $3!\,\mathrm{Vol}_3$);
- Exact `SA-19` degree-echelon sequence of $\mathrm{span}\{C_k(z_1, z_2)\}_{k=0}^{\deg_{z_3}}$ via $\mathbb{F}_p$ Gaussian RREF, certificate budget $w = \sum \mathrm{deg\_seq}$, theoretical 2-variable form-lattice reach $1/w$, and theoretical univariate Howgrave-Graham reach $1/\deg_{z_3}$;
- Empirical group-law vanishing check: `100%` of sampled valid zero-sum triples $P_1 + P_2 + P_3 = \mathcal{O}$ satisfy $S_3^{\mathcal{M}}(z(P_1), z(P_2), z(P_3)) \equiv 0 \pmod p$, and random non-collinear triples satisfy $S_3^{\mathcal{M}} \not\equiv 0 \pmod p$ (negative control).

## 3. Exact Birational Isomorphism Panel (Panel 2)

On four complete ordinary Twisted Edwards curves $E_{\mathrm{Ed}} : x^2 + y^2 = 1 + d_{\mathrm{ed}} x^2 y^2$ over $\mathbb{F}_p$ at $16, 18, 20, 22$ bits ($a_{\mathrm{ed}} = 1$ square, $d_{\mathrm{ed}}$ non-square in $\mathbb{F}_p$, order $\#E_{\mathrm{Ed}}(\mathbb{F}_p) = 4 r$ with $r$ prime, $j \notin \{0, 1728\}$), we construct the birationally isomorphic curves:
- **Montgomery** $E_{\mathrm{Mont}} : B v^2 = u^3 + A u^2 + u$ with $A = 2(1 + d_{\mathrm{ed}})/(1 - d_{\mathrm{ed}})$, $B = 4/(1 - d_{\mathrm{ed}})$, via $(u, v) = ((1+y)/(1-y),\; (1+y)/((1-y)x))$;
- **Short Weierstrass** $E_W : Y^2 = X^3 + a_W X + b_W$ with $a_W = (3 - A^2)/(3 B^2)$, $b_W = (2 A^3 - 9 A)/(27 B^3)$, via $(X, Y) = ((3 u + A)/(3 B),\; v/B)$.

We verify across all 4 bit sizes and both streams:
1. Round-trip point bijection `Ed -> Mont -> W -> Mont -> Ed` holds `100%` on random subgroup points and on all 2- and 4-torsion points;
2. Group homomorphism preservation $\phi(P + Q) = \phi(P) + \phi(Q)$ and scalar-multiplication preservation $\phi([k]G) = [k]\phi(G)$ hold `100%`;
3. Subgroup discrete logarithm agreement: every blind DLP solution $x \in [1, r-1]$ satisfies $[x]G_{\mathrm{Ed}} = Q_{\mathrm{Ed}} \iff [x]G_{\mathrm{Mont}} = Q_{\mathrm{Mont}} \iff [x]G_W = Q_W$ (`100%`).

## 4. Small-Root LLL Reach $\beta^*$ Panel (Panel 3)

We test **both** small-root regimes using exact arbitrary-precision `BigInt` LLL in zero-dependency Rust:

### 4.1 Panel 3A — Bivariate Form-Lattice Small-Root Reach (`SA-19` Budget `8` vs `9`)
On the small-integer birational triple $E_{\mathrm{Ed}}(a=8, d=4) \leftrightarrow E_{\mathrm{Mont}}(A=6, B=1) \leftrightarrow E_W(a_W=-11, b_W=14)$ modulo the 62-bit prime $p_{62} = 2^{62} - 57 = 4611686018427387847$ (where $p^{1/8} \approx 242$ and $p^{1/9} \approx 118$ cleanly separate finite-size rounding, supplemented by $22$-bit checks):
- Plant small coordinate pairs $z_1, z_2 \in [2, \lfloor p^\beta \rfloor]$ across $\beta \in \{0.095, 0.105, 0.110, 0.115, 0.120, 0.125, 0.130, 0.140\}$ (`32` trials per cell) that satisfy $S_3^{\mathcal{M}}(z_1, z_2, z_3) \equiv 0 \pmod p$ for a valid $\mathbb{F}_p$ root $z_3$;
- Build the 4D weighted degree-echelon form lattice of determinant $p B^8$ for Twisted Edwards $y$ (`deg_seq = [2, 2, 4]`, $w = 8$) vs determinant $p B^7$ (planted norm $\Theta(B^4)$, threshold $B^{9/4} \ll p^{1/4} \iff \beta < 1/9$) for Montgomery $x$ and Weierstrass $x$ (`deg_seq = [2, 3, 4]`, $w = 9$);
- Run LLL and measure the exact empirical 50%-crossing reach $\beta^*$ and exact coordinate pair recovery $(z_1, z_2)$ across all three models.

### 4.2 Panel 3B — Univariate Howgrave-Graham Shift-Lattice Reach (`1`-Variable Window $|t| < \lfloor p^\beta \rfloor$)
Across $p \in \{16, 18, 20, 22\}$ bits (`32` trials per cell) and $\beta \in \{0.25, 0.35, 0.40, 0.45, 0.50\}$:
- Compare `S_3^{Ed}(y_1, y_2, y_0 + t)`, `S_3^M(u_1, u_2, u_0 + t)`, `S_3^W(x_1, x_2, x_0 + t)` (all quadratic $d_f = 2$, $(m = 2, t_{\mathrm{shift}} = 1, \dim = 5)$, determinant threshold $\beta_{\max} = 2/5 = 0.4000$, asymptotic Coppersmith bound $< 1/2$), plus Jacobi quartic $u$ `S_3^{JQ,u}(u_1, u_2, u_0 + t)` ($d_f = 4$, $(m = 1, t_{\mathrm{shift}} = 1, \dim = 5)$, determinant threshold $\beta_{\max} = 1/5 = 0.2000$, asymptotic $< 1/4$);
- Verify `0` false roots and measure whether **any** model achieves Howgrave-Graham norm pass or $\ge 50\%$ root recovery at $\beta = 0.50$.

## 5. End-to-End Cold Blind ECDLP Panel (Panel 4: `16, 18, 20, 22` Bits, Stream A + Stream A')

Across $16, 18, 20, 22$ bits (`8` blind targets in Stream A + `8` blind targets in Stream A' = `16` blind targets per bit size, `320` total blind solves across 5 arms), every arm receives **only** the curve parameters, prime-order generator $G$, and blind target $Q = [x_{\mathrm{secret}}]G$:

1. **`edwards_m5_ic`:** Pure-IC factor base $\mathcal{B}_{\mathrm{Ed}} \subset \langle G_{\mathrm{Ed}} \rangle$ of cardinality $F \in \{6, 8, 11, 16\}$ selected deterministically from the smallest positive $y$-window $y \in [2, 2 + 2\lfloor p^{0.31}\rfloor)$, with 2-sum coordinate table $\mathcal{T}_2$ satisfying $|\mathcal{B}_{\mathrm{Ed}}| + |\mathcal{T}_2| < 0.45 \sqrt{r}$ at every bit size. Uses a bounded-cycle-escaped native Edwards step-table probe walk $R = [a]G + [b]Q$, `(3+2)` split shifts $R' = R - U_1$ ($U_1 \in \mathcal{T}_2$), batch-inverted native Twisted Edwards $S_3^{\mathrm{Ed}}$ root evaluation against $\mathcal{T}_2$ (verifying $S_3^{\mathrm{Ed}}(y(R'), y(B_k), y(U_2)) \equiv 0 \pmod p$ and exact 5-point group identity $R = \sum_{j=1}^5 \epsilon_j B_{i_j}$), and streaming sparse Gaussian elimination (`SparseEchelon`) over $\mathbb{F}_r$.
2. **`montgomery_m5_ic`:** Exact birational image $\mathcal{B}_{\mathrm{Mont}} = \phi_{\mathrm{Ed}\to\mathrm{Mont}}(\mathcal{B}_{\mathrm{Ed}})$ of identical cardinality $F$, native Montgomery `(3+2)` $S_3^M$ root evaluation with batch inversion, exact 5-point Montgomery verification, and `SparseEchelon` over $\mathbb{F}_r$.
3. **`weierstrass_m5_ic`:** Exact birational image $\mathcal{B}_W = \phi_{\mathrm{Ed}\to W}(\mathcal{B}_{\mathrm{Ed}})$ of identical cardinality $F$, native Short Weierstrass `(3+2)` $S_3^W$ root evaluation with batch inversion, exact 5-point Weierstrass verification, and `SparseEchelon` over $\mathbb{F}_r$.
4. **`edwards_coppersmith_s3`:** Identical pure-IC window factor base $\mathcal{B}_{\mathrm{Ed}} \subset \{y_0 + t : |t| < X = \lfloor p^{0.31} \rfloor + 2\}$, decomposing $R - U_1 \mp U_2 = \pm B_k$ by applying exact $3 \times 3$ (`m = 1, t_{\mathrm{shift}} = 1`) Howgrave-Graham shift-lattice LLL reduction to $f(t) = S_3^{\mathrm{Ed}}(y(R - U_1), y(U_2), y_0 + t) \equiv 0 \pmod p$, extracting exact integer small roots $|t| < X$, and solving the 5-point relation system via `SparseEchelon` over $\mathbb{F}_r$.
5. **`cyclefree_pollard_rho`:** Width-$W = 16$, $32$-branch Montgomery-batched distinguished-point Pollard's rho walk on $E_W(\mathbb{F}_p)$ with explicit bounded `max_trail` + fruitless-cycle reseed escape.

**Charged cost metric (`ops30`):**
$$\mathrm{ops30} = \mathrm{fp\_mul} + \mathrm{fp\_sqr} + \mathrm{fr\_mul} + 30 \cdot (\mathrm{fp\_inv} + \mathrm{fr\_inv}) + \mathrm{table\_ops} + \mathrm{lll\_ops},$$
charging **100% of cold setup** (factor-base construction, $\mathcal{T}_2$ table build, step-table generation) plus online relation collection and linear algebra, alongside cold wall-clock `ns/solve`. Every walk and probe loop includes a deterministic bounded cycle/step escape so no loop can ever hang.

## 6. Frozen Numeric Falsifier

> **Falsifier (`FALSIFIER-NON-WEIERSTRASS-SUB-RHO`):** Triggered if **any** non-Weierstrass coordinate model achieves:
> 1. 3-point coordinate summation multidegree strictly below $(2, 2, 2)$ in any variable, **OR**
> 2. Univariate Howgrave-Graham or bivariate form-lattice small-root 50%-recovery reach $\beta^* \ge 1/2 = 0.5000$, **OR**
> 3. Cold blind ECDLP median `ops30` **AND** cold wall-clock median `ns/solve` strictly lower than `cyclefree_pollard_rho` at `20–22` bits (in both `20`-bit and `22`-bit cells, or at `22` bits across Stream A and Stream A') with `100%` `[x]G == Q`.

If none of (1)–(3) occurs while all controls pass (`100%` `[x]G == Q` across all `320` blind solves, `100%` birational agreement across `E_W <-> E_Mont <-> E_Ed`, `0` false roots, `0` non-zero `S_3` evaluations on valid zero-sum triples), the falsifier verdict is **REFUTED (obstruction confirmed, leads closed in scope)**.

## 7. Formal Verification Requirement (Core Lean 4)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, zero `[[require]]`, `0 sorry`, standard Lean axioms only) in `lean/NonWeierstrassSummation.lean` proving:
1. **Twisted Edwards Curve Closure & $y$-Only $S_3^{\mathrm{Ed}}$ Elimination:** The Twisted Edwards addition law preserves $a x^2 + y^2 = 1 + d x^2 y^2$ (cleared of denominators), and eliminating $(x_1, x_2)$ from $y_3 (1 \mp d x_1 x_2 y_1 y_2) = y_1 y_2 \mp a x_1 x_2$ factors out $(a - d y_1^2 y_2^2)$ to yield the exact 9-monomial degree-$(2,2,2)$ polynomial $S_3^{\mathrm{Ed}}(y_1, y_2, y_3) = 0$ with $T_2$-translation parity $S_3^{\mathrm{Ed}}(-y_1, -y_2, y_3) = S_3^{\mathrm{Ed}}(y_1, y_2, y_3)$.
2. **Degree-2 Involution Coordinate Summation Lower Bound (`bidegree >= (2, 2, 2)` & `reach <= 1/2`):** Any degree-2 rational coordinate $\pi : E \to K$ realized as a `2`-to-`1` quotient by a group involution $\iota : E \to E$ (such as $\iota(P) = -P$) yields two distinct third-point coordinate fibers $\pi(-(P_1 + P_2)) \neq \pi(-(P_1 + \iota(P_2)))$ on generic non-2-torsion pairs, forcing every nonzero 3-point vanishing polynomial $S(z_1, z_2, z_3)$ over an integral domain to have degree $\ge 2$ in each variable (multidegree $\ge (2, 2, 2)$) and capping asymptotic univariate Coppersmith reach at $1/d_f \le 1/2$.
3. **Birational Isomorphism Preserves Subgroup DLP:** Any bijective group isomorphism $\phi : E_1 \to E_2$ commutes with scalar multiplication ($\phi([k]G) = [k]\phi(G)$ for all $k \in \mathbb{N}$ and $\mathbb{Z}$) and preserves exact discrete logarithms ($[k]G = Q \iff [k]\phi(G) = \phi(Q)$), together with the concrete algebraic birational equivalence identities between Twisted Edwards, Montgomery, and Short Weierstrass curves.
