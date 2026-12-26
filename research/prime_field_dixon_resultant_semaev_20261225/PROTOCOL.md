# Preregistered Experimental Protocol: Dixon / Bézout Resultant Matrix Elimination & Generalized Eigenvalue-Pencil Root-Finding for Prime-Field Semaev Systems (`PRIME-DIXON-RESULTANT-SEMAEV-20261225`)

- **Study ID:** `PRIME-DIXON-RESULTANT-SEMAEV-20261225`
- **Experiment Spec:** `EXP-PDRS-001` (`schema: crypto.experiment/v1`)
- **Date Frozen:** `2026-12-25`
- **Scope:** Public synthetic prime-order elliptic curves $E(\mathbb{F}_p)$ (`y^2 = x^3 + a x + b`, $j \notin \{0, 1728\}$, non-anomalous $|E(\mathbb{F}_p)| = N \neq p$ prime) ONLY. Zero real-world / cryptographic-parameter claims. All empirical figures, ratios, and findings carry `[pcc:unverified]`.

---

## 1. Research Questions

1. **Q1 (Positive Control — Bounded Bidegree `(2, 2)` Intersection):** On pairs of generic bidegree-`(2, 2)` plane curves $\{g_1(x, y) = 0, g_2(x, y) = 0\}$ over $\mathbb{F}_p$ ($p \in \{307, 1009, 4099, 16381\}$), does exact Cayley–Bézout ($2 \times 2$) / Sylvester ($4 \times 4$) resultant matrix elimination plus companion generalized eigenvalue-pencil linearization ($8 \times 8$) and Cantor–Zassenhaus univariate root-finding recover `100.0%` of exact $\mathbb{F}_p$ intersection roots while using smaller matrices and lower wall time than `msolve 0.11.0` F4 `[pcc:unverified]`?
2. **Q2 (Prime-Field `m = 2` Semaev — `S_3 + f_B`):** On $\{S_3(x_1, x_2, x_Q) = 0, f_B(x_1) = 0, f_B(x_2) = 0\}$ across $p \in \{307, 1009, 4099, 16381\}$ and $|B| \in \{4, 6, 8, 12, 16\}$, how does the exact $|B| \times |B|$ Cayley–Bézout/Dixon quadratic matrix pencil $D_2(x_1)$ (interpolated via $2|B| + 1$ determinant evaluations + $\gcd(\det(D_2(x_1)), f_B(x_1))$ + Cantor–Zassenhaus) compare in exact solution parity, matrix dimension, peak cells, `fmul`, wall time, and OLS scaling exponent in $|B|$ against:
   - exact $(|B| + 2) \times (|B| + 2)$ Sylvester resultant and $2|B| \times 2|B|$ generalized eigenvalue-pencil linearization,
   - `msolve 0.11.0` F4 (`-x 2 -v 2`), and
   - exact $O(|B|)$ direct $S_3$-quadratic-formula / pair-table MITM `[pcc:unverified]`?
3. **Q3 (Prime-Field `m = 3` Semaev — `S_4 + f_B` & End-to-End `12..18b` Pollard $\rho$):** On $\{S_4(x_1, x_2, x_3, x_Q) = 0, f_B(x_1) = 0, f_B(x_2) = 0, f_B(x_3) = 0\}$ across $p \in \{307, 1009, 4099\}$ and $|B| \in \{4, 6, 8\}$, how do:
   - the exact raw trivariate Dixon matrix $D_3^{\text{raw}}(x_1)$ of size $(|B|^2 + 16) \times (|B|^2 + 16)$ (with exact $16 \times 16$ corner extraneous-factor division $\det(D_3^{\text{ext}}(x_1))$ of degree `64` yielding exact degree-$4|B|^2$ resultant $R_3(x_1)$), and
   - the exact symmetric $(e_1, e_2, e_3)$ trivariate Dixon matrix $D_3^{\text{sym}}(e_1)$ on $\{\widetilde{S}_4(e_1, e_2, e_3, x_Q), r_1, r_2\}$ (rank-deficient Kapur–Saxena–Yang maximal non-singular minor + $r_0 = 0$ filtering)
   compare against `msolve 0.11.0` F4 (raw and symmetric), $O(|B|^2)$ direct pair-table MITM, exhaustive $B^3$ / $\binom{B}{3}$ verification, and matched $W = 16$ cycle-free Pollard $\rho$ across `12..18b` `[pcc:unverified]`?
4. **Q4 (Core Lean 4 Structural Certification):** Can the exact Cayley–Bézout/Dixon matrix dimension identities, resultant degree bounds, generalized eigenvalue-pencil linearization dimensions, per-trial determinant-interpolation lower bounds $\Omega(|B|^{(m-1)\omega + m - 1})$, and unconditional E2E relation-collection barrier $E_{\text{Dixon}}(m, \omega, \delta) > 1 > 1/2$ for every $m \ge 2, \omega \ge 2, \delta \in (0, 1)$ be proved constructively in zero-dep core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 35` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

---

## 2. Mathematical Constructions & Solvers

### 2.1 Exact Finite-Field Arithmetic & Univariate Root-Finding
- All prime-field arithmetic operates in exact `u64`/`u128` modular arithmetic over $\mathbb{F}_p$ with every field multiplication counted explicitly (`fmul`).
- Univariate root-finding over $\mathbb{F}_p$ uses exact squarefree Cantor–Zassenhaus (`gcd(g(x), x^p - x)` via repeated squaring modulo $g(x)$, followed by equal-degree splitting `gcd(g(x), (x + a)^{(p-1)/2} - 1)` with deterministic `splitmix64` shifts `a`).
- Determinant interpolation evaluates $\det(M(\xi_j))$ via exact Gaussian elimination over $\mathbb{F}_p$ at $D + 1$ distinct field points $\xi_0, \dots, \xi_D \in \mathbb{F}_p$ (verifying $D + 1 < p$) and reconstructs the unique degree-$\le D$ polynomial via exact Newton divided-difference interpolation over $\mathbb{F}_p$.

### 2.2 Panel 1A: Positive Control — Bidegree-`(2, 2)` Curve Intersection
For each $p \in \{307, 1009, 4099, 16381\}$ and `2` instances (`1` planted with `2` guaranteed distinct $\mathbb{F}_p$ intersection roots $(x^{(1)}, y^{(1)}), (x^{(2)}, y^{(2)})$ + `1` generic random pair; `8` instances total):
- Form generic bidegree-`(2, 2)` polynomials $g_1(x, y), g_2(x, y) \in \mathbb{F}_p[x, y]$.
- Build:
  1. Exact $2 \times 2$ Cayley–Bézout matrix $B_y(x)$ from $\delta(x; y, \alpha) = \frac{g_1(x, y) g_2(x, \alpha) - g_1(x, \alpha) g_2(x, y)}{y - \alpha}$ (entries of degree $\le 4$ in $x$),
  2. Exact $4 \times 4$ Sylvester resultant matrix $S_y(x)$ in $y$ (entries of degree $\le 2$ in $x$),
  3. Exact $8 \times 8$ companion generalized eigenvalue pencil $L_0 - x L_1$ of $S_y(x) = M_2 x^2 + M_1 x + M_0$, verifying $\det(B_y(x)) = \det(S_y(x)) = \det(L_0 - x L_1)$ identically at all $9$ interpolation points (degree $\le 8$),
  4. `msolve 0.11.0` F4 (`-x 2 -v 2 -t 1`) on `{g_1(x, y), g_2(x, y)}`.
- Extract all $\mathbb{F}_p$ roots $(x, y)$ by Cantor–Zassenhaus on $\det(B_y(x))$ + quadratic back-substitution for $y$, and verify `100.0%` exact root-set parity against `msolve 0.11.0` F4 (and exhaustive $\mathbb{F}_p$ sweep over $x \in \mathbb{F}_p$).

### 2.3 Panel 1B: Prime-Field `m = 2` Semaev (`S_3 + f_B`)
For each $p \in \{307, 1009, 4099, 16381\}$ (each paired with a deterministic prime-order curve $E(\mathbb{F}_p)$) and $|B| \in \{4, 6, 8, 12, 16\}$ (`20` cells $\times$ `2` targets = `40` instances: `1` planted decomposable $Q = P_1 + P_2$ with distinct $P_1, P_2 \in B$ and `1` random curve point $Q$):
- Construct $f_B(x) = \prod_{r \in B} (x - r)$ (monic, squarefree, distinct abscissae of $B \subset E(\mathbb{F}_p)$) and $S_3(x_1, x_2, x_Q) = A(x_1) x_2^2 + B(x_1) x_2 + C(x_1)$.
- Run ALL FOUR methods on the identical instance:
  1. **Dixon / Cayley–Bézout ($|B| \times |B|$):** Build exact quadratic matrix pencil $D_2(x_1) = x_1^2 K_2 + x_1 K_1 + K_0$ from $\delta_2(x_1; x_2, \alpha_2) = \frac{S_3(x_1, x_2, x_Q) f_B(\alpha_2) - S_3(x_1, \alpha_2, x_Q) f_B(x_2)}{x_2 - \alpha_2}$, evaluate $\det(D_2(\xi))$ at $2|B| + 1$ points, interpolate $R_2(x_1) = \det(D_2(x_1))$ (exact degree $2|B|$), compute $G_2(x_1) = \gcd(R_2(x_1), f_B(x_1))$, extract roots $x_1 \in B$ via Cantor–Zassenhaus, and recover matching $x_2 \in B$. Cross-check exact determinant equality against the $(|B| + 2) \times (|B| + 2)$ Sylvester matrix and the $2|B| \times 2|B|$ companion generalized eigenvalue pencil $L_0 - x_1 L_1$.
  2. **`msolve 0.11.0` F4:** Run `msolve -v 2 -x 2 -t 1` on `{S_3(x_1, x_2, x_Q), f_B(x_1), f_B(x_2)}`, parsing exact lex Gröbner basis roots, peak F4 matrix dimensions (`rows x cols`), peak cells, and wall time.
  3. **Direct Pair-Table / $S_3$-Quadratic MITM ($O(|B|)$):** For each $x_1 \in B$, solve the quadratic $A(x_1) x_2^2 + B(x_1) x_2 + C(x_1) = 0$ over $\mathbb{F}_p$ (Tonelli–Shanks / square root) and probe a hash/sorted table of $B$ in $O(1)$.
  4. **Exhaustive $B^2$ Oracle:** Evaluate $S_3(r_1, r_2, x_Q) \stackrel{?}{=} 0$ over all $|B|^2$ pairs to certify `100.0%` exact solution-set parity.

### 2.4 Panel 2: Prime-Field `m = 3` Semaev (`S_4 + f_B`) & Matched `12..18b` Pollard $\rho$
For each $p \in \{307, 1009, 4099\}$ and $|B| \in \{4, 6, 8\}$ (`9` cells $\times$ `2` targets = `18` instances: `1` planted decomposable $Q = P_1 + P_2 + P_3$ with distinct $P_1, P_2, P_3 \in B$ and `1` random curve point $Q$):
- Construct exact $S_4(x_1, x_2, x_3, x_Q) = \operatorname{Res}_z(S_3(x_1, x_2, z), S_3(x_3, x_Q, z))$ (125 terms, degree 4 per variable, total degree 12) and its unique elementary-symmetric reduction $\widetilde{S}_4(e_1, e_2, e_3, x_Q)$ (35 terms, total degree 4) plus cubic remainder equations $f_B(T) \equiv r_2 T^2 + r_1 T + r_0 \pmod{T^3 - e_1 T^2 + e_2 T - e_3}$.
- Run ALL FIVE methods:
  1. **Raw Trivariate Dixon $D_3^{\text{raw}}(x_1)$:** Exact $(|B|^2 + 16) \times (|B|^2 + 16)$ Dixon matrix from $\Delta(x_1; x_2, x_3, \alpha_2, \alpha_3) / ((x_2 - \alpha_2)(x_3 - \alpha_3))$. At $4|B|^2 + 1$ points $\xi \in \mathbb{F}_p$ with $\det(D_3^{\text{ext}}(\xi)) \neq 0$, compute the exact extraneous-free quotient $R_3(\xi) = \det(D_3^{\text{raw}}(\xi)) / \det(D_3^{\text{ext}}(\xi))$ (dividing out the exact $16 \times 16$ corner block of degree `64`), interpolate $R_3(x_1)$ (exact degree $4|B|^2$), compute $G_3(x_1) = \gcd(R_3(x_1), f_B(x_1))$, extract roots $x_1 \in B$ via Cantor–Zassenhaus, and back-solve for all $(x_1, x_2, x_3) \in B^3$.
  2. **Symmetric $(e_1, e_2, e_3)$ Trivariate Dixon $D_3^{\text{sym}}(e_1)$:** Exact trivariate Dixon matrix eliminating $(e_2, e_3)$ from $\{\widetilde{S}_4(e_1, e_2, e_3, x_Q), r_1, r_2\}$. Measure matrix dimensions and generic rank $r$, select a Kapur–Saxena–Yang maximal non-singular $r \times r$ minor $M(e_1)$, interpolate $\det(M(e_1))$, extract all $\mathbb{F}_p$ roots $e_1$ via Cantor–Zassenhaus, recover $(e_2, e_3)$ from the right nullspace / bivariate back-solve, verify $r_0 = 0$ and factor $T^3 - e_1 T^2 + e_2 T - e_3$ into distinct unordered triples $\{x_1, x_2, x_3\} \subset B$.
  3. **`msolve 0.11.0` F4 (Raw & Symmetric):** Run `msolve -v 2 -x 2 -t 1` on BOTH raw $\{S_4, f_B(x_1), f_B(x_2), f_B(x_3)\}$ AND symmetric $\{\widetilde{S}_4, r_0, r_1, r_2\}$.
  4. **Direct $O(|B|^2)$ Pair-Table MITM:** Enumerate all pairs $(x_1, x_2) \in B^2$ (solving $S_3(x_1, x_2, z) = 0$ for intermediate $z$) and match against $(x_3, x_Q)$ via $S_3(x_3, x_Q, z) = 0$ in $O(|B|^2)$ time.
  5. **Exhaustive $B^3$ / $\binom{B}{3}$ Oracle:** Verify `100.0%` exact parity on all ordered triples (raw solvers) and all distinct unordered triples (symmetric solvers).
- **Matched $W = 16$ Cycle-Free Pollard $\rho$ (`12..18b`):** Across `7` bit-lengths (`12..18b`), `4` prime-order curves per bit-length (`28` curves), `4` random targets per curve (`112` solves total), execute exact cycle-free $W = 16$ Teske-walk Pollard $\rho$ with Brent/Floyd detection, verify `[x_rec] G == Q` on `112/112` solves, measure $S_\rho = \text{ops}/\sqrt{N}$, and compare against the exact Dixon-Semaev end-to-end cost model at optimal $\delta^*$.

### 2.5 Panel 3: Zero-Dep Core Lean 4 Formalization
- `lean/DixonResultantSemaev.lean` under `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 35` constructive/algebraic theorems, `0 sorry`, standard axioms only, `lake build` `< 5 s`.

---

## 3. Validity, Invalidation, and Stop Rules

- **Strict bounded runtime:** `cargo test --release` `< 3 s`, full `benchrec` run `< 45 s` (target `< 20 s`), `lake build` `< 5 s`.
- **Invalidation triggers:**
  1. Any disagreement in exact solution sets between Dixon/Bézout, `msolve 0.11.0` F4, MITM, or exhaustive enumeration (`< 100.0%` parity).
  2. Any failure of $\det(B_y(x)) = \det(S_y(x)) = \det(L_0 - x L_1)$ in Panel 1A or extraneous-factor quotient identity $R_3(\xi) = \pm \prod_{r_2, r_3 \in B} S_4(\xi, r_2, r_3, x_Q)$ in Panel 2.
  3. Any Pollard $\rho$ solve failing `[x_rec] G == Q`.
  4. Any `sorry`, `axiom`, `native_decide`, or `lake build` error in `lean/DixonResultantSemaev.lean`.
- **No silent censoring:** Any solver failure or timeout is recorded explicitly in `results.json`.
- **Seed immutability:** `SEEDS.json` is committed in Commit 1 and never modified afterwards.
