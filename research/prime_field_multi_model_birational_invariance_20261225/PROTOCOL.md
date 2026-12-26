# Study Protocol: Prime-Field `E(F_p)` Multi-Model Birational-Equivalence & Encoding-Invariance Audit (`PRIME-MULTI-MODEL-BIRATIONAL-INVARIANCE-20261225`)

- **Study ID:** `PRIME-MULTI-MODEL-BIRATIONAL-INVARIANCE-20261225`
- **Spec ID:** `EXP-PMMB-001`
- **Wave:** Wave 62C
- **Date Frozen:** `2026-12-26`
- **Status:** Preregistered (Commit 1 — frozen before native implementation and measurement)
- **PCC Policy:** Every empirical number, ratio, exponent, Z-score, and claim in this study is tagged `[pcc:unverified]`; zero `PCC-*` IDs are minted.

## 1. Scientific Question & Motivation

Elliptic curves over prime fields $\mathbb{F}_p$ admit multiple birationally equivalent algebraic curve models and coordinate presentations:

1. **Short Weierstrass:** $W_{\alpha,\beta}: y^2 = x^3 + \alpha x + \beta$,
2. **Montgomery:** $M_{A,B}: B v^2 = u^3 + A u^2 + u$,
3. **Twisted Edwards:** $E_{a,d}: a x^2 + y^2 = 1 + d x^2 y^2$,
4. **Jacobi Quartic:** $J_{a_J}: w^2 = t^4 + 2 a_J t^2 + 1$,
5. **Hessian:** $H_d: X^3 + Y^3 + Z^3 = 3 d X Y Z$,
6. **Fractional-Linear Möbius Charts:** $u = \frac{c_1 x + c_2}{c_3 x + c_4}$ ($c_1 c_4 - c_2 c_3 \not\equiv 0 \pmod p$, pole chosen off $E(\mathbb{F}_p)$).

In constructive elliptic-curve cryptography, switching from Short Weierstrass to Montgomery ladders, Twisted Edwards extended coordinates, Jacobi quartics, or Hessian projective coordinates yields genuine constant-factor arithmetic speedups (and unified/complete addition formulas). A recurring cryptanalytic question is whether changing the algebraic model or coordinate chart also changes any *cryptanalytic* invariant of the prime-order subgroup $G_r \subset E(\mathbb{F}_p)$:

- Does small-coordinate factor-base smoothness ($m = 2$ or $m = 3$ relation yield) improve in Montgomery, Twisted Edwards, Jacobi Quartic, Hessian, or Möbius coordinates?
- Does scalar-to-coordinate leakage (Pearson $|r|$, `16x16` MI, `512`-pt FWHT spectral peak) appear in any model?
- Does expressing the $m = 2$ point-decomposition system in Montgomery, Twisted Edwards, Jacobi Quartic, or Hessian coordinates reduce `msolve 0.11.0` F4 regularity $d_{\mathrm{F4}}$ or peak Macaulay matrix size relative to Short Weierstrass Semaev $S_3(x_1, x_2, x_Q) = 0$?
- Can any birational curve transformation break the $\Omega(\sqrt{r})$ discrete-logarithm barrier?

This study answers all four questions end-to-end via zero-dependency `#![forbid(unsafe_code)]` Rust code, live `msolve 0.11.0` F4 solves, and a zero-dependency core Lean 4 (`v4.34.1`) formalization.

## 2. Experimental Design (4 Panels)

All random instances, curve selections, point samples, targets, and permutation nulls are generated deterministically from `SEEDS.json` (immutable after Commit 1) via `splitmix64-v1`.

### Panel 1 — Positive Controls: Exact 6-Model Birational Isomorphisms & Constant-Factor Arithmetic Speedup (`32` Prime-Subgroup Curves, `14..20b`)

1. **Family A (`12` curves, `14..20b`, $p \equiv 1 \pmod 4$, $\#E = 4 r$ with $r$ prime):**
   Constructed from Jacobi quartic parameter $a_J \in \mathbb{F}_p$ with $a_J^2 - 1 = c^2$ ($c \in \mathbb{F}_p^*$), yielding exact simultaneous $\mathbb{F}_p$-rational birational isomorphisms across **4 models**:
   - Jacobi Quartic $J_{a_J}: w^2 = t^4 + 2 a_J t^2 + 1$,
   - Short Weierstrass $W_{\alpha,\beta}: y^2 = x^3 + \alpha x + \beta$ with $\alpha = -4 - \frac{4a_J^2}{3}$, $\beta = \frac{16 a_J^3}{27} - \frac{16 a_J}{3}$, via $X = \frac{2(w+1)}{t^2}$, $x = X + \frac{2a_J}{3}$, $y = \frac{2(X+2a_J)}{t}$,
   - Montgomery $M_{A,B}: B v^2 = u^3 + A u^2 + u$ with $B = 2c$, $A = -\frac{2a_J}{c}$, via $u = \frac{x + 4a_J/3}{2c}$, $v = \frac{y}{4c^2}$,
   - Twisted Edwards $E_{a_E, d_E}: a_E x_e^2 + y_e^2 = 1 + d_E x_e^2 y_e^2$ with $a_E = \frac{A+2}{B}$, $d_E = \frac{A-2}{B}$, via $x_e = \frac{u}{v}$, $y_e = \frac{u-1}{u+1}$.
2. **Family B (`8` curves, `14..20b`, $p \equiv 2 \pmod 3$, $\#E = 3 r$ with $r$ prime):**
   Constructed from Hessian $H_d: X^3 + Y^3 + Z^3 = 3 d X Y Z$ ($d^3 \neq 1$) with exact birational map to Short Weierstrass $W_{A,B}$ ($A = -27 d(d^3 + 8)$, $B = 54(d^6 - 20 d^3 - 8)$):
   $$x = \frac{12(d^3 - 1) Z}{X + Y + d Z} - 9 d^2, \qquad y = \frac{36(d^3 - 1)(X - Y)}{X + Y + d Z},$$
   and denominator-free inverse $X = 36(d^3-1) - 3 d w + y$, $Y = 36(d^3-1) - 3 d w - y$, $Z = 6 w$ where $w = x + 9 d^2$.
3. **Family C (`12` curves, `14..20b`, strictly $h = 1$ prime-order $\#E = r$):**
   Short Weierstrass $y^2 = x^3 + A x + B$ paired with a PRNG-chosen invertible Möbius chart $u = \frac{c_1 x + c_2}{c_3 x + c_4}$ ($c_1 c_4 - c_2 c_3 \not\equiv 0$, $c_3 \neq 0$, pole $x_{\text{pole}} = -c_4 / c_3$ chosen with $x_{\text{pole}}^3 + A x_{\text{pole}} + B$ a quadratic non-residue in $\mathbb{F}_p$ so every affine point maps to a finite $u \in \mathbb{F}_p$).
4. **Isomorphism Gate:** On each of the `32` curves, sample `400` point pairs $(P, Q) \in G_r \times G_r$ (`12,800` pairs total) and assert `100.0%` on-curve equation satisfaction, exact round-trip $\phi^{-1}(\phi(P)) = P$, and exact group homomorphism $\phi(P + Q) = \phi(P) + \phi(Q)$ across every model.
5. **Arithmetic Speedup Positive Control:** On all `12` Family A curves (`100` random scalars each = `1,200` scalar multiplications) and all `8` Family B curves (`100` random scalars each = `800` scalar multiplications), count exact $\mathbb{F}_p$ multiplications (`fmul`, counting both `mul` and `sqr`) for:
   - Short Weierstrass Jacobian coordinates (double-and-add),
   - Montgomery $x$-only ladder (`xDBLADD`, constant-time),
   - Twisted Edwards extended coordinates $(X:Y:T:Z)$ (Hisil–Wong–Carter–Dawson),
   - Jacobi Quartic projective addition/doubling,
   - Hessian projective addition/doubling (on Family B).
   Verify `100.0%` exact output parity with affine `[k]G` and report `fmul/bit` ratio and `group_step_count` ratio (`1.0000x`).

### Panel 2 — Cross-Model Coordinate Pseudorandomness & `m = 2, 3` Relation-Yield Invariance (`24` Curves, `12..18b`)

Construct `24` curves across `12..18b` (`8` Family A, `8` Family B, `8` Family C), covering all `7` coordinate presentations: `weierstrass_x`, `montgomery_u`, `edwards_x`, `edwards_y`, `jacobi_u`, `hessian_xz`, `mobius_u`.

1. **`m = 2` and `m = 3` Relation-Yield Test:**
   - For $m = 2$, choose even $|B_2| = 2 \cdot \mathrm{round}(0.5 \sqrt{r})$ (clamped to $[6, r-2]$). For $m = 3$, choose even $|B_3| = 2 \cdot \mathrm{round}(0.6 r^{1/3})$ (clamped to $[6, r-2]$).
   - Construct the small-coordinate factor base $B_{\text{small}}$ as the $|B|$ non-identity points of $G_r$ with smallest integer `coord(P) in [0, p-1]`.
   - Construct `10` matched random factor bases $B_{\text{rand}}^{(t)}$ of identical cardinality $|B|$ and identical negation structure (pairs $\{P, -P\}$ for negation-invariant coordinates `weierstrass_x`, `montgomery_u`, `edwards_y`, `mobius_u`; uniform distinct points of $G_r \setminus \{\mathcal{O}\}$ for `edwards_x`, `jacobi_u`, `hessian_xz`).
   - Evaluate exact decomposition hit rate on `500` random targets $Q \in G_r \setminus \{\mathcal{O}\}$ (checking $Q \in B + B$ for $m = 2$ and $Q \in B + B + B$ for $m = 3$). Compute the two-sample binomial Z-score per curve (comparing `B_small` hit rate against the pooled `10`-trial random-FB hit rate) and combine across curves per model via Stouffer's Z.
2. **Coordinate Pseudorandomness Battery (`Pearson |r|`, `16x16 MI`, `512`-pt FWHT):**
   - Generate $S_k = \text{coord}([k]G)$ for $k = 1, \dots, 512$ (cycling only if $r \le 512$, though $r \ge 2^{10} > 512$ on all `12..18b` curves).
   - Compute (a) Pearson $|r(k, S_k)|$, (b) `16x16` Mutual Information in bits between 16 equal-width bins of $k$ and 16 equal-width bins of $S_k \in [0, p)$, and (c) `512`-pt Fast Walsh–Hadamard Transform peak $\max_{w \neq 0} |\mathrm{FWHT}(2 S_k / p - 1)[w]| / \sqrt{512}$.
   - Compare against `200` Fisher–Yates permutations of the exact same `512`-element vector $S$, compute per-curve Z-scores, and combine per model via Stouffer's Z.
3. **End-to-End Cold ECDLP Solves (`128` verified solves, `>= 96` required):**
   - On `8` Family A curves (`12..18b`, `2` random targets/curve = `16` targets), run `6` cold solvers: $W = 16$ Pollard rho in Weierstrass, Montgomery, and Twisted Edwards (`48` solves), plus cold $m = 2$ small-coordinate Index Calculus (exact $B + B$ table + random relation collection + signed cycle linear algebra over $\mathbb{F}_r$) in Weierstrass, Montgomery, and Twisted Edwards (`48` solves).
   - On `8` Family B curves (`1` target/curve), run $W = 16$ Pollard rho and cold $m = 2$ IC in Hessian (`16` solves).
   - On `8` Family C curves (`1` target/curve), run $W = 16$ Pollard rho and cold $m = 2$ IC in Möbius (`16` solves).
   - Verify `[k_rec]G == Q` on `128/128` solves and fit OLS log-log group-operation exponents across bit-lengths `12..18b`.

### Panel 3 — Live `msolve 0.11.0` F4 5-Model `m = 2` Decomposition Shootout (`p in {103, 307, 1009}`, `|B| in {4, 6, 8}`)

For each $p \in \{103, 307, 1009\}$ and $|B| \in \{4, 6, 8\}$, construct exact factor bases $B_{\pm}$ ($|B|$ distinct $\pm$-pairs) and a target $Q = P_0 + P_1 \notin 2 B_{\pm}$ (guaranteed decomposable, non-diagonal):
- On Family A (`W+M+E+J`, parameters `a_J in {3, 10, 54}`): emit exact algebraic systems in Short Weierstrass `S_3` (`2` vars), Montgomery `S_3^{Mont}` (`2` vars), Twisted Edwards complete addition (`4` vars), and Jacobi Quartic exact addition + $w = R_B(t^2)$ (`4` vars).
- On Family B (`W+H`, parameters `d in {5, 10, 2}`): emit Short Weierstrass `S_3` (`2` vars) and Hessian cubic addition with non-degeneracy Rabinowitsch variable `s * Z_3 = 1` (`5` vars).
- On the unified 5-model curve at $p = 1009$ (`d = 14`, $\#E = 1044 = 36 \cdot 29$, $r = 29$ prime): emit ALL FIVE models (`W, M, E, J, H`) on the **exact same curve and exact same factor base $B_{\pm}$ and target $Q$**.
- Solve every system with live `msolve 0.11.0 -v 2 -t 1` under a strict `2500 ms` per-call wall timeout (recording any timeout as explicitly censored, never silently dropped).
- Verify `100.0%` exact quotient-dimension / solution-set parity across all uncensored models, and compare `d_F4`, peak Macaulay matrix cells, and wall time against exact `O(|B|)` MITM and $W = 16$ Pollard rho.

### Panel 4 — Constructive Core Lean 4 (`v4.34.1`) Formal Verification

File `lean/PrimeMultiModelBirational.lean` (zero external dependencies, `leanprover/lean4:v4.34.1`, `>= 55` proved theorems, `0 sorry`, standard axioms only, `lake build < 15 s`) formalizing:
1. Exact group-isomorphism `m`-summand relation-set bijection and cardinality/multiplicity preservation,
2. Exact Montgomery $\leftrightarrow$ Short Weierstrass, Twisted Edwards $\leftrightarrow$ Montgomery, Jacobi Quartic, Hessian, and Möbius algebraic birational identities,
3. Exact Shoup/Nechaev generic-group encoding-invariance theorem and constructive $\Omega(\sqrt{r})$ query lower bound (`q^2 >= r / 2` for success probability $\ge 1/2$), plus constant-factor arithmetic scaling invariance.

## 3. Stopping, Invalidation & Censoring Rules

- **Invalidation:** Any homomorphism/round-trip failure in Panel 1; any ECDLP solve failing `[k_rec]G == Q`; any uncensored Panel 3 solution-set parity mismatch between models; or any `sorry`, custom axiom, or `native_decide` in Lean 4.
- **Censoring:** Any `msolve 0.11.0` call exceeding `2500 ms` is terminated cleanly, marked `censored: true`, and reported explicitly without dropping the cell.
- **Replay Discipline:** Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PMMB-001.yaml`, `experiment.yaml`, and `docs/ACTIVE.md` (`[ ]`). Commit 2 adds the zero-dep Rust crate and Lean 4 formalization. Commit 3 records the clean-tree `benchrec` run (`commit_dirty: false`, `< 20 s`), Otto certificate audit (`otto audit --reverify`), `otto lint-prose REPORT.md`, `REPORT.md`, `REPORT.svg` (`< 64 KiB`), `REPORT.pdf` (`< 64 KiB`), and `docs/ACTIVE.md` (`[x]`), removing `native/target/` and `lean/.lake/` prior to committing.
