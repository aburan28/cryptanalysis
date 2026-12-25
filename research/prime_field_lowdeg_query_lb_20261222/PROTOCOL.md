# Protocol: LOWDEG-QUERY-LOWER-BOUND-20261222

**Experiment ID:** `LOWDEG-QUERY-LOWER-BOUND-20261222`
**Leads:** `LEAD-EXO-low-degree-algebraic-query-bound`, `LEAD-EXO-lattice-query-lower-bound`
**Branch:** `research/prime-lowdeg-query-lb-20261222`
**Directory:** `research/prime_field_lowdeg_query_lb_20261222/`
**Status:** Frozen prior to implementation and measurement.

## 1. Scientific Question

Extends the generic group model (GGM) to permit an adversary to submit **degree-`D` polynomial coordinate tests** $F(x_1, y_1, \dots, x_m, y_m) = 0$ over $\mathbb{F}_p$ and **small-height integer/lattice queries** alongside group operations. We measure on four ordinary prime-order elliptic curves $E(\mathbb{F}_p)$ ($p \in \{101, 257, 509, 1009\}$, $r \ne p$), one anomalous control ($r = p = 257$), a generic $\mathbb{Z}/r\mathbb{Z}$ permutation null, and a planted linear control:

1. **Exact Interpolation & Annihilation Degree (`d_interp`):**
   - Bivariate coordinate-ring interpolation in $\mathbb{F}_p[x, y]/(y^2 - x^3 - a x - b)$ via exact even/odd decomposition $f(x, y) = A(x) + y B(x)$ over all $r - 1$ affine points $P_k = k G$ ($1 \le k \le r - 1$).
   - Weierstrass pole-order (Riemann–Roch / Lange–Winterhof) degree $d_{\mathrm{RR}} = \max(2 \deg A, 2 \deg B + 3)$ (with $d_{\mathrm{RR}} \le r$ on $r - 1$ points), plus univariate interpolation degree $\deg f(x)$ on the $m = (r - 1)/2$ distinct $x$-coordinates using representative $k_{\mathrm{rep}} = \min(k, r - k)$.
   - Target functions: $k \bmod p$, $k \bmod 2$, $k \bmod 3$, $\mathbf{1}_{k < r/2}$ (univariate: $\mathbf{1}_{k_{\mathrm{rep}} < r/4}$), and random permutation null $\pi(k) \bmod p$.
   - Exact annihilation check for binary predicates ($k \bmod 2$, $\mathbf{1}_{k < r/2}$) over $D = 1 \dots 16$: verify no nonzero $F(x, y)$ of Riemann–Roch degree $\le D$ vanishes on either support set.

2. **Exact Monomial Linear-Independence Rank Along Random `k`-Query Traces:**
   - For $D \in \{1, 2, 4, 8\}$, form the design matrix $M$ whose columns are all curve-reduced monomials $x^i y^j k^\ell$ ($j \in \{0, 1\}$, $i + j + \ell \le D$) evaluated along $T = \min(r - 1, \max(64, 2 \cdot \mathrm{ncols}))$ distinct random scalars $k_t \in \{1, \dots, r - 1\}$.
   - Measure exact rank deficiency $\mathrm{ncols} - \mathrm{rank}_{\mathbb{F}_p}(M)$ across `30` independent traces on $E(\mathbb{F}_p)$ vs `30` independent $\mathbb{Z}/r\mathbb{Z}$ permutation null traces, plus a planted low-degree control ($k = x$ at $D = 1$, $k = x^2 + 3x + 1$ at $D \ge 2$).
   - Also measure the curve-only coordinate monomial rank $\{x^i y^j : j \in \{0, 1\}, i + j \le D\}$ modulo $y^2 - x^3 - a x - b$.

3. **Exact Lattice-Query Short-Vector Leakage (2D Gauss / 3D LLL):**
   - For `100` random samples of $(x_i, y_i, k_i)$ with $P_i = k_i G$:
     - 2D relation lattice $\mathcal{L}_2(x_i, k_i) = \{(u, v) \in \mathbb{Z}^2 : u x_i + v k_i \equiv 0 \pmod p\}$, reduced by exact Gauss–Lagrange reduction; normalized metric $\|v_{\min}\|_2 / \sqrt{p}$.
     - 3D relation lattice $\mathcal{L}_3(x_i, y_i, k_i) = \{(u, v, w) \in \mathbb{Z}^3 : u x_i + v y_i + w k_i \equiv 0 \pmod p\}$, reduced by exact LLL ($\delta = 0.99$); normalized metric $\|v_{\min}\|_2 / p^{1/3}$.
   - Compare against a $\mathbb{Z}/r\mathbb{Z}$ permutation null (shuffled $k_i$) and a planted `x == k` positive control (exact short vector $(1, -1)$ with norm $\sqrt{2}$).

## 2. Frozen Curves

All curves are short Weierstrass $y^2 = x^3 + a x + b \pmod p$:

| Label | $p$ | $a$ | $b$ | $r = \#E(\mathbb{F}_p)$ | Type |
|---|---:|---:|---:|---:|---|
| `ord-101` | 101 | 1 | 46 | 109 | Ordinary prime-order |
| `ord-257` | 257 | 1 | 7 | 281 | Ordinary prime-order |
| `ord-509` | 509 | 1 | 17 | 503 | Ordinary prime-order |
| `ord-1009` | 1009 | 1 | 14 | 1013 | Ordinary prime-order |
| `anom-257` | 257 | 1 | 99 | 257 | Anomalous control ($r = p$) |

Generator $G$ is chosen deterministically as the affine point with smallest $x \ge 0$ (and smallest $y \in [0, p-1]$).

## 3. Pre-registered Falsifier

The lower-bound null hypothesis (ordinary prime-order $E(\mathbb{F}_p)$ behaves like a generic group against low-degree algebraic and small-height lattice coordinate queries over $\mathbb{F}_p$) is **falsified** if either:
- **(F1)** Any ordinary prime-order curve ($r \ne p$) exhibits bivariate Weierstrass interpolation degree $d_{\mathrm{RR}} < r / 2$ for any of $k$, $k \bmod 2$, $k \bmod 3$, or $\mathbf{1}_{k < r/2}$; OR
- **(F2)** Any degree-$D \le 4$ joint monomial trace reveals a non-trivial algebraic relation (rank deficiency) with $|z| \ge 4.0$ versus the $\mathbb{Z}/r\mathbb{Z}$ permutation null across $\ge 2$ primes.

## 4. Formal Verification Scope

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) in `lean/LowDegQueryLB.lean` proving:
1. Polynomial root-count bound over an integral domain / field: a nonzero univariate polynomial of degree $< N$ cannot vanish at $N$ distinct points (and thus cannot match a constant value at $\ge N$ distinct points unless constant).
2. Lagrange interpolation uniqueness: any two univariate polynomials of degree $< N$ agreeing on $N$ distinct points are identical.

## 5. Implementation & Audit Discipline

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/` passing `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
- Exact deterministic PRNG seeded from `SEEDS.json`.
- Closed `benchrec.py` record with `status: measured`, `commit_dirty: false`.
- `otto_lab/` passing `/home/adamburan/work/otto/bin/otto audit --reverify` with exit code `0`.
- Build directories (`native/target/`, `lean/.lake/`) deleted before final commit.
- Every empirical number/claim in `.md` files and PR body tagged `[pcc:unverified]`. Zero `PCC-*` IDs minted.
