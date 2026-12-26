# Pre-Registered Protocol: `PRIME-GROEBNER-F4-F5-MACAULAY-DEGREE-OF-REGULARITY-SEMAEV-EC-20261225` (`EXP-PGRB-001`)

**Wave:** 102D (Permanent Prime-Field `E(F_p)` ECDLP Research Campaign)  
**Experiment ID:** `EXP-PGRB-001`  
**Branch:** `research/prime-groebner-f4-f5-macaulay-dreg-semaev-ec-20261225`  
**Seed Manifest:** [`SEEDS.json`](./SEEDS.json) (immutable once committed)

---

## 1. Scientific Objective & Hypothesis

In algebraic cryptanalysis of elliptic-curve discrete logarithms over composite extension fields $\mathbb{F}_{q^n}$ (notably binary fields $\mathbb{F}_{2^n}$ via Gaudry–Diem–Faugère–Perret–Petit–Renault `FPPR` Weil descent), **Faugère `F4`/`F5` and XL Macaulay-matrix Gröbner basis solvers** achieve sub-exponential or low-degree solving because:
1. Restricting coordinates to a low-dimensional $\mathbb{F}_q$-linear subspace cuts the variable space with **degree-`1`** linear equations; and
2. Base-field equations $x_i^q - x_i = 0$ (degree `2` over $\mathbb{F}_2$) cap every variable's exponent at `1` (multilinear quotient of size $\le 2^n$) and collapse the **degree of regularity $d_{\text{reg}}$** to a tiny constant (`<= 3..4`) `[pcc:unverified]`.

Over a **prime field $\mathbb{F}_p$ directly** (no subfield $\mathbb{F}_q \subsetneq \mathbb{F}_p$, so Weil descent is trivial), index-calculus relation search via the $m$-th Semaev summation polynomial $S_m(x_1, \dots, x_{m-1}, x_Q) = 0$ must restrict each coordinate $x_i$ to a prime-field factor base $\mathcal{F}_B \subset \mathbb{F}_p$ of size $B \approx N^{1/m}$ using the defining polynomial
$$\Phi_B(x_i) = \prod_{b \in \mathcal{F}_B} (x_i - b) = 0, \qquad \deg(\Phi_B) = B.$$
Unlike $\mathbb{F}_2$, where the field equation has degree `2`, over $\mathbb{F}_p$ the factor-base defining polynomial has exact minimal degree $B = \lceil N^{1/m} \rceil$ (and the ambient prime-field equation $x_i^p - x_i = 0$ has degree $p$).

**Core Obstruction Hypothesis:** Over prime-order $E(\mathbb{F}_p)$ directly, the Macaulay matrix $M_D$ for the Semaev system $\{S_m(x_1, \dots, x_{m-1}, x_Q) = 0,\; \Phi_B(x_1) = 0, \dots, \Phi_B(x_{m-1}) = 0\}$ suffers **zero low-degree regularity collapse**:
- $\Phi_B(x_i)$ cannot even enter $M_D$ for $D < B$;
- For $m = 3$, the exact solving degree satisfies $D_{\text{sol}} = 2B + 1 > 2B = d_{\text{reg}}(3, B)$ with zero syzygy degree drops below $\min(4, B)$ until $D = 2B - 1$;
- For every $m \ge 3$, $d_{\text{reg}}(m, B) = (m - 1)(B - 1) + 2^{m-2}$ forces the Macaulay column count alone to satisfy
  $$\operatorname{Cols}(M_{d_{\text{reg}}}) = \binom{m - 1 + d_{\text{reg}}}{m - 1} = \Omega\big(B^{m-1}\big) = \Omega\big(N^{(m-1)/m}\big) \gg N^{1/2},$$
  and sparse/dense `F4` linear algebra to cost $\Omega(N^{2(m-1)/m}) \ge \Omega(N^{4/3})$ (sparse) and $\Omega(N^{3(m-1)/m}) \ge \Omega(N^2)$ (dense), strictly worse than $O(N^{1/2})$ Pollard rho for all $m \ge 3$ `[pcc:unverified]`.

---

## 2. Five-Panel Experimental Design

All native computation is implemented in a zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, edition `2021`) using deterministic `splitmix64-v1` streams seeded from `SEEDS.json`.

### Panel 1 — Positive Control A: Live Zero-Dep Rust `F4`/Macaulay Linearization Engine on Low-Degree $\mathbb{F}_p$ Systems
- **Engine:** Exact `grevlex` multivariate polynomials over $\mathbb{F}_p$, exact Macaulay matrix builder $M_D$ (shifting every $f_i$ by all monomials $u$ with $\deg(u) \le D - \deg(f_i)$), and exact $\mathbb{F}_p$ Gaussian row-echelon reduction (RREF), counting both exact nonzero-skipping (`sparse_fmuls`) and row-wise (`dense_fmuls`) field multiplications and inversions (`ops30 = fmuls + 30 * invs`).
- **Dataset:** `48` planted multivariate systems across `16` primes (`12..20b`: two primes at each of `12, 13, 14, 15, 16, 17, 18, 20b`):
  - `16` two-variable quadratic systems (`3` generic quadratics vanishing at planted $(r_1, r_2)$, solved at $D = 3$);
  - `8` two-variable cubic systems (`2` quadratics + `1` cubic vanishing at planted $(r_1, r_2)$, solved at $D = 4$);
  - `16` three-variable quadratic systems (`4` generic quadratics vanishing at planted $(r_1, r_2, r_3)$, solved at $D = 4$);
  - `8` three-variable bilinear/quadratic systems (`4` bilinear + `1` quadratic vanishing at planted $(r_1, r_2, r_3)$, solved at $D = 3$).
- **Checks:** Verify `48/48` (`100.0%`) exact root recovery directly from linear RREF rows of $M_{d_{\text{reg}}}$, zero evaluation residuals $f_i(r) = 0 \pmod p$, and OLS log-log slope of `sparse_fmuls` vs $\log_2(p)$ near `0.00 << 0.50` `[pcc:unverified]`.

### Panel 2 — Positive Control B: Live $\mathbb{F}_2$ Field-Equation $x_i^2 - x_i = 0$ Multilinear Cap & $d_{\text{reg}}$ Collapse
- **Dataset:** `32` planted $n$-variable quadratic systems over $\mathbb{F}_2$ (`8` systems for each $n \in \{3, 4, 5, 6\}$), each with a unique solution $r \in \mathbb{F}_2^n$ (exhaustively verified over all $2^n$ assignments) augmented with the $n$ degree-`2` Boolean field equations $x_i^2 - x_i = 0$.
- **Checks:** Run BOTH the explicit unquotiented Macaulay matrix $M_D$ (with $x_i^2 + x_i = 0$ literally included as input polynomials) AND the multilinear-quotient Macaulay matrix $M_D^{\text{ml}}$ (reducing $x_i^k \mapsto x_i$). Verify `32/32` (`100.0%`) exact root recovery at $D \le 3$ in both modes, exact parity between explicit and multilinear solutions, and multilinear column count strictly capped at $\sum_{d=0}^{D} \binom{n}{d} \le 2^n$ `[pcc:unverified]`.

### Panel 3A — Exact Prime-Field Semaev $S_3$ + $\Phi_B(x_i) = 0$ Macaulay-Matrix $d_{\text{reg}}$ & Column/Op Explosion Wall
- **Dataset:** `16` small prime-order curves $E(\mathbb{F}_p): y^2 = x^3 + Ax + b_E$ with $p \in [41, 251]$ and factor-base sizes $B \in \{3, 4, 5, 6, 7\}$ (schedule in `SEEDS.json`), each with a planted factor-base sum $Q = P_0 + P_1$ ($x(P_0), x(P_1) \in \mathcal{F}_B$, verified exact `2` symmetric roots $(b_0, b_1), (b_1, b_0)$ in $\mathcal{F}_B^2$) AND a paired empty target $Q_{\text{empty}}$ with `0` roots in $\mathcal{F}_B^2$.
- **Live Sweep:** Run the live Macaulay matrix engine $M_D$ across every degree $D = 2, 3, \dots, 2B + 1$:
  - Verify `16/16` have `0` factor-base rows and `0` degree drops for all $D < B$ (`Phi_B` cannot enter $M_D$ until $D \ge B$);
  - Verify exact first degree drop below $\min(4, B)$ occurs only at $D = 2B - 1$;
  - Verify exact solving degree $D_{\text{sol}} = 2B + 1 > 2B$ (`16/16` recover the exact univariate quadratic $(x_2 - b_0)(x_2 - b_1) = 0$ and linear sum $x_1 + x_2 = b_0 + b_1$ at $D = 2B + 1$, whereas at $D = 2B$ nullity is still `3` for both planted and empty targets!);
  - Record exact column count $\binom{2 + D_{\text{sol}}}{2} = (2B + 3)(B + 1) > 2B^2$, live `sparse_fmuls`, live `dense_fmuls`, and full dense Gaussian elimination cost, and regress $\log_2(\text{cost})$ against $\log_2(B)$ and $\log_2(D_{\text{sol}})$ `[pcc:unverified]`.

### Panel 3B — Cold Prime-Order $E(\mathbb{F}_p)$ Non-Degenerate $S_3$ & Universal $m \ge 3$ Macaulay Exponent Wall
- **Dataset:** `28` cold prime-order $E(\mathbb{F}_p)$ curves spanning `12..18b` (`4` curves per bit-length `12..18`), `1,000` cold targets $Q = [k]G$ per curve (`28,000` cold targets total).
- **Exact Algebraic Audits:**
  1. On all `28,000` cold targets, build $S_3(x_1, x_2, x_Q) = c_2(x_2) x_1^2 + c_1(x_2) x_1 + c_0(x_2)$ and verify:
     - Exact leading term $1 \cdot x_1^2 x_2^2$ ($\deg_{x_1} = \deg_{x_2} = 2$, total degree `4`);
     - Exact primitive coprimality $c_1(x_Q) = -4 y_Q^2 \ne 0 \pmod p$ (no $x_2$-only factor);
     - Exact discriminant identity $\Delta_{x_1}(x_2) \equiv 16 y_Q^2 (x_2^3 + A x_2 + b_E) \pmod p$ (all `5` polynomial coefficients identical, odd squarefree degree `3` since $4A^3 + 27b_E^2 \ne 0$ and $y_Q \ne 0$, certifying absolute irreducibility over $\overline{\mathbb{F}_p}$ with `0` degenerate factorizations across `28,000/28,000` targets!).
  2. On all `28` curves at $B = \lceil N^{1/3} \rceil$, construct exact $\Phi_B(x) = \prod_{b \in \mathcal{F}_B}(x - b)$ over $\mathbb{F}_p$, verify $\Phi_B(b) = 0$ for all $b \in \mathcal{F}_B$, monic degree exact `B`, and `0` degree drops (`28/28`).
  3. Across all `28` curves and $m \in \{3, 4, 5\}$ with $B = \lceil N^{1/m} \rceil$ and certified lower bound $d_{\text{reg}}(m, B) = (m - 1)(B - 1) + 2^{m-2}$, compute exact Macaulay columns $C(m - 1 + d_{\text{reg}}, m - 1)$, sparse-`F4` ($\text{Cols}^2$), and dense-`F4` ($\text{Cols}^3$), regressing log-log OLS slopes in $\log_2(N)$ and comparing head-to-head against matched Pollard rho `[pcc:unverified]`.

### Panel 4 — E2E Head-to-Head Benchmarks
- On all `28` cold prime-order curves (`12..18b`), run `W = 16` Montgomery-batched cycle-free negation Pollard rho across `4` cold targets per curve (`112` solves total), verifying `112/112` exact `[k_rec]G == Q`, measuring `ops30`, wall `ns`, peak RAM (`< 2 KiB`), and OLS scaling slope in $\log_2(N)$ (`~ 0.50`), and comparing directly against `F4`/Macaulay `S_3 + Phi_B` (`m = 3, 4, 5`) and the Panel 1 & Panel 2 positive controls `[pcc:unverified]`.

### Panel 5 — Zero-Dependency Core Lean 4 Formalization
- File: `lean/GroebnerF4F5MacaulayDregSemaevEcWall.lean`, toolchain `leanprover/lean4:v4.34.1`, zero Mathlib / external deps, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `>= 150` public constructive theorems covering:
  1. Binomial coefficient identities, Pascal monotonicity, and exact Macaulay column counts $C(n + D, n)$ including $C(2 + 2B, 2) = (2B+2)(2B+1)/2 > 2B^2$ and $C(2 + 2B + 1, 2) = (2B+3)(B+1) > 2B^2$;
  2. Prime-field factor-base defining-polynomial degree minimality ($\deg(\Phi_B) \ge B$ for any nonzero polynomial vanishing on $B$ distinct $\mathbb{F}_p$ elements, proving $\Phi_B$ cannot enter $M_D$ for $D < B$);
  3. Fröberg / Macaulay degree-of-regularity formula $d_{\text{reg}}(m, B) = (m - 1)(B - 1) + 2^{m-2}$, exact $m = 3$ (`B^3 >= N`) universal walls (`Cols^3 >= 8 N^2`, `sparse_LA^3 = Cols^6 >= 64 N^4`, `dense_LA = Cols^3 >= 8 N^2`), exact $m = 4$ (`B^4 >= N`) and $m = 5$ (`B^5 >= N`) universal walls, and strict dominance over Pollard rho $\sqrt{N}$ for all $m \ge 3$;
  4. Squarefree odd-degree-3 discriminant non-squareness obstruction for $S_3$ irreducibility and $\mathbb{F}_2$ multilinear cap $\sum \binom{n}{d} \le 2^n$ contrast;
  5. Concrete `secp256k1` (`2^{256}`, rho `2^{128}`) certification for $m = 3$ ($B = 2^{86}$, $\text{Cols} \ge 2^{173}$, sparse `F4` $\ge 2^{346}$, `+218` bits worse than `2^{128}` rho), $m = 4$ ($B = 2^{64}$, $\text{Cols} \ge 2^{194}$), and $m = 5$ ($B = 2^{52}$, $\text{Cols} \ge 2^{211}$) `[pcc:unverified]`.

---

## 3. Cost Model, Invalidation & Falsification Rules

- **Uniform Cost Metric:** `ops30 = fmuls + 30 * invs` (field multiplications + `30x`-weighted field inversions), alongside exact `sparse_fmuls`, `dense_fmuls`, Macaulay `Cols`, `Rows`, wall-clock time (`ns`), and peak working memory (`bytes`).
- **Invalidation Criteria:**
  1. Any Panel 1 (`48`) or Panel 2 (`32`) positive-control system fails exact root recovery or residual verification;
  2. Any Panel 3A (`16`) planted curve fails exact univariate root recovery at $D_{\text{sol}}$ or exhibits a factor-base row in $M_D$ for $D < B$;
  3. Any Panel 3B (`28,000`) cold target fails exact $\Delta_{x_1}(x_2) \equiv 16 y_Q^2(x_2^3 + A x_2 + b_E)$ or any of `112` Pollard rho solves fails `[k_rec]G == Q`;
  4. Any `sorry`, custom `axiom`, or `native_decide` appears in `lean/GroebnerF4F5MacaulayDregSemaevEcWall.lean`.
- **Falsification of Obstruction (Positive Lead Trigger):**
  If prime-field Semaev $S_3 + \Phi_B$ exhibited systematic syzygy degree drops reducing $D_{\text{sol}} = o(B)$ on Panel 3A, or reduced Macaulay column/LA scaling below `0.50` in $\log_2(N)$ on Panel 3B, or solved any cold `12..18b` curve faster than `W = 16` negation Pollard rho `[pcc:unverified]`.
