# Protocol: Bivariate Coppersmith / Howgrave-Graham `LLL` vs Semaev `S_3` Small-Root Existence on Prime-Order `E(F_p)` (`PRIME-COPPERSMITH-BIVARIATE-SEMAEV-SMALLROOT-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-BIVARIATE-SEMAEV-SMALLROOT-20261225`
- **Spec ID:** `EXP-PCBS-001`
- **Date:** `2026-12-26` (Wave 70B)
- **Branch:** `research/prime-coppersmith-bivariate-semaev-smallroot-20261225`
- **Status:** Preregistered before implementation and measurement `[pcc:unverified]`

## 1. Scientific Question

Coppersmith's bivariate modular small-root method (Howgrave-Graham / Jochemsz–May shift-polynomial `LLL` lattice reduction + exact integer Sylvester resultant) solves bivariate polynomial congruences $f(x_1, x_2) \equiv 0 \pmod{p}$ over $\mathbb{Z}$ in **polynomial time** whenever $(x_1, x_2)$ lies inside a sufficiently small box $[0, p^\beta]^2$. On a cold prime-order short-Weierstrass elliptic curve $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$, Semaev's third summation polynomial
$$
S_3(x_1, x_2, x_Q) = (x_1 - x_2)^2 x_Q^2 - 2\big((x_1 + x_2)(x_1 x_2 + A) + 2 B\big) x_Q + (x_1 x_2 - A)^2 - 4 B (x_1 + x_2) \equiv 0 \pmod{p}
$$
characterizes decompositions $P_1 + P_2 = \pm Q$ for factor-base abscissae $x_1, x_2 < B = p^\beta$.

We test rigorously whether bivariate Coppersmith `LLL` can recover cold $S_3$ factor-base relations faster than generic $O(\sqrt{N})$, or whether there is an **exact, formally provable Existence-vs-Coppersmith Disjointness Gap**:

- **Q1 (Positive Control & Calibration):** Does our zero-dependency exact-`BigInt` Howgrave-Graham `LLL` + integer Sylvester resultant + Cantor–Zassenhaus root-extraction engine achieve `100.0%` Howgrave-Graham norm satisfaction ($\|h_1\|_2 < p^m / \sqrt{\dim}$), `100.0%` exact over-$\mathbb{Z}$ vanishing ($h_1(\text{root}) = 0$ and $h_2(\text{root}) = 0$), and `100.0%` polynomial-time root & curve recovery ($P_1 + P_2 = \pm Q$) both on `48` planted real $E(\mathbb{F}_p)$ $S_3$ decompositions (`24..36b`, $\beta \in \{0.08, 0.10, 0.115, 0.128\}$ below $\beta_{\text{JM}}(S_3) = 1/6$) and on `32` calibrated total-degree-$2$ bivariate congruences (`24..36b`, $\beta \in \{0.10, 0.14, 0.18, 0.21\}$ below $\beta_{\text{deg2}} = 1/4$) `[pcc:unverified]`?
- **Q2 (Existence-vs-Coppersmith Disjointness Cliff):** Across `16` prime-order curves (`16..32b` LLL sweep across $\beta \in [0.08, 0.50]$) paired with `16` prime-order curves (`14..20b`, `64` cold random targets $Q$ exhaustively scanned across $\beta \in [0.10, 0.50]$), does the Howgrave-Graham norm ratio $\|h_1\|_2 / (p^m / \sqrt{\dim})$ cross `1.0` strictly below $\beta_{\text{JM}}(S_3) = 1/6 < 1/4$ and explode $\gg 1.0$ by $\beta \in [0.25, 0.50]$ (`0%` over-$\mathbb{Z}$ vanishing at $\beta = 0.50$), while cold $S_3$ solutions remain identically **`0/64`** inside both $[0, p^{1/6}]^2$ and $[0, p^{1/4}]^2$ and only begin to exist at $\beta \ge \beta_{\text{exist}} = 1/2$ `[pcc:unverified]`?
- **Q3 (Higher-Arity $S_{m+1}$ Exponential Divergence, Pollard Rho Baseline & Lean 4 Proof):** For general $S_{m+1}(x_1, \dots, x_m, x_Q) \equiv 0 \pmod{p}$ ($m \in \{2, 3, 4, 5, 6\}$, $\deg_{x_i} = 2^{m-1}$), does the exact Jochemsz–May ceiling $\beta_{\text{JM}}(m) = \frac{2}{m(m+1) 2^{m-1}}$ collapse exponentially relative to $\beta_{\text{exist}}(m) = 1/m$, while `64/64` verified cold $W = 16$ Pollard rho solves (`16..24b`) hold at OLS scaling $\hat{\alpha}_\rho \approx 0.50$ and `>= 65` zero-`sorry` core Lean 4 (`v4.34.1`) theorems formally certify the entire obstruction `[pcc:unverified]`?

## 2. Panel 1: Positive Control — Live Bivariate Coppersmith / Howgrave-Graham `LLL` + Integer Resultant

### 2.1 Algebraic Formulations Implemented
1. **$S_2$-Symmetric Quadratic Conic $S_3^{\text{sym}}(u, v; x_Q)$:** Exploiting $u = x_1 + x_2$, $v = x_1 x_2$:
   $$
   S_3^{\text{sym}}(u, v; x_Q) = v^2 - 2 x_Q u v + x_Q^2 u^2 - (4 x_Q^2 + 2 A) v - (2 A x_Q + 4 B) u + (A^2 - 4 B x_Q) \equiv 0 \pmod{p}.
   $$
   With $0 \le x_1, x_2 < X = \lfloor p^\beta \rfloor$, we center $u' = u - u_0$ ($|u'| \le U_{\text{eff}} = X$) and $v' = v - v_0$ ($|v'| \le V_{\text{eff}} = \lceil X^2 / 2 \rceil$), monic in $(v')^2$. Shift basis: triangular monomials $a + b \le 2m + t$ with $k(a, b) = \min(m, \lfloor b/2 \rfloor)$, shifts $(u')^a (v')^{b - 2k} F(u', v')^k p^{m - k}$. Asymptotic Coppersmith condition $U_{\text{eff}} V_{\text{eff}} < p^{1/2} \iff p^{3\beta} < p^{1/2} \iff \beta < \beta_{\text{JM}}(S_3) = 1/6 \approx 0.1667$.
2. **Direct Bidegree-$(2, 2)$ $S_3(x_1, x_2, x_Q)$:** Monic in $x_1^2 x_2^2$ on rectangular shifts $(a, b) \in [0, 2m + t] \times [0, 2m]$ with $k(a, b) = \min(m, \lfloor a/2 \rfloor, \lfloor b/2 \rfloor)$, scaled by centered coordinates $x_i' = x_i - \lfloor X/2 \rfloor$. Asymptotic Coppersmith condition $\beta < 1/(3 \cdot 2) = 1/6$, matching the symmetric representation identically while using larger lattice dimension (`dim = 30` at `m = 2, t = 1` vs `dim = 21`).
3. **Total-Degree-$2$ Equal-Bound Calibration Control $g(x_1, x_2) \equiv 0 \pmod{p}$:** Monic in $x_2^2$ with equal bounds $X_1 = X_2 = p^\beta$ (centered $X_{\text{eff}} = \lceil X/2 \rceil$), triangular shifts $a + b \le 2m + t$ (`m = 4, t = 2`, `dim = 66`), whose exact asymptotic ceiling is $\beta_{\text{deg2}} = 1/4 = 0.25$.

### 2.2 Corpus & Exact Polynomial-Time Recovery Pipeline
- **Panel 1A (`S_3` Planted Small-Root Recovery):** `12` prime-order curves (`24, 28, 32, 36b`, `3` per bit-size) $\times$ `4` planted $\beta \in \{0.08, 0.10, 0.115, 0.128\}$ = `48` instances (`m = 3, t = 2`, `dim = 45`), plus `12` direct bidegree-$(2, 2)$ cross-checks at $\beta = 0.08$ (`m = 2, t = 1`, `dim = 30`). For every instance, real curve points $P_1 = (x_1, y_1), P_2 = (x_2, y_2) \in E(\mathbb{F}_p)$ with $1 \le x_1 < x_2 < \lfloor p^\beta \rfloor$ are planted and $Q = P_1 + P_2$ is computed on $E(\mathbb{F}_p)$.
- **Panel 1B (Total-Degree-$2$ Calibration):** `8` prime moduli (`24, 28, 32, 36b`, `2` per bit-size) $\times$ `4` planted $\beta \in \{0.10, 0.14, 0.18, 0.21\}$ = `32` instances (`m = 4, t = 2`, `dim = 66`).
- **Exact Zero-Brute-Force Pipeline:**
  1. Exact arbitrary-precision `BigInt` shift-lattice construction (`#![forbid(unsafe_code)]`, zero external crates).
  2. Exact `BigInt`-basis `LLL` reduction ($\delta = 0.99$, iterative Babai size-reduction with re-orthogonalization).
  3. Exact `BigInt` Howgrave-Graham norm check: $\dim \cdot \|h_i\|_2^2 < p^{2m}$ (ratio $\|h_i\|_2 / (p^m / \sqrt{\dim}) < 1.0$).
  4. Exact over-$\mathbb{Z}$ evaluation verification: $h_1(\text{root}) = 0$ AND $h_2(\text{root}) = 0$ in exact `BigInt` arithmetic (not merely $\bmod p$).
  5. Exact integer Sylvester resultant $R(u') = \text{Res}_{v'}(h_1, h_j) \in \mathbb{Z}[u']$ (selecting the first LLL vector $h_j$ algebraically independent of $h_1$ via exact multi-prime Sylvester determinants + CRT) followed by Cantor–Zassenhaus root extraction over $\mathbb{F}_q$ ($q$ a `61`-bit prime $> 4 U$) and exact `BigInt` verification $R(u^*) = 0$, back-substitution into $h_1(u^*, v') = 0$ for $v^*$, exact integer quadratic solve $T^2 - u T + v = 0$ for $(x_1, x_2)$, and exact elliptic-curve verification $P_1 + P_2 = \pm Q$.

## 3. Panel 2: Exact Existence-vs-Coppersmith Disjointness Cliff

### 3.1 Coppersmith Norm-Ratio & Over-$\mathbb{Z}$ Vanishing Cliff (`16` Curves, `16..32b`)
Across `16` prime-order curves (`16, 18, 20, 22, 24, 26, 28, 32b`, `2` per bit-size) and `13` values of $\beta \in \{0.08, 0.10, 0.12, 0.14, 0.167, 0.18, 0.22, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50\}$ (`208` LLL runs at `m = 3, t = 1`, `dim = 36`), we measure:
- Exact Howgrave-Graham norm ratio $\rho_{\text{HG}} = \|h_1\|_2 / (p^m / \sqrt{\dim})$,
- Exact over-$\mathbb{Z}$ vanishing rate of $h_1$ and $h_2$ on planted roots inside $[0, p^\beta]^2$.

### 3.2 Exhaustive Cold `S_3` Relation Density Scan (`16` Curves, `14..20b`, `64` Cold Targets)
Across `16` prime-order curves (`14, 16, 18, 20b`, `4` per bit-size) and `4` scalar-blind random cold targets $Q = [k_Q] G$ per curve (`64` cold targets total), we exhaustively enumerate ALL ordered pairs $0 \le x_1 < x_2 < \lfloor p^\beta \rfloor$ corresponding to curve points $P_1, P_2 \in E(\mathbb{F}_p)$ satisfying $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$ (i.e., $P_1 + P_2 = \pm Q$) across $\beta \in \{0.10, 0.167, 0.22, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50\}$, comparing observed counts against the exact birthday expectation $\mathbb{E}[\#\text{sols}] = \binom{|F_B|}{2} \cdot \frac{2}{N} \approx \frac{p^{2\beta - 1}}{4}$ (for $|F_B| \approx p^\beta / 2$ distinct $x$-coordinates on $E(\mathbb{F}_p)$ with $2$ sign choices per pair and $\pm Q$ symmetry).

## 4. Panel 3: General $S_{m+1}$ (`m = 2..6`) Exponential Divergence & Cold `W = 16` Pollard Rho Baseline

1. **Exact Higher-Arity $S_{m+1}$ Bounds ($m \in \{2, 3, 4, 5, 6\}$):** Compute exact individual degree $d_m = 2^{m-1}$, exact asymptotic Jochemsz–May hypercube ceiling $\beta_{\text{JM}}(m) = \frac{2}{m(m+1) 2^{m-1}}$, naive degree ceiling $\beta_{\text{deg}}(m) = \frac{1}{m 2^{m-1}}$, univariate-oracle ceiling $\beta_{\text{univ}}(m) = \frac{1}{2^{m-1}}$, existence threshold $\beta_{\text{exist}}(m) = 1/m$, and the collapsing ratio $\beta_{\text{JM}}(m) / \beta_{\text{exist}}(m) = \frac{1}{(m+1) 2^{m-2}}$, together with exact finite-shift lattice dimensions and determinant ratios.
2. **Cold $W = 16$ Pollard Rho Baseline:** Across `16` prime-order curves (`16..24b`, `4` cold targets/curve = `64` runs), execute Montgomery-batched $W = 16$ negation-map Pollard rho with deterministic Floyd/distinguished-point collision detection, verifying `64/64` exact $[k_{\text{rec}}] G = Q$, OLS `ops30` scaling slope $\hat{\alpha}_\rho$, and $O(1)$ working memory (`< 2 KiB`).

## 5. Zero-Dependency Core Lean 4 Formalization & Verification Gates

- `lean/CoppersmithBivariateSemaevSmallRoot.lean` (`leanprover/lean4:v4.34.1`, zero external packages, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`).
- Clean-tree `python3 tools/benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`), `/home/adamburan/work/otto/bin/otto audit --reverify` (`status: accept`, exit `0`), `/home/adamburan/work/otto/bin/otto lint-prose REPORT.md` (exit `0`), `REPORT.svg` & `REPORT.pdf` (`< 64 KiB` each), and `python3 tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
