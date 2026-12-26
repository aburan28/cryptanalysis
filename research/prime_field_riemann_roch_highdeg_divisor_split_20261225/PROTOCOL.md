# Protocol: High-Degree Riemann–Roch $L(d \cdot O)$ Divisor Splitting on Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `EXP-PRRH-001` (`PRIME-RIEMANN-ROCH-HIGHDEG-DIVISOR-SPLIT-20261225`, Wave 69B)
- **Frozen Date:** `2026-12-25`
- **Branch:** `research/prime-riemann-roch-highdeg-divisor-split-20261225`
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1)

## 1. Scientific Question

Can **non-Semaev relation discovery via explicit Riemann–Roch spaces $L(d \cdot O)$ of high-degree divisors ($d \in \{3, 4, 5, 6, 8, 12\}$)** on a prime-order elliptic curve $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ — imposing $d - r$ factor-base vanishing conditions (including high-multiplicity osculating tangencies $\operatorname{ord}_P(f) \ge m$) via pure $O(d^3)$ linear algebra over $\mathbb{F}_p$ (bypassing Semaev resultant degree explosion) and testing special splitting conditions on the residual degree-$r$ divisor ($r \in \{1, 2, 3, 4\}$) — yield higher smoothness density, more independent relations, or any sub-rho ($< O(\sqrt{N})$) ECDLP solver? Or does every $(d, r)$ Riemann–Roch linear series stay locked at exact random splitting $(|B|/N)^r / r!$ ($\Omega(N^{2/3})$ best-case at $d = 3, r = 1$, degrading strictly with both higher $d$ and higher $r$)?

## 2. Exact Mathematical Construction

### 2.1 Canonical Monomial Basis of $L(d \cdot O)$
For $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ ($p > 3$ prime, $4A^3 + 27B^2 \not\equiv 0 \pmod p$), the Riemann–Roch theorem gives $\dim_{\mathbb{F}_p} L(d \cdot O) = d$ for every $d \ge 2$. Ordered by pole order at $O$ ($v_O(x) = -2$, $v_O(y) = -3$), the canonical basis is:
$$
\mathcal{B}_d = \{1, x, y, x^2, xy, x^3, x^2 y, \dots\}
$$
consisting of $\lfloor d/2 \rfloor + 1$ even-pole monomials $x^k$ ($0 \le k \le \lfloor d/2 \rfloor$) and $\lfloor (d - 3)/2 \rfloor + 1$ odd-pole monomials $x^k y$ ($0 \le k \le \lfloor (d - 3)/2 \rfloor$ for $d \ge 3$). Every $f \in L(d \cdot O)$ decomposes uniquely as $f(x, y) = A(x) + B(x) y$.

### 2.2 Exact Vanishing & Osculating Jet Linear System
For any affine point $P = (x_0, y_0) \in E(\mathbb{F}_p)$ with $y_0 \ne 0$, $t = x - x_0$ is a local uniformizer and $y(t) = \sum_{j=0}^{m-1} \alpha_j t^j \pmod{t^m}$ satisfies
$$
y(t)^2 \equiv (x_0 + t)^3 + A(x_0 + t) + B \pmod{t^m}, \qquad \alpha_0 = y_0,
$$
computed exactly in $O(m^2)$ field operations via $\alpha_j = (2 y_0)^{-1} \bigl([t^j]((x_0+t)^3 + A(x_0+t) + B) - \sum_{i=1}^{j-1} \alpha_i \alpha_{j-i}\bigr)$. Imposing $\sum_i m_i = d - r$ vanishing conditions $\operatorname{ord}_{P_i}(f) \ge m_i$ yields a $(d - r) \times d$ linear system $M c = 0$ over $\mathbb{F}_p$ whose right kernel $\ker(M) = L(d \cdot O - \sum_i m_i P_i)$ has dimension $\ge r$ (generically $r$).

### 2.3 Norm Polynomial, Exact Residual Division, & Sign Lifting
For any nonzero $f(x, y) = A(x) + B(x) y \in \ker(M)$, the norm polynomial
$$
N(f)(x) = A(x)^2 - (x^3 + A x + B) B(x)^2
$$
has degree $d' = -v_O(f) \le d$ and is exactly divisible by $\prod_i (x - x_{P_i})^{m_i}$ (modulo vertical factors $\gcd(A, B)$). Exact polynomial division yields the residual polynomial $R(x)$ of degree $r' = d' - (d - r) \le r$. We factor $R(x)$ over $\mathbb{F}_p$ using exact quadratic formula ($r' = 2$) or Cantor–Zassenhaus ($r' \ge 3$). For every $\mathbb{F}_p$-root $x_Q$ with $B(x_Q) \ne 0$, the unique matching curve point is $Q = (x_Q, -A(x_Q) B(x_Q)^{-1} \bmod p)$, automatically satisfying $f(Q) = 0$ and $Q \in E(\mathbb{F}_p)$. Abel–Jacobi conservation requires $\sum_i m_i P_i + \sum_j Q_j = O$ on $E(\mathbb{F}_p)$.

## 3. Experimental Design (3 Rigorous Panels)

### Panel 1 — Positive Controls: Exact $L(d \cdot O)$ Construction, Abel–Jacobi Conservation, & Structured-Splitting Controls
1. **Control 1A (Exact Engine & Abel–Jacobi Conservation):** Across $6$ prime-order curves ($12..16\text{b}$) and all $d \in \{3, 4, 5, 6, 8, 12\}$ with both distinct-point and osculating-jet ($\operatorname{ord}_P(f) \ge m$, $m \in \{2, 3, 4\}$) prescriptions across $r \in \{1, 2, 3, 4\}$, verify `100.0%` exact division remainder $0$, `100.0%` $f(Q_j) = 0$, and `100.0%` Abel–Jacobi conservation $\sum m_i P_i + \sum Q_j = O$.
2. **Control 1B (Planted Elliptic Subgroup Control):** On $4$ non-prime-order elliptic curves $E_{\text{sub}}(\mathbb{F}_p)$ ($12..15\text{b}$) containing an odd-order subgroup $H$ of index $h \in [16, 64]$, set factor base $B = H \setminus \{O\}$. Run the identical $L(d \cdot O)$ extractor ($d \in \{3, 4, 5, 6, 8, 12\}, r = 1$) and verify `100.0%` closure into $H$ (enrichment $16\times\text{--}64\times$ over random $|B|/N$, $Z \gg 50\sigma$).
3. **Control 1C (Genus-$0$ Conic Subgroup Control):** On $4$ genus-$0$ Pell conics $C(\mathbb{F}_p): u^2 - D v^2 = 1$ ($12..15\text{b}$) with planted subgroup $H \subset C(\mathbb{F}_p)$ of index $h \in [16, 64]$, verify that imposing $d - 1$ vanishing conditions in $H$ forces the $d$-th residual point into $H$ with `100.0%` rate ($Z \gg 50\sigma$).

### Panel 2 — High-Degree $d$ & Residual-Degree $r$ Special-Splitting Audit on 16 Cold Prime-Order $E(\mathbb{F}_p)$ Curves ($10..16\text{b}$)
Across $16$ deterministic cold prime-order curves ($4$ per rung at $10, 12, 14, 16\text{b}$, $N \ne p$), using natural low-$x$ factor bases $B$ (closed under negation):
1. **Panel 2A ($r = 1$ Sweep, $d \in \{3, 4, 5, 6, 8, 12\}$):** Measure splitting rate $\hat{p}_d$ vs $|B|/N$ ($1,000$ trials/curve $= 16,000$ trials/degree), binomial $Z$-score, exact $\mathbb{F}_p$ `ops30` per solve (verifying $O(d^3)$ growth), and relation weight $d$.
2. **Panel 2B ($r \in \{2, 3, 4\}$ Linear-Pencil & Special-Splitting Sweep, $d \in \{4, 6, 8, 12\}$):** Across all $10$ valid $(d, r)$ cells with $d - r \ge 2$ and calibrated factor-base fractions $\rho_2 = 0.25, \rho_3 = 0.45, \rho_4 = 0.60$, test three sampling modes from $\ker(M)$:
   - `random_pencil`: uniform nonzero $[f] \in \mathbb{P}^{r-1}(\mathbb{F}_p)$;
   - `osculating_jet`: prescribed tangency $\operatorname{ord}_{P_1}(f) \ge 2$ (and $\ge 3$ when $d - r \ge 3$);
   - `special_coeff_zero`: non-leading constant-term vanishing $a_0 = 0$ preserving residual degree $r$ (plus explicit verification that vanishing top-pole coefficient merely drops $(d, r) \to (d-1, r-1)$).
   Compare against exact finite-field null $p_{\text{exact}} = \binom{|B|+r-1}{r} / \bigl(N \cdot (p^r - 1)/(p - 1)\bigr)$ and asymptotic $(|B|/N)^r / r!$.
3. **Panel 2C (Exact Relation Independence & Matrix-Rank Audit):** Across $8$ curves ($10, 12\text{b}$), verify telescopic decomposition of every $d$-term relation into $d - 2$ chord-and-tangent ($d = 3$) relations and verify exact $\mathbb{F}_N$ matrix rank $\operatorname{rank}([R_3; R_d]) = \operatorname{rank}(R_3) = |B_{\text{half}}| - 1$ (`0` extra rank for $d \in \{4, 6, 8\}$).

### Panel 3 — Live End-to-End High-Degree Riemann–Roch ECDLP Solver vs Cold $W = 16$ Pollard Rho ($10..15\text{b}$)
Across $24$ cold prime-order curves ($4$ per rung at $10, 11, 12, 13, 14, 15\text{b}$), run $100\%$ verified live ECDLP solves (`[k_rec]G == Q`) via exact sparse symmetric Wiedemann $\bmod N$ for:
- `rr_d3_r1`, `rr_d4_r1`, `rr_d6_r1`, `rr_d8_r1` (using balanced factor base $|B_{\text{half}}| = \max(6, \lceil 0.55 N^{1/3} \rceil)$),
- `rr_d6_r2` (pencil-accelerated $r = 2$ residual solver with $|B_{\text{half}}| = \max(8, \lceil 0.45 N^{2/3} \rceil)$),
- `pollard_rho_w16` (and A/A control `pollard_rho_w16_aa`, $W = 16$ Montgomery-batched cycle-free negation walks).

All solvers are priced in canonical `ops30 = muls + sqrs + 30 * invs` (charging both $\mathbb{F}_p$ collection/elimination/factoring and $\mathbb{F}_N$ sparse Wiedemann linear algebra) and wall microseconds, with OLS log-log scaling slopes and 95% confidence intervals.

## 4. Formal Verification & Quality Gates

- **Rust (`native/`):** Zero dependencies, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (0 warnings), `cargo test --release` `< 2 s`.
- **Lean 4 (`lean/RiemannRochHighdegDivisorSplit.lean`):** Zero dependencies, `leanprover/lean4:v4.34.1`, $\ge 65$ constructive proved theorems, `0 sorry`, standard axioms only (`propext`, `Quot.sound`, `Classical.choice` at most), `lake build < 15 s`.
- **Execution & Audit:** Clean-tree `benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`), Otto V0 verifier (`otto audit --reverify` exit `0`, `status: accept`), `otto lint-prose REPORT.md` exit `0`, `REPORT.svg` and `REPORT.pdf` `< 64 KiB`, `prepush_research_gate.py --base origin/main` `STATUS: OK`.
