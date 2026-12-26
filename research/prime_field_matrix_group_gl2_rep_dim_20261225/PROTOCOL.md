# Protocol: Matrix-Group Discrete Logarithms (`GL_2(F_p)` / `SL_2(F_p)` Menezes–Wu Eigenvalue Reduction) vs Prime-Order `E(F_p)` Faithful Linear-Representation Dimension Wall (`PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225`)

- **Study ID:** `PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225`
- **Expspec ID:** `EXP-PGLD-001`
- **Branch:** `research/prime-matrix-group-gl2-rep-dim-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`), public synthetic primes and synthetic prime-order / supersingular elliptic curves only.

## 1. Research Questions

Matrix discrete logarithms $A^k \equiv B \pmod p$ in $\mathrm{GL}_2(\mathbb{F}_p)$ and $\mathrm{SL}_2(\mathbb{F}_p)$ collapse via the Menezes–Wu Jordan/eigenvalue reduction to $O(1)$ arithmetic (unipotent Jordan blocks) or live sub-rho finite-field index calculus over $\mathbb{F}_p^*$ (split diagonalizable) or $T_2(\mathbb{F}_p) \subset \mathbb{F}_{p^2}^*$ (nonsplit irreducible). Furthermore, $k = 2$ supersingular elliptic curves admit an explicit faithful regular-representation embedding $E(\mathbb{F}_p) \hookrightarrow \mathrm{SL}_2(\mathbb{F}_p)$ via the reduced Tate pairing, inheriting the exact same sub-rho collapse. We investigate rigorously why cold prime-order elliptic curves $E(\mathbb{F}_p)$ admit **zero** faithful $\mathbb{F}_p$-linear representations $E(\mathbb{F}_p) \hookrightarrow \mathrm{GL}_d(\mathbb{F}_p)$ for any dimension $d < \mathrm{ord}_N(p) = \Theta(N)$:

- **Q1 (Positive Control A — Live Menezes–Wu `GL_2(F_p)` / `SL_2(F_p)` Collapse across All `3` Conjugacy Classes):** Across `24` primes (`12b..22b`, $p \equiv 3 \pmod 4$) with strictly prime split and nonsplit subgroup orders, do our zero-dependency Menezes–Wu matrix-DLP solvers recover `24/24` exact unipotent logarithms in $O(1)$, `24/24` split diagonalizable logarithms via live $\mathbb{F}_p^*$ smooth-factor-base index calculus at live sub-rho OLS slope `< 0.35 << 0.50` vs matched $\mathrm{GL}_2$ Pollard $\rho$ (`~0.50`), and `24/24` nonsplit irreducible $\mathrm{SL}_2(\mathbb{F}_p)$ logarithms via live $\mathbb{Z}[i]$ smooth-norm index calculus in $T_2(\mathbb{F}_p)$ at live sub-rho OLS slope `< 0.35 << 0.50` vs matched $\mathrm{SL}_2$ Pollard $\rho$ `[pcc:unverified]`?
- **Q2 (Positive Control B — Live Faithful `k = 2` Supersingular `E(F_p) -> SL_2(F_p)` Embedding):** Across `16` supersingular $k = 2$ curves $y^2 = x^3 + x$ (`p == 3 mod 4`, `12b..22b`, prime subgroup $N \mid (p + 1)$), does the reduced Tate pairing regular representation $P \mapsto e_N(P, P_2) = u + v i \mapsto M(P) = \begin{pmatrix} u & -v \\ v & u \end{pmatrix} \in \mathrm{SL}_2(\mathbb{F}_p)$ verify `1,600/1,600` (`100.0%`) exact matrix homomorphisms $M(P + Q) = M(P) M(Q) \bmod p$ with $\det M(P) = 1$, and solve `16/16` live ECDLP instances via `M(G)^k == M(Q)` Menezes–Wu $\mathrm{SL}_2(\mathbb{F}_p)$ reduction at live sub-rho OLS slope `< 0.35 << 0.50` `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Order `E(F_p)` Faithful Linear-Representation Dimension Wall & Heuristic Lift Audit):** Across `32` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`), does $d_{\min}(\mathbb{F}_p) = \mathrm{ord}_N(p)$ satisfy `32/32` non-divisibility $N \nmid |\mathrm{GL}_d(\mathbb{F}_p)|$ for all $d \le 32$, scale at OLS `~1.00` ($\Theta(N)$, median $d_{\min}/N > 0.20$), and exhibit `0/160` auxiliary-characteristic pairs ($q \in \{2, 3, 5, 7, 11\}$) with $d_{\min}(\mathbb{F}_q) \le 32$? Across `28` cold curves (`12b..18b`, `28,000` cold additions), do explicit polynomial coordinate-to-matrix lifts into $\mathrm{GL}_2(\mathbb{F}_p)$ and $\mathrm{GL}_3(\mathbb{F}_p)$ yield `0/28,000` multiplicative homomorphisms and null invariant leakage (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks vs `Omega(d_min^2)` Floor):** Comparing all six head-to-head methods—`gl2_unipotent_o1_control`, `gl2_split_mw_ic_control`, `sl2_nonsplit_mw_ic_control`, `k2_ec_sl2_embed_mw_control`, `cold_ec_pollard_rho_w16_neg` (`112/112` verified across `28` curves $\times$ `4` seeds, $O(1)$ RAM), and `cold_gl_dmin_matmul_floor` ($\Omega(d_{\min}^2) = \Omega(N^2)$ ops for a single matrix-vector product)—does the faithful linear-representation matvec floor scale at OLS `~2.00` and lose exponentially to $O(\sqrt{N})$ Pollard $\rho$ on `32/32` curves `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can we machine-check the unipotent power formula, exact $2 \times 2$ similarity power identity and Menezes–Wu diagonalization reduction, $\mathrm{SL}_2$ complex-regular-rep homomorphism identity, exact $\mathrm{GL}_d(\mathbb{F}_p)$ prime-order divisibility dichotomy ($N \mid |\mathrm{GL}_d(\mathbb{F}_p)| \iff \exists i \in \{1..d\},\, N \mid (p^i - 1)$, proving no faithful $\mathrm{GL}_d(\mathbb{F}_p)$ representation exists for $d < \mathrm{ord}_N(p)$), and exact $\Omega(d_{\min}^2)$ vs $O(\sqrt{N})$ separation in `>= 105` constructive core Lean 4 theorems (`v4.34.1`, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: Live Menezes–Wu `GL_2(F_p)` / `SL_2(F_p)` Collapse (`24` Primes `12b..22b`)

### 2.1 Prime Corpus (`24` Primes)
Deterministically sampled from `SEEDS.json` (`panel1_prime_gen`) across bit-lengths:
`[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 21, 21, 22, 22, 22]`.
Every prime $p$ satisfies:
- $p \equiv 3 \pmod 4$ (so $-1$ is a quadratic nonresidue and $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$ uniformly),
- $p - 1$ has a strictly prime odd factor $r_{\text{split}} \ge p / 10$ with $\gcd(r_{\text{split}}, (p-1)/r_{\text{split}}) = 1$,
- $p + 1$ has a strictly prime odd factor $r_{\text{ns}} \ge p / 12$ with $\gcd(r_{\text{ns}}, (p+1)/r_{\text{ns}}) = 1$.

### 2.2 Three Conjugacy Classes & Exact Verification (`24/24` Each)
1. **Unipotent `U_2(F_p)` (`gl2_unipotent_o1_control`):**
   - Generate $A = P \begin{pmatrix} 1 & a \\ 0 & 1 \end{pmatrix} P^{-1} \bmod p$ with random invertible $P \in \mathrm{GL}_2(\mathbb{F}_p)$ and $a \in \mathbb{F}_p^*$, secret $k \in [2, p-2]$, $B = A^k \bmod p$.
   - Blind solver: given only $(A, B, p)$, form $N_A = A - I$, $N_B = B - I$, pick a nonzero entry $(N_A)_{ij}$, recover $k_{\text{rec}} = (N_B)_{ij} (N_A)_{ij}^{-1} \bmod p$ in $O(1)$ ops, verify $A^{k_{\text{rec}}} \equiv B \pmod p$.
2. **Split Diagonalizable `GL_2(F_p)` (`gl2_split_mw_ic_control` vs `gl2_split_pollard_rho`):**
   - Generate $A = P \operatorname{diag}(\lambda_1, \lambda_2) P^{-1} \bmod p$ with distinct $\lambda_1, \lambda_2 \in \mathbb{F}_p^*$ of exact prime order $r_{\text{split}}$, secret $k \in [2, r_{\text{split}}-2]$, $B = A^k \bmod p$.
   - Blind Menezes–Wu solver: factor $\chi_A(T) = T^2 - \operatorname{tr}(A) T + \det(A)$ over $\mathbb{F}_p$, construct eigenbasis $P_{\text{rec}}$, transform $D_B = P_{\text{rec}}^{-1} B P_{\text{rec}} = \operatorname{diag}(\mu_1, \mu_2)$, and solve $\lambda_1^k \equiv \mu_1 \pmod p$ via live $\mathbb{F}_p^*$ smooth-factor-base index calculus using Euclidean 2D rational reconstruction (`|r|, |t| <= sqrt(p)`), sparse Gaussian elimination mod $r_{\text{split}}$, and smooth descent; verify $A^{k_{\text{rec}}} \equiv B \pmod p$.
   - Matched baseline: direct $W = 16$ Pollard $\rho$ in $\langle A \rangle \subset \mathrm{GL}_2(\mathbb{F}_p)$ (using matrix multiplication without diagonalization), verifying $A^{k_{\text{rec}}} \equiv B \pmod p$.
3. **Nonsplit Irreducible `SL_2(F_p)` (`sl2_nonsplit_mw_ic_control` vs `sl2_nonsplit_pollard_rho`):**
   - Pick primitive element $\alpha = u + v i \in T_2(\mathbb{F}_p)$ of exact prime order $r_{\text{ns}} \mid (p+1)$ ($u^2 + v^2 \equiv 1 \pmod p$), conjugate $A = P \begin{pmatrix} u & -v \\ v & u \end{pmatrix} P^{-1} \in \mathrm{SL}_2(\mathbb{F}_p)$, secret $k \in [2, r_{\text{ns}}-2]$, $B = A^k \bmod p$.
   - Blind Menezes–Wu solver: solve irreducible $\chi_A(T) = T^2 - \operatorname{tr}(A) T + 1$ over $\mathbb{F}_{p^2} = \mathbb{F}_p[i]$, diagonalize $B$ over $\mathbb{F}_{p^2}$ to extract $\mu_1 \in T_2(\mathbb{F}_p)$, and solve $\lambda_1^k = \mu_1$ via live $\mathbb{Z}[i]$ smooth-norm index calculus: lift projective ratio $\rho = v_a u_a^{-1} \bmod p$ via Euclidean rational reconstruction to coprime $(x, y)$ with $x^2 + y^2 \le 2p$, factor over splitting Gaussian primes $\pi_q$ ($q \equiv 1 \pmod 4 \le B_{\text{fb}}$), solve sparse linear system mod $r_{\text{ns}}$, and perform smooth descent; verify $A^{k_{\text{rec}}} \equiv B \pmod p$.
   - Matched baseline: direct $W = 16$ Pollard $\rho$ in $\langle A \rangle \subset \mathrm{SL}_2(\mathbb{F}_p)$, verifying $A^{k_{\text{rec}}} \equiv B \pmod p$.

## 3. Panel 2 — Positive Control B: Live Faithful `k = 2` Supersingular `E(F_p) -> SL_2(F_p)` Embedding (`16` Curves `12b..22b`)

- Sample `16` primes $p \equiv 3 \pmod 4$ (`[12, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 19, 20, 21, 22, 22]`) with $N \mid (p + 1)$ odd prime, $N \ge (p + 1)/12$, $\gcd(N, (p+1)/N) = 1$.
- Curve $E: y^2 = x^3 + x$ over $\mathbb{F}_p$ (supersingular, $\#E(\mathbb{F}_p) = p + 1$, embedding degree $k = 2$), distortion map $\phi(x, y) = (-x, i y)$ on $E(\mathbb{F}_{p^2})$, subgroup generator $G \in E(\mathbb{F}_p)[N]$, independent torsion point $P_2 = \phi(G) \in E(\mathbb{F}_{p^2})[N]$.
- Embedding map: $P \mapsto e_N(P, P_2) = f_{N, P}(P_2)^{(p^2 - 1)/N} = u + v i \in T_2(\mathbb{F}_p) \mapsto M(P) = \begin{pmatrix} u & -v \\ v & u \end{pmatrix} \in \mathrm{SL}_2(\mathbb{F}_p)$ (with $M(\mathcal{O}) = I_2$).
- Homomorphism audit: test `100` deterministic pairs $(P, Q) \in \langle G \rangle^2$ per curve (`1,600` total) for exact $M(P + Q) \equiv M(P) M(Q) \pmod p$ and $\det M(P) \equiv 1 \pmod p$, plus faithfulness $M(G) \ne I_2$ and $M(G)^N = I_2$.
- Live ECDLP solve (`k2_ec_sl2_embed_mw_control`): for target $Q = [k]G$ on each of the `16` curves, compute $A = M(G)$, $B = M(Q)$, solve $A^k \equiv B \pmod p$ via our Menezes–Wu $\mathrm{SL}_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ index calculus engine (charging BOTH Miller pairing + final exponentiation AND Menezes–Wu + $\mathbb{Z}[i]$ index calculus ops!), verify $[k_{\text{rec}}]G = Q$ (`16/16`), and compare against matched $W = 16$ Pollard $\rho$ on the same `16` curves.

## 4. Panel 3 — Core Cold Prime-Order `E(F_p)` Faithful Linear-Representation Dimension Wall Audit

### 4.1 Panel 3A — Exact `d_min(F_p) = ord_N(p)` & Auxiliary `d_min(F_q) = ord_N(q)` (`32` Curves `12b..20b`)
- Sample `32` cold prime-order curves $E: y^2 = x^3 + A x + B$ over prime $p$ across bit-lengths:
  `[12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18, 19, 19, 20, 20]` (`28` curves in `12b..18b` + `4` curves in `19b..20b`).
- Require $N = \#E(\mathbb{F}_p)$ strictly prime, $N \ne p$, $t = p + 1 - N \ne 0$, $j(E) \notin \{0, 1728\}$ (no cherry-picking on $\mathrm{ord}_N(p)$ or $\mathrm{ord}_N(q)$!).
- Factor $N - 1$ exactly and compute exact multiplicative orders $d_{\min}(\mathbb{F}_p) = \mathrm{ord}_N(p)$ and $d_{\min}(\mathbb{F}_q) = \mathrm{ord}_N(q)$ for $q \in \{2, 3, 5, 7, 11\}$ (`192` `(curve, char)` pairs total: `32` native + `160` auxiliary).
- Verify directly whether $N \mid |\mathrm{GL}_d(\mathbb{F}_p)|$ for each $d \in \{1, \dots, 32\}$ (equivalently whether $p^i \equiv 1 \pmod N$ for any $1 \le i \le 32$), compute OLS log-log slope of $d_{\min}(\mathbb{F}_p)$ vs $N$, median $d_{\min}(\mathbb{F}_p) / N$, and count of auxiliary pairs with $d_{\min}(\mathbb{F}_q) \le 32$.

### 4.2 Panel 3B — Heuristic `GL_2(F_p)` / `GL_3(F_p)` Coordinate-to-Matrix Lift Audit (`28` Curves `12b..18b`, `28,000` Cold Additions)
- On the `28` cold curves (`12b..18b`), evaluate explicit polynomial coordinate-to-matrix lifts on `1,000` deterministic point additions $(P, Q) \mapsto P + Q$ per curve (`28,000` total):
  1. `gl2_rot_lift`: $M_{2a}(x, y) = \begin{pmatrix} x & -y \\ y & x \end{pmatrix}$ (direct coordinate analogue of the $k=2$ regular representation),
  2. `gl2_aff_lift`: $M_{2b}(x, y) = \begin{pmatrix} x & y \\ 1 & x + 1 \end{pmatrix}$,
  3. `gl3_weier_lift`: $M_3(x, y) = \begin{pmatrix} x & y & 1 \\ y & x^2 + A & x \\ 1 & x & y + 1 \end{pmatrix}$.
- Count exact multiplicative homomorphism hits $M(P + Q) \equiv M(P) M(Q) \pmod p$ out of `28,000` additions for each lift.
- On `1,000` random labeled points $Q_j = [k_j]G$ per curve (`28,000` pooled samples), compute matrix invariants (`tr(M_{2a})`, `det(M_{2a})`, `leg_disc(M_{2b})`, `tr(M_3)`, `det(M_3)`) and measure ROC AUC (Mann–Whitney) and Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\text{bc}}$ (`16` bins, in bits) against scalar parity $k_j \bmod 2$ and upper-half bit $\mathbf{1}[k_j \ge N/2]$.

## 5. Panel 4 — End-to-End Live Benchmarks & `Omega(d_min^2)` Floor
Head-to-head comparison under a unified counted $\mathbb{F}_p$-arithmetic cost model (`ops` = counted $\mathbb{F}_p$ multiplications + squarings + `30 * finv`, plus `fmul` and `wall_ms`):
1. `gl2_unipotent_o1_control` (`24/24` verified, $O(1)$),
2. `gl2_split_mw_ic_control` (`24/24` verified, live sub-rho OLS `< 0.35`),
3. `sl2_nonsplit_mw_ic_control` (`24/24` verified, live sub-rho OLS `< 0.35`),
4. `k2_ec_sl2_embed_mw_control` (`16/16` verified, live sub-rho OLS `< 0.35`),
5. `cold_ec_pollard_rho_w16_neg` (`28` cold curves `12b..18b` $\times$ `4` seeds = `112/112` verified, $W = 16$ Brent Pollard $\rho$, $O(1)$ RAM `< 1 KiB`),
6. `cold_gl_dmin_matmul_floor` (`32` cold curves `12b..20b`: exact arithmetic floor $d_{\min}(\mathbb{F}_p)^2$ $\mathbb{F}_p$-muls for a single $d_{\min} \times d_{\min}$ matrix-vector product over $\mathbb{F}_p$, OLS `~2.00`, compared directly against `cold_ec_pollard_rho_w16_neg` on all `28` shared `12b..18b` curves and against $\sqrt{N}$ on all `32/32` curves).

## 6. Panel 5 — Core Lean 4 Formalization (`lean/MatrixGroupGl2RepDimEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `< 15 s` build, `>= 105` public constructive theorems, `0 sorry`, standard axioms only.
- Machine-checks: `2 x 2` matrix ring & Cayley–Hamilton, unipotent power formula & $O(1)$ DLP, similarity power identity & Menezes–Wu diagonalization reduction, $\mathrm{SL}_2$ complex-regular-rep homomorphism & Brahmagupta–Fibonacci norm identity, $\mathrm{GL}_d(\mathbb{F}_p)$ order prime-divisibility dichotomy (`N ∣ glOrder p d <-> exists i in 1..d, N ∣ (p^i - 1)`) proving no faithful $\mathrm{GL}_d(\mathbb{F}_p)$ representation exists for $d < \mathrm{ord}_N(p)$ (both native $p$ and auxiliary $q$), $k = 2$ positive-control corollary, and $\Omega(d_{\min}^2)$ vs $O(\sqrt{N})$ separation.

## 7. Invalidating & Censoring Conditions
- Any unverified matrix DLP (`A^k != B mod p`) or ECDLP (`[k_rec]G != Q`) invalidates the corresponding panel.
- Any `k = 2` supersingular homomorphism failure (`M(P + Q) != M(P) * M(Q)` or `det != 1`) invalidates Panel 2.
- Any `sorry`, custom `axiom`, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
