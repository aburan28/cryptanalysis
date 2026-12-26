# Protocol: Prime-Field `E(F_p)` Waring Symmetric Tensor Rank, Sylvester Apolarity & Catalecticant Matrix Rank (`Cat_{2,2}(\tilde{S}_3)` & `Cat_{k,d-k}(\tilde{S}_4)`) + Evaluation-Indicator Rank Separation (`PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225`)

- **Study ID:** `PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225`
- **Expspec ID:** `EXP-PWCA-001`
- **Branch:** `research/prime-waring-catalecticant-apolarity-semaev-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`, standard axioms only), synthetic prime-order and singular curves only.

## 1. Scientific Mission & Research Questions

A homogeneous degree-$d$ polynomial $F(x_0, \dots, x_n)$ over $\mathbb{F}_p$ ($\mathrm{char}\,\mathbb{F}_p > d$) has **Waring symmetric tensor rank** $r$ if $F(x) = \sum_{i=1}^r c_i L_i(x)^d$ for linear forms $L_i$ and scalars $c_i \in \mathbb{F}_p^\times$. Low Waring rank yields a depth-3 $\Sigma\Pi\Sigma$ powering circuit whose evaluation and partial-derivative spaces collapse inside a low-dimensional subspace. By **Sylvester's catalecticant / apolarity lower bound**, for every split $a + b = d$, the catalecticant matrix $\mathrm{Cat}_{a,b}(F)$ indexed by degree-$a$ and degree-$b$ monomials with entries
$$\mathrm{Cat}_{a,b}(F)_{\alpha,\beta} = \frac{1}{d!}\,\frac{\partial^d F}{\partial x^{\alpha + \beta}} = \frac{(\alpha+\beta)!}{d!}\,[x^{\alpha+\beta}]F$$
satisfies $\mathrm{rank}(\mathrm{Cat}_{a,b}(F)) \le \mathrm{WaringRank}(F)$, and its kernel $\ker(\mathrm{Cat}_{a,b}(F))$ lies in the apolar ideal $F^\perp$ whose common zeros recover the linear forms $L_i$.

We investigate whether Semaev's summation polynomials $S_3$ and $S_4$ on prime-order short-Weierstrass elliptic curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ admit low Waring symmetric tensor rank, low catalecticant rank, or low relation-indicator rank that could compress prime-field ECDLP relation extraction:

- **Q1 (Positive Controls — Planted Apolarity Recovery & Singular-Curve Collapse):**
  1. On `50` planted Waring-rank-$r$ ternary quartics $F(X_1, X_2, Z) = \sum_{i=1}^r c_i (u_i X_1 + v_i X_2 + Z)^4$ over $\mathbb{F}_p$ ($r \in \{1,2,3,4,5\}$, `10` instances each), does our exact `6 x 6` catalecticant engine recover $\mathrm{rank}(\mathrm{Cat}_{2,2}(F)) = r$ on `50/50` (`100.0%`) instances, and for $r \in \{1, 2, 3\}$ (`30/30` instances) does exact Sylvester / Stetter–Möller apolarity decomposition recover the exact planted linear forms and weights with `100.0%` coefficient-by-coefficient reconstruction of $F$ `[pcc:unverified]`?
  2. On singular Weierstrass curves ($\Delta_E = -16(4A^3 + 27B^2) = 0$) across `16` primes (`12..18b`)—both cuspidal ($A = B = 0$) and nodal ($A = -3c^2, B = 2c^3$)—does the catalecticant rank drop cleanly relative to smooth curves (`10 -> 6` cuspidal and `10 -> 9` nodal on $10 \times 10$ $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,X_3,Z))$, and `6 -> 3` at the cusp $x_Q = 0$ and node $x_Q = c$ on $6 \times 6$ $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,Z;x_Q))$) `[pcc:unverified]`?
- **Q2 (Smooth Prime-Order `E(F_p)` Exact Catalecticant Rank & Closed-Form Determinant Spectrum of $\tilde{S}_3$ and $\tilde{S}_4$):**
  1. Across `32` generic smooth prime-order curves (`12..20b`, `16,384` points $x_Q$), does the exact closed-form identity
     $$\det\!\bigl(6\,\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1, X_2, Z; x_Q))\bigr) = (3 x_Q^2 + A)\bigl(5 A^3 + 45 A^2 x_Q^2 + 72 A B x_Q - 9 A x_Q^4 + 72 B^2 - 72 B x_Q^3 - 9 x_Q^6\bigr)$$
     hold on `100.0%` (`16,384/16,384`) of points, certifying maximal full rank `6/6` (hence Waring rank $\ge 6$) on `>= 99.9%` of smooth curve points `[pcc:unverified]`?
  2. On the $x_Q$-independent quaternary quartic $\tilde{S}_3(X_1, X_2, X_3, Z)$ (`10 x 10` $\mathrm{Cat}_{2,2}$), does the exact closed-form identity
     $$\det\!\bigl(6\,\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1, X_2, X_3, Z))\bigr) = 108\,A^2(4 A^3 + 27 B^2)$$
     hold `100.0%` across all `32` generic smooth prime-order curves (`10/10` full rank, Waring rank $\ge 10$), plus `j = 0` (`A = 0`, rank `8/10`) and `j = 1728` (`B = 0`, rank `10/10`) controls `[pcc:unverified]`?
  3. For $m = 3$ Semaev $\tilde{S}_4$ across all `32` prime-order curves (`2,048` targets $x_Q$ for symmetrized degree-4 $\tilde{S}_4^{\mathrm{sym}}(e_1,e_2,e_3,Z;x_Q)$ `10 x 10` $\mathrm{Cat}_{2,2}$, and `64` targets for raw degree-12 $\tilde{S}_4(X_1,X_2,X_3,Z;x_Q)$ `Cat_{4,8}`, `Cat_{5,7}`, and `Cat_{6,6}`): does $\tilde{S}_4^{\mathrm{sym}}$ achieve near-maximal rank `9/10` with its unique 1D apolar kernel spanned identically by the universal rational triple-point Veronese square $v_2(u(x_Q))$, while raw $\tilde{S}_4$ achieves maximal non-trivial ranks `35/35` (`Cat_{4,8}`), `53/53` (`Cat_{5,7}`), and `72/72` (`Cat_{6,6}`, proving Waring rank $\ge 72$) with zero low-rank collapse `[pcc:unverified]`?
- **Q3 (Polynomial-Value Rank vs Zero-Indicator Rank Separation & Matched Pollard $\rho$):**
  Across `24` prime-order curves (`12..18b`) and factor-base sizes $|B| \in \{16, 32, 64\}$, does the raw polynomial evaluation matrix $V_{i,j} = S_3(b_i, b_j, x_Q) \bmod p$ always collapse to exact $\mathbb{F}_p$-rank `3`, whereas both the paired zero-indicator relation matrix $Z_{i,j} = \mathbf{1}[S_3(b_i, b_j, x_Q) \equiv 0 \pmod p]$ and the uniform factor-base target-indexed relation matrix $R_{q,i} = \mathbf{1}[\exists j \ne i : S_3(b_i, b_j, x_{Q_q}) \equiv 0 \pmod p]$ inflate in both $\mathbb{F}_p$-rank and $\mathbb{R}$-SVD effective rank to $\Theta(|B|)$, statistically indistinguishable (`|Z| < 2.0`) from matched random sparse involution/2-sparse nulls, alongside `64/64` verified $W = 16$ Pollard $\rho$ solves `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 `v4.34.1` Formal Verification):**
  Can we prove `>= 55` constructive theorems (`0 sorry`, zero external deps, standard axioms only) certifying (i) Sylvester's catalecticant rank lower bound via rank-1 outer-product subadditivity, (ii) the exact closed-form `6 x 6` and `10 x 10` catalecticant determinant identities for $\tilde{S}_3$ and their singular/cuspidal/nodal rank-drop witnesses, (iii) the universal rational triple-point annihilator of $\tilde{S}_4^{\mathrm{sym}}$, and (iv) the exact Polynomial-Value vs Zero-Indicator Rank Non-Inheritance Theorem `[pcc:unverified]`?

## 2. Panel 1 — Positive Controls (Planted Waring-Rank Apolarity & Singular-Curve Collapse)

### 2.1 Control 1A: Planted Waring-Rank-$r$ Ternary Quartics (`50` Instances)
Deterministically sample `10` instances for each rank $r \in \{1, 2, 3, 4, 5\}$ (`50` total) over prime fields of bit-lengths `16..24b` (`SEEDS.json`: `panel1a_planted_quartics`).
- Sample $r$ general-position affine linear forms $L_i(X_1, X_2, Z) = u_i X_1 + v_i X_2 + Z$ (distinct, non-collinear for $r = 3$, Veronese matrix $V \in \mathbb{F}_p^{r \times 6}$ of exact rank $r$) and nonzero weights $c_i \in \mathbb{F}_p^\times$.
- Expand $F(X_1, X_2, Z) = \sum_{i=1}^r c_i L_i(X_1, X_2, Z)^4$ into its `15` monomial coefficients over $\mathbb{F}_p$.
- Construct the exact `6 x 6` middle catalecticant $\mathrm{Cat}_{2,2}(F)$ in monomial basis $(X_1^2, X_1 X_2, X_2^2, X_1 Z, X_2 Z, Z^2)$ using exact apolar contractions $(\alpha+\beta)! / 4! \cdot [x^{\alpha+\beta}] F \bmod p$.
- Compute exact $\mathbb{F}_p$-rank via Gaussian elimination and verify $\mathrm{rank}(\mathrm{Cat}_{2,2}(F)) = r$ (`50/50`).
- For $r \in \{1, 2, 3\}$ (`30` instances), run blind **Sylvester / Stetter–Möller apolarity recovery** taking ONLY the `15` coefficients of $F$ as input:
  - $r = 1$: extract $(u_1, v_1, 1)$ from the 1D column space of $\mathrm{Cat}_{2,2}(F)$ and solve for $c_1$.
  - $r = 2$: extract the unique line $a x + b y + c z = 0$ from $\ker(\mathrm{Cat}_{1,3}(F))$ (3x10), substitute into a non-vanishing quadric in $\ker(\mathrm{Cat}_{2,2}(F))$, solve the resulting univariate quadratic over $\mathbb{F}_p$ via Tonelli–Shanks, and solve for $(c_1, c_2)$.
  - $r = 3$: compute the `3`-dimensional apolar quadric space $I_2 = \ker(\mathrm{Cat}_{2,2}(F))$, reduce in column order $(x^2, xy, y^2 \mid x, y, 1)$ to obtain exact `3 x 3` quotient-ring multiplication matrices $M_x, M_y$ on $\mathbb{F}_p[x,y]/I_2$, factor the characteristic polynomial of a generic pencil $M = M_x + \lambda M_y$ via Cantor–Zassenhaus over $\mathbb{F}_p$, read off the `3` joint evaluation eigenvectors $(1, u_i, v_i)$, and solve the `3 x 3` linear system for $(c_1, c_2, c_3)$.
- Verify **exact `15/15` monomial coefficient reconstruction** of $F$ and exact set-equality of recovered linear forms and weights (`30/30`).

### 2.2 Control 1B: Singular-Curve ($\Delta_E = 0$) & Special-$j$ Catalecticant Collapse (`16` Primes `12..18b`)
Across `16` primes of bit-lengths `12..18b` (`SEEDS.json`: `panel1b_singular_curves`):
- Construct **cuspidal** ($A = 0, B = 0$), **nodal** ($A = -3c^2, B = 2c^3$ with $c \in \mathbb{F}_p^\times$), **$j = 0$ smooth** ($A = 0, B \ne 0$), **$j = 1728$ smooth** ($A \ne 0, B = 0$), and **generic smooth** ($A \ne 0, B \ne 0, 4A^3 + 27B^2 \ne 0$) curves.
- Measure exact `10 x 10` $\mathrm{rank}(\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,X_3,Z)))$ and `6 x 6` $\mathrm{rank}(\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,Z;x_Q)))$ at both singular abscissas ($x_Q = 0$ cusp, $x_Q = c$ node) and `64` generic abscissas per curve, plus `10 x 10` $\mathrm{Cat}_{2,2}(\tilde{S}_4^{\mathrm{sym}})$ on cuspidal and nodal curves.

## 3. Panel 2 — Smooth Prime-Order `E(F_p)` Exact Catalecticant Rank & Closed-Form Determinant Spectrum (`32` Curves `12..20b`)

Deterministically sample `32` generic smooth prime-order curves $E(\mathbb{F}_p)$ ($p > 5$, $N = \#E(\mathbb{F}_p)$ strictly prime, $A \ne 0$, $B \ne 0$, $4A^3 + 27B^2 \not\equiv 0 \pmod p$) across bit-lengths `12..20b` (`SEEDS.json`: `panel2_smooth_curves`):
- **2A (Ternary Quartic $\tilde{S}_3(X_1, X_2, Z; x_Q)$, `6 x 6` $\mathrm{Cat}_{2,2}$):** On `512` distinct curve abscissas $x_Q$ per curve (`16,384` total points), compute exact $\mathrm{Cat}_{2,2}(\tilde{S}_3)$ via normalized apolar derivatives, exact determinant via $\mathbb{F}_p$ Gaussian elimination, exact closed-form determinant formula, exact parity check (`16,384/16,384`), and exact rank distribution (`>= 99.9%` full rank `6/6`).
- **2B (Quaternary Quartic $\tilde{S}_3(X_1, X_2, X_3, Z)$, `10 x 10` $\mathrm{Cat}_{2,2}$):** Independent of $x_Q$; compute exact `10 x 10` catalecticant rank and determinant across all `32` curves, verifying `100.0%` exact equality with $108 \cdot 6^{-10} A^2 (4A^3 + 27B^2) \bmod p$ and exact full rank `10/10` on `32/32` generic curves.
- **2C ($m = 3$ Homogenized $\tilde{S}_4$ Catalecticants):**
  1. **Symmetrized degree-4 $\tilde{S}_4^{\mathrm{sym}}(e_1, e_2, e_3, Z; x_Q)$ (`10 x 10` $\mathrm{Cat}_{2,2}$):** Across `64` targets $x_Q$ per curve (`2,048` targets total), build the exact `35`-monomial symmetrized quartic, verify exact equality with $\mathrm{Res}_t(S_3(x_1,x_2,t), S_3(x_3,x_Q,t))$ in unit tests, measure exact `10 x 10` $\mathrm{Cat}_{2,2}$ rank (verifying universal rank `9/10` on generic points), and verify `100.0%` exact annihilation $\mathrm{Cat}_{2,2}(\tilde{S}_4^{\mathrm{sym}}) \cdot v_2(u(x_Q)) = 0$ by the universal rational triple point $u(x_Q)$!
  2. **Raw degree-12 $\tilde{S}_4(X_1, X_2, X_3, Z; x_Q)$ (`Cat_{4,8}` `35x165`, `Cat_{5,7}` `56x120`, `Cat_{6,6}` `84x84`):** Across `2` targets $x_Q$ per curve (`64` targets total), construct the exact raw degree-12 homogeneous resultant polynomial over $\mathbb{F}_p[X_1,X_2,X_3,Z]$ directly from $\mathrm{Res}_t(S_3(X_1,X_2,t), S_3(X_3,x_Q,t))$, assemble the exact catalecticants `Cat_{4,8}`, `Cat_{5,7}`, and `Cat_{6,6}`, and verify maximal non-trivial ranks `35/35`, `53/53`, and `72/72` (`0` low-rank Waring collapse!).

## 4. Panel 3 — Polynomial-Value Rank vs Zero-Indicator Rank Separation & Matched Pollard $\rho$ (`24` Curves `12..18b`)

Across `24` prime-order curves (`12..18b`) and factor-base sizes $|B| \in \{16, 32, 64\}$:
1. **Paired Evaluation-Grid Separation ($V_{i,j}$ vs $Z_{i,j}$):** For a fixed target $Q$, sample $|B|/2$ random points $P_k \in E(\mathbb{F}_p)$ and form the $Q$-paired basis $B_Q = \{P_k, Q - P_k\}$ (shuffled, $|B|$ distinct abscissas). On the identical $|B| \times |B|$ grid $(b_i, b_j)$:
   - Compute exact $\mathbb{F}_p$-rank of the raw evaluation matrix $V_{i,j} = S_3(b_i, b_j, x_Q) \bmod p$ (expect exact rank `3` across all `72` curve-size pairs!).
   - Compute exact $\mathbb{F}_p$-rank and real $\mathbb{R}$-SVD effective rank $\exp(H(\sigma^2))$ (via exact Jacobi symmetric eigendecomposition of $Z^T Z$ in pure Rust!) of the binary zero-indicator matrix $Z_{i,j} = \mathbf{1}[S_3(b_i, b_j, x_Q) \equiv 0 \pmod p]$.
   - Compare against `16` matched random involution/permutation null trials per instance (`|Z| < 2.0`).
2. **Uniform Factor-Base Target-Relation Matrix ($R_{q,i}$):** Sample a uniform random factor base $B = \{P_1, \dots, P_{|B|}\}$ (`|B|` distinct abscissas) and $|B|$ random decomposable targets $Q_q = P_{a_q} + P_{b_q}$ ($a_q \ne b_q$). Construct $R_{q,i} = \mathbf{1}[\exists j \ne i : S_3(x(P_i), x(P_j), x(Q_q)) \equiv 0 \pmod p]$. Measure exact $\mathbb{F}_p$-rank and $\mathbb{R}$-SVD effective rank vs `16` matched random 2-sparse binary null matrices per curve-size pair (`|Z| < 2.0`), contrasting directly with $\mathrm{rank}_{\mathbb{F}_p}(V^{(q)}) = 3$.
3. **Matched $W = 16$ Pollard $\rho$ Baseline (`64/64` Verified Solves):** Across all `32` prime-order curves (`12..20b`, `2` deterministic scalar-blind targets per curve = `64` targets), run our zero-dependency $W = 16$ Teske adding-walk Pollard $\rho$ with Brent cycle detection, verifying `[k_rec]G == Q` on `64/64` (`100.0%`) targets and recording mean normalized step count $S_\rho = \text{steps}/\sqrt{N}$.

## 5. Panel 4 — Constructive Lean 4 (`v4.34.1`) Formal Verification (`>= 55` Theorems, `0 sorry`)

File: `lean/WaringCatalecticantSemaev.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `0 sorry`, standard axioms only):
1. Exact **Sylvester Catalecticant Rank Lower Bound** via rank-1 outer-product decomposition ($\mathrm{Cat}(L^d) = v v^T$) and matrix-rank subadditivity ($\mathrm{rank}(\sum_{i=1}^r c_i u_i v_i^T) \le r$), plus determinant non-vanishing lower bound ($\det(M) \ne 0 \implies \mathrm{rank}(M) = n \implies \mathrm{WaringRank} \ge n$).
2. Exact **Closed-Form `6 x 6` Determinant Identity** for $6\,\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,Z;x_Q))$ over arbitrary `CommRing R` (proved constructively via polynomial ring algebra), plus exact cuspidal ($A = B = 0$), nodal ($A = -3c^2, B = 2c^3$), and $f'(x_Q) = 0$ collapse theorems and exact rank-`3` witness at the cusp $x_Q = 0$.
3. Exact **Closed-Form `10 x 10` Determinant Identity** $\det(6\,\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,X_3,Z))) = 108\,A^2(4A^3 + 27B^2)$ over arbitrary `CommRing R`, plus smooth non-vanishing (`WaringRank >= 10`), cuspidal `Z`-row annihilation, nodal vanishing, and $j = 0$ vanishing theorems.
4. Exact **Universal Triple-Point Annihilator Theorem** for $\tilde{S}_4^{\mathrm{sym}}(e_1,e_2,e_3,Z;x_Q)$ certifying $\mathrm{Cat}_{2,2}(\tilde{S}_4^{\mathrm{sym}}) \cdot v_2(u(x_Q)) = 0$ identically over `CommRing R`.
5. Exact **Polynomial-Value vs Zero-Indicator Rank Non-Inheritance Theorem** (explicit rank-3 bilinear form whose $0$-indicator matrix is the $n \times n$ identity/permutation matrix of exact full rank $n$, plus $S_3$ rank-3 bilinear factorization $v(x_1)^T M_3(x_Q) v(x_2)$ and exact $\det(M_3(x_Q))$ identity).

## 6. Invalidating & Censoring Conditions
- Any Control 1A rank discrepancy (`!= 50/50`) or $r \in \{1,2,3\}$ reconstruction discrepancy (`!= 30/30`) invalidates Panel 1.
- Any closed-form determinant mismatch (`6 x 6` across `16,384` points, `10 x 10` across `32` curves) or `S_4^{sym}` vs `Res_t` discrepancy or triple-point kernel residual `!= 0` invalidates Panel 2.
- Any Panel 3 `[k_rec]G != Q` failure (`!= 64/64`) or raw $V_{i,j}$ rank `> 3` invalidates Panel 3.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
