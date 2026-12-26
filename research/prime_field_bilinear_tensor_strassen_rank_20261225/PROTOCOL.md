# Protocol: Bilinear Tensor Rank, Strassen/Karatsuba/Chudnovsky–Chudnovsky Compression, and Arithmetic-Circuit Complexity of `E(F_p)` & Semaev `S_3` (`PRIME-ELLIPTIC-BILINEAR-TENSOR-STRASSEN-RANK-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-BILINEAR-TENSOR-STRASSEN-RANK-20261225`
- **Expspec ID:** `EXP-PBTN-001`
- **Branch:** `research/prime-bilinear-tensor-strassen-rank-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), public synthetic curves and finite-field instances only.

## 1. Core Scientific Question

Does low-rank bilinear/trilinear tensor decomposition (Strassen `7`-mul `2x2` matrix multiplication, Karatsuba/Toom-3 extension-field multiplication, Chudnovsky–Chudnovsky elliptic-point interpolation, or `3 x 3 x 3` symmetric tensor factorization of the Semaev polynomial $S_3(x_1, x_2, x_3)$) yield any super-constant / sub-rho advantage for relation finding or ECDLP on cold prime-order $E(\mathbb{F}_p)$, or does bilinear compression yield strictly constant-factor `fmul` gains while sub-rho arises only when the group itself admits a bilinear pairing or ring-multiplication homomorphism `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: Exact Bilinear Tensor Rank Compression

Verify our zero-dependency tensor-contraction & fast-multiplication engine on three classical algebraic compression controls across `5` distinct primes (`12b..20b`):

1. **Strassen `2x2` Matrix Multiplication (`4 x 4 x 4` tensor over `F_p`):**
   - Explicitly construct the `4 x 4 x 4` multiplication tensor $T_{\text{MM2}}$ and Strassen's rank-`7` CP factors $(U, V, W) \in (\mathbb{F}_p^{7 \times 4})^3$.
   - Verify exact entrywise tensor reconstruction (`64/64` entries across all `5` primes) and `1,200` random matrix-pair contractions (`240` per prime, `100%` exact parity, rank `7 < 8`).
   - Run recursive Strassen `N x N` multiplication for $N \in \{16, 32, 64, 128\}$ (base $N_0 = 1$) over $\mathbb{F}_p$, verifying `100%` exact entrywise equality against schoolbook $N^3$ multiplication and exact `fmul` count $7^{\log_2 N} = N^{\log_2 7} < N^{2.8074}$ versus $N^3$.
2. **Extension-Field Multiplication (`F_{p^2}` & `F_{p^3}`):**
   - Explicitly construct the `2 x 2 x 2` tensor for $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - \eta)$ ($\eta$ non-square) and its rank-`3` Karatsuba CP decomposition (`3 < 4`, `100%` tensor reconstruction and `1,200` random pairs).
   - Explicitly construct the `3 x 3 x 3` tensor for $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - \gamma)$ ($\gamma$ non-cube) and its rank-`5` Toom-3 interpolation CP decomposition at $\{0, 1, -1, 2, \infty\}$ (`5 < 9`, `100%` tensor reconstruction and `1,200` random pairs).
3. **Chudnovsky–Chudnovsky `E(F_p)` Point Interpolation (`deg f = d in {2, 3, 4}`):**
   - For each $d \in \{2, 3, 4\}$, construct an irreducible polynomial $f(X) \in \mathbb{F}_p[X]$ of degree $d$ and select `2d - 1` distinct rational affine points $P_1, \dots, P_{2d-1} \in E(\mathbb{F}_p)$ with distinct abscissas (verifying every $P_i \in E(\mathbb{F}_p)$).
   - Build the explicit rank-`(2d - 1)` CP tensor decomposition $(U, V, W)$ for multiplication in $\mathbb{F}_p[X]/(f(X))$ via evaluation at $x(P_1), \dots, x(P_{2d-1})$, Lagrange interpolation, and modular reduction mod $f(X)$.
   - Verify `100%` exact `d x d x d` tensor reconstruction and `1,200` random pair products per degree (`3,600` total) with exact rank `2d - 1 in {3, 5, 7} < d^2 in {4, 9, 16}`.

## 3. Panel 2 — Positive Control B: Bilinear-Structure DLP Collapse (`12b..22b`)

Sample `12` matched primes $p \equiv 3 \pmod 4$ across `12b, 14b, 16b, 18b, 20b, 22b` (`2` per bit-length) such that $p - 1 = 2 c_1 N_{\text{mul}}$ and $p + 1 = 4 c_2 N_{\text{ss}}$ with large prime subgroup orders $N_{\text{mul}}, N_{\text{ss}}$ ($c_1, c_2$ small odd cofactors):

1. **`F_p^+` Rank-`0` Linear Additive DLP:** Solve $k \cdot G \equiv Q \pmod p$ in `0` search multiplications via $k = Q \cdot G^{-1} \bmod p$ (`12/12` verified, $O(1)$).
2. **`F_p^*` Rank-`1` Bilinear Multiplicative DLP:** Live smooth-integer index calculus in the order-$N_{\text{mul}}$ subgroup of $\mathbb{F}_p^*$ (rational-reconstruction smoothness over prime factor base + exact $\mathbb{F}_{N_{\text{mul}}}$ linear algebra), verifying `12/12` exact $g^{k_{\text{rec}}} \equiv h \pmod p$ with sub-rho OLS scaling (`< 0.40 << 0.50`).
3. **`k = 2` Supersingular Tate Pairing (`y^2 = x^3 + x` over `F_p`, `p == 3 mod 4`):**
   - Implement denominator-eliminated Miller's algorithm with exact distortion map $\phi(x, y) = (-x, i y) \in E(\mathbb{F}_{p^2})$ and final exponentiation $(p^2 - 1) / N_{\text{ss}}$ to compute $\hat{e}_{N}(P, Q) \in \mu_{N} \subset \mathbb{F}_{p^2}^*$.
   - Verify `100%` exact bilinearity $\hat{e}_N([a]P, [b]Q) = \hat{e}_N(P, Q)^{ab}$ across `100` random `(a, b)` pairs per curve (`1,200/1,200`) and non-degeneracy $\hat{e}_N(P, P) \ne 1$.
   - Transfer cold targets $Q = [k]P$ via $\hat{e}_N(P, Q) = \hat{e}_N(P, P)^k$ into $\mu_N \subset (\mathbb{Z}[i]/(p))^*$ and solve live via Gaussian-integer ($\mathbb{Z}[i]$) rational-reconstruction index calculus + exact $\mathbb{F}_{N_{\text{ss}}}$ linear algebra (`12/12` verified `[k_rec]P == Q`), comparing OLS scaling (`< 0.40 << 0.50`) head-to-head against matched `W = 16` `<-1>`-rho on the identical supersingular instances (`OLS ~ 0.50`).

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Tensor & Multiplicative-Complexity Audit (`28` Curves, `12b..18b`)

Deterministically generate `28` ordinary prime-order short-Weierstrass curves $E: y^2 = x^3 + a x + b$ over $\mathbb{F}_p$ across `12, 13, 14, 15, 16, 17, 18` bits (`4` curves per bit-length, $N = \#E(\mathbb{F}_p)$ prime, $N \notin \{p, p+1\}$, $j(E) \notin \{0, 1728\}$):

- **3A. Group-Law Coordinate Multiplicative Complexity:**
  - Audit exact `fmul`, `fsqr`, `finv`, and `fmul_eq = fmul + fsqr + 30 * finv` per group operation for (i) affine Weierstrass, (ii) Jacobian projective (mixed add & doubling), and (iii) Brier–Joye Montgomery `x`-only differential-addition ladder on all `28` curves (`20` random scalars per curve = `560/560` exact `x`-coordinate parity).
  - Confirm every representation requires `>= 1` nonlinear field multiplication per independent group step (constant-factor speedup only).
- **3B. Exact `3 x 3 x 3` Semaev `S_3` Tensor Decomposition:**
  - Construct the exact `3 x 3 x 3` symmetric tensor $T_{S_3}$ with $S_3(x_1, x_2, x_3) = T_{S_3}(v(x_1), v(x_2), v(x_3))$, $v(x) = [1, x, x^2]$.
  - Verify `100%` symmetry under all `6` permutations of $S_3$ and exact contraction parity on `28 x 100 = 2,800` random triples.
  - Compute exact $\mathbb{F}_p$-ranks of all three `3 x 9` mode flattenings $T_{(1)}, T_{(2)}, T_{(3)}$ (expected `(3, 3, 3)` on `28/28` curves), exact `3 x 3` slice ranks $\operatorname{rank}(M_0), \operatorname{rank}(M_1), \operatorname{rank}(M_2)$, exact linear independence of $\{M_0, M_1, M_2\}$ (`rank = 3`, certifying Brockett–Dobkin lower bound $R(T_{S_3}) \ge 5$), and exact rank-`6` symmetric bilinear CP decomposition of $(c_2, c_1, c_0)$ (`28/28` exact parity).
  - Benchmark exact batched `|B| x |B|` evaluation via Strassen-tiled `(|B| x 3) * (3 x |B|)` matrix multiplication versus direct scalar `S_3` evaluation across all `28` curves (`100%` bit-exact parity).
- **3C. Fast-Matrix-Multiplication (`omega = 2.807` & Idealized `omega = 2.0`) Relation-Harvest Scaling:**
  - Sweep $|B| \in \{\lceil 0.75 p^{1/3}\rceil, \lceil 1.0 p^{1/3}\rceil, \lceil 1.25 p^{1/3}\rceil, \lceil 1.5 p^{1/3}\rceil\}$ across all `28` curves, measuring exact `S_3` pair-root hit density vs $1/p$ theory and total work under Strassen ($\omega = \log_2 7 \approx 2.8074$) and idealized ($\omega = 2.0$, $O(1)$-per-entry contraction) costing, verifying the $\Omega(p^{2/3})$ harvest floor $(B^2 + p/B)^3 \ge \frac{27}{4} p^2$.

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Cold Prime-Order Curves, `12b..18b`)

On identical seeded cold targets `(E, G, Q)` across all `28` curves (`100%` verified `[k_rec]G == Q`), compare five live solvers:
1. **`montgomery_jacobian_rho_w16`:** Matched cold `W = 16` `<-1>`-rho using `8`-lane Montgomery simultaneous-inversion batching (`4` seeds/curve = `112` verified solves).
2. **`affine_rho_w16`:** Matched cold `W = 16` `<-1>`-rho using direct affine steps (`4` seeds/curve = `112` verified solves; isolates pure constant-factor coordinate speedup vs identical `~0.50` exponent).
3. **`strassen_s3_tensor_ic`:** Strassen-batched `|B| x |B|` `S_3` tensor evaluation ($|B| = \lceil 1.25 p^{1/3}\rceil$) + Cantor–Zassenhaus quadratic root extraction + exact relation harvest + exact $\mathbb{F}_N$ linear algebra (`28` verified solves).
4. **`direct_s3_ic`:** Direct scalar `S_3` evaluation + CZ roots + exact harvest + exact $\mathbb{F}_N$ LA (`28` verified solves).
5. **`idealized_rank1_oracle_s3_ic`:** Same exact verified harvest and $\mathbb{F}_N$ LA, costing each `S_3` evaluation slice at `1` idealized `fmul` (`28` verified solves — verifying the `Omega(p^{2/3})` exponent still loses to `0.50` rho).

Report exact OLS log-log scaling exponents with bootstrap `95%` CIs (`1,000` deterministic resamples), `fmul_eq`, wall time (`ms`), and head-to-head win rates.

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization

- File: `lean/BilinearTensorStrassenRank.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 105` public theorems, `0 sorry`, standard axioms only, `< 15 s` build).
- Machine-checks: Strassen `7`-mul `2x2` identity over any commutative ring / `Int`, Karatsuba `3`-mul & Toom-3 `5`-mul identities, exact `3 x 3 x 3` `S_3` tensor contraction & full `S_3` (`6`-permutation) symmetry, slice determinants & full mode-flattening rank `(3, 3, 3)` & linear independence, constant-factor invariance, `Omega(p^{2/3})` `m = 2` Semaev harvest floor (`4 (B^2 + H)^3 >= 27 p^2` even at `omega = 2`), and `Omega(sqrt(p))` `a`-table MITM floor (`(B^a + T)^2 > p`).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 tensor reconstruction or matrix/extension/Chudnovsky multiplication mismatch invalidates Panel 1.
- Any Panel 2 Tate bilinearity failure or DLP recovery mismatch invalidates Panel 2.
- Any Panel 3 coordinate parity mismatch, `S_3` tensor mismatch, or flattening rank discrepancy invalidates Panel 3.
- Any Panel 4 ECDLP solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
