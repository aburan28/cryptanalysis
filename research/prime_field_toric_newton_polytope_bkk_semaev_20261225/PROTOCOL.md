# Protocol: BKK Mixed Volume, Exact `2D`/`3D` Newton Polytopes `Newt(S_3)` & `Newt(S_4)`, and Sparse Toric Resultant Matrices on Prime-Field Semaev Systems (`PRIME-TORIC-NEWTON-POLYTOPE-BKK-SEMAEV-20261225`)

- **Study ID:** `PRIME-TORIC-NEWTON-POLYTOPE-BKK-SEMAEV-20261225`
- **Expspec ID:** `EXP-PTNB-001`
- **Branch:** `research/prime-toric-newton-polytope-bkk-semaev-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

Bernstein–Khovanskii–Kushnirenko (BKK) theory replaces the dense Bézout root bound $\prod d_i$ with the exact integer mixed volume $\mathrm{MV}(P_1, \dots, P_n)$ of the Newton polytopes $P_i = \mathrm{Newt}(f_i)$, and Canny–Emiris / sparse Newton-polytope Macaulay resultants exploit polytope sparsity to prune elimination matrices and field multiplications. We test whether BKK toric geometry and sparse Newton-polytope resultants break the prime-field $E(\mathbb{F}_p)$ Semaev index-calculus barrier, contrasted against two live positive controls (`[pcc:unverified]`):

- **Q1 (Live Positive Control A — Sparse Toric / Multilinear BKK Speedup):** Using an exact zero-dependency `2D`/`3D` integer-lattice convex hull, exact normalized lattice volume ($2! \cdot \mathrm{Area}$ in `2D`, $3! \cdot \mathrm{Vol}$ in `3D`), exact Minkowski-sum inclusion-exclusion mixed volume `MV`, and an exact sparse Newton-polytope Macaulay elimination solver over $\mathbb{F}_p$, do sparse multilinear and toric systems (`(1,1)` bilinear `2D`, `(1,3)` sparse `2D`, `(1,1,1)` trilinear `3D`, `(1,1,2)` `3D`, and sparse cyclic-like / corner-shifted `3D` systems) exhibit `2x..16x` BKK-over-Bézout compression, exact torus-root counts bounded by `MV`, `3x..30x` smaller sparse resultant matrices, and `5x..100x` fewer exact $\mathbb{F}_p$-multiplications while recovering `100%` of exact torus roots `[pcc:unverified]`?
- **Q2 (Live Positive Control B — Composite-Extension $\mathbb{F}_{p^3}$ Weil-Descent `S_3` Compression & Sub-Rho Solves):** Expanding $S_3(x_1, x_2, x_3) = 0$ over an $\mathbb{F}_p$-basis of $\mathbb{F}_{p^3}$ (`3` equations in `3` $\mathbb{F}_p$-variables: both 3-line $S_3(\alpha_1 u_1 + \beta_1, \alpha_2 u_2 + \beta_2, \alpha_3 u_3 + \beta_3) = 0$ and fixed-target $S_3(u_0 + u_1 t, v_0, x_Q) = 0$), is the exact `3D` mixed volume $\mathrm{MV}_3(\mathrm{Newt}(f_1), \mathrm{Newt}(f_2), \mathrm{Newt}(f_3)) \le 24\text{--}28 < 64$ strictly `O(1)` independent of $p$, and do live verified $\mathbb{F}_{p^3}$ Weil-descent ECDLP solves achieve sub-rho scaling (`slope < 0.50` vs $\log_2(p^3)$) `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit — Exact `Newt(S_3)`/`Newt(S_4)` Geometry, BKK Sharpness, & End-to-End ECDLP):**
  1. Across generic ($A, B \ne 0$), $j = 0$ ($A = 0$), and $j = 1728$ ($B = 0$) prime-field curves, what are the exact monomial supports, vertex counts, and normalized `3D` lattice volumes of `Newt(S_3)`, `Newt(S_3|_{x_Q})`, and `Newt(S_4|_{x_Q})`, and does the mixed volume with factor-base vanishing polynomials $\Phi_B(x_i) = \prod_{b \in B}(x_i - b)$ (`|B| = 4..64`) trim only an `O(1)` constant factor (`2x..4x`) while still growing strictly polynomially as $\Theta(|B|)$ (`2|B|`) and $\Theta(|B|^2)$ (`2|B|^2` / `4|B|^2`) with zero sub-polynomial collapse `[pcc:unverified]`?
  2. Across `>= 8,000` cold $E(\mathbb{F}_p)$ `S_3` / factor-base instances (`12b..20b`), does cold $E(\mathbb{F}_p)$ exhibit any excess face-system root vanishing at infinity or $\mathbb{F}_p^*$-torus root drop (`roots_torus / MV` vs matched random sparse polynomials with identical `Newt(S_3)`, testing `|Z| < 2`) `[pcc:unverified]`?
  3. Across live verified `12b..18b` ECDLP solves (`100%` `[k_rec]G == Q`), how do matched cold `<-1>`-Pollard $\rho$ (`W = 16`), exact Newton-pruned sparse resultant `toric_bkk_s3_fp_ic`, `dense_bezout_s3_fp_ic`, and live `toric_bkk_fp3_weil_control` compare in matrix dimensions, exact `fmul`, wall-clock ns, and scaling slopes `[pcc:unverified]`?
- **Q4 (Core Lean 4 `v4.34.1` Formalization):** Can we constructively prove `>= 80` `0-sorry` theorems (zero external dependencies, standard axioms only) covering `2D`/`3D` Minkowski-sum mixed volume, `BKK <= Bezout`, exact `Newt(S_3)` vertex membership/exclusion and volume (`16 < 27 < 28 < 48 < 64`), `O(1)` $\mathbb{F}_{p^3}$ Weil-descent compression, and the prime-field `MV = 2|B|` / `2|B|^2` / `4|B|^2` scaling lower bounds preserving the $\Omega(p^{2/3})$ (`m = 2`) and $\Omega(p^{3/4})$ (`m = 3`) IC barriers strictly above $O(p^{1/2})$ Pollard $\rho$ `[pcc:unverified]`?

## 2. Panel 1: Live Positive Control A — Exact `2D`/`3D` Lattice Hull, `MV`, & Sparse Toric Resultant (`2x..16x`)

### 2.1 Exact Geometry Engine (Zero Dependencies, `i128` Exact Arithmetic)
- **2D:** Monotone-chain convex hull (strict extreme vertices), exact normalized area $A_2(P) = 2! \cdot \mathrm{Area}(P) = \left|\sum (x_i y_{i+1} - y_i x_{i+1})\right|$, exact Minkowski sum $P_1 + P_2$, exact BKK mixed volume $\mathrm{MV}_2(P_1, P_2) = (A_2(P_1 + P_2) - A_2(P_1) - A_2(P_2))/2$.
- **3D:** Exact `i128` incremental beneath-beyond 3D convex hull (strict visibility $n \cdot (p - a) > 0$), exact extreme vertex filtering (rank-3 primitive normal set), exact normalized volume $V_3(P) = 3! \cdot \mathrm{Vol}_3(P) = \sum_{(a,b,c)} \det(a, b, c)$, exact 3D BKK mixed volume:
  $$\mathrm{MV}_3(P_1, P_2, P_3) = \frac{V_3(P_1+P_2+P_3) - V_3(P_1+P_2) - V_3(P_1+P_3) - V_3(P_2+P_3) + V_3(P_1) + V_3(P_2) + V_3(P_3)}{6}.$$

### 2.2 Sparse Toric Positive-Control Benchmark Families (over $\mathbb{F}_p$, $p \in \{10007, 65521\}$)
1. `2d_bilinear_1_1`: $P_1 = P_2 = [0,1]^2$ (total deg `2`, Bézout `4`, exact `MV = 2`, `2.00x`).
2. `2d_bideg_1_3`: $P_1 = P_2 = [0,1]\times[0,3]$ (total deg `4`, Bézout `16`, exact `MV = 6`, `2.67x`).
3. `2d_bideg_1_4`: $P_1 = P_2 = [0,1]\times[0,4]$ (total deg `5`, Bézout `25`, exact `MV = 8`, `3.125x`).
4. `3d_trilinear_1_1_1`: $P_1 = P_2 = P_3 = [0,1]^3$ (total deg `3`, Bézout `27`, exact `MV = 6`, `4.50x`).
5. `3d_sparse_corner_1_1_1`: $P_i = \mathrm{conv}\{0, e_1, e_2, e_3, (1,1,1)\}$ (total deg `3`, Bézout `27`, exact `MV = 3`, `9.00x`).
6. `3d_sparse_corner_2_1_1`: $P_i = \mathrm{conv}\{0, e_1, e_2, e_3, (2,1,1)\}$ (total deg `4`, Bézout `64`, exact `MV = 4`, `16.00x`).
7. `3d_cyclic_like_sparse`: $f_1 = c_0 + c_1 x + c_2 y + c_3 z, f_2 = d_0 + d_1 x y + d_2 y z + d_3 z x, f_3 = e_0 + e_1 x y z$ (total degs `1, 2, 3`, Bézout `6`, exact `MV = 6` vs shifted cyclic `2d`/`3d` toric controls).

For each family (`8` deterministic instances per family), run BOTH **Sparse Newton-Polytope Pruned Macaulay Elimination** and **Dense Bézout Macaulay Elimination** over $\mathbb{F}_p$, extract all $\mathbb{F}_p^*$ torus roots via exact Cantor–Zassenhaus + recursive back-substitution, verify `100%` of planted and exhaustive roots (`<= MV`, zero missed roots), and record exact matrix rows/cols and exact $\mathbb{F}_p$-multiplications (`fmul`) `[pcc:unverified]`.

## 3. Panel 2: Live Positive Control B — Composite-Extension $\mathbb{F}_{p^3}$ Weil-Descent `S_3` & Sub-Rho Solves

1. **Exact `3D` Newton Polytopes & `O(1)` Mixed Volume across Primes $p \in \{11, 17, 29, 43, 101, 1009\}$:**
   - **3-line `S_3` Weil descent:** Expand $S_3(\alpha_1 u_1 + \beta_1, \alpha_2 u_2 + \beta_2, \alpha_3 u_3 + \beta_3) = f_0 + f_1 t + f_2 t^2 = 0$ over $\mathbb{F}_{p^3} = \mathbb{F}_p[t]/(t^3 - c)$ (`3` equations in `3` $\mathbb{F}_p$-variables $(u_1, u_2, u_3)$). Verify exact `MV_3 = 28 < 64` (`2.286x` compression, `O(1)` strictly constant across all $p$).
   - **Fixed-target `S_3` Weil descent:** Expand $S_3(u_0 + u_1 t, v_0, x_Q) = f_0 + f_1 t + f_2 t^2 = 0$ (`3` equations in `3` $\mathbb{F}_p$-variables $(u_0, u_1, v_0)$). Verify exact `MV_3 <= 24 < 64` (`>= 2.667x` compression, `O(1)` strictly constant across all $p$).
2. **Live Sub-Rho $\mathbb{F}_{p^3}$ Weil-Descent ECDLP Solves (`toric_bkk_fp3_weil_control`):**
   - Generate prime-order (or large-prime-subgroup $r \approx p^3$) curves $E(\mathbb{F}_{p^3})$ across `8` primes $p \in \{11, 13, 17, 19, 23, 29, 31, 37\}$ ($\log_2(r) \in [10, 16]$ bits, `2` targets per prime = `16` verified solves).
   - Factor base $B = \{P \in E(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p\}$ (`|B| ~ p / 2 = O(r^{1/3})`).
   - Collect $|B| + 3$ verified $m = 3$ Weil-descent relations $[a]G + [b]Q = \pm P_1 \pm P_2 \pm P_3$ using the exact `O(1)`-degree Weil-descent system over $\mathbb{F}_p$, solve mod $r$ via exact Gaussian elimination, verify `[k_rec]G == Q` on `16/16` (`100%`) solves, and fit the OLS scaling slope vs $\log_2(r) \approx \log_2(p^3)$ (confirming `slope < 0.50` strictly beating Pollard $\rho$) `[pcc:unverified]`.

## 4. Panel 3: Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit

### 4.1 Exact `Newt(S_3)` & `Newt(S_4)` Geometry Census + Factor-Base `MV` Scaling (`|B| = 4..64`)
- Compute exact monomial support, vertex count, normalized lattice volume, and Bézout/cube ratios for:
  - `Newt(S_3)` (`3D`), `Newt(S_3|_{x_Q})` (`2D`), and `Newt(S_4|_{x_Q})` (`3D`, computed via exact Sylvester resultant in `5x5x5` $\mathbb{F}_p$-polynomial arithmetic) across generic ($A, B \ne 0$), $j = 0$ ($A = 0$), and $j = 1728$ ($B = 0$) curves.
- Compute exact `MV_2(Newt(S_3|_{x_Q}), [0, |B|] x {0})`, `MV_3(Newt(S_3), [0, |B|] e_1, [0, |B|] e_2)`, and `MV_3(Newt(S_4|_{x_Q}), [0, |B|] e_1, [0, |B|] e_2)` across `|B| in {4, 8, 12, 16, 24, 32, 48, 64}` (`8` levels $\times$ `3` curve families), verifying exact `2|B|`, `2|B|^2`, and `4|B|^2` polynomial growth with zero sub-polynomial collapse `[pcc:unverified]`.

### 4.2 BKK Sharpness & Face-System Non-Degeneracy Audit (`9,600` Cold Instances, `12b..20b`)
- Across `20` cold prime-order curves (`b in {12, 14, 16, 18, 20}`, `4` curves per bit-length) $\times$ `480` cold targets/factor-base systems (`|B| = 12`) = **`9,600` cold $E(\mathbb{F}_p)$ instances** paired with **`9,600` matched random sparse polynomials with identical `Newt(S_3|_{x_Q})`** support:
  - Measure exact algebraic-closure BKK sharpness (`deg(Res_{x_1}(f, Phi_B)) / MV` and face-system root vanishing counts at $w \in \{(0,1), (0,-1)\}$).
  - Measure exact $\mathbb{F}_p^*$-torus root density `roots_Fp_torus / MV` on interval factor-base $x_1 \in \{1, \dots, |B|\}$ for cold $E(\mathbb{F}_p)$ vs matched random sparse `Newt(S_3|_{x_Q})` polynomials; compute two-sample Welch `Z`-score and confirm `|Z| < 2.0` (`0` hidden toric root drops) `[pcc:unverified]`.

### 4.3 End-to-End Live ECDLP Benchmarks (`12b..18b`, `100%` Verified `[k_rec]G == Q`)
- Across `14` prime-order curves (`b in {12, 13, 14, 15, 16, 17, 18}`, `2` curves per bit-length):
  1. `cold_neg1_rho_w16`: Matched cold `<-1>`-negation-map Pollard $\rho$ (`W = 16` Teske walk with canonical $y \le (p-1)/2$ equivalence & cycle escape), `2` targets per curve (`28` solves).
  2. `toric_bkk_s3_fp_ic`: Live prime-field $S_3$ index calculus (`|B| = max(6, floor(0.65 * p^{1/3}))`) using exact Newton-polytope sparse resultant (`MV_2 = 2|B|`, matrix dim `(|B|+2) x (|B|+2)`, `2|B|+1` evaluations) + exact GCD & Cantor–Zassenhaus + mod-$N$ Gauss (`14` solves).
  3. `dense_bezout_s3_fp_ic`: Matched live prime-field $S_3$ index calculus replacing the sparse resultant with the dense Bézout resultant (`deg = 4|B|`, matrix dim `(|B|+4) x (|B|+4)`, `4|B|+1` evaluations) (`14` solves).
  4. `toric_bkk_fp3_weil_control`: Live $\mathbb{F}_{p^3}$ Weil-descent index calculus from Panel 2 (`16` solves).
- Verify `[k_rec]G == Q` on `100%` (`72/72`) of solves and report exact matrix dimensions, exact `fmul`, wall-clock ns, and OLS scaling slopes `[pcc:unverified]`.

## 5. Panel 4: Zero-Dependency Lean 4 Formalization

File: `lean/ToricNewtonPolytopeBkkSemaev.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 80` constructive `0-sorry` theorems, standard axioms only (`#print axioms` checked), build time `< 15 s` `[pcc:unverified]`.

## 6. Invalidating & Censoring Conditions
- Any Positive Control A family failing `100%` torus-root recovery or exhibiting `roots > MV` invalidates Panel 1.
- Any Positive Control B $\mathbb{F}_{p^3}$ solve failing `[k_rec]G == Q` or exhibiting `MV_3` growing with $p$ invalidates Panel 2.
- Any prime-field E2E solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 4.
