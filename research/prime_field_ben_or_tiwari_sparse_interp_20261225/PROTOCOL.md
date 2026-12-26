# Protocol: Wave 90A — Prime-Field `E(F_p)` Ben-Or–Tiwari / Prony Sparse Polynomial Interpolation vs Maximal Monomial Density (`||P_{DLP}||_0 ~ p`) Wall (`PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225`)

- **Study ID:** `PRIME-BEN-OR-TIWARI-PRONY-SPARSE-INTERP-EC-WALL-20261225`
- **Experiment ID:** `EXP-PNPS-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_ben_or_tiwari_sparse_interp_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Core Scientific Question

Even though dense Lagrange interpolation of the prime-field elliptic-curve discrete logarithm map `x(Q) |-> dlog_G(Q)` over `F_p` has degree `~ M - 1 = (N - 1)/2 - 1` (or `~ p - 2` on `F_p^*`, Lange–Winterhof), could the interpolation polynomial `P_{DLP}(x)` be **`t`-sparse** (`t << sqrt(p)` nonzero monomials in `x` or in any shifted `(x - c)` basis) so that **Ben-Or–Tiwari / Prony sparse polynomial interpolation** recovers the global DLP map from `2t` black-box evaluations in `O(t^2 log p) << O(sqrt(p))`? Or does `P_{DLP}(x)` saturate **maximal monomial density (`||P_{DLP}||_0 / M ~ 1 - 1/p >= 97%`)** across every basis shift and **full Hankel rank `rank(H_m) == m`** on every cold prime-order `E(F_p)` curve, forcing Ben-Or–Tiwari / Prony to `Omega(N)` queries and `Omega(N^2)` operations (`>> Omega(sqrt(N))` Pollard rho) [pcc:unverified]?

## 2. Five Required Experimental & Formal Panels

### 2.1 Panel 1 — Positive Control A: Exact Zero-Dep Ben-Or–Tiwari / Prony Sparse Interpolation on `t`-Sparse Degree-`p - 2` Polynomials over `F_p`
- **Algorithms (zero-dep `#![forbid(unsafe_code)]` Rust):**
  1. **Smooth-`(p - 1)` primes & primitive roots:** Generate `24` primes `p` across `b in {12, 14, 16, 18, 20}` (`[5, 5, 5, 5, 4]` primes per bit-length = `24` primes total) whose `p - 1` is `31`-smooth, and compute the smallest primitive root `g` of `F_p^*`.
  2. **Black-box evaluations (`2t` queries):** For each prime `p` and sparsity `t in {4, 8, 12, 16}` (`96` polynomials total), plant a `t`-sparse polynomial `f(x) = sum_{r=1}^t c_r x^{e_r}` with `t` distinct random exponents `e_r in [0, p - 2]` and nonzero coefficients `c_r in F_p^*`. Query `y_j = f(g^j) mod p` for `j = 0..2t - 1`.
  3. **Exact `F_p` Berlekamp–Massey:** Recover the minimal linear recurrence `C(X)` of length `t` and locator polynomial `Lambda(Z) = Z^t C(Z^{-1}) = prod_{r=1}^t (Z - g^{e_r})`.
  4. **Cantor–Zassenhaus root extraction:** Split `Lambda(Z)` over `F_p` via exact equal-degree factorization `gcd(h, (Z + s)^{(p-1)/2} - 1)` to extract all `t` roots `alpha_r = g^{e_r} in F_p^*`.
  5. **Pohlig–Hellman exponent recovery:** Recover exact `e_r = dlog_g(alpha_r) in [0, p - 2]` in `O(polylog p)` using the smooth factorization of `p - 1`.
  6. **`O(t^2)` transposed Vandermonde solve:** Compute `Q_r(Z) = Lambda(Z) / (Z - alpha_r) = sum_{j=0}^{t-1} q_{r,j} Z^j` by synthetic division and recover exact coefficients `c_r = (sum_{j=0}^{t-1} q_{r,j} y_j) / Lambda'(alpha_r)`.
- **Gates:** `96/96` (`100.0%`) exact exponent & coefficient recovery in `2t` queries, `OLS < 0.15 << 0.50` in `log_2(p)` for fixed `t`, beating dense `O(p)` interpolation by `50x..10,000x+` in query count [pcc:unverified].

### 2.2 Panel 2 — Positive Control B: Exact Hankel-Rank Sparsity Detection (`F_p^+` Additive `t = 1` & Low-Sparsity `t in {4, 8}` vs Dense Random Polynomials)
- **Workload (`24` smooth-`(p - 1)` primes x `4` regimes = `96` `20 x 20` Hankel matrices):**
  For `m = 20` (`2m - 1 = 39` evaluations `y_0..y_{38}`):
  1. **`F_p^+` additive map (`t = 1`):** `f(x) = g^{-1} x mod p` (`rank(H_20) == 1` on `24/24` primes; exact `2`-query Prony recovery solving `240/240` held-out `F_p^+` additive DLP challenges).
  2. **Low-sparsity `t = 4`:** `rank(H_20) == 4` on `24/24` primes.
  3. **Low-sparsity `t = 8`:** `rank(H_20) == 8` on `24/24` primes.
  4. **Dense random degree-`p - 2` polynomials:** Full rank `rank(H_20) == 20` on `24/24` primes.
- **Gates:** Exact `24/24` Hankel rank equality in all four regimes (`96/96` exact) and `24/24` (`240/240` challenges) `2`-query `F_p^+` Prony recoveries [pcc:unverified].

### 2.3 Panel 3 — Core Cold Prime-Field `E(F_p)` Exact Monomial-Sparsity & Hankel-Rank Audit
- **Panel 3A — Exhaustive Exact Monomial Sparsity `||P_{DLP}||_0` on `16` Prime-Order `E(F_p)` Curves (`8b..10b`, `p in [257, 1031]`):**
  - Generate `16` prime-order short Weierstrass curves `E(F_p): y^2 = x^3 + A x + B` with `p in [257, 1031]`, `N = #E(F_p)` odd prime, `N != p`.
  - Construct the exact unique minimal-degree interpolation polynomial `P_{DLP}(x) in F_p[x]` of degree `<= M - 1` interpolating `x(P) |-> min(k, N - k)` across ALL `M = (N - 1)/2` distinct curve abscissas `X(E(F_p))` via exact `O(M^2)` Newton divided-difference interpolation, verifying `P_{DLP}(x_i) == y_i` on `100.0%` of curve abscissas. Also construct `P_{DLP_full}(x)` on `F_p^*` (zero-extended off `X(E(F_p))`).
  - Expand `P_{DLP}(x)` in the standard basis `x` (`16` polynomials) AND in `4` deterministic nonzero shifted bases `u = x - c` (`64` shifted polynomials = `80` total exact polynomials).
  - **Gates:** `100.0%` (`64/64` shifted and `16/16` standard) saturate maximal monomial density `t / M in [0.97, 1.00]` (matching exact random-polynomial density `1 - 1/p`, `0` sparse collapses in any shifted basis), and OLS slope of `log_2(||P_{DLP}||_0)` vs `log_2(N)` equals `~ 1.00` (`in [0.95, 1.05]`) [pcc:unverified].
- **Panel 3B — Full-Rank Hankel / Ben-Or–Tiwari Obstruction on `28` Cold Prime-Order `E(F_p)` Curves (`12b..18b`):**
  - Generate `28` cold prime-order `E(F_p)` curves (`4` curves per bit-length across `b in {12, 13, 14, 15, 16, 17, 18}`).
  - For each curve and `m in {16, 32, 48}` (`84` `(curve, m)` pairs), evaluate `y_j = dlog_G(P_j)` (canonical `min(k, N - k)`) along the `g^j`-ordered curve abscissas in `X(E(F_p))` (and also verify the `F_p^*` zero-extended `g^j` sequence) and compute exact `F_p` and `F_N` Hankel ranks `rank(H_m(y))`.
  - Run the Ben-Or–Tiwari sparse interpolation probe on `2m` training evaluations (`m = 48`) and evaluate out-of-sample predictions across `500` held-out cold targets per curve (`14,000` held-out cold targets total).
  - **Gates:** `84/84` (`100.0%`) exact full Hankel rank `rank(H_m) == m` over both `F_p` and `F_N` (`0` rank drops, `0` sparse locators), `0/28` out-of-sample Ben-Or–Tiwari cold curve recoveries, `AUC in [0.493, 0.507]`, and Miller–Madow `MI_bc <= 0.0002` bits across `14,000` held-out cold targets [pcc:unverified].

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves `12b..18b` + `24` `t`-Sparse Controls, `100%` Checked) [pcc:unverified]
Head-to-head comparison across five arms:
1. `ben_or_tiwari_sparse_poly_control`: `96/96` exact `t in {4, 8, 12, 16}` recoveries on degree-`p - 2` polynomials across `24` smooth-`(p-1)` primes (`12b..20b`), `OLS < 0.15 << 0.50`.
2. `fp_additive_t1_prony_control`: `24/24` exact `t = 1` Prony recoveries (`2` queries, `O(1)` queries, `OLS < 0.15 << 0.50`, `240/240` held-out `F_p^+` DLP checks).
3. `cold_ec_pollard_rho_w16_neg`: `28` cold curves x `4` seeds = `112/112` checked `[k_rec]G == Q` solves via `W = 16` negation-map (`<-1>`) Brent Pollard rho with fruitless-cycle escape (`OLS ~ 0.50`, `O(1)` RAM — wins all cold EC arms on `28/28` curves) [pcc:unverified].
4. `cold_ec_ben_or_tiwari_probe`: Ben-Or–Tiwari sparse interpolation probe (`m = 48`, `96` queries) on all `28` cold curves (`0/28` curve recoveries, `0/112` cold target recoveries).
5. `cold_ec_dense_prony_floor`: Exact `O(t^2)` Berlekamp–Massey + transposed-Vandermonde operational floor at observed maximal density `t = M = (N - 1)/2` (`>= 2 t^2` fmuls, `OLS = 2.000`, losing `28/28` curves to `cold_ec_pollard_rho_w16_neg` by `> 10^6x` at `18b`) [pcc:unverified].

### 2.5 Panel 5 — Core Lean 4 Formalization (`lean/BenOrTiwariSparseInterpEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, no custom `axiom`, no `native_decide`, build `< 15 s`.
- Minimum `>= 105` public theorems covering:
  1. Finite-sum & exponential-sum algebra (`finSum` linearity, double-sum exchange);
  2. Exact Prony / Ben-Or–Tiwari Annihilating Recurrence Theorem (`forall j < t, Lambda(alpha_j) = 0 -> forall n, sum_{r=0}^d l_r y(n + r) = 0` over `Int` and mod `p`);
  3. Exact Hankel-Rank Sparsity Lower Bound (`rank(H_m) <= d` under annihilating recurrence; contrapositive: full Hankel rank `m` rules out ALL `t`-sparse representations with `t < m`);
  4. Exact Vandermonde invertibility / interpolation uniqueness and `O(t^2)` Lagrange coefficient recovery formula over any integral domain / prime field;
  5. Shifted-basis degree preservation and exact `M = (N - 1)/2` curve abscissa count;
  6. Exact Monomial-Density vs Pollard-Rho lower bound (`t >= N / 4 -> 2t >= N / 2` queries and `16 t^2 >= N^2`, `(N / 2)^2 > N` for `N >= 6` and `N^2 > 4 N` for `N >= 5`, `secp256k1` `2^{508} >> 2^{128}` separation) [pcc:unverified].

## 3. Invalidation & Hygiene Rules

- `SEEDS.json` is immutable after Commit 1.
- Any failed sparse polynomial recovery in Panel 1, any Hankel rank mismatch in Panel 2, any interpolation mismatch in Panel 3A, any failed `[k_rec]G == Q` verification in Panel 4, or any Lean `sorry`/custom axiom invalidates the study.
- Every empirical number/ratio/exponent/finding carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
