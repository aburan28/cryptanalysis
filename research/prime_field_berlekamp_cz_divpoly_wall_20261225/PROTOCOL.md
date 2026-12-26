# Protocol: Wave 87D — Prime-Field `E(F_p)` Berlekamp Frobenius Matrix & Cantor–Zassenhaus Factorization vs Unknown-`k` Elliptic Division-Polynomial Degree Explosion (`PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225`)

- **Study ID:** `PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225`
- **Experiment ID:** `EXP-PBCZ-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_berlekamp_cz_divpoly_wall_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Core Scientific Question

Why do **Berlekamp's algorithm** (`ker(Q - I)` of the `d x d` Frobenius matrix `Q_{i,j} = [X^j](X^{i p} mod f)`) and **Cantor–Zassenhaus** (`DDF` + `EDF`, `O~(d^2 log p)`) factor arbitrary degree-`d` polynomials over `F_p[X]` in polynomial time — even computing exact curve division `[k]^{-1} Q` on prime-order `E(F_p)` **without knowing `#E(F_p) = N`** in `O(k^4 log p)` for small known `k in {2, 3, 5, 7}` via the elliptic multiplication-polynomial equation `F_k(x) = phi_k(x) - x(Q) psi_k(x)^2 = 0` — yet fail completely to solve cold prime-order `E(F_p)` ECDLP (`(G, Q = [k]G) |-> k`), where `deg(F_k) = k^2` explodes quadratically in `k`, batching `M` scalar candidates explodes as `sum_{j=1}^M j^2 = M(M+1)(2M+1)/6 = Theta(M^3)`, and the Berlekamp splitting pattern `dim ker(Q - I)` of `F_k(x)` leaks `0` bits about `dlog_G(Q)` [pcc:unverified]?

## 2. Five Required Experimental & Formal Panels

### 2.1 Panel 1 — Positive Control A: Exact Zero-Dep Berlekamp Frobenius Matrix `Q - I` & Cantor–Zassenhaus Full Factorization Parity over `F_p[X]`
- **Algorithms (zero-dep `#![forbid(unsafe_code)]` Rust):**
  1. **Berlekamp's algorithm:** Given monic square-free `f in F_p[X]` of degree `d`, construct the exact `d x d` Frobenius matrix `Q_{i,j} = [X^j](X^{i p} mod f)`, form `Q^T - I`, compute exact `ker(Q^T - I)` via `F_p` Gaussian elimination (`dim ker(Q - I) = r` = exact number of monic irreducible factors), verify `v(X)^p == v(X) mod f` for every kernel basis vector, and split `f` into `r` irreducible factors using random kernel combinations `h in ker(Q - I)` and `gcd(g, (h + c)^{(p-1)/2} - 1)`.
  2. **Cantor–Zassenhaus (`DDF` + `EDF`):** Distinct-degree factorization `g_i = gcd(X^{p^i} - X, f)` followed by equal-degree splitting `gcd(h, a^{(p^i - 1)/2} - 1)` using exact `p`-power product accumulation `prod_{j=0}^{i-1} (a^{(p-1)/2})^{p^j} mod h`.
- **Workload (`96` polynomials):** Across primes `p` of bit-lengths `b in {12, 14, 16, 18, 20}` (`20, 20, 20, 18, 18` polynomials per bit-length = `96` total) and degrees `d in {4, 8, 12, 16, 24}`, construct planted monic square-free products of irreducible polynomials of mixed degrees.
- **Gates:** `96/96` (`100.0%`) exact sorted irreducible-factor parity between Berlekamp and CZ, `96/96` exact `dim ker(Q - I) == num_irreducible_factors`, `96/96` exact product reconstruction, and polynomial `O(log p)` scaling (`OLS` slope of `log_2(fmul)` vs `log_2(p)` `< 0.12 << 0.50`) [pcc:unverified].

### 2.2 Panel 2 — Positive Control B: Live `N`-Free Polynomial-Time Small-Known-`k` Curve Division `[k]^{-1} Q`
- **Ensemble (`28` cold prime-order `E(F_p)` curves):** `4` curves per bit-length across `b in {12, 13, 14, 15, 16, 17, 18}` (`28` curves total), each short Weierstrass `y^2 = x^3 + A x + B` with prime order `N = #E(F_p)`, `N != p`, `gcd(k, N) = 1` for all `k in {2..15}`, generated deterministically from `SEEDS.json`.
- **Exact Division & Multiplication Polynomials:** Zero-dep recurrence for reduced division polynomials `g_n(x)` (`psi_n = g_n` for odd `n`, `psi_n = 2 y g_n` for even `n`), `psi_k(x)^2`, and `phi_k(x) = x psi_k^2 - psi_{k+1} psi_{k-1}` for `k in {2, 3, 5, 7}` (`deg(F_k) = 4, 9, 25, 49`).
- **Workload (`1,120` division tests):** `28` curves x `4` multipliers `k in {2, 3, 5, 7}` (`112` pairs) x `10` random targets `Q in E(F_p) \ {O}` = `1,120` tests. Solve `[k]P = Q` purely by finding `F_p`-roots of `F_k(x) = phi_k(x) - x(Q) psi_k(x)^2` via `gcd(X^p - X, F_k)` (using **ZERO** knowledge of `N`!), lifting `x(P)` to `+-y(P)` via Tonelli–Shanks, and picking the sign with `[k]P == Q`.
- **Gates:** `1,120/1,120` (`100.0%`) exact unique `F_p`-rational root `x(P) == x([k^{-1} mod N]Q)` and `[k]P == Q`, exact `deg(F_k) == k^2` (`4, 9, 25, 49`), and `O(log p)` scaling (`OLS < 0.12 << 0.50`) [pcc:unverified].

### 2.3 Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (`28` Cold Prime-Order Curves `12b..18b`)
- **Panel 3A — Exact `F_k(x)` Degree-`k^2` Splitting Pattern & Zero Key Leakage (`14,000` cold targets):**
  For `k in {2, 3, 5}` (`deg = 4, 9, 25`) across all `28` curves x `500` cold targets/curve (`14,000` targets per `k`, `42,000` factorizations total):
  1. Compute exact Berlekamp Frobenius matrix `Q`, exact `dim ker(Q - I)`, Frobenius trace `Tr(Q) mod p`, and exact irreducible degree partition of `F_k(x) = phi_k(x) - x(Q) psi_k(x)^2`.
  2. Verify `100.0%` exact `1` linear factor `(x - x([k^{-1}]Q))` on `E(F_p)` (`0` extra `E(F_p)` roots and `0` twist roots).
  3. Verify algebraic Frobenius-orbit invariance across `Q`: the cycle structure of `pi` on `{x(P_0 + T) : T in E[k]}` is isomorphic to `pi|_{E[k]}` and hence `100.0%` independent of `Q`.
  4. Compute tie-aware ROC-AUC and Miller–Madow bias-corrected mutual information `MI_bc` of `dim ker(Q - I)`, non-linear degree profile, and `Q`-varying `Tr(Q)` against `dlog_G(Q)` (`MSB`, `LSB`, `dlog mod 3`), verifying `AUC in [0.493, 0.507]` and `MI_bc <= 0.0002` bits [pcc:unverified].
- **Panel 3B — Exact Quadratic/Cubic Degree Blowup Wall:**
  Construct exact `F_k(x)` for `k = 1..15`, verify `deg(F_k) == k^2` (`1..225`), verify exact root vanishing `F_k(x(P)) == 0` for `Q = [k]P`, and verify cumulative batch degree `D_cum(M) = sum_{j=1}^M j^2 = M(M+1)(2M+1)/6 = Theta(M^3)` (`OLS` slope `~ 3.00`, exact rational identity `6 * D_cum(M) == M(M+1)(2M+1)`) [pcc:unverified].

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves `12b..18b`)
Head-to-head on identical seeded cold instances (`28` curves x `4` seeds = `112` targets per arm, `100%` verified `[k_rec]G == Q` or `[k]P == Q`):
1. `small_k_divpoly_cz_control`: `k = 3` `N`-free exact curve division (`112/112` across `28/28` curves, `OLS < 0.12 << 0.50`).
2. `pollard_rho_w16_neg`: `W = 16` negation-map (`<-1>`) Pollard rho with fruitless-cycle escape (`112/112` verified, `OLS ~ 0.50`, `O(1)` RAM — wins all cold ECDLP arms).
3. `berlekamp_splitting_guided_rho`: `W = 16` `<-1>`-rho computing exact Berlekamp Frobenius matrix `Q` and `dim ker(Q - I)` of `F_3(x)` (`deg = 9`) at every step to drive the partition (`112/112` verified, identical `~0.50` step slope with `> 50x` Berlekamp Frobenius-matrix `fmul` overhead).
4. `divpoly_sequential_cz_scan`: hybrid live small-`k` CZ + exact sequential division-polynomial `F_k(x(G)) = phi_k(x(G)) - x(Q) psi_k(x(G))^2 == 0` scan (`112/112` verified, `OLS ~ 1.00`, losing `28/28` curves to `pollard_rho_w16_neg` by `> 100x` at `18b`) [pcc:unverified].

### 2.5 Panel 5 — Core Lean 4 Formalization (`lean/BerlekampCzDivPolyWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, no custom `axiom`, no `native_decide`, build `< 15 s`.
- Minimum `>= 105` public theorems covering:
  1. Cantor–Zassenhaus half-exponent factorization identity `a^{2m} = 1 -> (a^m - 1)(a^m + 1) = 0` and splitting algebra;
  2. Frobenius linear-map additivity and `ker(Q - I)` subspace closure (`0`, `+`, `-`, scalar multiplication, powers);
  3. Prime-order unique `k`-division bijection (`gcd(k, N) = 1 -> exists! P, [k]P = Q`) and twist exclusion;
  4. Translation-orbit Frobenius equivariance (`pi^m(P_0 + T) = P_0 + pi^m(T)`), proving `Q`-invariance of `F_k(x)` splitting;
  5. Sum-of-squares cubic cumulative degree formula `6 * sum_{j=1}^M j^2 = M(M+1)(2M+1)` by induction in `Nat`;
  6. Degree-`k^2` / `Omega(M^3)` vs `sqrt(N)` complexity separation [pcc:unverified].

## 3. Invalidation & Hygiene Rules

- `SEEDS.json` is immutable after Commit 1.
- Any Berlekamp-vs-CZ factorization mismatch, any `dim ker(Q - I) != num_factors` mismatch, any failed `[k]P == Q` or `[k_rec]G == Q` verification, any extra `E(F_p)` root of `F_k(x)`, or any Lean `sorry`/custom axiom invalidates the study.
- Every empirical number/ratio/exponent/finding carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
