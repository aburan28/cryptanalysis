# Protocol: Prime-Field `E(F_p)` `2`-Descent & `3`-Descent Homogeneous Spaces (`C_d` Quartics, `C_3` Plane Cubics), Local Kummer-Selmer Map `delta_ell`, & Global Lift Height Compression Audit (`PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225`)

- **Study ID:** `PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225` (Wave 50D)
- **Branch:** `research/prime-selmer-descent-kummer-20261225`
- **Target class:** Public synthetic ordinary elliptic curves `E(F_p) : y^2 = x^3 + A x + B` (`12..20b`, prime-order `#E(F_p) = N` and cofactor-`ell` positive controls `#E(F_p) = 4 N` or `3 N`), plus `10` explicit rank-`>= 1` rational elliptic curves `E / Q` as positive height-compression controls.
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 formalization (`lean/SelmerDescentKummer.lean`, `leanprover/lean4:v4.34.1`).

## 1. Research Question

Over `Q`, `2`-descent (`C_d : v^2 = a u^4 + b u^3 + c u^2 + d u + e`) and `3`-descent (`C_3 : F(U, V, W) = 0`) genuinely shrink rational-point logarithmic heights by `4x` and `9x` via canonical height quadraticity `h_hat([m]R) = m^2 h_hat(R)`. This protocol tests rigorously whether:
1. Pulling a prime-field target `Q = [k]P in E(F_p)` back along `[m^{-1} mod N]` (`m in {2, 3, 5, 7}`) onto `E`, onto a `2`-covering quartic `phi_2 : C_d -> E`, or onto a `3`-covering plane cubic `phi_3 : C_3 -> E` compresses naive or exact LLL (`2D` rational / `3D` projective) `F_p -> Z` lift bit-height or perturbs `x(R_m) / p` coordinate uniformity;
2. The local Kummer–Selmer coboundary map `delta_ell : E(F_p) / ell E(F_p) -> H^1(F_p, E[ell])` (`ell in {2, 3}`) leaks any bit of `k` on prime-order subgroups `E(F_p)[N]` (`gcd(ell, N) = 1`), contrasted against `100%` exact `k mod ell` recovery on cofactor-`ell` positive-control curves (`ell | #E(F_p)`, `E[ell](F_p) != 0`);
3. Cold end-to-end relation search on `2`-cover quartics `C_d` or `3`-cover plane cubics `C_3` (collinearity search) improves hit rate or scaling exponent over matched `W = 16` cycle-free Pollard rho across `12..18b`.

## 2. Panel Specifications

### Panel 1 — `E(Q)` Positive Control (`4x` & `9x` Height Compression) vs Prime-Field `E(F_p)` `[m^{-1} mod N]` Lift-Height Audit (`12..20b`)

1. **Panel 1A (`E(Q)` Positive Control — `10` explicit rank-`>= 1` curves):**
   - Curves frozen in `SEEDS.json`: `E01_mordell_m2` (`A=0, B=-2, R=(3,5)`), `E02_mordell_17` (`A=0, B=17, R=(-2,3)`), `E03_37a1_sw` (`A=-1, B=1, R=(1,1)`), `E04_cong5` (`A=-25, B=0, R=(-4,6)`), `E05_cong6` (`A=-36, B=0, R=(-3,9)`), `E06_m4_4` (`A=-4, B=4, R=(2,2)`), `E07_m7_10` (`A=-7, B=10, R=(1,2)`), `E08_p7_1` (`A=7, B=1, R=(0,1)`), `E09_p3_5` (`A=3, B=5, R=(-1,1)`), `E10_p2_1` (`A=2, B=1, R=(0,1)`).
   - Exact arbitrary-precision signed `BigInt` / `BigRat` arithmetic (zero external crates).
   - For each curve: verify `4 A^3 + 27 B^2 != 0`, verify `R` lies on `E(Q)` and `[m]R != O` for `m in 1..=12` (confirming infinite order). Starting at the least dyadic multiple `P_0 = [2^s]R` (`s >= 2`) with naive Weil height `h(P_0) = ln max(|num(x)|, |den(x)|) >= 20.0`, compute `[2]P_0` and `[3]P_0` exactly in `Q`, verify curve membership, and record `h([2]P_0) / h(P_0)` (expected `~ 4.0`, i.e., `2`-descent shrinks height by `4x`) and `h([3]P_0) / h(P_0)` (expected `~ 9.0`, i.e., `3`-descent shrinks height by `9x`) `[pcc:unverified]`.

2. **Panel 1B (Prime-Field `E(F_p)` `2`-Cover Quartics `C_d` & `3`-Cover Cubics `C_3` — `32` prime-order curves `12..20b`):**
   - Deterministically generate `32` synthetic prime-order curves (`#E(F_p) = N` prime, `gcd(2*3*5*7, N) = 1`): `6` curves at `12b`, `6` at `14b`, `7` at `16b`, `7` at `18b`, `6` at `20b`.
   - **Exact `2`-Cover Quartic `C_d` & Cremona Covariant Map `phi_2 : C_d -> E`:**
     - Fix basepoint `O' = (x_0, y_0) in E(F_p)` with `y_0 != 0`.
     - Birational model `C_d : v^2 = g(u) = a u^4 + b u^3 + c u^2 + d u + e` with `a = y_0^2`, `b = 3 x_0^2 + A`, `c = 3 x_0`, `d = 1`, `e = 0`, birational isomorphism `psi_2(u, v) = (x_0 + u^{-1}, v u^{-2})`, and Cremona invariants `I = 12 a e - 3 b d + c^2 = -3 A`, `J = 72 a c e + 9 b c d - 27 a d^2 - 27 e b^2 - 2 c^3 = -27 B`.
     - Explicit Cremona `2`-covering covariant map `phi_2(u, v) = (X_cov, Y_cov)` where `H(u) = (8 a c - 3 b^2) u^4 + (24 a d - 4 b c) u^3 + (48 a e + 6 b d - 4 c^2) u^2 + (24 b e - 4 c d) u + (8 c e - 3 d^2)`, `X_cov = -H(u) / (12 g(u))`, `Y_cov = -(g'(u) H(u) - g(u) H'(u)) / (24 v^3)`.
     - Verify `phi_2(u, v) == [2](psi_2(u, v))` on `1,000` distinct points per curve (`32,000` points total).
   - **Exact `3`-Cover Dense Ternary Plane Cubic `C_3` & `phi_3 : C_3 -> E`:**
     - Apply the unimodular `SL_3(Z)` projective change of coordinates `X = U + V + W`, `Y = V + W`, `Z = U + W` (inverse `U = X - Y`, `V = X - Z`, `W = Z - X + Y`, `det = 1`) to `Y^2 Z - X^3 - A X Z^2 - B Z^3 = 0`, yielding a dense ternary plane cubic `C_3 : F(U, V, W) = 0` with isomorphism `psi_3 : C_3 -> E` and `3`-covering map `phi_3(U:V:W) = [3](psi_3(U:V:W))`.
     - Verify `F(U, V, W) = 0`, `phi_3(U:V:W) == [3](psi_3(U:V:W))`, and exact collinearity equivalence (`det([P_1, P_2, P_3]) = 0 mod p` iff `psi_3(P_1) + psi_3(P_2) + psi_3(P_3) = O`) on `1,000` points/triples per curve (`32,000` checks total).
   - **Lift-Height Compression & Uniformity Audit:**
     - For each of the `32` curves, sample `250` random targets `Q = [k]P` (`8,000` targets total) and compute exact preimages `R_m = [m^{-1} mod N] Q` for `m in {2, 3, 5, 7}`.
     - Compute:
       1. Naive centered bit-height `h_naive(x) = log2(max(|x_c|, 1))` on `E`;
       2. Exact 2D Gauss/LLL rational-reconstruction lift bit-height `h_LLL2(x) = log2(max(|a|, |b|))` for the shortest vector `(a, b)` of `span{(p, 0), (x, 1)}` on `E` and for `u(R_2)` on `C_d`;
       3. Exact 3D LLL projective lift bit-height `h_LLL3(U:V:W) = log2(max(|a|, |b|, |c|))` for the shortest reduced vector `(a, b, c)` of `span{(p,0,0), (0,p,0), (U W^{-1} mod p, V W^{-1} mod p, 1)}` on `C_3`;
       4. Ratios `mean(h(R_m)) / mean(h(Q))` across all four lift metrics;
       5. Kolmogorov–Smirnov `D_KS` and `16`-bin Pearson `chi^2` (`df = 15`) on `x(R_m) / p`, plus `16`-bin Shannon entropy `H_16` vs `4.000` bits.

### Panel 2 — Local Kummer–Selmer Map `delta_ell : E(F_p) / ell E(F_p) -> H^1(F_p, E[ell])` (`ell in {2, 3}`)

- Across `48` synthetic curves (`12..20b`):
  - **`24` pure prime-order curves** (`#E(F_p) = N` prime, `gcd(6, N) = 1`; `4` at `12b`, `5` each at `14b, 16b, 18b, 20b`):
    - Verify `E[2](F_p) = {O}` and `E[3](F_p) = {O}` (hence `H^1(F_p, E[2]) = 0` and `H^1(F_p, E[3]) = 0` over `F_p`).
    - Additionally construct the cubic splitting field `F_{p^3} = F_p[theta] / (theta^3 + A theta + B)` and evaluate the splitting-field `2`-descent Kummer coboundary `delta_2^{(F_{p^3})}(P) = (x(P) - theta)^{(p^3 - 1)/2} in F_{p^3}` across `200` random points per curve (`4,800` points total), testing triviality `delta_2^{(F_{p^3})}(P) = +1` and mutual information `MI(delta_2; k mod 2)` and `MI(delta_3; k mod 3)`.
  - **`12` cofactor-`2` positive-control curves** (`#E(F_p) = 4 N`, `N` odd prime, full rational 2-torsion `E[2](F_p) = {(e_1, 0), (e_2, 0), (e_3, 0), O}` across `12..20b`):
    - Evaluate exact `delta_2(P) = (chi_2(x - e_1), chi_2(x - e_2), chi_2(x - e_3)) in {±1}^3` on `300` points in the full group `<T_1 + G_sub>` (order `2 N`) and `300` points in the prime-order subgroup `E(F_p)[N]`.
    - Record `k mod 2` recovery rate, exact mutual information `MI(delta_2; k mod 2)` (bits), Legendre-product invariant `prod_i chi_2(x - e_i) == +1`, and subgroup triviality rate `delta_2(P) == (+1, +1, +1)`.
  - **`12` cofactor-`3` positive-control curves** (`p == 1 mod 3`, `#E(F_p) = 3 N`, `N` prime with `gcd(3, N) = 1`, explicit rational `3`-torsion point `T = (x_T, y_T) in E[3](F_p)` across `12..20b`):
    - Evaluate exact `delta_3(P) = t_T(P)^{(p-1)/3} mod p` where `t_T(x, y) = y - y_T - lam_T (x - x_T)` (using homomorphic shift `delta_3(P + S) / delta_3(S)` if `P = T`) on `300` points in the full group `<G_full>` (order `3 N`) and `300` points in the prime-order subgroup `E(F_p)[N]`.
    - Record `k mod 3` recovery rate, exact mutual information `MI(delta_3; k mod 3)` (bits), and subgroup triviality rate `delta_3(P) == +1`.

### Panel 3 — Descent-Pulled-Back Relation Search vs Matched `W = 16` Cycle-Free Pollard Rho (`12..18b`)

- Across `8` prime-order curves (`2` curves each at `12b, 14b, 16b, 18b` drawn from Panel 1B):
  - **Matched `W = 16` cycle-free Pollard rho:** `30` cold random targets per curve (`240` solves total), reporting `ops30`, wall time, and `100%` `[k]P == Q` verification.
  - **`2`-Cover Quartic `C_d` Factor-Base Relation Search (cold E2E):** Factor base `F_{C_d}` of size `B = ceil((2 N)^{1/3})` selected by smallest `u`-coordinate on `C_d` (no known logs); pull back random combinations `R_2 = [2^{-1} mod N](a P + b Q)` onto `C_d` to collect `B + 4` exact `2`-summand relations `R_2 = F_i + F_j` (`a P + b Q = phi_2(F_i) + phi_2(F_j)`), and solve via exact Gaussian elimination mod `N` (`10` cold targets per curve = `80` solves).
  - **`3`-Cover Plane Cubic `C_3` Collinearity Search (cold E2E):** Factor base `F_{C_3}` of size `B = ceil((2 N)^{1/3})` selected by smallest projective ratio `U/W` on `C_3` (no known logs); pull back `R_3 = [3^{-1} mod N](a P + b Q)` onto `C_3` to collect `B + 4` exact collinearity relations `det([R_3, F_i, F_j]) == 0 (mod p)` (`a P + b Q + phi_3(F_i) + phi_3(F_j) = O`), and solve via exact Gaussian elimination mod `N` (`10` cold targets per curve = `80` solves).
  - **Factor-Base Hit-Rate Null Check:** Compare `C_d` and `C_3` relation hit rates across `2,000` trials per curve against `5` cardinality-matched uniform random subgroup nulls (`Z`-score test).
  - **Scaling Regression:** Fit OLS log-log exponents `alpha` (`log2(ops) = c + alpha * log2(N)`) with `95%` confidence intervals for Pollard rho, `C_d` relation search, and `C_3` collinearity search.

### Panel 4 — Core Lean 4 Formalization (`lean/SelmerDescentKummer.lean`)

- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, `lake build < 5 s`).
- Prove `>= 35` theorems covering:
  1. Canonical height quadraticity from the parallelogram law (`h(m * x) = m^2 * h(x)`, explicit `4x` and `9x` compression, strict descent inequality, iterated `4^k` and `9^k` towers);
  2. Prime-order division bijection (`gcd(m, N) = 1` implies `x -> m * x mod N` and `y -> m^{-1} * y mod N` are exact inverse bijections on `Fin N`, leaving finite sums / uniform expectations / histogram bin counts of ANY coordinate observable strictly invariant);
  3. Kummer–Selmer triviality (`gcd(ell, N) = 1` implies every additive homomorphism `Fin N -> Fin ell` is identically `0` and `ell`-multiplication is surjective, juxtaposed with the exact surjective projection `Fin (ell * N) -> Fin ell` whose kernel is the prime-order subgroup);
  4. `2`-descent Legendre-product identity `chi_2(x - e_1) * chi_2(x - e_2) * chi_2(x - e_3) = 1`, exact Cremona quartic invariant identities `I = -3 A`, `J = -27 B`, exact `SL_3(Z)` cubic coordinate-change invertibility, and the exact `Omega(N^{2/3})` `2`-summand relation-search AM-GM lower bound.

## 3. Invalidation & Falsifier Rules

- **Falsifier (`FALSIFIER-DESCENT-COMPRESSION-OR-SUBRHO`):** Triggered if ANY of the following occurs on prime-order `E(F_p)`:
  1. Mean `F_p -> Z` lift bit-height ratio `h_lift(R_m) / h_lift(Q) <= 0.90` on `>= 25%` of `32` prime-order curves for any `m in {2, 3, 5, 7}` on `E`, `C_d`, or `C_3`;
  2. Local Kummer–Selmer map `delta_ell` yields `MI > 0.01` bits on any prime-order subgroup `E(F_p)[N]` (`gcd(ell, N) = 1`);
  3. Either `C_d` or `C_3` relation search achieves a strictly smaller OLS scaling exponent `alpha < 0.50` (with upper `95%` CI `< 0.50`) or beats matched `W = 16` cycle-free Pollard rho in `ops` at `18b`.
- **Invalidation:** Any `E(Q)` positive-control height ratio failure, any `phi_2`/`phi_3` algebraic mismatch, any cofactor-`ell` positive-control recovery `< 100%`, any cold E2E verification failure, any `sorry` or non-standard Lean axiom, or total benchmark wall time `>= 45 s`.
