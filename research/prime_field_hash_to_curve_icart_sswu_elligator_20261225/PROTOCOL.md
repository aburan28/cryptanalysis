# Protocol: Wave 74B — Prime-Field `E(F_p)` Hash-to-Curve Algebraic Maps (`Icart`, `SSWU`, `Elligator 2`), `u`-Space Pullback Semaev Inflation, Preimage Scalar-Leakage Audit, & Subgroup Non-Closure (`PRIME-HASH-TO-CURVE-ICART-SSWU-ELLIGATOR-20261225`)

- **Study ID:** `PRIME-HASH-TO-CURVE-ICART-SSWU-ELLIGATOR-20261225`
- **Experiment ID:** `EXP-PHCI-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_hash_to_curve_icart_sswu_elligator_20261225/SEEDS.json` (immutable after Commit 1)
- **Branch:** `research/prime-hash-to-curve-icart-sswu-elligator-20261225`

## 1. Scientific Question

Modern elliptic-curve standards (`RFC 9380`) construct explicit low-degree algebraic maps `f : F_p -> E(F_p)` covering `37.5%..62.5%` of `E(F_p)` with polynomial-time preimage inversion `Q |-> {u in F_p : f(u) = Q}`:

1. **Icart's Cube-Root Map** (`p == 2 mod 3`, `E: y^2 = x^3 + A x + B`): `v = (3 A - u^4)/(6 u)`, `x = (v^2 - B - u^6/27)^{(2p-1)/3} + u^2/3`, `y = u x + v` (`f(0) = O`).
2. **Simplified Shallue–van de Woestijne–Ulas (`SSWU`, RFC 9380 Section 6.6.2)** (`E: y^2 = x^3 + A x + B`, `A B != 0`, non-square `Z` with `g(B/(Z A))` square): `x_1 = (-B/A)(1 + 1/(Z^2 u^4 + Z u^2))`, `x_2 = Z u^2 x_1`, exact algebraic identity `g(x_2) = (Z u^2)^3 g(x_1)`, sign rule `sgn0(y) == sgn0(u)`.
3. **Elligator 2 (RFC 9380 Section 6.7.1)** (`E: y^2 = x^3 + A x^2 + B x`, `A B != 0`, `A^2 - 4 B` non-square, cofactor-2 `#E(F_p) = 2 N` with prime `N`, non-square `Z`): `x_1 = -A / (1 + Z u^2)`, `x_2 = -A - x_1 = Z u^2 x_1`, exact algebraic identity `g(x_2) = (Z u^2) g(x_1)`, RFC 9380 sign rule (`gx1` square => `sgn0(y) = 0`, else `sgn0(y) = 1`; `1 + Z u^2 = 0 -> (0, 0)`).

This study tests whether pulling prime-order `E(F_p)` ECDLP back into the affine parameter line `u in F_p` — via `u`-interval factor bases `B_u = {f(u) : 1 <= u <= M}`, `u`-substituted Semaev polynomials `S_3(x(f(u_1)), x(f(u_2)), x(Q)) = 0`, preimage multiplicity `{0, 1, 2, 3, 4}`, single-map non-uniformity, or `Im(f)`-filtered walks — yields ANY relation enrichment, algebraic degree reduction, scalar-bit leakage, or sub-rho advantage on cold prime-order `E(F_p)` [pcc:unverified].

## 2. Panel 1 — Positive Controls: Exact Algebraic Maps, Single-Map Non-Uniformity (`>> 50 sigma`), & RFC 9380 Two-Map Sum Uniformity (`10..20b`)

### 2.1 Curve Ensemble
Deterministically generated from `SEEDS.json` (`splitmix64-v1`):
- **Exhaustive `10..14b` ensemble (`12` curves: `4` per map at `b in {10, 11, 12, 14}`):**
  - `Icart` (`4` prime-order curves, `p == 2 mod 3`, `A B != 0`, prime `#E(F_p) = N`).
  - `SSWU` (`4` prime-order curves, `A B != 0`, prime `#E(F_p) = N`, RFC 9380 non-square `Z` with `g(B/(Z A))` square).
  - `Elligator 2` (`4` cofactor-2 curves `y^2 = x^3 + A x^2 + B x`, `A B != 0`, `A^2 - 4 B` non-square, `#E(F_p) = 2 N` with prime `N`, cyclic `E(F_p) ~= Z/(2N)Z`, non-square `Z`).
- **Sampled `16..20b` membership verification (`9` curves: `3` per map at `b in {16, 18, 20}`, `20,000` sampled `u in F_p` per curve = `180,000` points):** Verify `100.0%` exact on-curve membership (`0` off-curve points) [pcc:unverified].

### 2.2 Single-Map Non-Uniformity Positive Control (`10..14b` Exhaustive)
- Evaluate `f(u)` exhaustively across every `u in F_p`: verify `100.0%` exact on-curve membership (`0` off-curve points).
- Measure exact image coverage `rho_f = |Im(f)| / #E(F_p)`, exact preimage-multiplicity histogram `h_k = #{P in E(F_p) : |f^{-1}(P)| = k}` for `k in {0, 1, 2, 3, 4, >=5}`, and exact Total Variation Distance `TVD(D_f, U) = (1/2) sum_P |D_f(P) - 1/#E|`.
- Draw `M = 16 * #E(F_p)` independent uniform random inputs `u_i <- F_p` and compute the Pearson `chi^2` goodness-of-fit statistic against the uniform oracle `U(E(F_p))` (`df = #E - 1`, `Z_chi2 = (chi^2 - df) / sqrt(2 df)`): verify every single map fires at `>> 50 sigma` (`min Z_chi2 > 50`) [pcc:unverified].

### 2.3 RFC 9380 Two-Map Sum `f(u_1) + f(u_2)` Indifferentiability Control (`10..12b` Exhaustive Convolution)
- On all `9` curves at `b in {10, 11, 12}` (`3` Icart, `3` SSWU, `3` Elligator 2), compute the EXACT exhaustive convolution `D_{f+f}(P) = #{(u_1, u_2) in F_p^2 : f(u_1) + f(u_2) = P} / p^2` via exact discrete-log indexing of cyclic `E(F_p)`.
- Verify:
  1. `Im(f) + Im(f) == E(F_p)` (`100.0%` exact full-group coverage across all `9/9` curves — unconditionally guaranteed by Cauchy–Davenport / pigeonhole whenever `|Im(f)| > #E/2`, as for Icart's `~ 5/8`),
  2. Exact `TVD(D_{f+f}, U)` collapses from `~ 0.375..0.625` down to `O(1/sqrt(p))` (`< 0.03`),
  3. Matched `M = 16 * #E(F_p)` sampled `chi^2` test on `f(u_1) + f(u_2)` collapses from `>> 50 sigma` down to uniform noise (`|Z_chi2| < 4.0`) [pcc:unverified].

## 3. Panel 2 — `u`-Space Factor Base `B_u`, `S_3 o f` Pullback Degree Inflation, & Preimage Inversion Scalar-Leakage Audit (`12..18b`)

### 3.1 Curve Ensemble (`16` Prime-Order Short-Weierstrass + `16` Cofactor-2 Prime-Subgroup Elligator 2 Curves)
- `16` cold prime-order short-Weierstrass curves (`4` each at `b in {12, 14, 16, 18}`, `p == 2 mod 3`, `A B != 0`, prime `#E(F_p) = N`) supporting BOTH `Icart` and `SSWU` on the exact same prime-order groups (`32` curve-map instances).
- `16` cold cofactor-2 Elligator 2 curves (`4` each at `b in {12, 14, 16, 18}`, `y^2 = x^3 + A x^2 + B x`, `A^2 - 4 B` non-square, `#E(F_p) = 2 N` with prime `N`), evaluated directly on the prime-order subgroup `G_N = 2 E(F_p)` of exact prime order `N`.

### 3.2 Preimage Inversion Positive Control & Zero Scalar-Leakage Audit
- Implement exact polynomial-time preimage inversion `Q |-> {u in F_p : f(u) = Q}`:
  - **Icart:** Exact Cantor–Zassenhaus root-finding of the depressed quartic `u^4 - 6 x u^2 + 6 y u - 3 A = 0` over `F_p*`.
  - **SSWU:** Exact quadratic solving of `(A x + B) t^2 + (A x + B) t + B = 0` and `B t^2 + (A x + B) t + (A x + B) = 0`, square-root extraction `u = +/- sqrt(t / Z)`, plus boundary cases `u = 0` and `Z u^2 = -1`.
  - **Elligator 2:** Exact inversion `t_1 = -(x + A)/x` and `t_2 = -x/(x + A)`, square-root extraction `u = +/- sqrt(t / Z)`, plus boundary cases `u = 0` and `1 + Z u^2 = 0`.
- Draw `2,000` uniform random scalars `k in [1, N - 1]` per curve (`32,000` scalars per map; `96,000` total):
  1. **Round-Trip Positive Control:** Verify `100.0%` exact `f(u) == Q` for every recovered preimage `u`, AND verify completeness by exhaustive cross-check against brute-force preimage tables on all `12` Panel 1 curves (`0` missed preimages).
  2. **Leakage-Detector Positive Control:** Verify that a planted observable (`LSB(k)` with `10%` flip noise) triggers `AUC ~ 0.90`, `MI > 0.50` bits, and `Z >> 50 sigma`.
  3. **Scalar-Leakage Audit (`6` observables x `4` scalar properties x `3` maps = `72` cells):**
     - Observables: `hit_in_Im`, `num_preimages`, `min_u` (binned into 8 quantiles for MI, continuous for ROC-AUC), `lsb_u`, `msb_u`, `legendre_u`.
     - Scalar properties: `lsb_k = k & 1`, `msb_k = (k >> (bitlen(N)-1)) & 1`, `half_cut = (2*k < N)`, `k_mod_3` (with binary `k mod 3 == 0` for ROC-AUC and 3-class for exact MI).
     - Measure exact pooled Mutual Information `MI` (bits), ROC-AUC, and standardized `Z`-score [pcc:unverified].

### 3.3 `u`-Space Factor Base `B_u` Relation-Density Audit
- On all `16` short-Weierstrass curves (`B_icart`, `B_sswu` vs `B_x`) and `16` Elligator 2 curves (`B_ell2` vs `B_x` in `G_N`), construct factor bases of exact matched cardinality `M = floor(sqrt(N))` distinct points in `G_N` (`B_u` from scanning `u = 1, 2, ...` via `f(u)`; `B_x` from scanning `x = 1, 2, ...` with canonical `y`).
- Over `T = 500` random targets `Q in G_N` per curve (`8,000` targets per map), count exact verified `m = 2` signed relations `P_1 + P_2 = Q` (`P_1, P_2 in B`, verifying both exact EC addition `P_1 + P_2 == Q` and Semaev `S_3(x_1, x_2, x_Q) == 0 mod p`)!
- Measure exact pooled yield ratio `hits(B_u) / hits(B_x)` and two-sample Poisson `Z`-score [pcc:unverified].

### 3.4 Exact Pullback Polynomial Degree Inflation (`S_3 o f`)
- Construct the exact cleared bivariate polynomials over `F_p` for concrete curves from the ensemble (`12..18b`) and verify:
  - Standard `S_3(x_1, x_2, x_Q)`: exact bidegree `(2, 2)`, total degree `4`.
  - **Elligator 2** cleared `D(u_1)^2 D(u_2)^2 S_3(x_i(u_1), x_j(u_2), x_Q)`: exact bidegree `(4, 4)`, total degree `8` (same-branch) and `6` (mixed-branch).
  - **SSWU** cleared `D(u_1)^2 D(u_2)^2 S_3(x_i(u_1), x_j(u_2), x_Q)`: exact bidegree `(8, 8)`, total degree `16` across all 3 branch pairs.
  - **Icart** exact single-variable Sylvester resultant `Res_{x_1}(S_3(x_1, x_2, x_Q), I(x_1, u_1))`: exact `deg_{u_1} = 16`, auxiliary cube-root form `S_3(t_1 + u_1^2/3, t_2 + u_2^2/3, x_Q)` bidegree `(4, 4)` total `8` + degree-`8` cube-root equations `108 u_i^2 t_i^3 + u_i^8 + 18 A u_i^4 + 108 B u_i^2 - 27 A^2 = 0`, and full two-variable resultant bidegree `(48, 48)` total `96`.
- Cross-check exact vanishing `P(u_1, u_2) == 0 mod p` on `100%` of verified `(u_1, u_2)` relation witnesses [pcc:unverified].

## 4. Panel 3 — Subgroup Non-Closure of `Im(f)` & Live Cold `W = 16` Pollard Rho (`12..20b`, `64/64` Verified Solves)

### 4.1 Additive Non-Closure of `Im(f)`
- Across all `16` short-Weierstrass curves (`Icart`, `SSWU`) and `16` Elligator 2 curves (`G_N`), draw `10,000` random pairs `(P, Q) in Im(f) x Im(f)` per curve (`160,000` pairs per map) and measure `p_sum = Pr[P + Q in Im(f) | P, Q in Im(f)]` vs unconditional `rho_f = Pr[R in Im(f)]` (`10,000` uniform random points per curve).
- Verify exact independence `p_sum == rho_f` (`|Z| < 2.0`, zero additive closure) [pcc:unverified].

### 4.2 Live Cold `W = 16` Pollard Rho (`12..20b`, `64/64` Verified `[k_rec]G == Q` Solves per Arm)
- Bit schedule `b in {12, 14, 16, 18, 20}` with target counts `[12, 12, 12, 14, 14]` = **`64` targets** on cold prime-order short-Weierstrass curves (`Icart` + `SSWU` compatible) and **`64` targets** on matched cofactor-2 Elligator 2 prime-order subgroups `G_N`.
- Compare on identical targets:
  - `std_rho_w16`: Standard cold `W = 16` r-adding Brent Pollard rho (`64/64` verified `[k_rec]G == Q`).
  - `icart_filtered_rho_w16`: Deterministic `Im(f_icart)`-filtered / `u`-reparametrized `W = 16` walk (`64/64` verified).
  - `sswu_filtered_rho_w16`: Deterministic `Im(f_sswu)`-filtered / `u`-reparametrized `W = 16` walk (`64/64` verified).
  - `ell2_std_rho_w16` vs `ell2_filtered_rho_w16`: Standard vs `Im(f_ell2)`-filtered `W = 16` walk in `G_N` (`64/64` verified each).
- Record exact EC group operations, rejection multiplier `ops_filt / ops_std` (theory `1 / sqrt(rho_f)`: `1.265x` Icart, `1.414x` Elligator 2, `1.633x` SSWU), total field-multiplication-equivalent work ratio (charging exact `f^{-1}` membership checks, `>> 1.6x..2.0x`), and OLS scaling slope `alpha_rho = d ln(ops) / d ln(N)` (`~ 0.50`) [pcc:unverified].

## 5. Core Lean 4 Formalization (`lean/HashToCurveIcartSswuElligator.lean`)

- Zero external dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, no custom `axiom`, no `native_decide`, `>= 65` proved theorems covering:
  1. Exact SSWU algebraic identity `g(x_2) = (Z u^2)^3 g(x_1)` and non-square on-curve guarantee,
  2. Exact Elligator 2 algebraic identity `g(x_2) = (Z u^2) g(x_1)` and non-square on-curve guarantee,
  3. Exact Icart cube-root algebraic identity `y^2 = x^3 + A x + B` and quartic preimage equivalence,
  4. Cauchy–Davenport / pigeonhole two-map full-group sum coverage (`|A| + |B| > N => A + B = Z/NZ`),
  5. Prime-order subgroup non-closure, pullback degree inflation `deg(S_3 o f) > deg(S_3)`, and filtered-rho rejection overhead `1 / rho > 1` [pcc:unverified].

## 6. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any off-curve point (`> 0`), any preimage round-trip failure (`< 100%`), any exhaustive preimage cross-check mismatch, any single-map `chi^2` positive control failing `> 50 sigma`, any two-map sum coverage `< 100.0%`, any failed `[k_rec]G == Q` verification in Panel 3, or any pullback polynomial non-vanishing on a true relation invalidates the study.
- Every empirical metric carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
