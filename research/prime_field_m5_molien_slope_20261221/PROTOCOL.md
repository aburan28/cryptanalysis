# Protocol: Symmetry and Monodromy-Reduced Semaev F4 Slope Spectroscopy (`M5-MOLIEN-SLOPE-20261221`)

- **Study ID:** `M5-MOLIEN-SLOPE-20261221`
- **Branch:** `research/prime-m5-molien-slope-20261221`
- **Origin:** Wave 7D — Mythos 5.1 Lead 5 (`M5-MOLIEN-SLOPE`, adjacent to `PRIME-FIELD-PRESENTATION-WALL-20261214` and `prime_field_qrs_tower_split_20261213`).
- **Standing:** Public synthetic toy prime-field curves only (`p in {769, 12289, 40897}`). Every empirical count, column measurement, and fitted growth slope carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP evaluator is claimed).

## 1. Research question

Prior studies in this repository (`research/prime_field_presentation_wall_20261214/` and `research/prime_field_qrs_tower_split_20261213/`) measured how factor-base presentations (`dense` vs `qrs` squaring chain vs Riemann–Roch norm quotients) affect the F4 solving degree `D` and Macaulay matrix column count on generic non-special prime-field curves `[pcc:unverified]`.

Mythos 5.1 Lead 5 (`M5-MOLIEN-SLOPE`) asks a distinct structural question across special-`j` and 2-torsion monodromy strata over prime fields `F_p` chosen with `p = 1 mod 48` (specifically `p in {769, 12289, 40897}`, each satisfying `192 | (p - 1)` so `mu_{16}`, `beta` of exact order `3`, and `iota` of exact order `4` coexist in every `F_p^*`):

When the factor base `V subset x(E(F_p))` of size `|V| in {6, 12, 18, 24}` is strictly invariant under the curve's rational abscissa automorphism/monodromy group `Gamma`, and Semaev's `m`-summand decomposition system (`m in {2, 3}`) is passed through the `S_m` Molien invariant ring `F_p[e_1, ..., e_m]`, does special-`j` or `full_e2` monodromy **only shift the log-column intercept** while leaving the F4 solving-degree slope and log-column growth slope in `|V|` within `+-15%` (`~ +-10%` expected) of `generic`, or does any special-`j` / `full_e2` stratum exhibit a **`> 15%` growth-slope drop** (a genuine algebraic weak class for prime-field index calculus)?

## 2. The four curve strata and `Gamma`-invariant factor bases

For each prime `p in {769, 12289, 40897}` and each A/A replicate `rep in {0, 1}`, deterministic seeded streams in `SEEDS.json` construct one nonsingular short-Weierstrass curve `E: y^2 = x^3 + A x + B` per stratum (`4 A^3 + 27 B^2 != 0 mod p`):

1. **`generic` (`|Gamma| = 1`, `|E[2](F_p)| = 1`):**
   `y^2 = x^3 + 3 x + b` with `b in F_p^*`, `j not in {0, 1728}`, and `x^3 + 3 x + b` irreducible over `F_p` (no `F_p`-rational 2-torsion). `V` consists of `|V|` distinct non-zero on-curve abscissae `x in x(E(F_p))`.
2. **`j0` (`|Gamma| = 3`, CM order-3 abscissa symmetry):**
   `y^2 = x^3 + b` with `b in F_p^*` a cubic non-residue (`b^((p-1)/3) != 1 mod p`, so `|E[2](F_p)| = 1`). With `beta in F_p^*` of exact order `3`, `Gamma = <x -> beta x>` partitions `x(E(F_p)) \ {0}` into size-3 on-curve orbits `{v, beta v, beta^2 v}`. Every `Gamma`-invariant base `V` of size `|V| in {6, 12, 18, 24}` is a union of `|V|/3` disjoint size-3 orbits, so `f_V(X) = prod_{v in V} (X - v) = g_V(X^3)` has two-thirds of its coefficients identically zero.
3. **`j1728` (`|Gamma| = 2`, CM order-2 abscissa symmetry):**
   `y^2 = x^3 + a x` with `a in F_p^*` a quadratic non-residue (`|E[2](F_p)| = 2`). Because `p = 1 mod 4`, `-1 = iota^2` is a square in `F_p`, so `(x, y) -> (-x, iota y)` preserves `E(F_p)` and `Gamma = <x -> -x>` partitions `x(E(F_p)) \ {0}` into size-2 on-curve orbits `{v, -v}`. Every `Gamma`-invariant base `V` of size `|V| in {6, 12, 18, 24}` is a union of `|V|/2` disjoint size-2 orbits, so `f_V(X) = h_V(X^2)` is purely even.
4. **`full_e2` (`|Gamma| = 4`, Klein-4 rational 2-torsion Mobius monodromy):**
   `y^2 = (x - r_1)(x - r_2)(x - r_3) = x^3 + A x + B` with distinct `r_1, r_2, r_3 in F_p`, `r_1 + r_2 + r_3 = 0`, `j not in {0, 1728}`, and rational 4-torsion abscissa pair `O_2 = {r_1 + s, r_1 - s} subset x(E(F_p))` where `s^2 = (r_1 - r_2)(r_1 - r_3) = d_1`. Translation by `T_i = (r_i, 0) in E[2](F_p)` acts on `x` via the rational Mobius involutions `tau_i(x) = r_i + d_i / (x - r_i)` (`i = 1, 2, 3`), fixing `O_2` as a size-2 `E[2]`-orbit (`tau_1` fixes `r_1 +- s`, `tau_2` and `tau_3` swap them) and partitioning general on-curve abscissae into size-4 Klein-4 orbits `{v, tau_1(v), tau_2(v), tau_3(v)}`. Thus `V` is strictly `E[2]`-invariant at every matched size `|V| in {6, 12, 18, 24}` (`1` size-4 orbit `+ O_2` at `6`; `3` size-4 orbits at `12`; `4` size-4 orbits `+ O_2` at `18`; `6` size-4 orbits at `24`).

## 3. Presentations and solver telemetry

Fix `V subset x(E(F_p))` of size `N = |V| in {6, 12, 18, 24}` with monic squarefree vanishing polynomial `f_V(X) = prod_{v in V} (X - v) in F_p[X]`, arity `m in {2, 3}`, and target abscissa `x_R in F_p \ V`. We compare two exact presentations of distinct-abscissa Semaev decomposition (`{x_1, ..., x_m} subset V` pairwise distinct, `S_{m+1}(x_1, ..., x_m, x_R) = 0`):

1. **`point_level` (unquotiented `S_m`-symmetric point presentation):**
   Variables `(x_1, ..., x_m, u)`. Equations:
   - `f_V(x_i) = 0` for `i = 1, ..., m`,
   - Rabinowitsch Vandermonde distinctness `u * prod_{1 <= i < j <= m} (x_i - x_j) - 1 = 0`,
   - `S_3(x_1, x_2, x_R) = 0` (at `m = 2`, total degree `4`) or `S_4(x_1, x_2, x_3, x_R) = Res_w(S_3(x_1, x_2, w), S_3(x_3, x_R, w)) = 0` (at `m = 3`, total degree `12`).
2. **`molien_sym` (`S_m`-symmetric Molien elementary-symmetric quotient):**
   Variables `(e_1, ..., e_m)` representing the elementary symmetric polynomials of `(x_1, ..., x_m)` with `C_e(X) = X^m - e_1 X^(m-1) + ... + (-1)^m e_m`. Equations:
   - The `m` remainder coefficients `r_0(e), ..., r_{m-1}(e)` of `f_V(X) mod C_e(X) = 0` (which vanishes over `bar(F_p)` iff `C_e(X) | f_V(X)`, i.e., iff the `m` roots of `C_e` are pairwise distinct elements of `V`),
   - The `S_m`-invariant summation polynomial `tilde(S)_3(e_1, e_2; x_R) = 0` (total degree `2` at `m = 2`) or `tilde(S)_4(e_1, e_2, e_3; x_R) = 0` (total degree `4`, `35` terms over `Z[x_R, A, B]` at `m = 3`).

Every system is evaluated with `/home/adamburan/.local/bin/msolve -v 2 -t 1` (`msolve 0.11.0`, degrevlex first Gröbner basis, single thread) `[pcc:unverified]`. From the first Gröbner-basis F4 table we record:
- `sat` (`true` if output is not `[-1]:`, `false` if `[-1]:`),
- `solving_degree` (`D`, maximum `deg` across F4 rounds of the first Gröbner basis),
- `first_gb_max_cols` (maximum matrix column count across the F4 rounds of the first Gröbner basis),
- `first_gb_max_rows`, `rounds_count`, and `wall_ms`.

For each `(p, rep, stratum, m, presentation)`, we fit OLS slopes over `N in {6, 12, 18, 24}`:
- **Log-column growth slope:** `beta_col = d ln(first_gb_max_cols) / d N` (OLS of `ln(cols)` against `N`),
- **Solving-degree growth slope:** `beta_deg = d D / d N` (OLS of `D` against `N`).

## 4. Targets, replicates, and controls

- **Exhaustive ground-truth oracle:** Independent Rust enumeration over all `binom(|V|, m)` distinct `m`-subsets `{v_1, ..., v_m} subset V`, checking both `S_{m+1}(v_1, ..., v_m, x_R) == 0 mod p` and signed elliptic-curve point addition `+-P_1 +- ... +- P_m + R == O` whenever `x_R in x(E(F_p))`.
- **Target panel per `(p, rep, stratum, m, |V|)`:**
  - `1` planted `SAT` target: `R = -(P_1 + ... + P_m)` for distinct seeded points `P_i` over `V` chosen so `x_R not in V`.
  - `1` certified `UNSAT` target: deterministic seeded scan over `R in E(F_p) \ {O}` (`x_R not in V`) checked non-decomposable by the exhaustive oracle; if `E(F_p) \ V` is `100%` SAT-saturated (which occurs at `p = 769, m = 3, |V| >= 12`), the seeded fallback selects a quadratic-twist abscissa `x_R in F_p \ x(E(F_p))` (guaranteed UNSAT over `V subset x(E(F_p))` by subgroup closure of `E(F_p)` and checked by the exhaustive `S_{m+1}` oracle) and flags `unsat_twist_fallback = true` `[pcc:unverified]`.
- **Full panel size:** `3` primes `x 2` replicates `x 4` strata `x 2` arities `x 4` sizes `x 2` targets `x 2` presentations `= 768` msolve runs (`384` paired `point_level` vs `molien_sym` cells).
- **Controls:**
  - **Symmetry-invariance control:** Verify `Gamma(V) == V` for every constructed base (`beta V == V` on `j0`, `-V == V` on `j1728`, `tau_i(V) == V` for `i = 1, 2, 3` on `full_e2`) and `f_V` coefficient sparsity on `j0` and `j1728` (`0` violations allowed).
  - **Negative control (shuffled non-invariant base on `j0`):** On `p = 12289`, break `Gamma`-invariance on `j0` by replacing `V` with `|V|` arbitrary non-orbit-closed on-curve abscissae and compare its `molien_sym` slope against `generic` (must agree within `5%`).
  - **A/A control:** Compare `rep = 0` vs `rep = 1` fitted slopes per `(p, stratum, m, presentation)`.
  - **Deterministic replay control:** Re-run a `32`-cell subset and verify `100%` exact equality of `input_sha256`, `sat`, `D`, and `first_gb_max_cols`.

## 5. Otto preregistration and Lean 4 formalization

- **Otto lab (`research/prime_field_m5_molien_slope_20261221/otto_lab`):** Record the research question, preregister and pin the hypothesis comparing `j0`, `j1728`, and `full_e2` `molien_sym` F4 column burdens and growth metrics against `generic` (with A/A negative control on `generic`), execute `otto run`, `otto judge`, and verify `otto audit` passes.
- **Core Lean 4 (`lean/MolienInvariance.lean`, `leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`, standard axioms only):**
  1. Establish the exact `S_2` elementary-symmetric representation of `S_3(x_1, x_2, x_R)` in `(s_1 = x_1 + x_2, s_2 = x_1 x_2)`:
     `S_3(x_1, x_2, x_R) = (s_1^2 - 4 s_2) x_R^2 - 2 (s_1 (s_2 + A) + 2 B) x_R + (s_2 - A)^2 - 4 B s_1`.
  2. Establish that on `j = 0` (`A = 0`), diagonal scaling `(x_1, x_2, x_R) -> (beta x_1, beta x_2, beta x_R)` with `beta^3 = 1` multiplies `S_3` by `beta^4 = beta` (hence preserves `S_3 == 0` whenever `beta` is a unit / `beta^3 = 1`).
  3. Establish that on `j = 1728` (`B = 0`), diagonal negation `(x_1, x_2, x_R) -> (-x_1, -x_2, -x_R)` leaves `S_3` strictly invariant (`S_3(-x_1, -x_2, -x_R) = S_3(x_1, x_2, x_R)`).
