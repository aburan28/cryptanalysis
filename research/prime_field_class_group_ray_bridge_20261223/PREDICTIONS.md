# Pre-Registered Predictions: CLASS-GROUP-RAY-FIBER-BRIDGE-20261223

Frozen prior to implementation and measurement.

1. **P1 (Structural Controls & Planted Cofactor-`2` CHM Character — `100%` Pass):**
   - **Planted cofactor-`2` control:** On `<G_{2r}> = E_0(F_p)[2r]` across `|D_0| in {23, 31}` and `12..20` bits (`10,240` pooled trials), the horizontal `2`-isogeny Vélu denominator Legendre character `(D_{i*}(Q) / p)` will act as an exact group homomorphism `<G_{2r}> -> {+-1}`, recovering `d mod 2` on `100.0%` of trials (`1.0000` bit MI).
   - **`Z / p^2 Z` `E_1` subgroup collapse & Greenberg `1`-jet invariance:** On `6/6` `12`-bit canonical lifts `E_0^can(Z / p^2 Z)`, all `p - 1` torsor shifts `P_tilde_k = P_tilde_0 + k * T` with `psi(P_tilde_k) != 0 mod p` will generate the exact same prime-order formal subgroup `E_1(Z / p^2 Z)`, collapsing `j(E_0^can / <[r] P_tilde_k>) mod p^2` to `1` constant `j`-invariant (`j_0^can mod p^2`), while `xi_can(P)` will be `100%` invariant across all `p` shifts `k`.
   - **Loop endomorphism linearity & self-pairing:** Across `15/15` cells, the composed `h = 3` horizontal crater walk `phi_a in End(E_0)` will act on `<G>` as pure scalar multiplication `[lambda_a]` with `lambda_a^2 - tr(phi_a) * lambda_a + ell^3 == 0 (mod r)`, and reduced Tate self-pairing on the `k = 1` auxiliary control will satisfy `e_r(Q, phi_a(Q)) == e_r(Q, Q)^{lambda_a}` identically.

2. **P2 (Arm A — Zero Leakage from `Z / p^2 Z` Partial-Vélu / Greenberg `1`-Jet & `Cl(ell^2 O) / Cl(O)` Volcano-Floor Selectors, `sigma_MI <= 3.5`):**
   - In Arm A1 (`12` bits), `w_1(Q_tilde_0 + k * T) mod p^2` shifts affine-linearly in `k` (`+ k * p * C(Q)`), inheriting `E_1(Z / p^2 Z)` torsor uniformity, while the torsor-invariant `xi_can([d]G)` is a high-degree Greenberg `1`-jet rational function of `[d]G`; both `velu_w1_hensel` and `greenberg_can_jet1` will remain within `<= 3.5` sigma of the permutation null (`delta_mi_bits ~ 0`).
   - In Arm A2 (`12..20` bits), because fixed descending `ell`-isogenies act bijectively on `<G>` when `gcd(r, ell) = 1` and non-homomorphic coordinate/twist mappings into `Cl(ell^2 O)` floor curves behave as pseudorandom coordinate hashes, both `twist_torsion_ray_fiber` and `velu_branch_selector` will stay within `<= 3.5` sigma without replication across `15/15` cells.

3. **P3 (Arm B(i) — Prime-Order CHM Collapse vs Non-Homomorphic Vélu Half-Denominator Pseudorandomness):**
   - On prime-order `<G>` (`gcd(r, 2 * ell) = 1`), the full Vélu denominator character vector `chi_CHM(Q)` will collapse identically to `(+1, +1, +1)` on `100.0%` (`15,360 / 15,360`) of trials (`0.0000` bits MI, `sigma_MI = 0.0000`), because `Hom(Z / r Z, {+-1}) = 1` for odd `r` (`ell = 2`) and `D_i(Q_i) = d_i(Q_i)^2` is an exact square (`ell = 3`).
   - Along odd-`ell` horizontal `3`- and `5`-isogeny crater cycles, the half-denominator kernel-root sign vector `chi_ker(Q) in {+-1}^3` will be genuinely non-homomorphic (`~50% / 50%` `+-1` marginals) yet Weil-equidistributed across `d`, keeping pooled `sigma_MI <= 3.5` without stream replication on `15/15` cells.

4. **P4 (Arm B(ii) — Crater-Bridged Multi-Curve Walk vs Single-Curve `cyclefree_pollard_rho`):**
   - Both `crater_bridged_rho` and `cyclefree_pollard_rho` will verify `100.0%` (`384/384` each) blind `[d]G == Q` recoveries across `14..20` bits, with log-log `ops30` scaling slopes near `0.50` vs `log2 r` (confirming the counted-moves `Omega(sqrt(r))` bound).
   - Because `mathfrak{a}^3 = (alpha)` has norm `N(alpha) = ell^3 != 1` (`lambda_a` is not a unit root of order `3` mod `r`) and horizontal Vélu steps add `F_p` field-op overhead without shrinking the `r`-element collision space, `crater_bridged_rho / cyclefree_pollard_rho` ratios will exceed `1.0` in `ops30` (and fail to beat `rho` in both `ops30` and wall time) at `18–20` bits on all three discriminants `|D_0| in {23, 31, 59}`.

5. **P5 (Falsifier Verdict):**
   - Neither `F1` nor `F2` will fire (`falsifier_fired = false`, verdict `OBSTRUCTION_CONFIRMED`).
