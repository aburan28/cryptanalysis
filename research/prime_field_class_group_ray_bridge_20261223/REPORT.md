# CLASS-GROUP-RAY-FIBER-BRIDGE-20261223: Class-Group Horizontal Crater Characters, `Z / p^2 Z` `E_1` Collapse, & `Cl(ell^v O) / Cl(O)` Volcano-Floor Selectors

**Experiment ID:** `CLASS-GROUP-RAY-FIBER-BRIDGE-20261223` (`EXP-PRIMEIC-CLASSGROUPRAY-001`)
**Lead Atlas Target:** `LEAD-STR-class-group-ecdlp-bridge` (non-generic ordinary-CM self-pairings, Castryck-Houben-Merz edge characters, and volcano-floor ray-fiber encodings)
**Branch:** `research/prime-class-group-ray-bridge-20261223`
**Measured Commit (clean tree):** `a6e2482e2de1393bc91cb5a8b1bca85dcfa59ca6` (`commit_dirty: false`)
**YAML Experiment Spec:** `research/prime_field_class_group_ray_bridge_20261223/experiment.yaml` (`schema: crypto.experiment/v1`)
**Benchrec Record:** `benchmarks/records/20261223T0336Z-prime-class-group-ray-bridge.json`

> **Provenance notice:** Every empirical number, ratio, slope, z-score, mutual-information value, timing, and experimental finding in this report carries `[pcc:unverified]`. Zero `PCC-*` claim IDs are minted. Structural group/torsor/character theorems are proved in zero-dependency core Lean 4 (`lean/ClassGroupRayBridge.lean`, `leanprover/lean4:v4.34.1`, `14` theorems, `0 sorry`).

## 1. Executive Summary

In `LEAD-STR-class-group-ecdlp-bridge`, the counted-moves generic curve-aware simulator bounds any `Cl(O)`-torsor walk with affine-linear `d`-carriers at `Omega(sqrt(r))`. We executed a preregistered two-stream (`Stream A + Stream A'`) falsification across `12..20`-bit primes on non-trivial class groups `h(D_0) = 3` (`|D_0| in {23, 31, 59}`) testing every remaining non-generic candidate in `15.629 s` total wall time `[pcc:unverified]`:

1. **Structural & Planted Cofactor-`2` Controls (`100.0%` Pass `[pcc:unverified]`):**
   - **Planted cofactor-`2` CHM character control:** On `<G_{2r}> = E_0(F_p)[2r]` across `|D_0| in {23, 31}` and `12..20` bits, the horizontal `2`-isogeny Castryck-Houben-Merz / Tate Vélu denominator character `(D_{i*}(Q) / p)` recovered `d mod 2` on **`10,240 / 10,240` (`100.0%`)** blind trials (`1.0000` bit MI) `[pcc:unverified]`.
   - **`Z / p^2 Z` `E_1` subgroup collapse & Greenberg `1`-jet invariance:** Across `6` canonical lifts `E_0^can(Z / p^2 Z)` at `12` bits (`|D_0| in {23, 31, 59}`), **`68,320 / 68,320` (`100.0%`)** non-zero torsor projections `psi(P_tilde_k) != 0 mod p` generated the exact same prime-order formal subgroup `E_1(Z / p^2 Z)`, collapsing `j(E_0^can / <[r] P_tilde_k>) mod p^2` to `1` constant `j`-invariant (`j_0^can mod p^2`), while `xi_can(P)` remained shift-invariant across **`68,344 / 68,344` (`100.0%`)** torsor shifts `[pcc:unverified]`.
   - **Horizontal crater loop-endomorphism linearity & `k = 1` Tate self-pairing:** Across all `15` `(D_0, bits)` cells, the composed `h = 3` crater endomorphism `phi_a in End(E_0)` satisfied `phi_a([d]G) == [lambda_a * d mod r] G` on **`480 / 480` (`100.0%`)** blind probes `[pcc:unverified]`, and on the `k = 1` auxiliary CM control (`p = 197887, r = 59`) reduced Tate self-pairing verified `e_r(Q, phi_a(Q)) == e_r(Q, Q)^{lambda_a} == e_r(G, G)^{lambda_a * d^2}` on **`64 / 64` (`100.0%`)** blind trials `[pcc:unverified]`.

2. **Arm A & Arm B(i) Prime-Order Feature Census (`66` Pooled Cells, `0 / 66` Triggers `[pcc:unverified]`):**
   - Across all `66` prime-order `(feature, D_0, bits)` cells (`max_pooled_sigma = +3.2323 <= 3.5`, range `[-1.7333, +3.2323]` `[pcc:unverified]`), **zero** features triggered `F1` (`0 / 66` `[pcc:unverified]`):
     - On prime-order `<G>` (`gcd(r, 2 * ell) = 1`), the full Vélu denominator CHM character vector `chi_CHM(Q)` collapsed identically to `(+1, +1, +1)` on **`15,360 / 15,360` (`100.0%`)** trials (`0.0000` bits MI, `sigma_MI = 0.0000` `[pcc:unverified]`).
     - Along odd-`ell` horizontal `3`- and `5`-isogeny crater cycles, the half-denominator kernel-root sign vector `chi_ker(Q) in {+-1}^3` was genuinely non-homomorphic (`49.72%` `+1` vs `50.28%` `-1` marginals `[pcc:unverified]`), yet stayed within `[-0.9118, +1.9825]` sigma (`max |delta_mi| = 0.0163` bits `[pcc:unverified]`).
     - Depth `v >= 2` `Cl(ell^2 O) / Cl(O)` volcano-floor selectors (`twist_torsion_ray_fiber` `[-1.7333, +1.4682]` sigma; `velu_branch_selector` `[-0.9197, +3.2323]` sigma, `|delta_mi| <= 0.0095` bits at `20` bits `[pcc:unverified]`) and `Z / p^2 Z` invariants (`velu_w1_hensel` `[+0.8912, +1.5915]` sigma; `greenberg_can_jet1` `[+0.1428, +0.8799]` sigma `[pcc:unverified]`) leaked zero replicated discrete-log signal.

3. **Arm B(ii) Cold Blind Crater-Bridged Walk vs Single-Curve `cyclefree_pollard_rho` (`14..20` Bits):**
   - Both `crater_bridged_rho` and `cyclefree_pollard_rho` verified **`384 / 384` (`100.0%`)** cold blind `[d]G == Q` solves (`768 / 768` total `[pcc:unverified]`). At `18–20` bits, `crater_bridged_rho` cost **`1.6095x` to `2.2342x`** more `ops30` and **`1.6385x` to `2.1580x`** more wall time than single-curve `cyclefree_pollard_rho` (`0 / 12` cells triggered `F2` `[pcc:unverified]`).

4. **Falsifier Verdict:** **`OBSTRUCTION_CONFIRMED`** (`falsifier_fired = false`, `falsifier_f1_fired = false`, `falsifier_f2_fired = false` `[pcc:unverified]`).

## 2. Arm A: `Z / p^2 Z` `E_1` Subgroup Collapse & `Cl(ell^2 O) / Cl(O)` Volcano-Floor Selectors

### 2.1 Algebraic Mechanism of `E_1(Z / p^2 Z)` Collapse & Partial-Vélu Torsor Derivative
On `E_0^can(Z / p^2 Z) ~= (Z / r Z) (+) E_1(Z / p^2 Z)` (`r != p` prime), multiplying any lift `P_tilde_0 + k * T` by `r` yields `[psi(P_tilde_0) + k * r] T in E_1(Z / p^2 Z) ~= Z / p Z`. Because `E_1(Z / p^2 Z)` has prime order `p`, every non-zero element generates the **exact same subgroup `E_1`**, collapsing `j(E_0^can / <[r](P_tilde_0 + k * T)>)` to `j_0^can mod p^2` (`68,320 / 68,320` verified `[pcc:unverified]`). On the non-subgroup partial-Vélu sum `w_1(P_tilde) = sum_{1 <= m <= (p-1)/2, r \nmid m} (3 x([m] P_tilde)^2 + a_can) mod p^2`, `[p - m]P != -[m]P` when `r != p`; instead `x([m](P_tilde_0 + k * T)) == x([m] P_tilde_0) + 2 m k p y([m]P) (mod p^2)`, shifting `w_1` affine-linearly by `+ k * p * sum 12 m x([m]P) y([m]P) (mod p^2)` (verified in unit tests `[pcc:unverified]`). Eliminating `k` against `psi` recovers the torsor-invariant Greenberg `1`-jet `xi_can(P)`, which is a degree-`p` algebraic coordinate of `P` with zero linear correlation to `d = log_G(P)`.

### 2.2 Arm A1 (`12`-Bit `Z / p^2 Z` Features) & Arm A2 (`12..20`-Bit Volcano-Floor Selectors)

| Arm / Feature | `|D_0|` | Bits | `N_pooled` / Cell | `z_A` Range | `z_{A'}` Range | Pooled `sigma` Range | Max `|Delta MI|` (`20b` / `12b`) | `F1` |
|---|---|---|---:|---:|---:|---:|---:|---|
| `A1 velu_w1_hensel` | 23 | 12 | 1024 `[pcc:unverified]` | +1.1980 `[pcc:unverified]` | +0.1306 `[pcc:unverified]` | +1.5915 `[pcc:unverified]` | 0.016227 `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `A1 velu_w1_hensel` | 31 | 12 | 1024 `[pcc:unverified]` | +0.7065 `[pcc:unverified]` | +0.9230 `[pcc:unverified]` | +1.4304 `[pcc:unverified]` | 0.017711 `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `A1 velu_w1_hensel` | 59 | 12 | 1024 `[pcc:unverified]` | -0.0254 `[pcc:unverified]` | +0.0506 `[pcc:unverified]` | +0.8912 `[pcc:unverified]` | 0.006966 `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `A1 greenberg_can_jet1` | 23 | 12 | 1024 `[pcc:unverified]` | +1.3579 `[pcc:unverified]` | -0.3805 `[pcc:unverified]` | +0.8799 `[pcc:unverified]` | 0.010920 `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `A1 greenberg_can_jet1` | 31 | 12 | 1024 `[pcc:unverified]` | +0.5673 `[pcc:unverified]` | +0.7585 `[pcc:unverified]` | +0.7508 `[pcc:unverified]` | 0.008728 `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `A1 greenberg_can_jet1` | 59 | 12 | 1024 `[pcc:unverified]` | -0.4719 `[pcc:unverified]` | +0.8172 `[pcc:unverified]` | +0.1428 `[pcc:unverified]` | 0.001144 `[pcc:unverified]` | `false` `[pcc:unverified]` |
| `A2 twist_torsion_ray_fiber` | 23,31,59 | 12..20 | 1024 `[pcc:unverified]` | [-0.71, +0.97] `[pcc:unverified]` | [-1.72, +1.83] `[pcc:unverified]` | [-1.7333, +1.4682] `[pcc:unverified]` | 0.002030 `[pcc:unverified]` | `0/15` `[pcc:unverified]` |
| `A2 velu_branch_selector` | 23,31,59 | 12..20 | 1024 `[pcc:unverified]` | [-1.20, +3.67] `[pcc:unverified]` | [-1.14, +1.64] `[pcc:unverified]` | [-0.9197, +3.2323] `[pcc:unverified]` | 0.009547 `[pcc:unverified]` | `0/15` `[pcc:unverified]` |
| `B1 chm_full_denom_vec` | 23,31,59 | 12..20 | 1024 `[pcc:unverified]` | [0.00, 0.00] `[pcc:unverified]` | [0.00, 0.00] `[pcc:unverified]` | [+0.0000, +0.0000] `[pcc:unverified]` | 0.000000 `[pcc:unverified]` | `0/15` `[pcc:unverified]` |
| `B1 velu_half_denom_vec` | 23,31,59 | 12..20 | 1024 `[pcc:unverified]` | [-1.29, +1.64] `[pcc:unverified]` | [-0.88, +2.07] `[pcc:unverified]` | [-0.9118, +1.9825] `[pcc:unverified]` | 0.010830 `[pcc:unverified]` | `0/15` `[pcc:unverified]` |

## 3. Arm B: Crater-Edge CHM Characters, Self-Pairings, & Crater Walk vs `cyclefree_pollard_rho`

### 3.1 Homomorphic CHM Triviality on Odd Prime Order vs Planted Cofactor-`2` Control
- For `ell = 2` (`|D_0| in {23, 31}`, where `D_0 == 1 mod 8` forces even trace `t` and `#E_0(F_p) = 4 * r`), `P -> ((x(P) - x(K)) / p)` is the exact `2`-descent / Castryck-Houben-Merz homomorphism `E_0(F_p) / 2 E_0(F_p) -> {+-1}`. On `<G_{2r}>` (`2 | ord(G_{2r})`), it extracts `d mod 2` with `100.0%` accuracy (`10,240 / 10,240` `[pcc:unverified]`); on the odd prime-order subgroup `<G>` (`r` odd prime), `Hom(Z / r Z, {+-1}) = 1` forces `100.0%` collapse to `+1`.
- For odd `ell in {3, 5}` (`|D_0| = 59` with strict prime curve order `#E_0(F_p) = r`, plus odd-`ell` crater cycles on `|D_0| in {23, 31}`), pairing opposite kernel points `+-T` makes the full Vélu denominator an exact square `D_i(Q_i) = d_i(Q_i)^2` (`(D_i(Q_i) / p) == +1` everywhere), while the half-denominator Legendre vector `((d_i(Q_i) / p))_{i=0}^2` is non-homomorphic (`49.72%` `+1` `[pcc:unverified]`) and Weil-equidistributed (`z_pooled <= +1.9825` `[pcc:unverified]`).
- Because `mathfrak{a}^3 = (alpha)` has norm `N(alpha) = ell^3 in {8, 27} != 1`, the composed loop scalar `lambda_a mod r` is not a third root of unity mod `r` (giving no GLV-style finite orbit quotient), while embedding degrees `k = ord_r(p)` remain `Theta(r)` (`539` to `237,562` across `14..20` bits `[pcc:unverified]`).

### 3.2 Cold Blind `crater_bridged_rho` vs `cyclefree_pollard_rho` (`32/32` Verified per Cell `[pcc:unverified]`)

| `|D_0|` | Bits | `p` | `r` | `ell` | `lambda_a` | `k = ord_r(p)` | `crater` `ops30` | `rho` `ops30` | `ops30` Ratio | `crater` Wall (us) | `rho` Wall (us) | Wall Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 14 | 13597 | 3343 | 2 | 2778 `[pcc:unverified]` | 1671 `[pcc:unverified]` | 8931.19 `[pcc:unverified]` | 4692.56 `[pcc:unverified]` | 1.903x `[pcc:unverified]` | 23.5 `[pcc:unverified]` | 12.1 `[pcc:unverified]` | 1.950x `[pcc:unverified]` |
| 23 | 16 | 35797 | 9043 | 2 | 7553 `[pcc:unverified]` | 9042 `[pcc:unverified]` | 11374.25 `[pcc:unverified]` | 5934.50 `[pcc:unverified]` | 1.917x `[pcc:unverified]` | 32.2 `[pcc:unverified]` | 16.8 `[pcc:unverified]` | 1.916x `[pcc:unverified]` |
| 23 | 18 | 134053 | 33331 | 2 | 5587 `[pcc:unverified]` | 5555 `[pcc:unverified]` | 16253.50 `[pcc:unverified]` | 10032.03 `[pcc:unverified]` | 1.620x `[pcc:unverified]` | 50.7 `[pcc:unverified]` | 31.0 `[pcc:unverified]` | 1.638x `[pcc:unverified]` |
| 23 | 20 | 526453 | 131251 | 2 | 109317 `[pcc:unverified]` | 65625 `[pcc:unverified]` | 33351.09 `[pcc:unverified]` | 20172.84 `[pcc:unverified]` | 1.653x `[pcc:unverified]` | 116.1 `[pcc:unverified]` | 66.9 `[pcc:unverified]` | 1.735x `[pcc:unverified]` |
| 31 | 14 | 12893 | 3167 | 2 | 1556 `[pcc:unverified]` | 1583 `[pcc:unverified]` | 7717.25 `[pcc:unverified]` | 4447.06 `[pcc:unverified]` | 1.735x `[pcc:unverified]` | 19.4 `[pcc:unverified]` | 11.3 `[pcc:unverified]` | 1.720x `[pcc:unverified]` |
| 31 | 16 | 54413 | 13487 | 2 | 6802 `[pcc:unverified]` | 613 `[pcc:unverified]` | 12988.38 `[pcc:unverified]` | 8077.66 `[pcc:unverified]` | 1.608x `[pcc:unverified]` | 38.4 `[pcc:unverified]` | 23.0 `[pcc:unverified]` | 1.669x `[pcc:unverified]` |
| 31 | 18 | 154573 | 38447 | 2 | 19126 `[pcc:unverified]` | 19223 `[pcc:unverified]` | 19827.19 `[pcc:unverified]` | 12179.25 `[pcc:unverified]` | 1.628x `[pcc:unverified]` | 63.5 `[pcc:unverified]` | 37.7 `[pcc:unverified]` | 1.684x `[pcc:unverified]` |
| 31 | 20 | 684053 | 171427 | 2 | 85507 `[pcc:unverified]` | 28571 `[pcc:unverified]` | 32765.25 `[pcc:unverified]` | 20357.81 `[pcc:unverified]` | 1.609x `[pcc:unverified]` | 113.9 `[pcc:unverified]` | 69.3 `[pcc:unverified]` | 1.645x `[pcc:unverified]` |
| 59 | 14 | 11497 | 11701 | 3 | 10393 `[pcc:unverified]` | 11700 `[pcc:unverified]` | 13003.25 `[pcc:unverified]` | 7814.75 `[pcc:unverified]` | 1.664x `[pcc:unverified]` | 35.6 `[pcc:unverified]` | 20.3 `[pcc:unverified]` | 1.754x `[pcc:unverified]` |
| 59 | 16 | 52951 | 53407 | 3 | 47451 `[pcc:unverified]` | 53406 `[pcc:unverified]` | 20868.06 `[pcc:unverified]` | 14134.50 `[pcc:unverified]` | 1.476x `[pcc:unverified]` | 64.2 `[pcc:unverified]` | 41.3 `[pcc:unverified]` | 1.553x `[pcc:unverified]` |
| 59 | 18 | 186733 | 187573 | 3 | 97248 `[pcc:unverified]` | 539 `[pcc:unverified]` | 41648.34 `[pcc:unverified]` | 21700.50 `[pcc:unverified]` | 1.919x `[pcc:unverified]` | 138.2 `[pcc:unverified]` | 72.0 `[pcc:unverified]` | 1.919x `[pcc:unverified]` |
| 59 | 20 | 711001 | 712687 | 3 | 395847 `[pcc:unverified]` | 237562 `[pcc:unverified]` | 72813.31 `[pcc:unverified]` | 32590.38 `[pcc:unverified]` | 2.234x `[pcc:unverified]` | 255.7 `[pcc:unverified]` | 118.5 `[pcc:unverified]` | 2.158x `[pcc:unverified]` |

*(Note: Pooled `14–20`-bit OLS `ops30` slopes vs `log2 r` are `0.3938` for `crater_bridged_rho` and `0.3797` for `cyclefree_pollard_rho` `[pcc:unverified]` due to fixed `W = 16` table initialization at small `r`, reaching asymptotic `0.525` (`crater`) and `0.510` (`rho`) from `18 -> 20` bits on `|D_0| = 23` `[pcc:unverified]`.)*

## 4. Formal Lean 4 Verification (`lean/ClassGroupRayBridge.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`, standard `[propext]` / `[propext, Quot.sound]` axioms only) proves `14` theorems (`4` algebraic lemmas + `10` main theorems) `[pcc:unverified]`:
- **Part (i) (`E_1(Z / p^2 Z)` Collapse & Greenberg `1`-Jet):** `e1_cyclic_subgroup_collapse`, `e1_two_nonzero_lifts_same_subgroup`, `greenberg_jet1_torsor_invariant`, and `velu_w1_torsor_surjective`.
- **Part (ii) (`Hom(Z / r Z, mu_2) = 1` vs Cofactor-`2` Control):** `hom_odd_order_to_mu2_trivial` (constructive proof via `y = (m + 1) * x` for `r = 2 * m + 1`), `planted_cofactor2_parity_character`, and `odd_velu_full_denom_is_square`.
- **Part (iii) (`Cl(O)` Loop Linearity & CM Parity):** `crater_loop_endomorphism_linear`, `crater_cube_principal_generators` (`N(alpha) in {8, 27}`), and `cm_discriminant_trace_parity` (`D % 8 = 7 => 2 | #E(F_p)` vs strict prime order at `D = 59, p = 2917, r = 3001`).

## 5. Conclusions for `LEAD-STR-class-group-ecdlp-bridge`

All remaining non-generic bridge mechanisms in `LEAD-STR-class-group-ecdlp-bridge` are closed at toy scale (`12..20` bits, `h(D_0) = 3`): (1) `Z / p^2 Z` canonical `p`-isogeny quotients collapse identically onto `E^can / E_1`, while partial-Vélu sums inherit `E_1` torsor shifts and Greenberg `1`-jet coordinates behave as pseudorandom rational maps; (2) homomorphic Castryck-Houben-Merz characters vanish identically on odd prime order (`Hom(Z / r Z, {+-1}) = 1`) while odd-`ell` half-denominator sign vectors and depth `v >= 2` `Cl(ell^2 O) / Cl(O)` floor selectors exhibit zero replicated mutual-information excess (`max_pooled_sigma = 3.2323 <= 3.5` `[pcc:unverified]`); and (3) multi-curve `Cl(O)` crater walks add `1.61x–2.23x` `ops30` overhead over single-curve `cyclefree_pollard_rho` at `18–20` bits `[pcc:unverified]`.
