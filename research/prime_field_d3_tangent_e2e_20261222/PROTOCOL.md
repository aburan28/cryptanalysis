# PROTOCOL: D3-TANGENT-COVER-E2E-20261222

**Experiment ID:** `D3-TANGENT-COVER-E2E-20261222`
**Follow-up to:** PR `#3347` (`CYCLIC-COVER-GENUS-SWEEP-20261222`, Branch 2 relation-scan caveat)
**Date:** 2026-12-22
**Branch:** `research/prime-d3-tangent-cover-e2e-20261222`
**Directory:** `research/prime_field_d3_tangent_e2e_20261222/`

## 1. Scientific Question

PR `#3347` found that `d = 3, g_min = 3` cyclic tangent covers `C : z^3 = ell_tan(x, y)` achieve `E_IC = 4/3 < 3/2` on `37.70%` of `n = 3` curves (`9/9` explicit covers verified `P_E(T) | P_C(T)`) and that a *relation-scan lower bound* looked cheaper than `cyclefree_pollard_rho` at `q in {13, 19, 61, 103}` (`q = 103: 1,355 vs 2,214 FPM`) `[pcc:unverified]`. However, PR `#3347` explicitly omitted:
1. tangent-line construction and `F_q`-rational factor-base construction on `C`,
2. divisor pullback / reduction, cubic residuosity, cube-root extraction, and smoothness factoring of `[a_j] G + [b_j] Q`,
3. streaming `2`-core peeling + homogeneous `col_G`-pivot linear algebra over `F_r`, and
4. cold, blind `[x_secret] G = Q` recovery and verification.

This experiment implements the **complete, honest, cold, blind end-to-end `d = 3, g = 3` tangent cover DLP solver** over `F_q` for `q in {13, 19, 31, 61, 103, 199}` (all satisfying `3 | q - 1`), charges **every** `F_q` and `F_r` operation in unified `FPM`, compares directly against both `cyclefree_pollard_rho` and `best_of_2_shared_pm` (`W = 16`), and explicitly tests the **base-field obstruction** when `E` is defined over `F_{q^3}` (`n = 3`) rather than `F_q`.

## 2. Test Matrix

- **Prime-field curves:** `q in {13, 19, 31, 61, 103, 199}` (`3 | q - 1`). For each `q`, select the first non-supersingular Weierstrass curve `y^2 = x^3 + a x + b` (`a >= 1, b >= 1`) with large prime-order subgroup `r = sub_order` (largest prime factor of `#E(F_q)`), generator `G` of order `r` with `3G != O` and `2G != O`, and deterministic blind target `Q = [x_secret] G` (`x_secret` withheld from all solvers).
- **Trials per prime:** `3` independent deterministic blind instances per `q` (total `18` blind DLP instances across `6` primes).
- **Extension-field base-field check (`n = 3`):** For `q in {7, 13, 19}`, construct ordinary curves `E / F_{q^3}` with `j(E) not in F_q` and a rational point `T in E(F_{q^3})`, form `ell_tan(x, y) = y - lam x - c_0`, and verify whether `lam, c_0 in F_q` (allowing a curve over `F_q`) or `lam, c_0 in F_{q^3} \ F_q` (base-field obstruction).

## 3. Charged Operations (Unified `FPM`)

Every algorithm is instrumented with exact operation counting in `F_q` multiplications/squarings (`1 FPM = 1 F_q mul or sqr`, `1 F_q inv = charged via extended/Fermat cost` — specifically we use the exact same `FpmField` convention as PR `#3347` where `mul` = 1, `sqr` = 1, `inv` = 12 or `bitlen` — we record both `muls_only` and `total_fpm` with `inv = ceil(log2(q))` FPM, `F_r` ops charged identically as `F_q` ops since `r ~ q`):
- **Phase 1 (Setup & Factor Base):** constructing `ell_tan(x, y)` at `T = G`, checking `3 | q - 1`, enumerating/lifting factor-base points `P_i = (x_i, y_i, z_i) in C(F_q)` with cubic-residue check and cube-root extraction (`z_i^3 = ell_tan(x_i, y_i)`).
- **Phase 2 (Relation Pullback / Smoothness Factoring):** generating blind combinations `R_j = [a_j] G + [b_j] Q`, testing direct lift to `C(F_q)` and degree-3 line intersection `R_j + S_1 + S_2 = O_E` (quadratic polynomial discriminant, Legendre symbol, Tonelli–Shanks square root, cubic-residue checks, and cube-root extractions for `-S_1, -S_2`).
- **Phase 3 (Linear Algebra mod `r`):** streaming `2`-core peeling + homogeneous `col_G`-pivot Gaussian elimination over `F_r` (charging every `F_r` mul and inv).
- **Phase 4 (Recovery Verification):** computing `x_hat = (-alpha * beta^{-1}) mod r` and verifying `[x_hat] G == Q` on `E(F_q)`.

Baselines (same curves, same blind `Q`, same `FpmField` meter):
1. `cyclefree_pollard_rho`: Brent cycle detection, 16-branch table (identical algorithm to PR `#3347`).
2. `best_of_2_shared_pm`: best-of-2 shared-walk `±`-symmetry Pollard rho with `W = 16` distinguishing/branch table width.

## 4. Pre-registered Falsifier

> **Falsifier:** The **complete cold end-to-end `d = 3, g = 3` tangent cover DLP solver** (including tangent-line & factor-base construction, divisor pullback/reduction, smoothness factoring, `2`-core `col_G`-pivot LA, and `100%` blind scalar recovery!) beats `cyclefree_pollard_rho` in total charged `F_q` `FPM` across `>= 2` primes `q >= 61`.

## 5. Formal Verification Requirements

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/`, passing `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proof in `lean/D3TangentPullback.lean`, `0 sorry`, standard axioms only (`propext`, `Quot.sound`, `Classical.choice`), proving the `d = 3` cyclic pullback norm/pushforward homomorphism `pi_* (sum [P_k]) = sum [pi(P_k)]` preserves the discrete-log linear relation mod `r`.
- Otto lab ledger in `otto_lab/` passing `otto audit --reverify` exit `0` and `lint-prose` exit `0`.
- `benchrec.py` record closed `measured` with `commit_dirty: false`.
- All empirical numbers and claims tagged `[pcc:unverified]`. Zero `PCC-*` IDs minted.
