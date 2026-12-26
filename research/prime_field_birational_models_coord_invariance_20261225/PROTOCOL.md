# Protocol: Wave 95C — Prime-Field `E(F_p)` Birational Models (Montgomery, Twisted Edwards, Hessian) & `PGL_2(F_p)` Coordinate-Invariance Wall (`PRIME-BIRATIONAL-MODELS-MONTGOMERY-EDWARDS-HESSIAN-INVARIANCE-20261225`)

- **Study ID:** `PRIME-BIRATIONAL-MODELS-MONTGOMERY-EDWARDS-HESSIAN-INVARIANCE-20261225`
- **Experiment ID:** `EXP-PMED-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_birational_models_coord_invariance_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

Alternative elliptic-curve models — **Montgomery** (`B v^2 = u^3 + A u^2 + u`, `Curve25519` family), **Twisted Edwards** (`a_E x^2 + y^2 = 1 + d_E x^2 y^2`, `Ed25519` family with complete unified addition), **Hessian** (`X^3 + Y^3 + Z^3 = 3 d_H X Y Z`), and **`PGL_2(F_p)` Möbius coordinate transforms** `z -> (alpha z + beta)/(gamma z + delta)` — dramatically alter curve equations and accelerate forward scalar multiplication. This study rigorously tests whether switching coordinate models or applying `PGL_2(F_p)` Möbius transforms can:
1. Even exist over `F_p` on prime-order curves `#E(F_p) = N` (`N > 5` prime);
2. Lower `F_p`-Berlekamp–Massey linear complexity of coordinate sequences on prime-order subgroups;
3. Increase `13`-smoothness density, `ROC AUC`, or bias-corrected mutual information `MI_bc` on prime-order subgroups; or
4. Alter the `Theta(sqrt(N))` ECDLP scaling exponent of matched `W = 16` negation Pollard rho across models [pcc:unverified].

## 2. Five-Panel Experimental Design

### Panel 1 — Exact 4-Model Birational Isomorphism Calibration Positive Control A (`24` Curves, `12b..18b`)
- **Montgomery / Twisted Edwards family (`12` curves, `3` each at `12b, 14b, 16b, 18b`):**
  Construct `a_E x_E^2 + y_E^2 = 1 + d_E x_E^2 y_E^2` over `b`-bit prime `p > 3` with `a_E` a square in `F_p` (`a_E = -1` for `p ≡ 1 (mod 4)`, `a_E = 1` for `p ≡ 3 (mod 4)`), `d_E` a non-square in `F_p` (guaranteeing a **100% complete unified Edwards addition law** with zero exceptional points), and exact group order `#E(F_p) = 4 * N` with `N` prime (`N > 5`). Derive exact birational Montgomery parameters `A = 2(a_E + d_E)/(a_E - d_E)`, `B = 4/(a_E - d_E)` (`B v^2 = u^3 + A u^2 + u`) and Short Weierstrass parameters `a_W = (3 - A^2)/(3 B^2)`, `b_W = A(2 A^2 - 9)/(27 B^3)` (`y_W^2 = x_W^3 + a_W x_W + b_W`).
- **Hessian family (`12` curves, `3` each at `12b, 14b, 16b, 18b`):**
  Construct `X^3 + Y^3 + Z^3 = 3 d_H X Y Z` over `b`-bit prime `p ≡ 2 (mod 3)` (`d_H^3 != 1`) with exact group order `#E(F_p) = 3 * N` (`N` prime `> 5`), yielding a cyclic group with exact rational `3`-torsion `{O_H = (1:-1:0), (0:1:-1), (1:0:-1)}` and exception-free Joye–Quisquater addition/doubling. Derive exact Short Weierstrass parameters `a_W = -27 d_H (d_H^3 + 8)`, `b_W = 54 (d_H^6 - 20 d_H^3 - 8)` via `X = 12(d_H^3 - 1)/(x + y + d_H) - 9 d_H^2`, `Y = 36(d_H^3 - 1)(x - y)/(x + y + d_H)`.
- **Verification (`24,000` points, `1,000` per curve):**
  Verify `100.0%` (`24,000/24,000`) exact round-trip birational inversion `Phi^{-1}(Phi(P)) == P` AND exact group-homomorphism parity `Phi(P +_W Q) == Phi(P) +_{M/E/H} Phi(Q)` across all `4` models (`W <-> M <-> E` on `12` curves, `W <-> H` on `12` curves) [pcc:unverified].

### Panel 2 — Cofactor-Subgroup `k mod 4` / `k mod 3` Leak Positive Control B (`24` Curves, `24,000` Full-Group Targets)
- On the `12` full-group `Curve25519`/`Ed25519`-family curves (`#E = 4 * N`, full-group cyclic generator `P_full`), test `1,000` uniform random full-group targets per curve (`12,000` targets) for exact `O(1)` Pohlig–Hellman cofactor extraction (`[N]Q`) of `k mod 2` and `k mod 4` across Weierstrass, Montgomery, and Twisted Edwards models (`12,000/12,000` expected) [pcc:unverified].
- On the `12` full-group Hessian curves (`#E = 3 * N`, full-group cyclic generator `P_full`), test `1,000` uniform random full-group targets per curve (`12,000` targets) for exact `O(1)` cofactor extraction (`[N]Q`) of `k mod 3` across Weierstrass and Hessian models (`12,000/12,000` expected) [pcc:unverified].
- Demonstrates why Montgomery/Edwards models necessarily carry `4 | #E` and Hessian models carry `3 | #E`, while isolating cofactor leaks strictly outside the prime-order subgroup `<G>` [pcc:unverified].

### Panel 3 — Core Prime-Order Model-Invariance & Non-Existence Wall
- **Panel 3A (Prime-Order Non-Existence over `F_p` — `28` Cold Prime-Order Curves, `12b..18b`):**
  Generate `28` cold prime-order Short Weierstrass curves (`7` each at `12b, 14b, 16b, 18b`, `#E = N` prime `> 5`). Verify exact `F_p[x]` polynomial GCD tests `gcd(x^p - x, x^3 + a x + b)` (rational `2`-torsion) and `gcd(x^p - x, psi_3(x))` lifting to `E(F_p)` (rational `3`-torsion), confirming `0/28` admit a Montgomery model, `0/28` admit a Twisted Edwards model, and `0/28` admit a Hessian model over `F_p` [pcc:unverified].
- **Panel 3B (`F_p`-Berlekamp–Massey Linear Complexity Invariance — `16` `4*N` Curves `p` in `9b..11b`, `N` prime):**
  On the exact same prime-order subgroup `<G>` of order `N` (`k = 1, ..., N - 1`), compute exact `F_p`-Berlekamp–Massey linear complexity `LC` for:
  - Weierstrass `x_W([k]G)`,
  - Montgomery `u_M([k]G)`,
  - Twisted Edwards `x_E([k]G)` and `y_E([k]G)`,
  - `4` independent pole-free `PGL_2(F_p)` Möbius transforms `(alpha x_W + beta)/(gamma x_W + delta)` (`64` Möbius series total),
  plus an `F_p^*` multiplicative geometric positive control `g^k mod p` (`LC == 1`) and affine arithmetic progression (`LC == 2`). Fit `log(LC)` vs `log(N)` OLS slopes and `R^2` across all `8` coordinate families [pcc:unverified].
- **Panel 3C (Cross-Model `13`-Smoothness, `ROC AUC`, & `MI_bc` Invariance — `24,000` Subgroup Targets + `14,000` Cold Targets, `12b..18b`):**
  - `12` `4*N` curves x `1,000` prime-order subgroup targets (`12,000` targets): compare `W_x`, `M_u`, `Ed_x`, `Ed_y`.
  - `12` `3*N` curves x `1,000` prime-order subgroup targets (`12,000` targets): compare `W_x`, `Hess_x`, `Hess_y`.
  - `28` cold prime-order curves x `500` targets (`14,000` targets): compare `W_x` vs `4` pole-free `PGL_2(F_p)` Möbius transforms.
  Measure exact `13`-smoothness density (compared against the exact uniform `13`-smoothness density on `{1, ..., p-1}` via Z-score), `ROC AUC` for `k mod 2` and `k >= N/2`, and Miller–Madow bias-corrected `MI_bc` (`16` coordinate bins x `2` scalar bins, in bits) [pcc:unverified].

### Panel 4 — End-to-End Live Benchmarks (Matched Prime-Order Subgroups Across Models + `28` Cold Curves)
- Run matched `W = 16` negation Pollard rho natively in **Weierstrass**, **Montgomery**, **Twisted Edwards**, and **Hessian** coordinates on the exact same prime-order subgroups (`8` targets per curve across `12` `4*N` curves x `3` models = `288` solves, `12` `3*N` curves x `2` models = `192` solves, and `28` cold prime-order curves = `224` solves; `704` total live solves, `100%` `[k_rec]G == Q` verified).
- Fit `log2(mean_steps)` vs `log2(N)` OLS slopes across every model and record live per-step field-operation counts, confirming birational models alter only the per-step `fmul` constant while leaving the `Theta(sqrt(N))` asymptotic exponent invariant [pcc:unverified].
- Run `28` cold model-transfer & `16`-transform `PGL_2(F_p)` Möbius smoothness-boost probes, verifying `0/28` cold curves gain a sub-rho advantage [pcc:unverified].

### Panel 5 — Zero-Dependency Core Lean 4 Formalization (`lean/BirationalModelsCoordInvarianceEcWall.lean`)
- Toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`:
  1. Exact Montgomery <-> Twisted Edwards birational polynomial identity & round-trip inverse, `A^2 - 4 = 16 a d / (a - d)^2`, and non-square `d` pole exclusion (`u = -1 => v^2 = d`);
  2. Exact Montgomery <-> Short Weierstrass and Hessian <-> Short Weierstrass birational identities, Hessian discriminant `4 a_W^3 + 27 b_W^2 = -5038848 (d^3 - 1)^3`, and rational `3`-torsion points `(0 : 1 : -1)`, `(1 : 0 : -1)`;
  3. Birational group-isomorphism `k`-invariance `Phi([k]G) = [k]Phi(G)` and `O(1)` ECDLP equivalence;
  4. Prime-order non-existence theorems (`2 | #E`, `4 | #E`, `3 | #E` exclude all primes `N > 5`) and cofactor-leak isolation outside `<G>`;
  5. Exact `PGL_2` Möbius group laws, determinant multiplicativity, explicit inverse `(d z - b)/(-c z + a)`, `Omega(sqrt(N))` generic birthday wall, and concrete `Curve25519` (`2^{252}` prime subgroup) / `secp256k1` (`2^{256}`) arithmetic certifications [pcc:unverified].

## 3. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified.
- Any birational round-trip failure, group-homomorphism failure, failed `[k_rec]G == Q` recovery in Panel 4, or failed cofactor / BM positive control invalidates the study.
- Every empirical claim carries `[pcc:unverified]` and zero `PCC-*` IDs are minted.
