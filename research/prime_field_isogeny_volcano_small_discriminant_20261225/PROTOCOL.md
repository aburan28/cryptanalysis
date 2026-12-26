# Protocol: Isogeny-Volcano Navigation & Small-Discriminant Endomorphism Coordinates on Prime-Order `E(F_p)` (`PRIME-ISOGENY-VOLCANO-SMALL-DISCRIMINANT-20261225`)

**Wave:** 68B  
**Spec ID:** `EXP-PIVS-001`  
**Study Directory:** `research/prime_field_isogeny_volcano_small_discriminant_20261225/`  
**Branch:** `research/prime-isogeny-volcano-small-discriminant-20261225`  
**Status:** Preregistered (`[pcc:unverified]`)

## 1. Scientific Question

Can **isogeny-volcano navigation** (using exact classical modular polynomials `Phi_2, Phi_3, Phi_5` over `F_p`) or **endomorphism-ring coordinates on curves with small imaginary-quadratic discriminant `|D|`** (`|D| in {3, 4, 7, 8, 11, 15, 19}`, where a small-degree non-scalar endomorphism `phi` of degree `1, 2, 3, 4, 5` acts as `[lambda]P` on a prime-order subgroup `<G> <= E(F_p)` and furnishes `O(1)` 2D Cornacchia/Babai short-vector coordinates `k = k_1 + k_2 * lambda (mod N)`) yield **more independent `mod N` relations**, **higher Semaev smoothness**, or **any sub-rho (`< O(sqrt(N))`) ECDLP algorithm** on prime-order `E(F_p)`? And what is the exact fundamental discriminant `|d_K|` and minimum non-scalar endomorphism-degree floor on generic prime-order `E(F_p)` curves? `[pcc:unverified]`

## 2. Exact Mathematical Preliminaries & Cofactor Classification

For an ordinary elliptic curve `E/F_p` (`p > 5`) with trace of Frobenius `t = p + 1 - #E(F_p)` and Frobenius discriminant `Delta_F = t^2 - 4p < 0`:
1. Writing `Delta_F = f^2 * d_K` with `d_K < 0` fundamental (`d_K == 1 mod 4` squarefree, or `d_K = 4m` with `m == 2, 3 mod 4` squarefree) and conductor `f >= 1`, the endomorphism ring `End_{F_p}(E)` satisfies `Z[pi] <= End(E) <= O_K`, and its `ell`-isogeny volcano has exact theoretical height `h = v_ell(f) = (1/2) v_ell((t^2 - 4p) / d_K)`.
2. For the seven small fundamental discriminants `|D| in {3, 4, 7, 8, 11, 15, 19}`, the exact Hilbert class polynomials `H_D(X)` and minimal non-scalar endomorphism generators `omega in O_K \ Z` are:
   - `|D| = 3` (`h=1`, `H_{-3}(X) = X`, `j = 0`): `omega = zeta_3`, `tr = -1`, `deg = 1`, `|Aut(E)| = 6`; prime order `#E(F_p) = N` (`c = 1`).
   - `|D| = 4` (`h=1`, `H_{-4}(X) = X - 1728`, `j = 1728`): `omega = i`, `tr = 0`, `deg = 1`, `|Aut(E)| = 4`; minimal forced cofactor `c = 2` (`#E(F_p) = 2N`, since `2 | t` forces `2 | (p+1-t)`).
   - `|D| = 7` (`h=1`, `H_{-7}(X) = X + 3375`): `omega = (1+sqrt(-7))/2`, `tr = 1`, `deg = 2` (explicit Vélu `2`-isogeny + `F_p`-iso); minimal forced cofactor `c = 4` (`#E(F_p) = 4N`, since `|D| == 7 mod 8` forces `4 | #E`).
   - `|D| = 8` (`h=1`, `H_{-8}(X) = X - 8000`): `omega = sqrt(-2)`, `tr = 0`, `deg = 2` (explicit Vélu `2`-isogeny + `F_p`-iso); minimal forced cofactor `c = 2` (`#E(F_p) = 2N`).
   - `|D| = 11` (`h=1`, `H_{-11}(X) = X + 32768`): `omega = (1+sqrt(-11))/2`, `tr = 1`, `deg = 3` (explicit Vélu `3`-isogeny + `F_p`-iso); prime order `#E(F_p) = N` (`c = 1`).
   - `|D| = 15` (`h=2`, `H_{-15}(X) = X^2 + 191025 X - 121287375`): `omega = (1+sqrt(-15))/2`, `tr = 1`, `deg = 4` (explicit composition of two Vélu `2`-isogenies `E(j_1) -> E'(j_2) -> E''(j_1)` + `F_p`-iso); minimal forced cofactor `c = 4` (`#E(F_p) = 4N`).
   - `|D| = 19` (`h=1`, `H_{-19}(X) = X + 884736`): `omega = (1+sqrt(-19))/2`, `tr = 1`, `deg = 5` (explicit Vélu `5`-isogeny + `F_p`-iso); prime order `#E(F_p) = N` (`c = 1`).
3. Every non-scalar endomorphism `phi in O_K \ Z` obeys the exact norm-discriminant floor `4 * deg(phi) >= |d_K|`, hence `deg(phi) >= ceil(|d_K|/4)` (and for `|d_K| >= 4`, a fortiori `deg(phi) >= sqrt(|d_K|)/2`).

## 3. Experimental Design (3 Panels, Immutable `SEEDS.json`)

All curve generation, target selection, factor bases, and walks are deterministically seeded from `SEEDS.json` (`SplitMix64` PRNG) in a zero-dependency Rust crate (`native/`, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings`, clean-tree `benchrec` wall time `< 20 s`).

### Panel 1 — Positive Controls: Exact `Phi_2, Phi_3, Phi_5`, Complete `ell`-Isogeny Volcanoes, and Small-`|D|` Endomorphism Eigenvalues
- **Part 1A (`Phi_2, Phi_3, Phi_5` Modular Polynomial Parity, `12..20b`):** Across `24` curves spanning `12, 14, 16, 18, 20` bits with explicit Vélu `2`-, `3`-, and `5`-isogenies (using exact kernel-polynomial Vélu formulas over `F_p` with Cantor-Zassenhaus factorization of `psi_3` and `psi_5`), verify `100.0%` codomain curve membership, `100.0%` homomorphism `phi(P+Q) = phi(P)+phi(Q)`, and `100.0%` exact vanishing `Phi_ell(j(E), j(E')) == 0 mod p` across all `ell in {2, 3, 5}` (`>= 72` explicit isogenies). `[pcc:unverified]`
- **Part 1B (Complete `2`- and `3`-Isogeny Volcano Mapping, `12..18b`):** Construct `16` ordinary curves (`8` for `ell = 2` with `h in {1, 2, 3}` and `8` for `ell = 3` with `h in {1, 2}`, avoiding `j in {0, 1728}`), map each complete connected component solely via `F_p`-roots of `Phi_ell(j, Y) == 0 mod p`, peel degree-`1` floor layers to identify exact `crater`, `surface`, `interior`, `floor`, and empirical volcano height `h_emp`, and verify `100.0%` (`16/16`) exact agreement `h_emp == v_ell((t^2 - 4p)/d_K) / 2`. `[pcc:unverified]`
- **Part 1C (Small-`|D|` Endomorphism & 2D Cornacchia/Babai Control, `|D| in {3, 4, 7, 8, 11, 15, 19}`, `14..18b`):** Construct `21` CM curves (`3` bit sizes `14, 16, 18` for each of the `7` discriminants). Verify `21/21` (`100.0%`) exact `H_D(j(E)) == 0 mod p`, explicit endomorphism evaluation `phi(P) == [lambda]P` on `210/210` test points (`10`/curve) with `lambda^2 - tr*lambda + deg == 0 mod N` (`21/21`), and exact `O(1)` 2D Gauss-Lagrange/Babai short-vector decomposition `k == k_1 + k_2 * lambda mod N` and `[k_1]G + [k_2]phi(G) == [k]G` on `420/420` random scalars (`20`/curve) with `max(|k_1|, |k_2|) / sqrt(N) < 2.0`. `[pcc:unverified]`

### Panel 2 — Small-`|D|` Endomorphism-Ring Coordinate Relation Search & Live ECDLP Shootout (`14..22b`)
- **Part 2A (Endomorphism-Orbit & Volcano Factor-Base Semaev Smoothness & `mod N` Rank Invariance, `14..16b`):** Across `14` small-`|D|` curves (`7` discriminants x `2` bit sizes `14b, 16b`) plus matched ordinary large-`|D|` controls, compare matched-cardinality factor bases: (a) plain `x`-interval `B_x`, (b) `phi`-closed `B_phi`, and (c) volcano-neighbor union `B_volc`.
  1. Collect explicit `m = 2` relations `R` over `B_phi`, push each relation by `phi`, verify `phi(R) == [lambda]R (mod N)` on `100.0%` of pushed relations, and compute exact `mod N` Gaussian-elimination rank before and after appending `phi(R)` in the reduced orbit-basis (verifying `delta_rank == 0` on `100.0%` of curves!). `[pcc:unverified]`
  2. Measure exact non-tautological Semaev `m = 2` and `m = 3` splitting yields across `B_x`, `B_phi`, `B_volc`, and ordinary control against exact combinatorial Poisson null expectations (`max |Z| < 2.5` per arm and pooled `|Z| < 2.0`, zero enrichment). `[pcc:unverified]`
- **Part 2B (Live Small-`|D|` vs Ordinary Large-`|D|` ECDLP Shootout, `14..22b`):** Across `5` bit sizes `b in {14, 16, 18, 20, 22}`, build matched curves for `|D| in {3, 4, 7, 8, 11}` plus ordinary prime-order control (`30` curves total, `32` targets per curve-arm = `1,920+` verified `[k_rec]G == Q` solves), benchmarking:
  1. `rho_std` (`W=16` standard Pollard rho on ordinary control),
  2. `rho_neg` (`W=16` `<-1>`-quotient Pollard rho on ordinary control and small-`|D|` curves),
  3. `rho_aut4` (`W=16` `|Aut(E)| = 4` quotient Pollard rho on `|D| = 4`),
  4. `rho_aut6` (`W=16` `|Aut(E)| = 6` quotient Pollard rho on `|D| = 3`),
  5. `rho_endo_deg23` (`W=16` `<-1>`-quotient Pollard rho augmented with non-invertible `deg >= 2` endomorphism steps `P -> phi(P)` on `|D| in {7, 8, 11}`),
  6. `bsgs_2d_endo` (`2D` endomorphism-coordinate BSGS using `k = k_1 + k_2 * lambda` on `|D| in {3, 4, 7, 8, 11}`).
  Record exact group operations, field-op equivalents (`ops30`), step counts, speedups vs `rho_neg`, and OLS log-log scaling slopes `alpha` across `14..22b`. `[pcc:unverified]`

### Panel 3 — Generic Prime-Order `E(F_p)` Fundamental Discriminant `|d_K|` Census & Endomorphism-Degree Floor (`12..24b`)
- Across `7` bit sizes `b in {12, 14, 16, 18, 20, 22, 24}`, sample `50` deterministic random prime-order `E(F_p)` curves per bit size (`350` prime-order curves total, exact BSGS Hasse-interval point counting verified against `[N]G == O`).
- Factor `4p - t^2 = f^2 * |d_K|` exactly for every curve to extract exact fundamental discriminant `|d_K|`, conductor `f`, ratio `|d_K|/p`, `f == 1` and `f <= 4` fractions, exact non-scalar endomorphism degree floor `deg_min(phi) >= ceil(|d_K|/4)` (and `sqrt(|d_K|)/2`), and OLS log-log scaling slope of median `|d_K|` vs `b`. `[pcc:unverified]`

## 4. Formal Verification Plan (Zero-Dep Core Lean 4 `v4.34.1`)

Write `lean/IsogenyVolcanoSmallDiscriminant.lean` (zero external dependencies, `leanprover/lean4:v4.34.1`, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`) formalizing:
1. Frobenius characteristic polynomial & discriminant positivity `4p - t^2 = f^2 * |d_K| > 0`, plus exact congruence cofactor obstructions for `|D| == 0, 4, 7 (mod 8)`.
2. Endomorphism eigenvalue congruence `lambda^2 - tr*lambda + deg == 0 (mod N)` and scalar-action compatibility `phi([k]G) = [k * lambda]G`.
3. Exact rank-invariance theorem: pushing any `mod N` relation vector `R` by scalar `lambda` produces `[lambda]R`, adding `0` new independent rank `mod N` (`span(S U {lambda*r}) = span(S)`).
4. Finite automorphism ceiling: `|Aut(E)| in {2, 4, 6}` bounds quotient walk speedup strictly by `<= sqrt(6)` (`|Aut(E)| <= 6`) and never alters the `Omega(sqrt(N))` exponent.
5. `2D` endomorphism-coordinate box-area theorem: any covering `[-M_1, M_1] x [-M_2, M_2]` of `N` scalars satisfies `(2M_1+1)(2M_2+1) >= N`, forcing `M_1 + M_2 >= Omega(sqrt(N))` via AM-GM.
6. Minimum non-scalar endomorphism degree floor: `4 * deg(phi) >= |d_K|` (hence `deg(phi) >= |d_K|/4 = Theta(p)` and `deg(phi) >= sqrt(|d_K|)/2 = Omega(sqrt(p))` whenever `|d_K| = Theta(p)`).

## 5. Invalidation Criteria & Censoring Rules

The run is invalidated if:
- Any Panel 1A explicit Vélu `2, 3, 5`-isogeny fails codomain membership, homomorphism, or `Phi_ell(j(E), j(E')) == 0 mod p`.
- Any Panel 1B volcano height `h_emp` disagrees with `v_ell((t^2 - 4p)/d_K)/2`.
- Any Panel 1C CM curve fails `H_D(j) == 0`, `phi(P) == [lambda]P`, `lambda^2 - tr*lambda + deg == 0 mod N`, or exact 2D Babai scalar reconstruction.
- Any Panel 2B ECDLP solver fails `[k_rec]G == Q`.
- Any Panel 3 curve is not prime-order or `f^2 * |d_K| != 4p - t^2`.
- Any `sorry`, custom `axiom`, or `native_decide` appears in Lean 4, or `cargo clippy --all-targets -- -D warnings` emits a warning, or `benchrec` records `commit_dirty: true` or `wall_s >= 20 s`.
- Every empirical metric, ratio, exponent, and claim MUST carry `[pcc:unverified]` and ZERO `PCC-*` IDs may be minted.
