# PROTOCOL — PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225

- **Study ID:** `PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225`
- **Experiment Spec ID:** `EXP-PGLV-001`
- **Branch:** `research/prime-glv-secp256k1-mu6-mu4-orbit-ic-20261225`
- **Date:** `2026-12-25`
- **Status:** Preregistered before code/execution (Commit 1)

## 1. Research Objective

Rigorous, methodical scientific audit of whether the complex-multiplication (CM) automorphism groups on `secp256k1`-family prime-field elliptic curves `j = 0` (`y^2 = x^3 + B`, `mu_6`, `p == 1 mod 3`) and `j = 1728` (`y^2 = x^3 + A x`, `mu_4`, `p == 1 mod 4`, prime subgroup order `N` with minimal cofactor `h = 2`) yield anything beyond an exact constant-factor `O(1)` reduction in prime-field ECDLP complexity — specifically auditing:

1. **Panel 1 (Live Positive Control A) — Exact `mu_6` / `mu_4` Automorphism Algebra & Orbit-Quotient `W = 16` Pollard Rho (`12b..20b`):**
   - Generate deterministic prime-order `j = 0` (`h = 1`, `p == 1 mod 3`, `beta^3 == 1 mod p`, `beta != 1`, `lambda^2 + lambda + 1 == 0 mod N`), `j = 1728` (`h = 2`, `#E(F_p) = 2 N`, `N` prime with `N == 1 mod 4`, `p == 1 mod 4`, `i^2 == -1 mod p`, `lambda^2 + 1 == 0 mod N`), and matched generic `j not in {0, 1728}` (`h = 1`, `mu_2` negation-only) curves across rungs `b in {12, 14, 16, 18, 20}` (`4` curves per rung per family = `60` curves total) `[pcc:unverified]`.
   - Verify `100%` exact `phi(x, y) = (beta * x, y) = [lambda]P` (`mu_6`), `psi(x, y) = (-x, i * y) = [lambda]P` (`mu_4`), exact `6`-fold / `4`-fold / `2`-fold orbit partition, and exact invariance of `u = x^3` (`j = 0`) and `v = x^2` (`j = 1728`) across `64` deterministic non-identity points per curve `[pcc:unverified]`.
   - Execute live `W = 16` canonical-orbit Pollard rho (with deterministic fruitless-cycle escape and `O(1)` memory) across `16` deterministic random targets `Q = [k]G` per curve (`960` target instances per family) comparing raw (`c = 1`), negation (`c = 2`), and full automorphism-orbit (`c = 6` for `j = 0`, `c = 4` for `j = 1728`) walks; verify `100%` `[k_rec]G == Q` recovery, exact `O(1)` speedup (`~sqrt(6) = 2.449x` over raw / `~sqrt(3) = 1.732x` over `mu_2` for `j = 0`; `~sqrt(4) = 2.000x` over raw / `~sqrt(2) = 1.414x` over `mu_2` for `j = 1728`), and OLS scaling exponent `alpha_rho ~ 0.50` `[pcc:unverified]`.

2. **Panel 2 (Live Positive Control B) — Exact `2D` GLV Gauss Lattice Decomposition & Biased Short-Box `O(N^{1/4})` Attack vs Cold Uniform `k`:**
   - Implement exact integer (`i128`) 2D Gauss-Lagrange lattice reduction on `L = Z (N, 0) + Z (-lambda, 1)` for all `j = 0` and `j = 1728` curves across `12b..20b` plus extended `j = 0` / `j = 1728` rungs `24b, 28b, 32b` (`2` curves per extended rung per family) `[pcc:unverified]`.
   - Verify `100%` exact `k == k_1 + k_2 * lambda mod N` with `max(|k_1|, |k_2|) <= sqrt(N)` across `256` uniform random scalars per curve (`100%` exact) and measure empirical box-fill ratio `max(|k_1|, |k_2|) / sqrt(N)` showing cold uniform scalars fill the full `Theta(sqrt(N)) x Theta(sqrt(N))` box (area `Theta(N)`) `[pcc:unverified]`.
   - Execute live **planted short-box 2D-BSGS** (`|k_1|, |k_2| <= ceil(N^{1/4})`) vs matched cold `mu_6`/`mu_4` `W = 16` Pollard rho across `12b..32b` (`8` targets per rung at `12b..20b`, `4` targets per rung at `24b..32b`), verifying `100%` `[k_rec]G == Q` recovery, `slope ~ 0.25`, and `>= 20x..150x` speedup over cold `mu_6`-rho at `24b..32b` `[pcc:unverified]`.
   - Execute live **cold uniform 2D-BSGS** (`k` uniform in `[1, N-1]`, decomposing into `|k_1|, |k_2| <= B_full = O(sqrt(N))`) on `12b..20b`, verifying `100%` recovery, exponent `alpha ~ 0.50`, `O(sqrt(N))` RAM, and strictly higher total ops than `O(1)`-memory `mu_6`-rho `[pcc:unverified]`.

3. **Panel 3 (Core Cold Prime-Field Audit) — `mu_6` (`u = x^3`) / `mu_4` (`v = x^2`) Invariant Descent of Semaev `S_3` & Live Orbit-Quotient Index Calculus vs Matched Orbit Pollard Rho:**
   - **Part 3A — Symbolic & Empirical Semaev `S_3` Invariant-Descent Audit:**
     - For `j = 0` (`A = 0`): `S_3(x_1, x_2, x_3) = (x_1 x_2 + x_2 x_3 + x_3 x_1)^2 - 4(x_1 + x_2 + x_3)(x_1 x_2 x_3 + B)`.
     - Verify `100%` exact **diagonal** `mu_3`-covariance `S_3(beta x_1, beta x_2, beta x_3) == beta * S_3(x_1, x_2, x_3) mod p` (and `S_3(beta^2 x_1, beta^2 x_2, beta^2 x_3) == beta^2 * S_3(x_1, x_2, x_3) mod p`, noting `beta^4 == beta mod p` since `beta^3 == 1`) across `500` deterministic triples per curve (`10,000` triples total) `[pcc:unverified]`.
     - Verify `> 99%` **non-invariance** under independent `mu_3^3` orbit actions `(beta^{a_1} x_1, beta^{a_2} x_2, beta^{a_3} x_3)` with `(a_1, a_2, a_3)` non-constant, and explicitly construct the univariate `mu_3^2`-norm resultant `R_3^{(j=0)}(u_1, u_2, u) = prod_{a_2, a_3 in {0,1,2}} S_3(x_1, beta^{a_2} x_2, beta^{a_3} x_3)` in `u = x_3^3` via exact `F_p` polynomial multiplication/interpolation, confirming exact degree inflation from `deg_{x_3}(S_3) = 2` (`deg_tot = 4`) to `deg_{u_3}(R_3) = 6` (`deg_tot(u) = 12`, `deg_tot(x) = 36`) `[pcc:unverified]`.
     - Same exact audit for `j = 1728` (`B = 0`, `S_3(x_1, x_2, x_3) = (x_1 x_2 + x_2 x_3 + x_3 x_1 - A)^2 - 4(x_1 + x_2 + x_3)(x_1 x_2 x_3)`): `100%` exact diagonal `mu_2`-invariance `S_3(-x_1, -x_2, -x_3) == S_3(x_1, x_2, x_3)`, non-invariance under `(-x_1, x_2, x_3)`, and exact `mu_2^2`-norm resultant degree inflation from `deg_{x_3}(S_3) = 2` (`deg_tot = 4`) to `deg_{v_3}(R_3) = 4` (`deg_tot(v) = 8`, `deg_tot(x) = 16`) in `v = x^2` `[pcc:unverified]`.
   - **Part 3B — Live End-to-End Orbit-Quotient `m = 2` (`S_3`) Index Calculus vs Matched Orbit Pollard Rho (`12b..18b`):**
     - Across `b in {12, 14, 16, 18}` (`4` curves per rung per family = `48` curves total, `4` targets per curve = `192` targets across `j = 0`, `j = 1728`, generic `mu_2`), run end-to-end `m = 2` pairwise-table Semaev `S_3` index calculus with `2`-core leaf peeling and exact sparse Wiedemann (`M_core^T D M_core` Berlekamp-Massey) `mod N` `[pcc:unverified]`.
     - For `j = 0`: compare unquotiented `mu_2`-IC (`|B|` x-coords) vs `mu_6`-quotiented IC (`|B_orb| = ceil(|B| / 3)` orbits) vs matched `mu_6`-orbit `W = 16` Pollard rho (`ops`, `fmul`, `la_muls`, `ram_bytes`, `wall_ns`, OLS exponent `alpha`).
     - For `j = 1728`: compare unquotiented `mu_2`-IC (`|B|` x-coords) vs `mu_4`-quotiented IC (`|B_orb| = ceil(|B| / 2)` orbits) vs matched `mu_4`-orbit `W = 16` Pollard rho.
     - For generic `mu_2`: compare `mu_2`-IC vs matched `mu_2`-orbit `W = 16` Pollard rho.
     - Verify `100%` `[k_rec]G == Q` recovery AND `100%` `S_3(x_1, x_2, x_T) == 0 mod p` across every collected relation `[pcc:unverified]`.
     - Project exact `secp256k1` (`256b`) cost comparison (`mu_6`-rho `~ 2^{127.21}` ops, `O(1)` RAM vs idealized `m = 2` `mu_6`-IC `>= 2^{170}` ops, `>= 2^{83}` RAM) `[pcc:unverified]`.

4. **Core Lean 4 `v4.34.1` Formalization (`>= 80` constructive `0-sorry` theorems, zero external deps):**
   - Pure core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib, zero `sorry`, zero `axiom`, zero `native_decide`, `#print axioms` clean) covering `j = 0` `mu_6` and `j = 1728` `mu_4` curve/endomorphism algebra, Semaev `S_3` diagonal covariance and constructive non-invariance / non-factorization through `(x_1^3, x_2^3, x_3^3)` and `(x_1^2, x_2^2, x_3^2)` with exact degree inflation, `2D` GLV lattice decomposition and box-area conservation, exact constant-factor birthday bounds (`log_2(sqrt(6)) < 1.3` bits, `log_2(sqrt(3)) < 0.80` bits), and exact AM-GM `Omega(p^{2/3}) >> Omega(sqrt(p))` orbit-compressed `m = 2` IC lower bound `[pcc:unverified]`.

## 2. Deterministic Seed Governance

All PRNG streams are fixed in immutable `SEEDS.json` (`splitmix64-v1`, master seed `202612257502`) prior to any code implementation or measurement run. No seed tuning, curve cherry-picking, or post-hoc filtering is permitted.

## 3. Instrumentation & Invalidation Criteria

Every solver records exact deterministic operation counts (`ops`, `fmul`, `la_muls`), peak table memory (`ram_bytes`), wall-clock time (`wall_ns`), and `100%` cryptographic verification (`[k_rec]G == Q`). The study is invalidated if:
- Any curve fails primality of `p` or `N`, or fails `j`-invariant / automorphism / eigenvalue checks;
- Any reported ECDLP recovery in Panel 1, Panel 2, or Panel 3 fails `[k_rec]G == Q`;
- Any Semaev `S_3` diagonal covariance check or live IC relation fails `S_3 == 0 mod p`;
- Any Lean 4 theorem uses `sorry`, `axiom`, or `native_decide`, or theorem count `< 80`.
