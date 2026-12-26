# Protocol: Wave 72D — Algebraic Torus `T_2(F_p)` / `T_6(F_p)` (`XTR`) Rationality & Subexponential `Z[i]` Index Calculus vs Prime-Order `E(F_p)` Non-Rationality (`PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225`)

- **Study ID:** `PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225`
- **Experiment ID:** `EXP-PATT-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_algebraic_torus_t2_t6_xtr_rationality_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Core Scientific Question

Both a prime-order elliptic curve `E(F_p)` (`#E(F_p) = p + 1 - t_E`, `1` affine `x`-coordinate over `F_p` up to sign) and the norm-`1` algebraic torus `T_2(F_p) = ker(N_{F_{p^2}/F_p})` (`#T_2(F_p) = p + 1`, `1` affine parameter `t in F_p` via the Cayley parametrization `t |-> (t + u)/(t - u)`) are **`1`-dimensional algebraic groups of order `~ p` over `F_p`**, while `T_6(F_p)` (`XTR` / Rubin–Silverberg `CEILIDH`) achieves exact `3x` birational trace compression of `F_{p^6}^*` [pcc:unverified].

Why does `T_2(F_p)` STILL succumb to **subexponential `L_{p^2}[1/2]` Gaussian-integer `Z[i]` index calculus** while cold prime-order `E(F_p)` stays locked at `Omega(p^{1/2})` [pcc:unverified]?

This study proves—empirically across `16..30b` primes and matched prime-order curves, and formally in zero-dependency Lean 4—that **two exact algebraic invariants** completely separate `T_2` / `T_6` from cold prime-order `E(F_p)` [pcc:unverified]:
1. **Rationality (`g = 0` vs `g = 1`):** `T_2` is rational (`g = 0`, birational to `P^1` via the Cayley map `t |-> (t + i)/(t - i)`), so projective lifts `(u, c) in Z^2` (`u == c t mod p`, `u^2 + c^2 <= 2p`) factor multiplicatively in the Euclidean UFD `Z[i]` over small Gaussian primes `pi_j` (`N(pi_j) <= B`) with constant Dickman-type density and `100.0%` exact group-homomorphic relation lifting into `T_2(F_p)`. By Riemann–Hurwitz (`2 g_src - 2 = deg * (2 g_dst - 2) + R`), no non-constant rational map exists from `P^1` (`g_src = 0`) to an elliptic curve `E` (`g_dst = 1`), stripping `E(F_p)` of any `Z[i]`/`Z` homomorphic coordinate lift [pcc:unverified].
2. **Cyclotomic Embedding Coprimality (`Hom(E(F_p), T_n(F_p)) = {0}`):** For cold prime-order `E(F_p)` (`#E = N` prime), `gcd(N, Phi_n(p)) = 1` across every low-dimensional rational algebraic torus `n in {1, 2, 3, 4, 6, 12}`, forcing `Hom(E(F_p), T_n(F_p)) = {0}` and blocking every Weil/Tate transfer to `T_2`/`T_6`/`T_{12}` (in sharp contrast to supersingular `y^2 = x^3 + x` positive controls where `Phi_2(p) = p + 1` divides `#E`) [pcc:unverified].

## 2. Panel 1 — Positive Controls: Exact `T_2` Cayley Parametrization, `T_6` `XTR` Trace Recurrence & Live `T_2(F_p)` `Z[i]` Index Calculus (`16..30b`)

### 2.1 Prime Ensemble
For each bit length `b in {16, 18, 20, 22, 24, 26, 28, 30}`, deterministically generate from `SEEDS.json` a certified prime `p = 4q - 1 in (2^{b-1}, 2^b)` where both `p` and `q` are proved prime via deterministic 64-bit Miller–Rabin [pcc:unverified]. Every such prime automatically satisfies `p == 3 mod 4` (`-1` non-square in `F_p`, so `F_{p^2} = F_p[i]/(i^2 + 1)`), `p == 7 mod 12` (`3 | (p^2 - 1)`, so `F_{p^6} = F_{p^2}[w]/(w^3 - xi)` for a non-cube `xi in F_{p^2}^*`), and `|T_2(F_p)| = p + 1 = 4q`, yielding an exact prime-order subgroup `G_q = {alpha^4 : alpha in T_2(F_p)}` of order `q ~ p/4` [pcc:unverified].

### 2.2 Control 1A — Exact `T_2(F_p)` Cayley Parametrization (`2x`) & `T_6(F_p)` `XTR` Compression (`3x`) (`16..28b`)
Across `b in {16, 18, 20, 22, 24, 26, 28}` (`7` bit sizes):
- **`T_2(F_p)` Cayley Bijection (`2,000` samples per bit size = `14,000` samples):** Verify `100.0%` exact norm `N(phi(t)) = 1`, exact order `phi(t)^{p+1} = 1`, exact round-trip `psi(phi(t)) == t` and `phi(psi(alpha)) == alpha` (`phi(t) = (t + i)/(t - i)`, `psi(x + y i) = y/(1 - x)`), and exact `2x` compression (`2` `F_p`-coords -> `1` `F_p`-coord), plus exact affine Cayley group law `t_{a*b} == (t_a t_b - 1)/(t_a + t_b) mod p` [pcc:unverified].
- **`T_6(F_p)` `XTR` Third-Order Trace Recurrence (`4` generators x `500` consecutive exponents per bit size = `14,000` trace verifications):** Construct exact `F_{p^6} = F_{p^2}[w]/(w^3 - xi)` elements `g in T_6(F_p)` satisfying `g^{p^2 - p + 1} == 1` (`g != 1`), compute `c_n = c_1 c_{n-1} - c_1^p c_{n-2} + c_{n-3}` in `F_{p^2}` (`2` `F_p`-coords = `3x` compression over `F_{p^6}`), and verify `100.0%` exact agreement with direct `F_{p^6}^*` powering `Tr_{F_{p^6}/F_{p^2}}(g^n) = g^n + (g^n)^{p^2} + (g^n)^{p^4}` [pcc:unverified].

### 2.3 Control 1B — Live Zero-Dep `T_2(F_p)` `Z[i]` Index Calculus vs Matched `W = 16` Pollard Rho (`16..30b`)
Across `b in {16, 18, 20, 22, 24, 26, 28, 30}` (`8` bit sizes, `4` cold targets `h = g^{k^*} in G_q` per bit size = `32` targets per solver, zero amortization across targets):
1. **`t2_zi_ic` (Zero-Dep `Z[i]` Gaussian-Integer `L_{p^2}[1/2]` Index Calculus with `1LP`):**
   - Factor base `FB = {pi_j = a_j + b_j i : ell_j = a_j^2 + b_j^2 <= B, ell_j prime == 1 mod 4}` representing `beta_{pi_j} = pi_j / bar{pi_j} in T_2(F_p)`.
   - For sequential `alpha = g^a in G_q \ {1}`, compute Cayley parameter `t = psi(alpha) in F_p`, apply Half-GCD projective Cayley lift `(u, c) in Z^2` (`u == c t mod p`, `gcd(u, c) = 1`, `u^2 + c^2 <= 2p`, so `(u + c i)/(u - c i) == (t + i)/(t - i) == alpha`), factor `u^2 + c^2` over `FB` (plus `1`-Large-Prime merging via canonical root sign `min(r, L - r)`), where all Gaussian units `{1, -1, i, -i}` and ramified `(1+i)/(1-i) = i` cancel identically under the `4`-th power projection `T_2(F_p) -> G_q`.
   - Solve the sparse linear system `mod q` via exact Markowitz Gaussian elimination, verify `g^{4 L_j} == beta_{pi_j}^4` for every solved factor-base element, perform individual-log descent `h * g^s = (u + c i)/(u - c i)` -> `k_rec = (sum s_j e_j L_j - s) mod q`, and verify `100.0%` exact `g^{k_rec} == h` in `T_2(F_p)` [pcc:unverified].
2. **`t2_rho_w16` (Matched Cold `W = 16` Pollard Rho in `G_q \subset T_2(F_p)`):**
   - Cold `W = 16`-walk distinguished-point Pollard rho with `32`-entry `r`-adding table inside the exact same `G_q`, verifying `100.0%` exact `g^{k_rec} == h` [pcc:unverified].
- Fair accounting records `group_la_ops` (group muls + LA + descent + inversions), `ops30` (all `F_p`-equivalent muls with inversion = `30` muls, `F_{p^2}` mul = `3` muls, trial-div & Half-GCD steps charged), and `wall_us`. Fit OLS slopes `d log_2(ops) / d log_2(q)` across `16..30b` and compare head-to-head at `24..30b` [pcc:unverified].

## 3. Panel 2 — Exact `g = 0` (`T_2`) vs `g = 1` (`E`) Norm-Smoothness & Cyclotomic Hom-Vanishing Audit (`16..28b`)

### 3.1 Gaussian-Norm Smoothness vs `E(F_p)` Non-Lifting (`16..28b`, `140,000` Samples & Triples)
Across `b in {16, 18, 20, 22, 24, 26, 28}` (`7` bit sizes, pairing `p = 4q - 1` with a certified cold prime-order short Weierstrass curve `E(F_p)` over the exact same `p`, `20,000` samples and `20,000` triples per prime):
- Measure smooth density across `u in {2, 3, 4}` for:
  1. `T_2(F_p)` projective Cayley Gaussian norm `u^2 + c^2 <= 2p` (`B = floor(p^{1/u})`) and affine Cayley norm `t^2 + 1` (`B_aff = floor((p^2/4)^{1/u})`), verifying **`100.0%`** exact `Z[i] -> T_2(F_p)` multiplicative group-relation validity on EVERY smooth hit!
  2. `E(F_p)` coordinate integer norms `x(P)` (`B = floor(p^{1/u})`) and `x(P)^2 + 1` (`B_aff = floor((p^2/4)^{1/u})`), measuring smooth density AND verifying **`0.000%`** valid group-homomorphic relations on `E(F_p)`!
- Across `140,000` random pairs `(a, b)` in `T_2(F_p)` vs `(P, Q)` in `E(F_p)`, audit exact Cayley rational group-law consistency (`t_{a*b} == (t_a t_b - 1)/(t_a + t_b) mod p`: `100.0%` on `T_2` vs `<= 0.01%` random `1/p` coincidence on `E(F_p)`) and multiplicative consistency (`0.000%` on `E(F_p)`) [pcc:unverified].

### 3.2 Cyclotomic Embedding Coprimality Audit (`64` Cold Prime-Order Curves `16..28b`, `n in {1, 2, 3, 4, 6, 12}`)
- Deterministically generate `64` independent cold prime-order elliptic curves `E(F_p)` (`8` curves at each of `b in {16, 18, 20, 22, 24, 25, 26, 28}`, verified prime order `N = #E(F_p)` via BSGS + `[N]G = O` + deterministic Miller–Rabin) [pcc:unverified].
- For each curve, test `gcd(N, Phi_n(p))` across all six low-degree cyclotomic polynomials `Phi_1(p) = p - 1`, `Phi_2(p) = p + 1`, `Phi_3(p) = p^2 + p + 1`, `Phi_4(p) = p^2 + 1`, `Phi_6(p) = p^2 - p + 1`, `Phi_{12}(p) = p^4 - p^2 + 1` (`384` checks total) AND compute the exact embedding degree `k_emb = ord_N(p)`!
- Positive control: verify that supersingular `E_ss: y^2 = x^3 + x` over `p = 4q - 1` (`7` primes `16..28b`) satisfies `q | Phi_2(p)` (`k_emb = 2`, `7/7` detected) while cold prime-order curves yield `64/64` (`100.0%`) coprimality (`0/384` hits, `Hom(E(F_p), T_n(F_p)) = {0}`) [pcc:unverified].

## 4. Panel 3 — Unified 3-Way Head-to-Head Benchmark (`16..28b`, `84/84` Verified Solves)

Across `b in {16, 18, 20, 22, 24, 26, 28}` (`7` bit sizes, `4` cold targets per bit size = `28` targets per solver = `84` live verified solves), benchmark side-by-side over the exact same primes `p = 4q - 1`:
1. `T_2(F_p)` `Z[i]` Index Calculus (`t2_zi_ic`, OLS slope `<< 0.50`, decisively sub-rho),
2. `T_2(F_p)` `W = 16` Pollard Rho (`t2_rho_w16`, OLS slope `~ 0.50`),
3. Cold prime-order `E(F_p)` `W = 16` Pollard Rho (`ec_rho_w16`, Montgomery batch inversion `W = 16`, OLS slope `~ 0.50`, `O(1)` RAM) [pcc:unverified].

## 5. Panel 4 — Zero-Dep Core Lean 4 Formalization (`lean/AlgebraicTorusT2T6XtrRationality.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies (`lake build < 15 s`), `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, no `native_decide` [pcc:unverified].
- Formalizes: exact Cayley-map norm-`1` identity and bijection/addition algebra; `Z[i]` Gaussian-integer norm multiplicativity, unit `4`-th power cancellation, and `T_2` relation lifting; `XTR` `T_6(F_p)` cubic characteristic polynomial and third-order trace recurrence; Riemann–Hurwitz `g = 0 -> g = 1` non-rationality obstruction; and cyclotomic coprime Hom-vanishing `gcd(N, Phi_n(p)) = 1 => Hom(Z/NZ, Z/Phi_n(p)Z) = {0}` across `n in {1, 2, 3, 4, 6, 12}` [pcc:unverified].

## 6. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any unverified `T_2(F_p)` or `E(F_p)` solve, any Cayley bijection or `XTR` trace mismatch, or `T_2(F_p)` `Z[i]` IC failing to beat `T_2(F_p)` Pollard rho at `24..30b` invalidates the study.
- Every empirical number, ratio, exponent, and finding carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
