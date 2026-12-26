# Protocol: Prime-Field Ritt Trichotomy — Chebyshev/Dickson & Power-Map Sub-Rho Breaks vs `E(F_p)` Lattès Non-Polynomiality Wall

- **Study ID:** `PRIME-RITT-LATTES-CHEBYSHEV-DICKSON-COMMUTING-EC-WALL-20261225` (`EXP-PCHD-001`)
- **Wave:** 94D
- **Branch:** `research/prime-ritt-lattes-chebyshev-dickson-20261225`
- **Seeds manifest:** [SEEDS.json](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/SEEDS.json)

## 1. Scientific Motivation

Ritt's Theorem (1922) classifies all commuting families of non-linear rational maps of degree `>= 2` over a field into exactly **three** equivalence classes up to Möbius conjugation:

1. **Power polynomials** `P_k(x) = x^k`, descending from the multiplicative group `G_m = F_p^*` (`2` branch points `{0, infinity}`, genus `g = 0`) `[pcc:unverified]`.
2. **Chebyshev / Dickson polynomials** `D_k(x, a)` (`D_0 = 2`, `D_1 = x`, `D_{n+2} = x D_{n+1} - a D_n`), descending from the algebraic norm-1 torus `T_2(F_p)` via the `2`-to-`1` genus-`0` cover `x = u + a/u` (`2` branch points `{-2 sqrt(a), +2 sqrt(a)}`, genus `g = 0`) — broken in sub-exponential `L_p[1/2]` time by Bergamo–D'Arco–De Santis–Kocarev (`2005`) via quadratic lift `u^2 - x u + a = 0` into `F_{p^2}` followed by `T_2(F_p)` index calculus `[pcc:unverified]`.
3. **Elliptic-curve Lattès rational maps** `L_k(x) = phi_k(x) / psi_k(x)^2`, descending from scalar multiplication `[k]P` on an elliptic curve `E: y^2 = x^3 + a x + b` via the `2`-to-`1` genus-`1` Kummer cover `E -> P^1` (`4` branch points `{e_1, e_2, e_3, infinity}`, genus `g = 1` by Riemann–Hurwitz `2g - 2 = 2(-2) + 4 = 0`) `[pcc:unverified]`.

Crucially, classes (1) and (2) are **polynomial** (`deg(denom) = 0`) and admit genus-`0` algebraic-group lifts (`F_p^*` and `T_2(F_p)`) with norm-based smoothness (`Z` and `Z[i]`) and `O(1)` Kozen–Landau polynomial functional decomposition, whereas class (3) is **strictly non-polynomial** with coprime denominator `psi_k(x)^2` of quadratic degree `k^2 - 1` and genus `g = 1`, blocking every polynomial decomposition and genus-`0` torus lift `[pcc:unverified]`.

## 2. Five-Panel Experimental Design

### Panel 1: Live Chebyshev/Dickson `D_k(x, 1)` Sub-Rho Break Positive Control A (`20` Primes `12b..22b`)
- **Corpus:** `20` deterministic primes `p ≡ 3 (mod 4)` across `b in {12, 14, 16, 18, 20, 22}` with counts `[3, 3, 4, 4, 3, 3]` such that `N = (p + 1) / 4` is prime (`|T_2(F_p)| = p + 1 = 4 N`) `[pcc:unverified]`.
- **Commutation & Covering Verification:** Implement exact `O(log k)` Lucas doubling for `D_k(x, 1) mod p`. Verify `2,000/2,000` (`100` per prime) exact polynomial commutation checks `D_m(D_n(x, 1), 1) == D_{m*n}(x, 1) mod p` and `2,000/2,000` exact genus-`0` covering checks `D_k(u + u^{-1}, 1) == u^k + u^{-k}` in `F_{p^2} = F_p[i]/(i^2 + 1)` `[pcc:unverified]`.
- **Live Bergamo–D'Arco–De Santis–Kocarev / `T_2(F_p)` `Z[i]` Index-Calculus Break:**
  - Given `x = u + u^{-1}` (with `u in G_N <= T_2(F_p)`) and target `y = D_k(x, 1) mod p`, solve `u^2 - x u + 1 = 0` and `v^2 - y v + 1 = 0` in `F_{p^2}`.
  - Parametrize `w = a + b i in G_N` via `t = b / (1 + a) mod p` so `phi(1 + t i) = (1 + t i)/(1 - t i) = w`.
  - Apply 2D Gauss lattice reduction to `L_t = {(c, d) in Z^2 : d ≡ c t (mod p)}` to obtain a short primitive vector `(c, d)` with `gcd(|c|, |d|) = 1` and Gaussian norm `c^2 + d^2 = O(p)`.
  - Factor `(c^2 + d^2)` (stripped of powers of `2`) over split primes `q ≡ 1 (mod 4)`, `q <= B(p)` (`L_p[1/2]` factor base in `Z[i]`), eliminating `4`-torsion via `phi(z)^4`.
  - Solve the sparse linear system over `F_N` (charging all relation trials + smoothness checks + exact sparse elimination operations) and recover `k_rec` via individual logarithm.
  - Verify `20/20` (`100.0%`) exact `D_{k_rec}(x, 1) == y mod p` and compare OLS log-log scaling against matched `W = 16` negation-aware `T_2(F_p)` Pollard rho (`OLS < 0.32 << 0.50`) `[pcc:unverified]`.

### Panel 2: Live Power-Map `x^k` & Polynomial Functional Decomposition Positive Control B (`20` Primes `12b..20b`)
- **Corpus:** `20` deterministic Sophie Germain primes `p = 2 q + 1` (`q` prime, `4` per bit length across `b in {12, 14, 16, 18, 20}`) `[pcc:unverified]`.
- **Live `F_p^*` `L_p[1/2]` Index-Calculus Break:** Solve `g^k == y mod p` in the prime-order `q` subgroup `G_q <= F_p^*` via rational `B(p)`-smooth relation collection (exploiting `+-w mod p` via squaring), sparse Gaussian elimination mod `q`, and individual log. Verify `20/20` exact recoveries at strictly sub-rho `OLS < 0.32 << 0.50` vs matched `W = 16` `F_p^*` Pollard rho `[pcc:unverified]`.
- **Exact Kozen–Landau Functional Decomposition:** For all `20` primes, run exact `O(1)` polynomial functional decomposition over `F_p[x]` on `D_6(x, 1) = x^6 - 6 x^4 + 9 x^2 - 2` and `P_6(x) = x^6`, verifying `20/20` exact recovery of `D_2(D_3(x, 1), 1) == D_6(x, 1)` and `(x^2)^3 == x^6` `[pcc:unverified]`.

### Panel 3: Core Prime-Field Cold `E(F_p)` Ritt–Lattès Non-Polynomiality & Chebyshev-Lift Wall (`28` Cold Curves `12b..18b`)
- **Corpus:** `28` deterministic cold ordinary prime-order curves `E: y^2 = x^3 + a x + b` (`4` per bit length across `b in {12, 13, 14, 15, 16, 17, 18}`, `N = #E(F_p)` prime, `N != p`, `j not in {0, 1728}`) `[pcc:unverified]`.
- **3A (Lattès Commutation, Coprimality, & Quadratic Denominator Degree):** Compute exact univariate `phi_k(x)` and `psi_k(x)^2` in `F_p[x]` for `k in {2, 3, 4, 5}` from `(a, b)`:
  - Verify `280/280` (`10` per curve) exact rational commutation `L_m(L_n(x(P))) == L_{m*n}(x(P)) == x([m*n]P)` `[pcc:unverified]`.
  - Verify `112/112` exact coprimality `gcd(phi_k(x), psi_k(x)^2) == 1` in `F_p[x]` `[pcc:unverified]`.
  - Verify `112/112` exact degrees `deg(phi_k) == k^2` and `deg(psi_k^2) == k^2 - 1` (`3, 8, 15, 24` vs `0` for `x^k` and `D_k`) `[pcc:unverified]`.
- **3B (Chebyshev/Dickson Quadratic Lift Failure on `28,000` Cold Targets):** Across `28` curves x `1,000` random targets `Q = [k]G`, apply the exact Bergamo–Dickson lift `u_G^2 - x(G) u_G + 1 = 0`, `v_Q^2 - x(Q) v_Q + 1 = 0`. Count exact `D_k(x(G), 1) == x(Q)` matches (`0/28` curves) and audit pooled ROC-AUC and Miller–Madow bias-corrected `MI_bc` (`8` bins) of lift Legendre/trace/sqrt/ratio features against `MSB(k)`, `LSB(k)`, and `k mod 3` (`AUC ~ 0.50`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`.
- **3C (Branch-Point / Genus Trichotomy Verification):** Verify `28/28` non-zero discriminant `Delta = -16(4a^3 + 27b^2) != 0 mod p`, `28/28` exact `gcd(f, f') == 1` (`4` distinct branch points `{e_1, e_2, e_3, infinity}` -> genus `g = 1`), and `28/28` exact `L_2` Bézout resultant identity `(3 x^2 + 4 a) phi_2(x) + (-3 x^3 + 5 a x + 27 b) f(x) == 4 a^3 + 27 b^2 != 0 mod p` `[pcc:unverified]`.

### Panel 4: End-to-End Live Benchmarks
Compare five live solvers on identical harnesses:
1. `chebyshev_dickson_t2_ic_break` (`20/20`, `OLS < 0.32 << 0.50`) `[pcc:unverified]`.
2. `fp_star_power_ic_break` (`20/20`, `OLS < 0.32 << 0.50`) `[pcc:unverified]`.
3. `cold_ec_pollard_rho_w16_neg` (`112/112` on `28` cold curves `12b..18b`, `W = 16`, `O(sqrt(N))`, `O(1)` RAM) `[pcc:unverified]`.
4. `cold_ec_chebyshev_lift_probe` (`0/28` cold EC solves) `[pcc:unverified]`.
5. `cold_ec_ritt_poly_decomp_probe` (`0/28` cold EC solves — blocked by `gcd(phi_k, psi_k^2) = 1` and `deg(psi_k^2) = k^2 - 1 > 0`) `[pcc:unverified]`.

### Panel 5: Zero-Dep Core Lean 4 Formalization (`lean/RittLattesChebyshevDicksonEcWall.lean`)
Constructively formalize (`>= 120` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `leanprover/lean4:v4.34.1`):
- Dickson recurrence `D_k(x, a)`, inductive proof of the exact genus-`0` covering law `D_k(u + v, u * v) = u^k + v^k` for all `k : Nat`, and the exact Chebyshev/Dickson commutation theorem `D_m(D_n(u + v, u * v), (u * v)^n) = D_{m*n}(u + v, u * v)` `[pcc:unverified]`.
- Exact Lattès `L_2(x)` Bézout resultant identity `(3 x^2 + 4 a) phi_2(x) + (-3 x^3 + 5 a x + 27 b) (x^3 + a x + b) = 4 a^3 + 27 b^2`, proving that `phi_2(x)` and `psi_2(x)^2` share zero common roots on any smooth elliptic curve (`4 a^3 + 27 b^2 != 0 mod p`) `[pcc:unverified]`.
- Exact `f`/`f'` Bézout squarefree discriminant identity, Riemann–Hurwitz genus-`0` (`2` branch points) vs genus-`1` (`4` branch points) obstruction, quadratic denominator degree `deg(psi_k^2) = k^2 - 1`, `Omega(sqrt(N))` generic square-root wall, and `secp256k1` `2^{256}` certification `[pcc:unverified]`.

## 3. Execution Safety & Reproducibility Invariants
- Zero external Rust crates (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings).
- Strict timeouts (`timeout 15 cargo test --release`, `timeout 30 <binary>`, target wall time `< 5 s`, strictly `< 20 s`).
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`), Otto certificate `verify` + `audit --reverify`, `otto lint-prose REPORT.md`, `REPORT.{md,svg,pdf}` all `< 64 KiB`, and `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
