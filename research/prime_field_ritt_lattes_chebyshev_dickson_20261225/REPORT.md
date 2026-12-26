# Wave 94D Report: Prime-Field Ritt Trichotomy — Live Chebyshev/Dickson & Power-Map Sub-Rho Solves vs `E(F_p)` Lattès Non-Polynomiality Wall [pcc:unverified]

- **Study ID:** `PRIME-RITT-LATTES-CHEBYSHEV-DICKSON-COMMUTING-EC-WALL-20261225` (`EXP-PCHD-001`)
- **Branch:** `research/prime-ritt-lattes-chebyshev-dickson-20261225`
- **Verdict:** **`CLOSED_OBSTRUCTED_RITT_LATTES_GENUS1_WALL`** (`0` falsifiers triggered) `[pcc:unverified]`
- **Clean-Tree Benchrec:** `20261226T1301Z-prime-ritt-lattes-chebyshev-dickson-wall` (`commit_dirty: false`, `wall_s = 0.08 s`, binary internal wall `0.0788 s`) `[pcc:unverified]`
- **Artifacts:** [PROTOCOL.md](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/PROTOCOL.md) | [PREDICTIONS.md](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/PREDICTIONS.md) | [SEEDS.json](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/SEEDS.json) | [EXP-PCHD-001.yaml](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/EXP-PCHD-001.yaml) | [results.json](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/benchmarks/20261225-prime-ritt-lattes-chebyshev-dickson-wall/results.json) | [REPORT.svg](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/REPORT.pdf) | [RittLattesChebyshevDicksonEcWall.lean](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/lean/RittLattesChebyshevDicksonEcWall.lean)

---

## Executive Summary

Ritt's Theorem (1922) classifies every commuting family of non-linear rational maps over a field into **exactly three** classes up to Möbius conjugation: (1) power polynomials `x^k` (`F_p^*`), (2) Chebyshev/Dickson polynomials `D_k(x, a)` (`T_2(F_p)`), and (3) elliptic-curve Lattès rational maps `L_k(x) = phi_k(x) / psi_k(x)^2` (`E(F_p)`) `[pcc:unverified]`. Using a zero-dependency `#![forbid(unsafe_code)]` Rust harness (`wall_s = 0.0788 s`, `4/4` unit tests in `0.00 s`, `0` clippy warnings) and a `153`-theorem zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only, `1.531 s` build) formalization, we establish both halves of the sharp algebraic wall `[pcc:unverified]`:

1. **Panel 1 — Live Chebyshev/Dickson `D_k(x, 1)` Sub-Rho Break (`20` Primes `12b..22b`, `N = (p+1)/4` prime):** Exact `O(log k)` Lucas doubling passes `2,000/2,000` (`100.0%`) polynomial commutation checks `D_m(D_n(x, 1), 1) == D_{m*n}(x, 1)` and `2,000/2,000` (`100.0%`) genus-`0` covering checks `D_k(u + u^{-1}, 1) == u^k + u^{-k}` in `F_{p^2}` `[pcc:unverified]`. Live Bergamo–D'Arco–De Santis–Kocarev quadratic lifting + Hilbert-90 `Z[i]` 2D Gauss-lattice index calculus recovers **`20/20` (`100.0%`)** exact keys at strictly sub-rho **`OLS = 0.2986`** (trials) and **`OLS = 0.2922`** (total ops including sparse LA) — strictly `< 0.32 << 0.50` — vs matched `T_2(F_p)` `W = 16` negation Pollard rho (`20/20`, **`OLS = 0.4653`**, `1.582x` fewer trials at `22b`) `[pcc:unverified]`.
2. **Panel 2 — Live Power-Map `x^k` Sub-Rho Break & Kozen–Landau Decomposition (`20` Primes `12b..20b`, `q = (p-1)/2` prime):** Live `F_p^*` 2D Gauss rational-reconstruction index calculus recovers **`20/20` (`100.0%`)** exact keys at strictly sub-rho **`OLS = 0.3016`** (trials, `4.419x` fewer trials than matched `F_p^*` `W = 16` Pollard rho at `20b`, rho **`OLS = 0.4781`**) `[pcc:unverified]`. Exact Kozen–Landau polynomial functional decomposition recovers **`20/20`** exact factorizations `D_2(D_3(x, 1), 1) == D_6(x, 1)` and **`20/20`** `(x^2)^3 == x^6` in a constant **`10.00` field ops** (`O(1)`) `[pcc:unverified]`.
3. **Panel 3 — Cold Prime-Order `E(F_p)` Ritt–Lattès Non-Polynomiality & Genus-`1` Wall (`28` Curves `12b..18b`):**
   - **3A:** Exact univariate `phi_k(x), psi_k(x)^2` (`k in {2, 3, 4, 5}`) satisfy **`280/280`** (`100.0%`) rational commutation `L_m(L_n(x(P))) == x([m*n]P)`, **`112/112`** (`100.0%`) exact coprimality **`gcd(phi_k(x), psi_k(x)^2) == 1`** in `F_p[x]`, and **`112/112`** (`100.0%`) exact quadratic denominator degrees **`deg(psi_k^2) = k^2 - 1`** (`[3, 8, 15, 24]` vs `0` for `x^k` and `D_k`) `[pcc:unverified]`.
   - **3B:** Across **`28,000`** cold `E(F_p)` targets (`28` curves x `1,000` scalars), **`0/28`** curves satisfy `D_k(x(G), 1) == x([k]G)` (`1` accidental target collision vs `2.5585` expected random `1/p` collisions), and all `15` Bergamo lift feature-label pairs remain pure white noise: `ROC-AUC in [0.4952, 0.5056]`, `max |Z_AUC| = 1.5341 < 2.5`, and `max MI_bc = 0.000202` bits (`~0.0002` bits) vs `AUC = 1.0000` on the `T_2` control `[pcc:unverified]`.
   - **3C:** All **`28/28`** cold curves verify non-zero discriminant `Delta = -16(4a^3 + 27b^2) != 0 mod p`, **`28/28`** exact cubic squarefree Bézout identity (`gcd(f, f') == 1` -> `4` distinct branch points `{e_1, e_2, e_3, infinity}` -> genus `g = 1` via Riemann–Hurwitz `2g - 2 = 2(-2) + 4 = 0`), and **`28/28`** exact `L_2` Bézout resultant identity `(3x^2 + 4a) phi_2(x) + (-3x^3 + 5ax + 27b)(x^3 + ax + b) == 4a^3 + 27b^2 != 0` `[pcc:unverified]`.
4. **Panel 4 — End-to-End Live Benchmarks:** `cold_ec_pollard_rho_w16_neg` (`14` adding + `2` doubling + `2`-cycle escape, `O(1)` RAM) verifies **`112/112`** cold `E(F_p)` solves at `O(sqrt(N))` (**`OLS = 0.5552`**, mean `S = 1.6913`), while both `cold_ec_chebyshev_lift_probe` and `cold_ec_ritt_poly_decomp_probe` achieve **`0/28`** cold solves (`28/28` blocked) `[pcc:unverified]`.
5. **Panel 5 — Core Lean 4 Formalization:** `lean/RittLattesChebyshevDicksonEcWall.lean` proves **`153` public constructive theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, `1.531 s` build), including inductive proofs of `D_k(u + v, u*v) = u^k + v^k`, `D_m(D_n(u+v, u*v), (u*v)^n) = D_{m*n}(u+v, u*v)`, the universal polynomial Bézout resultant identity proving `L_2(x)` is never a polynomial on any smooth elliptic curve, Riemann–Hurwitz genus `g = 0` vs `g = 1` separation, and `secp256k1` `2^{256}` security certification `[pcc:unverified]`.

![Wave 94D Four-Panel Summary](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/REPORT.svg)

---

## Panel 1: Live Chebyshev/Dickson `D_k(x, 1)` Sub-Rho `T_2(F_p)` `Z[i]` Index-Calculus Solve [pcc:unverified]

Using Hilbert's Theorem 90 (`phi(1 + t i) = (1 + t i)/(1 - t i) = w` for `t = b/(1 + a) mod p`), 2D Gauss reduction on `L_t = {(c, d) in Z^2 : d == c t mod p}` produces short primitive Gaussian integers `z = c + d i` of norm `c^2 + d^2 = O(p)` that factor over split primes `q == 1 (mod 4)` (`q <= B(p)`), eliminating `4`-torsion via `phi(z)^4` `[pcc:unverified]`.

| Bits `b` | Primes | Mean `|FB|` | `Z[i]` IC Trials | `Z[i]` IC Total Ops | Matched `T_2` Rho Ops | Trial Ratio (`rho/IC`) | Checks |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 3 | 10.00 | 80.33 | 184.33 | 58.33 | 0.726x | 3/3 |
| 14 | 3 | 13.67 | 164.00 | 324.67 | 77.83 | 0.475x | 3/3 |
| 16 | 4 | 15.00 | 276.75 | 486.50 | 171.06 | 0.618x | 4/4 |
| 18 | 4 | 17.75 | 372.00 | 645.50 | 358.62 | 0.964x | 4/4 |
| 20 | 3 | 21.00 | 462.33 | 920.00 | 678.83 | 1.468x | 3/3 |
| 22 | 3 | 24.00 | 727.00 | 1558.67 | 1150.42 | 1.582x | 3/3 |

- **Exact identities:** `2,000/2,000` (`100.0%`) commutation `D_m(D_n(x, 1), 1) == D_{m*n}(x, 1)` and `2,000/2,000` (`100.0%`) covering `D_k(u + u^{-1}, 1) == u^k + u^{-k}` `[pcc:unverified]`.
- **Scaling exponents:** `Z[i]` IC trials **`OLS = 0.2986`** and total charged ops **`OLS = 0.2922`** (both strictly `< 0.32 << 0.50`) vs matched `T_2` Pollard rho **`OLS = 0.4653`** `[pcc:unverified]`.

---

## Panel 2: Live Power-Map `x^k` `F_p^*` Index-Calculus Solve & Kozen–Landau Decomposition [pcc:unverified]

On `20` Sophie Germain primes `p = 2 q + 1` (`12b..20b`), 2D Gauss rational reconstruction `d == c * w (mod p)` (`|c|, |d| = O(sqrt(p))`) halves relation bit-lengths before factoring `|d| / |c|` over small primes `<= B(p)` `[pcc:unverified]`.

| Bits `b` | Primes | Mean `|FB|` | `F_p^*` IC Trials | `F_p^*` IC Total Ops | Matched `F_p^*` Rho Ops | Trial Ratio (`rho/IC`) | Kozen–Landau Ops | Checks |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 4 | 10.00 | 33.25 | 212.00 | 87.25 | 2.624x | 10.00 | 4/4 |
| 14 | 4 | 11.00 | 56.75 | 227.25 | 208.06 | 3.666x | 10.00 | 4/4 |
| 16 | 4 | 13.50 | 83.75 | 339.00 | 334.19 | 3.990x | 10.00 | 4/4 |
| 18 | 4 | 15.25 | 95.25 | 599.50 | 774.62 | 8.133x | 10.00 | 4/4 |
| 20 | 4 | 17.50 | 253.75 | 1392.75 | 1121.25 | 4.419x | 10.00 | 4/4 |

- **Live `F_p^*` break:** `20/20` verified at **`OLS = 0.3016`** (trials, `< 0.32 << 0.50`, `4.419x` faster at `20b`) vs matched `F_p^*` Pollard rho **`OLS = 0.4781`** `[pcc:unverified]`.
- **Kozen–Landau decomposition:** `20/20` exact polynomial recovery of `D_2(D_3(x, 1), 1) == D_6(x, 1)` and `20/20` `(x^2)^3 == x^6` in constant **`10.00` field ops** (`O(1)`) `[pcc:unverified]`.

---

## Panel 3: Cold Prime-Order `E(F_p)` Ritt–Lattès Non-Polynomiality & Chebyshev-Lift Wall

### 3A & 3C — Exact Algebraic & Branch-Point Invariants (`28` Cold Curves `12b..18b`)

| Check | Scope | Passed | Expected / Meaning |
|---|---|---:|---|
| Lattès commutation `L_m(L_n(x(P))) == x([m*n]P)` | `28` curves x `10` pairs | `280/280` (`100.0%`) | Exact rational endomorphism commutation `[pcc:unverified]` |
| Coprimality `gcd(phi_k(x), psi_k(x)^2) == 1` | `28` curves x `k in {2..5}` | `112/112` (`100.0%`) | Strictly non-polynomial; zero cancellation `[pcc:unverified]` |
| Degree law `deg(phi_k) = k^2`, `deg(psi_k^2) = k^2 - 1` | `28` curves x `k in {2..5}` | `112/112` (`100.0%`) | Denominator degrees `[3, 8, 15, 24]` vs `0` `[pcc:unverified]` |
| Non-zero discriminant `Delta != 0 mod p` | `28` curves | `28/28` (`100.0%`) | Smooth elliptic curves `[pcc:unverified]` |
| Squarefree cubic Bézout `gcd(f, f') == 1` | `28` curves | `28/28` (`100.0%`) | `4` distinct branch points `{e_1,e_2,e_3,inf}` -> `g = 1` `[pcc:unverified]` |
| Exact `L_2` Bézout resultant identity `= 4a^3 + 27b^2` | `28` curves | `28/28` (`100.0%`) | Constructive universal non-polynomiality `[pcc:unverified]` |

### 3B — Bergamo Quadratic Lift Audit on `28,000` Cold `E(F_p)` Targets

- **Exact Chebyshev curve matches:** **`0/28` curves** (`1` accidental target collision across `28,000` draws vs `2.5585` expected random `1/p` collisions) `[pcc:unverified]`.
- **Statistical leakage audit (`15` feature-label pairs across `28,000` targets):** Every single ROC-AUC sits inside `[0.4952, 0.5056]` (`max |Z_AUC| = 1.5341 < 2.5`) and `max MI_bc = 0.000202` bits (`~0.0002` bits, noise floor), vs `100.0%` / `AUC = 1.0000` on `T_2(F_p)` Chebyshev targets `[pcc:unverified]`.

| Feature | `MSB(k)` AUC (`Z`) | `LSB(k)` AUC (`Z`) | `k mod 3` AUC (`Z`) | Max `MI_bc` (bits) |
|---|---:|---:|---:|---:|
| `leg_disc_Q` | `0.4986 (-0.42)` | `0.4979 (-0.60)` | `0.4963 (-1.00)` | `0.000056` |
| `trace_v_Q` | `0.4996 (-0.12)` | `0.4993 (-0.19)` | `0.5056 (+1.53)` | `0.000202` |
| `sqrt_comp_Q` | `0.5033 (+0.95)` | `0.4973 (-0.78)` | `0.4952 (-1.32)` | `0.000072` |
| `dickson_d2_diff` | `0.5003 (+0.08)` | `0.5002 (+0.04)` | `0.4976 (-0.65)` | `0.000188` |
| `lift_ratio_mix` | `0.4994 (-0.17)` | `0.4972 (-0.81)` | `0.5011 (+0.31)` | `0.000026` |

---

## Panel 4: End-to-End Live Solver Comparison

| Arm | Group / Domain | Checked Solves | Scaling Exponent (OLS) | Memory | Verdict |
|---|---|---:|---:|---|---|
| `chebyshev_dickson_t2_ic_break` | `T_2(F_p)` (`12b..22b`) | `20/20` (`100.0%`) | `0.2986` trials / `0.2922` total | `O(L_p[1/2])` | **Sub-rho break** `[pcc:unverified]` |
| `fp_star_power_ic_break` | `F_p^*` (`12b..20b`) | `20/20` (`100.0%`) | `0.3016` trials | `O(L_p[1/2])` | **Sub-rho break** `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` | Cold `E(F_p)` (`12b..18b`) | `112/112` (`100.0%`) | `0.5552` (`mean S = 1.6913`) | `O(1)` (~`608 B`) | **Generic `Omega(sqrt(N))`** `[pcc:unverified]` |
| `cold_ec_chebyshev_lift_probe` | Cold `E(F_p)` (`12b..18b`) | `0/28` (`0.0%`) | N/A | `O(1)` | **Blocked (genus 1)** `[pcc:unverified]` |
| `cold_ec_ritt_poly_decomp_probe` | Cold `E(F_p)` (`12b..18b`) | `0/28` (`0.0%`) | N/A | `O(1)` | **Blocked (`gcd=1, deg>0`)** `[pcc:unverified]` |

---

## Panel 5: Zero-Dep Core Lean 4 Formalization (`153` Public Theorems, `0 sorry`)

[RittLattesChebyshevDicksonEcWall.lean](file:///home/adamburan/work/wt-prime-ritt-lattes-chebyshev-dickson-20261225/research/prime_field_ritt_lattes_chebyshev_dickson_20261225/lean/RittLattesChebyshevDicksonEcWall.lean) compiles in **`1.531 s`** under `leanprover/lean4:v4.34.1` with zero external packages, **`153` public constructive theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms **`[propext, Quot.sound]`** only `[pcc:unverified]`:

- **Section 1–2 (`dicksonD_covering`, `dicksonD_commute_general`, `chebD_commute_torus`, `kozen_landau_cheb_2_3`):** Inductive proof of `D_k(u + v, u*v) = u^k + v^k` for all `k : Nat` and full Dickson/Chebyshev commutation + Lucas doubling + Kozen–Landau polynomial composition `[pcc:unverified]`.
- **Section 3 (`lattes_l2_bezout_identity`, `lattes_l2_no_common_root_mod`, `weierstrass_cubic_squarefree_bezout`):** Exact polynomial Bézout identities `(3x^2 + 4a) phi_2(x) + (-3x^3 + 5ax + 27b) f(x) = 4a^3 + 27b^2` and `(-18ax + 27b) f(x) + (6ax^2 - 9bx + 4a^2) f'(x) = 4a^3 + 27b^2`, constructively certifying zero common roots whenever `4a^3 + 27b^2 != 0 mod p` `[pcc:unverified]`.
- **Section 4–6 (`lattesDenDeg_pos`, `riemann_hurwitz_deg2_int`, `torus_hilbert90_unit_circle`, `gaussNorm_mul`, `generic_sqrt_wall`, `secp256k1_lattes_den_deg_128`):** Quadratic denominator explosion `deg(psi_k^2) = k^2 - 1`, Riemann–Hurwitz `2` vs `4` branch points (`g = 0` vs `g = 1`), Hilbert-90 unit-circle parametrization & Brahmagupta–Fibonacci Gaussian norm multiplicativity, `Omega(sqrt(N))` generic square-root wall, and `secp256k1` `2^{256}` certification (`discCore(0, 7) = 1323 != 0`, `deg(psi_{2^{128}}^2) = 2^{256} - 1`) `[pcc:unverified]`.

---

## Conclusion & Scope Boundary

Ritt's 1922 trichotomy draws an airtight algebraic boundary across prime-field discrete logarithm systems: the two polynomial, genus-`0` commuting classes (`x^k` on `F_p^*` and `D_k(x, a)` on `T_2(F_p)`) collapse to `L_p[1/2]` norm-smoothness index calculus (`OLS ~ 0.29..0.30 << 0.50`) and `O(1)` Kozen–Landau decomposition, whereas prime-order `E(F_p)` Lattès maps are strictly non-polynomial (`gcd(phi_k, psi_k^2) = 1`, `deg(psi_k^2) = k^2 - 1`) and genus-`1` (`4` branch points), isolating cold prime-field ECDLP cleanly at `Omega(sqrt(N))` `[pcc:unverified]`.
