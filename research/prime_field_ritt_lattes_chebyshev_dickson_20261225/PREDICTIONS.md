# Preregistered Predictions: Wave 94D (`PRIME-RITT-LATTES-CHEBYSHEV-DICKSON-COMMUTING-EC-WALL-20261225`)

All quantitative thresholds below are frozen before any native code or benchmark execution and tagged `[pcc:unverified]`.

## P1 — Panel 1: Chebyshev/Dickson `D_k(x, 1)` Sub-Rho `T_2(F_p)` `Z[i]` Index-Calculus Break (`20` Primes `12b..22b`)
- **Commutation & Covering:** `2,000/2,000` (`100.0%`) exact `D_m(D_n(x, 1), 1) == D_{m*n}(x, 1) mod p` and `2,000/2,000` (`100.0%`) exact `D_k(u + u^{-1}, 1) == u^k + u^{-k}` in `F_{p^2}` `[pcc:unverified]`.
- **Live Break:** `20/20` (`100.0%`) verified exact recoveries `D_{k_rec}(x, 1) == y mod p` with strictly sub-rho OLS slope `< 0.32 << 0.50` (on both relation trials and total charged ops), decisively beating matched `W = 16` `T_2(F_p)` Pollard rho (`20/20` verified, OLS in `[0.42, 0.58]`) at `20b..22b` `[pcc:unverified]`.

## P2 — Panel 2: Power-Map `x^k` Sub-Rho `F_p^*` Index-Calculus Break & Kozen–Landau Decomposition (`20` Primes `12b..20b`)
- **Live `F_p^*` Break:** `20/20` (`100.0%`) verified exact recoveries `g^{k_rec} == y mod p` with strictly sub-rho OLS slope `< 0.32 << 0.50` vs matched `W = 16` `F_p^*` Pollard rho (`20/20` verified, OLS in `[0.42, 0.58]`) `[pcc:unverified]`.
- **Kozen–Landau Decomposition:** `20/20` (`100.0%`) exact `O(1)` polynomial recovery of `D_2(D_3(x, 1), 1) == D_6(x, 1)` and `(x^2)^3 == x^6` in `<= 12` field operations per prime `[pcc:unverified]`.

## P3 — Panel 3: Cold Prime-Order `E(F_p)` Ritt–Lattès Non-Polynomiality & Chebyshev-Lift Wall (`28` Curves `12b..18b`)
- **3A (Lattès Commutation, Coprimality, & Denominator Degree):**
  - `280/280` (`100.0%`) exact rational commutation `L_m(L_n(x(P))) == L_{m*n}(x(P))` `[pcc:unverified]`.
  - `112/112` (`100.0%`) exact coprimality `gcd(phi_k(x), psi_k(x)^2) == 1` in `F_p[x]` for `k in {2, 3, 4, 5}` `[pcc:unverified]`.
  - `112/112` (`100.0%`) exact degrees `deg(phi_k) == k^2` (`4, 9, 16, 25`) and `deg(psi_k^2) == k^2 - 1` (`3, 8, 15, 24`, vs `0` for `x^k` and `D_k`) `[pcc:unverified]`.
- **3B (Chebyshev/Dickson Lift Failure across `28,000` Cold Targets):**
  - `0/28` cold curves satisfy `D_k(x(G), 1) == x([k]G)` (accidental per-target matches consistent with random `1/p`) `[pcc:unverified]`.
  - Pooled ROC-AUC across all lift features against `MSB(k)`, `LSB(k)`, and `k mod 3` lies in `[0.490, 0.510]` (`max |Z_AUC| < 2.5`) and `max MI_bc <= 0.0002` bits (vs `100.0%` / `AUC = 1.0000` on `T_2` Chebyshev positive control) `[pcc:unverified]`.
- **3C (Branch-Point / Genus Trichotomy):**
  - `28/28` cold curves satisfy `Delta = -16(4a^3 + 27b^2) != 0 mod p`, `gcd(f, f') == 1` (`4` distinct branch points -> genus `g = 1`), and exact `L_2` Bézout resultant identity `A(x) phi_2(x) + B(x) f(x) == 4 a^3 + 27 b^2 != 0 mod p` `[pcc:unverified]`.

## P4 — Panel 4: End-to-End Live Solver Comparison
- `cold_ec_pollard_rho_w16_neg` verifies `112/112` solves (`28` cold curves x `4` targets) at `O(sqrt(N))` (OLS in `[0.42, 0.58]`, `O(1)` RAM) `[pcc:unverified]`.
- `cold_ec_chebyshev_lift_probe` achieves `0/28` cold solves `[pcc:unverified]`.
- `cold_ec_ritt_poly_decomp_probe` achieves `0/28` cold solves (`28/28` blocked by non-polynomial `gcd(phi_k, psi_k^2) == 1` and `deg(psi_k^2) > 0`) `[pcc:unverified]`.

## P5 — Panel 5: Zero-Dep Core Lean 4 Formalization
- `lean/RittLattesChebyshevDicksonEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.

## Falsifiers
Any of the following immediately refutes the obstruction claim:
1. Any cold prime-order curve (`12b..18b`) exhibits `gcd(phi_k, psi_k^2) != 1` or `deg(psi_k^2) < k^2 - 1` for `k in {2, 3, 4, 5}` `[pcc:unverified]`.
2. Any cold prime-order curve admits a valid Chebyshev/Dickson lift or Kozen–Landau polynomial decomposition recovering `dlog_G(Q)` (`> 0/28` solves) `[pcc:unverified]`.
3. Cold Bergamo lift features leak signal beyond `|Z_AUC| >= 3.0` or `MI_bc > 0.001` bits across `28,000` targets `[pcc:unverified]`.
