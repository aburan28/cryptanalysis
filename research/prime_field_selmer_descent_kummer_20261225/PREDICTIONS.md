# Pre-Registered Predictions: `PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225`

All quantitative predictions below are frozen prior to implementing `native/` and `lean/` and are tagged `[pcc:unverified]`.

- **P1 (`E(Q)` Positive Control vs `E(F_p)` Lift-Height Invariance & Covering-Map Parity):**
  - On `10 / 10` (`100.0%`) explicit rank-`>= 1` rational curves `E / Q`, exact `BigRat` arithmetic will verify `[2]P_0` and `[3]P_0` on-curve membership with naive Weil height ratios `h([2]P_0) / h(P_0) in [3.90, 4.10]` (`~ 4.0x` `2`-descent height compression) and `h([3]P_0) / h(P_0) in [8.75, 9.25]` (`~ 9.0x` `3`-descent height compression) `[pcc:unverified]`.
  - Across all `32` prime-order `E(F_p)` curves (`12..20b`), `phi_2 : C_d -> E` and `phi_3 : C_3 -> E` (plus `C_3` collinearity equivalence) will pass `32,000 / 32,000` (`100.0%`) exact algebraic parity checks `[pcc:unverified]`.
  - Across all `8,000` prime-order targets (`32` curves x `250` targets) and `m in {2, 3, 5, 7}`, all four lift bit-height ratios (`h_naive` on `E`, `h_LLL2` on `E`, `h_LLL2` on `C_d`, `h_LLL3` on `C_3`) will cluster tightly around `1.000` (`mean in [0.99, 1.01]`, `0 / 32` curves with ratio `<= 0.90`), and `x(R_m) / p` uniformity (`KS`, `16`-bin `chi^2`, `H_16 ~ 4.000` bits) will match the uniform null `[pcc:unverified]`.

- **P2 (Local Kummer–Selmer Map `delta_ell` Separation):**
  - On all `12 / 12` cofactor-`2` positive-control curves (`#E = 4 N`), `delta_2` will achieve `100.0%` exact `k mod 2` recovery (`MI = 1.000000` bits) on `<T_1 + G_sub>` and `100.0%` Legendre-product invariant `prod = +1`, while collapsing to `100.0%` exact triviality `(+1, +1, +1)` (`MI = 0.000000` bits) on the prime-order subgroup `E(F_p)[N]` `[pcc:unverified]`.
  - On all `12 / 12` cofactor-`3` positive-control curves (`#E = 3 N`, `3 | p - 1`), `delta_3` will achieve `100.0%` exact `k mod 3` recovery (`MI = 1.584963` bits) on `<G_full>`, while collapsing to `100.0%` exact triviality `+1` (`MI = 0.000000` bits) on the prime-order subgroup `E(F_p)[N]` `[pcc:unverified]`.
  - On all `24 / 24` pure prime-order curves (`gcd(6, N) = 1`), `H^1(F_p, E[2]) = H^1(F_p, E[3]) = 0` AND splitting-field `delta_2^{(F_{p^3})}(P) = +1` on `4,800 / 4,800` (`100.0%`) points (`MI = 0.000000` bits) `[pcc:unverified]`.

- **P3 (Descent Relation Search vs Matched `W = 16` Cycle-Free Pollard Rho):**
  - Across all `8` curves (`12..18b`), cold E2E solvers will achieve `100.0%` verified discrete-log recovery (`240 / 240` Pollard rho, `80 / 80` `C_d` relation search, `80 / 80` `C_3` collinearity search) `[pcc:unverified]`.
  - Factor-base hit rates on `C_d` and `C_3` will show `0 / 8` replicated `|Z| >= 3.0` excesses over uniform random subgroup nulls `[pcc:unverified]`.
  - OLS scaling exponents will confirm `alpha_rho ~ 0.50` vs `alpha_Cd ~ 0.67` and `alpha_C3 ~ 0.67` (`0` sub-rho routes; Pollard rho strictly faster in ops and wall time at every bit size `12..18b`) `[pcc:unverified]`.

- **P4 (Core Lean 4 Formalization):**
  - `lean/SelmerDescentKummer.lean` will compile cleanly under `leanprover/lean4:v4.34.1` in `< 5 s` with `>= 35` theorems, `0 sorry`, zero external dependencies, and standard axioms only `[pcc:unverified]`.
