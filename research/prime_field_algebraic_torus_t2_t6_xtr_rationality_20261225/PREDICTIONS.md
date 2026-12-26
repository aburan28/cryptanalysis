# Preregistered Predictions: `PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Controls: Exact `T_2` Cayley, `T_6` `XTR`, & Live `T_2(F_p)` `Z[i]` IC (`16..30b`)

- **P1.1 (100% Exact `T_2` Cayley `2x` Compression & `T_6` `XTR` `3x` Compression, `16..28b`):**
  - Across `7` bit sizes (`16..28b`), `14,000/14,000` (`100.0%`) Cayley samples satisfy `N(phi(t)) == 1`, `phi(t)^{p+1} == 1`, `psi(phi(t)) == t`, `phi(psi(alpha)) == alpha`, and exact `2x` compression (`2 -> 1` `F_p`-coords) [pcc:unverified].
  - Across `7` bit sizes (`16..28b`, `4` generators x `500` steps = `14,000` exponents), `14,000/14,000` (`100.0%`) `XTR` third-order trace recurrence steps `c_{n+1} = c_1 c_n - c_1^p c_{n-1} + c_{n-2}` match direct `F_{p^6}^*` powering `Tr_{F_{p^6}/F_{p^2}}(g^n)` with exact `3x` compression (`6 -> 2` `F_p`-coords) [pcc:unverified].
- **P1.2 (100% Verified Live `T_2(F_p)` `Z[i]` Index Calculus & Sub-`0.50` Scaling, `16..30b`):**
  - Across `8` bit sizes (`16..30b`, `4` targets per bit size = `32` targets per solver = `64/64` solves), both `t2_zi_ic` and `t2_rho_w16` achieve `32/32` (`100.0%`) exact `g^{k_rec} == h` verification in `T_2(F_p)` [pcc:unverified].
  - `t2_zi_ic` achieves OLS scaling slope `d log_2(ops) / d log_2(q) in [0.22, 0.38]` (`<< 0.50`), whereas matched `t2_rho_w16` tracks `slope in [0.43, 0.57]` (`~ 0.50`) [pcc:unverified].
- **P1.3 (Decisive Live Victory of `T_2(F_p)` `Z[i]` IC Over `T_2(F_p)` Pollard Rho at `24..30b`):**
  - `t2_zi_ic` beats matched `W = 16` `t2_rho_w16` across `24..30b`, reaching **`>= 3x`** speedup at `28b` and **`>= 6x`** speedup at `30b` in counted operations [pcc:unverified].

## Panel 2 — `g = 0` (`T_2`) vs `g = 1` (`E`) Norm-Smoothness & Cyclotomic Hom-Vanishing Audit (`16..28b`)

- **P2.1 (Constant Dickman-Type Gaussian-Norm Smoothness + `100.0%` Valid `Z[i] -> T_2` Relations vs `0.000%` on `E(F_p)`):**
  - Across `16..28b` (`140,000` samples per group, `u in {2, 3, 4}`), `T_2(F_p)` projective (`u^2 + c^2`) and affine (`t^2 + 1`) Gaussian norms maintain constant Dickman-type smooth density (`|OLS slope|` near `0` in `log_2 p`), and **`100.0%`** of smooth hits lift to exact verified multiplicative `T_2(F_p)` group relations [pcc:unverified].
  - Across `140,000` random triples `(P, Q, P+Q)`, `T_2(F_p)` obeys the rational Cayley group law `140,000/140,000` (`100.000%`), whereas `E(F_p)` satisfies `<= 0.01%` (`~ 1/p` random coincidences) for Cayley/multiplicative coordinate laws and **`0.000%`** valid group-homomorphic relations from `x(P)` or `x(P)^2 + 1` factorization [pcc:unverified].
- **P2.2 (`64/64` Cold Prime-Order `E(F_p)` Cyclotomic Coprimality & Supersingular Control):**
  - **`64/64` (`100.0%`)** cold prime-order `E(F_p)` curves across `16..28b` satisfy `gcd(N, Phi_n(p)) == 1` for ALL `n in {1, 2, 3, 4, 6, 12}` (`0/384` cold hits, `Hom(E(F_p), T_n(F_p)) = {0}`, `min k_emb > 12`), while **`7/7` (`100.0%`)** supersingular `y^2 = x^3 + x` controls hit `q | Phi_2(p)` (`k_emb = 2`) [pcc:unverified].

## Panel 3 — Unified 3-Way Head-to-Head Benchmark (`16..28b`)

- **P3.1 (Clean Separation of Rational `T_2` IC from Both `O(p^{1/2})` Pollard Rho Arms):**
  - Across `16..28b` (`28` targets per solver = `84/84` verified solves), `t2_zi_ic` achieves OLS slope `<= 0.38` (`<< 0.50`, beating `t2_rho_w16` decisively at `24..28b`), while BOTH `t2_rho_w16` and `ec_rho_w16` stay strictly locked at `slope in [0.43, 0.57]` (`~ 0.50`, `O(1)` RAM) [pcc:unverified].

## Panel 4 — Zero-Dep Core Lean 4 Formalization

- **P4.1 (Formal Certification):** `lean/AlgebraicTorusT2T6XtrRationality.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 65`** constructive proved theorems, `0 sorry`, `0` custom axioms, and no `native_decide` [pcc:unverified].
