# Preregistered Predictions: `EXP-PHMC-001` (`PRIME-HAFNER-MCCURLEY-IMAG-CLASS-GROUP-NORM-EC-WALL-20261225`)

Locked prior to implementing the Rust probe and running any measurements. Every quantitative bound below is tagged `[pcc:unverified]`.

## Predictions

1. **P1 (Panel 1 — `Cl(Delta)` Group Law & Ideal-Norm Exactness):**
   Across all `18` fundamental discriminants `Delta < 0` (`20b..44b`, `h(Delta)` in `10b..22b`), Gauss composition + Lagrange reduction verifies `100.0%` exact associativity, `100.0%` exact inverse `(a, -b, c)`, `100.0%` exact reduced-norm bound `3 * a^2 <= |Delta|`, and `100.0%` exact prime-ideal norm splitting `(a, b, c) == prod P_{q_i}^{s_i * e_i}` on every collected smooth relation `[pcc:unverified]`.

2. **P2 (Panel 1 — Live Hafner–McCurley `L_{|Delta|}[1/2]` Sub-Rho Positive Control):**
   Live Hafner–McCurley Index Calculus solves `18/18` (`100.0%`) `Cl(Delta)` DLPs (`I_gen^{k_rec} == I_target`) with strictly sub-rho OLS slope `< 0.32 << 0.50` in `log2(h(Delta))`, while matched `Cl(Delta)` Pollard rho solves `18/18` discriminants (`72/72` targets) with OLS slope in `[0.44, 0.56]`, and Hafner–McCurley strictly beats Pollard rho in group operations on the largest discriminants (`38b..44b`) `[pcc:unverified]`.

3. **P3 (Panel 2 — Exact HNF Class-Number Recovery Positive Control):**
   Across all `16` fundamental discriminants `Delta < 0` (`18b..30b`), exact integer `BigInt` Hermite Normal Form (`HNF`) of the Hafner–McCurley smooth-form relation lattice recovers `h_hnf = det(HNF) == h_enum` on `16/16` (`100.0%`) discriminants, matching complete reduced-form enumeration exactly `[pcc:unverified]`.

4. **P4 (Panel 3A — Cold `E(F_p)` Zero Multiplicative Factorization Wall):**
   Across `28` cold prime-order `E(F_p)` curves (`12b..18b`, `28,000` targets and `28,000` random pairs), `19`-smooth `x(Q)` filtering yields `0/28,000` (`0.0%`) valid multiplicative `E(F_p)` group relations, and `x(P + Q) != (x(P) * x(Q)) mod p` holds on `> 99.99%` of tested pairs `[pcc:unverified]`.

5. **P5 (Panel 3B — Cold `E(F_p)` Zero Lagrange Norm Reduction & Zero Scalar Leakage):**
   While `100.0%` of reduced `Cl(Delta)` forms satisfy `log2(a) / log2(|Delta|) <= 0.50`, `28,000` cold `E(F_p)` targets span full field width (`mean x(Q)/p` in `[0.48, 0.52]`, `mean log2(x(Q))/log2(p) >= 0.88`), and `19`-smoothness of `x(Q)` exhibits zero scalar leakage (`ROC AUC` in `[0.48, 0.52]`, bias-corrected mutual information `MI_bc <= 0.002` bits) `[pcc:unverified]`.

6. **P6 (Panel 3C — `Cl(D_pi)` vs `E(F_p)` Category Separation):**
   On `28/28` (`100.0%`) cold prime-order `E(F_p)` curves (`12b..18b`), the Frobenius order class number satisfies `gcd(N, h(D_pi)) == 1` and `h(D_pi) << N`, certifying `Hom(E(F_p), Cl(D_pi)) = {1}` `[pcc:unverified]`.

7. **P7 (Panel 4 — End-to-End 5-Arm Benchmark Dichotomy):**
   `cold_ec_pollard_rho_w16_neg` verifies `112/112` (`100.0%`) cold `E(F_p)` solves in `O(1)` RAM (`< 2 KiB`) with OLS slope in `[0.45, 0.56]`, while both `cold_ec_smooth_x_hmc_probe` (`0/28`) and `cold_ec_cl_dpi_transfer_probe` (`0/28`) achieve zero cold `E(F_p)` solves `[pcc:unverified]`.

8. **P8 (Panel 5 — Zero-Dep Core Lean 4 Formalization):**
   `lean/HafnerMcCurleyImagClassGroupEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.

## Falsification Criteria

The structural obstruction thesis would be falsified if ANY of the following occurred `[pcc:unverified]`:
- `19`-smooth `x(Q)` filtering yielded systematic (`> 0.1%`) valid multiplicative `E(F_p)` relations or `> 0.01` bits `MI_bc` scalar leakage `[pcc:unverified]`.
- Either `cold_ec_smooth_x_hmc_probe` or `cold_ec_cl_dpi_transfer_probe` achieved non-trivial cold prime-order `E(F_p)` solves (`> 0/28`) or beat `cold_ec_pollard_rho_w16_neg` `[pcc:unverified]`.
- Any positive control (`Cl(Delta)` Hafner–McCurley `18/18` DLP, `Cl(Delta)` HNF `16/16` class-number recovery) failed verification or failed to achieve sub-rho `OLS < 0.32` `[pcc:unverified]`.
