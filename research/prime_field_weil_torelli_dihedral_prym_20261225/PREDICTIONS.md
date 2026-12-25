# Predictions: WEIL-TORELLI-DIHEDRAL-PRYM-20261225

Frozen in Commit 1 prior to implementation or measurement. All numeric expectations below are pre-registered predictions (`[pcc:unverified]`).

## Arm A Predictions (`LEAD-TRF-weil-restriction-jacobian-class` / `IDEA-20261024-a29e53`)

- **P-A1 (`n = 2` Control Exact Obstructions):**
  - Over `F_2`: `2/3` (`66.67%`) ordinary non-subfield classes hit (`t_E in {-1, +1}`), with `t_E = +3` strictly missed due to the Newton obstruction `N_2 = -1 < 3 = N_1` (`100%` of the single irreducible `{+1, -1}` twist pair hit; `t_E = +3` is paired with reducible subfield `t_E = -3`). `[pcc:unverified]`
  - Over `F_3`: `4/6` (`66.67%`) ordinary non-subfield classes hit, with `t_E in {+4, +5}` strictly missed due to `N_2 < N_1` (`t_E <= (q^2 - q)/2 = 3`). `[pcc:unverified]`
  - Over `F_5` and `F_7`: `10/12` (`83.33%`) and `17/19` (`89.47%`), with `t_E = 2q - 1` (`9` at `q = 5`, `13` at `q = 7`) missed by the Howe–Nart–Ritzenthaler `(0, 1 - 2q)` obstruction; `100%` of irreducible `{t, -t}` twist pairs are hit. `[pcc:unverified]`
- **P-A2 (`n = 3` Exhaustive `q = 2` & `q = 3` Torelli `{t, -t}` Coverage):**
  - Over `F_2` (100% exhaustive hyperelliptic + all `32,767` ternary quartics): `3/4` (`75.00%`) of ordinary non-subfield classes hit (`t_E in {-3, -1, +1}`), `t_E = +3` strictly missed by the Newton obstruction `N_3 = 0 < 3 = N_1`, AND **`2/2` (`100%`) of irreducible `{t, -t}` twist pairs hit** (`{-3, 3}` and `{-1, 1}`). Brute-force and `PGL_3(F_2)` canonical 3-point-set orbit counts agree with `0` discrepancy. `[pcc:unverified]`
  - Over `F_3` (100% exhaustive hyperelliptic + 100% exhaustive `(a_1, a_2) = (0, 0)` plane quartics via 3 canonical `PGL_3(F_3)` 4-point orbits): `8/10` (`80.00%`) of ordinary non-subfield classes hit, **`5/5` (`100%`) of irreducible `{t, -t}` twist pairs hit** (including odd `t_E` / odd `#E(F_{27})` classes `{+-1, +-5, +-7}`!), while hyperelliptic curves alone achieve **`0` odd-`t_E` hits** (only even `t_E` classes hit). `[pcc:unverified]`
- **P-A3 (`n = 3` Fixed-Seed `q = 5, 7` & Isogeny-Degree Gap):**
  - At `q = 5` and `q = 7`, smooth plane quartics hit `>= 80%` of ordinary non-subfield classes and `100%` of sampled irreducible `{t, -t}` pairs (including odd `t_E` / odd `#E(F_{q^3})`), whereas Ciani `(2,2,2)` quartics and odd-`q` hyperelliptic curves hit `0` odd-`t_E` classes. Thus existence in the isogeny class holds (`IDEA-20261024-a29e53` `{t, -t}` existence confirmed at `q = 2, 3`), while odd-`#E(F_{q^3})` classes admit NO degree-`2^3 = 8` rational `(2,2,2)` Ciani isogeny (forcing odd-prime isogeny degree `>= 3^3 = 27`). `[pcc:unverified]`

## Arm B Predictions (`Same-Field F_p Bielliptic & S_3 / D_6 / D_4 Prym Obstruction`)

- **P-B1 (100% Exact Correspondence Verification):**
  - Across all `48` prime-order curves (`12..18b`), `100%` pass exact pullback/pushforward homomorphism checks and `phi_*(phi^*(P)) = [deg phi] P` for B1 (`deg 2` bielliptic `C_2`), B2a (`deg 3` non-cyclic `S_3` quintic `C_{S_3}`), B2b (`deg 6` dihedral `D_6` genus-3 `C_{D_6}`), and B2c (`deg 4` dihedral `D_4` `C_{D_4}`). `[pcc:unverified]`
- **P-B2 (Zero Smooth-Divisor Splitting Anomaly):**
  - Neither `phi_{S_3}^*(E(F_p))` nor `phi_{D_6}^*(E(F_p))` nor `phi_{D_4}^*(E(F_p))` exhibits any sub-`p^{1/2}` smooth-divisor concentration: measured splitting ratios over generic Weil/Chebotarev null remain within `0.85x–1.15x` across all rungs (`12b..18b`), showing zero asymptotic excess. `[pcc:unverified]`
- **P-B3 (Same-Field Ambient-Inflation Loss vs Pollard Rho):**
  - Across all `48` cold E2E solves (`12b..18b`), `100%` recover exact `[x_rec]G == Q`; `cyclefree_pollard_rho` and `cyclefree_pollard_rho_aa` match within statistical noise (`OLS alpha in [0.44, 0.56]`, `A/A ratio in [0.85, 1.15]`); BOTH `bielliptic_g2_jac_ic` and `s3_trigonal_g2_jac_ic` obey the `O(p^1)` same-field genus-2 floor (`OLS alpha in [0.90, 1.12]`), trailing Pollard rho by `> 20x` in `ops30` at `18b` (`transfers_to_prime_field_fp = false`). `12/12` planted smooth-divisor positive controls pass `100%`. `[pcc:unverified]`

## Lean 4 Predictions

- **P-L1:** `lean/WeilTorelliDihedralPrym.lean` builds cleanly under `leanprover/lean4:v4.34.1` with `>= 32` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only. `[pcc:unverified]`

## Falsifiers

- **F1 (Arm A Torelli Refutation):** Any irreducible `{t_E, -t_E}` twist pair over `F_2` or `F_3` with `0` smooth genus-3 curves (hyperelliptic or plane quartic) in BOTH `t_E` and `-t_E` refutes the `IDEA-20261024-a29e53` genus-3 Torelli-plus-Serre claim.
- **F2 (Arm B Same-Field Sub-Rho Breakthrough):** Either (a) `phi^*(E(F_p))` achieves a statistically persistent `> 2x` smooth-divisor splitting excess that grows with `p`, OR (b) `bielliptic_g2_jac_ic` or `s3_trigonal_g2_jac_ic` beats `cyclefree_pollard_rho` in median `ops30` at `18b` or achieves OLS exponent `< 0.70` (with 95% CI upper bound `< 0.75`).
