# Preregistered Predictions: `PRIME-WEAKCLASS-INSTRUMENT-CALIBRATION-20261225`

Frozen in Commit 1 prior to executing any measurement or producing any empirical data. All quantitative targets carry `[pcc:unverified]`.

## Curve Panel & A/A Null Calibration

- **P0.1 (Strictly prime-order matched panel):** All `240` curves (`48` each in Classes A, B, C, D, and `D_AA`) pass exact `O(p)` Legendre order verification with prime `N = #E(F_p)` (`0` cofactor curves, `0` subgroup-order mismatch); Class A has `48/48` `t_E = 1`; Class B has `48/48` `ord_N(p) in {3, 4, 6}` (`16` each); Class C has `48/48` `j = 0, p == 1 mod 3, ord_N(p) > 20`; Classes D and `D_AA` have `96/96` `j != 0, 1728, t_E != 1, ord_N(p) > 20` [pcc:unverified].
- **P0.2 (Clean A/A null calibration):** Across all coordinate/spectral/sumset comparisons of `D_AA` (`48` curves) vs Class D (`48` curves) on I1 (`L = 10, 12`), I2, I3, and I4, zero cells reject at `p < 0.01` (`|t| < 2.7`, two-sided AUC `<= 0.65`) [pcc:unverified].

## Instrument I1 — Non-Saturated QTT / MPS Middle-Bond SVD Rank

- **P1.1 (Proven non-saturation & positive control separation):** At `L = 12` (`64 x 64`, `chi_max = 64`), the synthetic rank-`<= 4` structured control achieves exact `r_eff <= 4.0` (`E_4 == 1.000`) and the periodic-4 control achieves `r_eff == 1.000`, whereas `random_perm_null` sits strictly interior (non-saturated) at `r_eff in [34.0, 44.0]` out of `64` (`S_vN in [3.50, 3.80]` vs saturation `ln 64 = 4.159`, `> 100 sigma` separation from the rank-`<= 4` control) [pcc:unverified].
- **P1.2 (Complete natural-class blindness on I1):** Across `L = 10` (`48` curves/class) and `L = 12` (`40` curves/class, zero wrap), Classes A, B, C, and D are all statistically indistinguishable from Class D and from `random_perm_null` (`|t| < 2.7`, permutation `p > 0.01`, `r_eff` ratio to null in `[0.97, 1.03]`) [pcc:unverified].

## Instrument I2 — Character-Sum Maximum `max_{a != 0} |C_E(a)| / sqrt(p)`

- **P2.1 (Exactness & blindness for Classes A, B, and non-`zeta` Class C):** Bluestein vs direct DFT max error `< 1e-7` across all `240` curves. Classes A, B, and Class C (`B_int` / `B_rand`) vs Class D are strictly blind (`|t| < 2.7`, permutation `p > 0.01`, tight `80%`-power MDE `< 0.12` in `max |C_E| / sqrt(p)`) [pcc:unverified].
- **P2.2 (Massive `zeta_3`-stable FB detection on Class C):** On Class C (`48` curves) with `zeta_3`-stable factor base `B_zeta`, `max_{a != 0} |C_E(a)| / sqrt(p)` exhibits a massive, cleanly detected symmetry shift (`p < 1e-6`, `|t| > 5.0` vs Class D and paired vs Class C `B_rand`) driven by exact `6`-fold spectral collapse (`corr_3(C_E) == 1.000000` on `48/48` curves vs `|corr_3| < 0.15` on `B_rand` / `B_int`) [pcc:unverified].

## Instrument I3 — Low-Degree Polynomial Evaluation Rank

- **P3.1 (Complete blindness on natural classes, `100%` detection on algebraic controls):** All `240/240` natural-class curves with random secret scalar `k` and `25` relation-free Sidon multipliers achieve full exact `F_p` rank `21/21` (`d = 5`); planted controls detect `100%` of curves (`k = 2` doubling map rank `<= 18/21`, planted quadratic rank `<= 11/21`, Class C `k = lambda` CM scalar exact rank `6/21`) [pcc:unverified].

## Instrument I4 — `m = 2` `x`-Keyed Sumset / Decomposition Yield (`48` Curves/Class)

- **P4.1 (Exact null for Classes A, B, and non-`zeta` Class C):** Under small-`x` interval factor base `B_x` (`|B| ~ sqrt(p)`) vs matched `B_rand`, Classes A, B, C (`B_x`), D, and `D_AA` all exhibit coverage ratio `cov(B_x)/cov(B_rand) in [0.98, 1.02]` and self-decomposition (`3`-relation) yield ratio `Y_self(B_x)/Y_self(B_rand) in [0.95, 1.05]` with zero Class A/B/C(`B_x`) vs D separation (`p > 0.01`) [pcc:unverified].
- **P4.2 (Exact `zeta_3`-orbit excess & trivial-relation isolation on Class C `B_zeta`):** On Class C (`48` curves) with `B_zeta`, `Y_self(B_zeta) / Y_self(B_rand)` exhibits a massive excess (`>= 1.25x`, permutation `p < 1e-6`) and `100.0%` exact orbit-multiplicity equivariance `r_{B+B}(lambda * q) == r_{B+B}(q)`. Subtracting the exact `4 * |B_zeta|` deterministic horizontal-line identities `P + phi(P) + phi^2(P) = O` collapses the non-trivial yield ratio straight back to `in [0.95, 1.05]`, proving zero asymptotic speedup beyond the constant `sqrt(3)`/`sqrt(6)` quotient [pcc:unverified].

## Instruments I5 & I6 — Explicit Algebraic-Geometry Detectors

- **P5.1 (Exact `100%` Smart detection on Class A, `0%` false positives):** I5 detects `48/48` (`100.0%`) Class A curves with `48/48` verified live `[k_rec] P == Q` solves and `0/144` (`0.0%`) false positives on Classes B, C, D (`0/192` with `D_AA`) [pcc:unverified].
- **P5.2 (Exact `100%` MOV Tate detection on Class B, `0%` false positives):** I6 detects `48/48` (`100.0%`) Class B curves with `48/48` exact `ord_N(p) in {3, 4, 6}`, `48/48` exact bilinear Miller–Tate transfers `e_N(Q, R) == e_N(P, R)^k` in `F_{p^k}^*`, `48/48` verified live `F_{p^k}^*` BSGS recoveries `[k_rec] P == Q`, and `0/144` (`0.0%`) false positives on Classes A, C, D (`0/192` with `D_AA`) [pcc:unverified].

## Panel 4 — Core Lean 4 Formalization

- **P6.1 (Zero-dep Lean 4 `v4.34.1` formalization):** `lean/WeakClassInstrumentCalibration.lean` builds cleanly in `< 15 s` with `>= 55` constructive proved theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
