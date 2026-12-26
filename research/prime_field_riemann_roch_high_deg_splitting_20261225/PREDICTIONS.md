# Preregistered Predictions (`EXP-PRRD-001`)

**Study ID:** `PRIME-RIEMANN-ROCH-HIGH-DEGREE-SPLITTING-DIVISOR-EC-20261225`  
**Frozen Before Code Execution (Commit 1)**

All quantitative predictions below are preregistered empirical expectations and carry `[pcc:unverified]`.

## P1 — Panel 1: Exact `L(m(O))` & Higher-Multiplicity Abel–Jacobi Calibration (Positive Control A)
- Across `24` cold prime-order `E(F_p)` curves (`12b..18b`), all `2,880/2,880` (`100.0%`) Riemann–Roch functions across `m in {3, 4, 5, 6, 8}` and all `12` multiplicity patterns (`(1,1,1)`, `(2,1)`, `(1,1,1,1)`, `(2,1,1)`, `(2,2)`, `(3,1)`, `(1^5)`, `(2,2,1)`, `(1^6)`, `(2,1,1,1,1)`, `(1^8)`, `(3,2,2,1)`) plus all `480/480` (`100.0%`) `Q`-shifted `L((Q)+(m-1)(O))` functions satisfy exact polynomial norm division (zero remainder) and exact Abel–Jacobi zero-sum identity (`3,360/3,360` = `100.0%` > `2,400/2,400`) `[pcc:unverified]`.

## P2 — Panel 2: Genus-`3` Hyperelliptic `Jac(C_3)` Sub-Rho Positive Control (Positive Control B)
- On `12/12` prime-order genus-`3` hyperelliptic curves `C_3: y^2 = f_7(x)` (`p` in `5b..8b`, `|Jac(C_3)|` in `14.5b..23.5b`):
  - Exact genus-`3` Riemann–Roch dimension `dim L(m(O)) = m - 2` (`m >= 6`) and exact Weierstrass gap set `{1, 3, 5}` verify on `12/12` curves `[pcc:unverified]`.
  - Live Gaudry–Thériault Mumford index calculus recovers `12/12` (`100.0%`) exact discrete logarithms `[k_rec]G == Q` with strictly sub-rho OLS slope `< 0.42 << 0.50` in `log2 |Jac(C_3)|` (both in Cantor group ops and total field ops), beating matched `Jac(C_3)` Pollard rho (`12/12` verified, OLS slope in `[0.44, 0.58]`) on the larger `7b..8b` rungs `[pcc:unverified]`.

## P3 — Panel 3A & 3C: Cold `E(F_p)` 1-Residual Uniformity, `O(m^3)` Cost Blowup, & Zero Leakage
- Across `28` cold prime-order curves (`12b..18b`) and `44,800` Riemann–Roch functions (`8` `(m, pattern)` families x `200` trials/curve) with `|B| = floor(sqrt(N))`:
  - Every family hits `B` at exact uniform rate `|B| / N`, with pooled ratio `obs / exp` in `[0.80, 1.20]` (overall pooled ratio in `[0.90, 1.10]`), and `0/28` curves show statistically significant enrichment (`z > 3.0`) `[pcc:unverified]`.
  - Per-trial linear-system + norm-division field ops climb strictly with degree `m`: `m = 3 < 4 < 5 < 6 < 8`, producing `Omega(m^3 * N)` total harvest work `[pcc:unverified]`.
  - Feature-vs-hit leakage is null: `|AUC - 0.50| <= 0.03` and bias-corrected mutual information `MI_bc <= 0.010` bits `[pcc:unverified]`.

## P4 — Panel 3B: `s = 2` Free-Zero Subspace Quadratic Splitting Collapse
- Across `28` cold curves x `m in {4, 6}` x `24,000` `lambda` samples (`1,344,000` total trials), residual quadratic `q_2(x; lambda)` splits over `F_p` at rate `0.500 +/- 0.010` with `100.0%` Abel–Jacobi verification on every split pair, and simultaneous `B`-membership `(P_{m-1} in B AND P_m in B)` matches exact quadratic suppression `(|B|/N)^2 / 2` with pooled `obs / exp` in `[0.65, 1.45]` (strictly worse than `s = 1` by factor `|B| / (2 N) ~ 1 / (2 sqrt(N))`) `[pcc:unverified]`.

## P5 — Panel 4: End-to-End Live Benchmarks
- `cold_ec_pollard_rho_w16_neg` verifies `112/112` (`100.0%`) live solves across `28` curves (`4` targets/curve) with OLS slope in `[0.44, 0.58]` and `O(1)` memory `< 2,048` bytes `[pcc:unverified]`.
- `cold_ec_rr_m3_ic_harvest` (`28/28` live full `|B|`-relation harvest) exhibits OLS slope in `[0.92, 1.08]` (`Omega(N)`) and loses to Pollard rho on `28/28` curves `[pcc:unverified]`.
- `cold_ec_rr_m6_tangency_ic_harvest` (`28/28` live full `|B|`-relation harvest) exhibits OLS slope in `[0.92, 1.08]` (`O(m^3 * N)`) and loses strictly to BOTH Pollard rho and `m = 3` on `28/28` curves `[pcc:unverified]`.
- `cold_ec_rr_s2_subspace_harvest` (`28/28` curves at optimal `B_opt = round(N^{2/3})`, `32` live verified `s = 2` relations/curve = `896` verified) exhibits OLS slope in `[1.22, 1.45]` (`Omega(N^{4/3})`) and loses worst on `28/28` curves `[pcc:unverified]`.

## P6 — Panel 5: Core Lean 4 Formalization
- `lean/RiemannRochHighDegSplittingEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, and `#print axioms` restricted to `[propext, Quot.sound]` only `[pcc:unverified]`.

## Falsification Criteria
Any of the following falsifies the obstruction thesis:
1. Any curve in Panel 3A exhibits reproducible enrichment (`obs / exp > 1.25` with `z > 3.5` across fresh seeds) for any degree `m`, tangency pattern, or `Q`-shift `[pcc:unverified]`.
2. Any `E(F_p)` Riemann–Roch harvest track (`m = 3`, `m = 6` tangency, or `s = 2` subspace) achieves OLS scaling slope `< 0.85` or beats matched Pollard rho in field ops on `16b..18b` curves `[pcc:unverified]`.
3. Positive controls fail (Panel 1 `< 100%` Abel–Jacobi parity or Panel 2 `Jac(C_3)` fails `12/12` recovery or fails `OLS < 0.42`) `[pcc:unverified]`.
