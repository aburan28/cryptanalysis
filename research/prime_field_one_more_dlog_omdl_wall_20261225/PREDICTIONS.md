# Preregistered Predictions: `PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225`

Frozen in Commit 1 prior to executing any experiment. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Composite CRT Packing & Dependent-Target Collapse)

- **P1.1 (Composite CRT `1 -> 4` OMDL Break):** Across all `24` composite-order curves (`14b..22b`, `#E = r_1 * r_2 * r_3 * r_4` with `4` distinct primes), packing `R = sum_{j=1}^4 [#E / r_j] Q_j` and issuing `1` single `DLOG` oracle query recovers `24/24` (`100.0%`, `96/96` residues) exact target residues `k_j mod r_j` (`[k_{j,rec}]G_j == [#E/r_j]Q_j`) in `O(1)` (`0` Pollard rho steps) [pcc:unverified].
- **P1.2 (Linearly Dependent `q -> q + 1` Collapse):** Across all `28` prime-order `E(F_p)` curves (`12b..18b`) and `q in {2, 4, 8}` (`84/84` instances, `476/476` keys), `q` oracle queries recover all `q + 1` keys in `O(q)` field operations (`100.0%` verified `[k_rec]G == Q_i`) [pcc:unverified].

## Panel 2 — Positive Control B (Exact Adaptive `q x (q + 1)` Linear-Oracle Reduction)

- **P2.1 (Exact Rank-Nullity Rigidity):** Across all `140/140` `(curve, q)` instances (`28` curves x `q in {1, 2, 4, 8, 16}`), exact `F_N` Gauss–Jordan elimination on adaptive full-rank queries `A * k = y - b (mod N)` yields exact `rank(A) == q` (`140/140`), exact `1`-dimensional nullspace `v != 0` (`A * v == 0 mod N`, `140/140`), and exact single-challenge reduction `Q_eff = Q_{i*} - [k_{0,i*}]G` whose solution `t` reconstructs ALL `q + 1` keys identically (`140/140`, `100.0%` verified `[k_{rec,i}]G == Q_i`) [pcc:unverified].
- **P2.2 (Cubic Elimination Scaling):** Measured `F_N` elimination field operations grow as `Theta(q^3)` across `q in {1, 2, 4, 8, 16}` while the reduced single-challenge scalar `t_true / N` stays uniform on `[0, 1)` (sample mean in `[0.42, 0.58]`) [pcc:unverified].

## Panel 3 — Core Cold Prime-Field `E(F_p)` Audit

- **P3.1 (Zero Cross-Key Leakage across `28,000` Trials):** Across `28,000` cold `(Q_1..Q_{16}, k_1..k_{16}) -> k_{17}` trials on `28` prime-order curves (`12b..18b`), all four cross-key predictors (`nn_x`, `lin_reg`, `quad_reg`, `diff_ratio`) land at `AUC in [0.493, 0.507]` and Miller–Madow bias-corrected `MI_bc <= 0.0002` bits, whereas the calibrated affine positive control separates cleanly at `AUC >= 0.99` and `MI_bc >= 0.90` bits [pcc:unverified].
- **P3.2 (Known-Key Pool `q = 64` Walk-Seeding Invariance):** Across `28` cold prime-order curves (`112/112` verified solves per arm), `known_64keys_seeded_rho` is statistically invariant to `cold_rho_w16_q0` (`mean ratio in [0.88, 1.12]`, `|Welch Z| < 2.0`, OLS exponents both in `[0.44, 0.56]`) [pcc:unverified].

## Panel 4 — End-to-End Live Benchmarks

- **P4.1 (Head-to-Head 5-Arm Verdict):**
  - `composite_crt_1query_omdl_control`: `24/24` verified `4`-target solves from `1` query (`O(1)`).
  - `cold_rho_w16_q0`: `112/112` verified, OLS slope in `[0.44, 0.56]`, `O(1)` RAM.
  - `cold_omdl_q16_after_elim_rho`: `112/112` verified full `17`-key recoveries (`1,904/1,904` target keys), OLS slope in `[0.44, 0.56]`, group-op ratio vs `cold_rho_w16_q0` in `[0.88, 1.12]` (`|Welch Z| < 2.0`), plus measured `O(q^3)` elimination overhead.
  - `known_64keys_seeded_rho`: `112/112` verified, OLS slope in `[0.44, 0.56]`, ratio vs `cold_rho_w16_q0` in `[0.88, 1.12]` (`|Welch Z| < 2.0`).
  - `known_key_interp_probe`: `0/28` cold exact recoveries from `16`-point `x`-coordinate interpolation [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-Dep Lean 4 Formalization):** `lean/OneMoreDlogRankRigidityWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
