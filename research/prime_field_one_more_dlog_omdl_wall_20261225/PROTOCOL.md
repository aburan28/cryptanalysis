# Protocol: Wave 88B — Prime-Field One-More Discrete Logarithm (`OMDL`) Rank-Nullity Rigidity Wall & Known-Key Invariance Audit (`PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225`)

- **Study ID:** `PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225`
- **Experiment ID:** `EXP-POMD-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_one_more_dlog_omdl_wall_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

This study investigates the exact algebraic boundary separating composite-order / linearly-dependent One-More Discrete Logarithm (`OMDL`, Bellare–Palacio / Bauer–Fuchsbauer–Loss) collapses from prime-order `E(F_p)` rank-nullity rigidity [pcc:unverified]:

> Why can a **single** `DLOG` oracle query simultaneously recover `m = 4` independent target keys on a composite-order curve `#E = prod_{j=1}^4 r_j` via CRT subgroup packing, and why do `q` oracle queries solve `q + 1` linearly dependent targets in `O(1)`, YET on a **prime-order** `E(F_p)` curve, receiving **`q` arbitrary adaptive `DLOG` oracle answers** (or holding `q = 64` already-solved keys `(Q_i, k_i)` on the exact same curve) leaves the `(q + 1)`-th challenge locked at full **`Omega(sqrt(N))`** with **`1.00x`** identical work [pcc:unverified]?

We evaluate this question across five preregistered panels implemented in zero-dependency `#![forbid(unsafe_code)]` Rust and zero-dependency core Lean 4 (`v4.34.1`) [pcc:unverified].

## 2. Curve Ensembles

All curves are deterministically generated from `SEEDS.json` using `splitmix64-v1` and exact Shanks–Mestre (`O(p^{1/4})`) order certification with explicit prime-factor order verification:

1. **Composite-Order Ensemble (`24` curves, `14b..22b`):**
   - Bit schedule: `4` curves at `14b` and `5` curves each at `16b, 18b, 20b, 22b` (`24` total).
   - Every curve has exact squarefree order `#E(F_p) = M = r_1 * r_2 * r_3 * r_4` where `r_1 < r_2 < r_3 < r_4` are `4` distinct primes (hence `E(F_p) ~= Z/M Z` is strictly cyclic), with a verified generator `G` of exact order `M` (`[M]G == O` and `[M/r_j]G != O` for all `j = 1..4`).
2. **Cold Prime-Order Ensemble (`28` curves, `12b..18b`):**
   - Bit schedule: `7` curves at each `b in {12, 14, 16, 18}` (`28` total; `5` generic `A != 0, B != 0` and `2` `j = 0` `A = 0, B != 0` per bit size).
   - Every curve has strictly prime order `N = #E(F_p)` (cofactor `h = 1`, non-anomalous `N != p`), with verified generator `G` of exact order `N`.

## 3. Panel Designs

### 3.1 Panel 1 — Positive Control A (Composite CRT Packing Collapse & Linearly Dependent Target Collapse)

- **A1 (Composite-Order CRT Packing, `24` curves `14b..22b`):**
  - Sample `4` independent challenges `Q_1 = [k_1]G, ..., Q_4 = [k_4]G` with `k_j in {1..M-1}` (and subgroup generators `G_j = [M/r_j]G` of exact prime order `r_j`, subgroup projections `P_j = [M/r_j]Q_j = [k_j mod r_j]G_j`).
  - Pack all `4` independent targets into **one** point `R = sum_{j=1}^4 [M / r_j] Q_j` and submit **1 single `DLOG` oracle query** `y = dlog_G(R)`.
  - Recover all `4` residues simultaneously via `k_{j,rec} = y * ((M / r_j)^{-1} mod r_j) mod r_j` and verify `[k_{j,rec}]G_j == [M/r_j]Q_j` and `k_{j,rec} == k_j mod r_j` on all `24/24` curves (`96/96` target residues, `1 < 4` queries -> live `OMDL` break) [pcc:unverified].
- **A2 (Linearly Dependent Targets on Prime-Order `E(F_p)`, `28` curves `12b..18b`, `q in {2, 4, 8}`):**
  - Across `28 * 3 = 84` `(curve, q)` instances, generate `q` independent targets `Q_1, ..., Q_q` and `Q_{q+1} = sum_{i=1}^q [c_i]Q_i + [c_0]G`.
  - Submit `q` oracle queries `y_i = dlog_G(Q_i)`, compute `k_{q+1,rec} = (c_0 + sum c_i y_i) mod N` in `O(q)` scalar operations, and verify `[k_{i,rec}]G == Q_i` for all `q + 1` targets (`84/84` instances, `476/476` target keys) [pcc:unverified].

### 3.2 Panel 2 — Positive Control B (Exact Adaptive `q x (q + 1)` Linear-Oracle Reduction on Prime-Order `E(F_p)`)

- Across `28` cold prime-order `E(F_p)` curves (`12b..18b`) and `q in {1, 2, 4, 8, 16}` (`140` `(curve, q)` instances):
  - Generate `q + 1` independent cold targets `Q_1, ..., Q_{q+1}`.
  - Issue `q` **adaptive** full-rank linear queries `R_j = sum_{i=1}^{q+1} [A_{j,i}]Q_i + [b_j]G` (`j = 1..q`), where row `j` depends adaptively on prior oracle answers `y_1..y_{j-1}` (with linear independence mod `N` enforced) and `y_j = dlog_G(R_j)` is verified `[y_j]G == R_j`.
  - Perform exact `F_N` Gauss–Jordan elimination on `A * k = y - b (mod N)`:
    - Certify exact `rank(A) == q` and exact `1`-dimensional nullspace `k = k_0 + t * v (mod N)` (`v != 0`, `A * v == 0 mod N`, `v_{i*} != 0` at pivot/free index `i*`) on `140/140` instances [pcc:unverified].
    - Form the reduced single challenge `Q_eff = Q_{i*} - [k_{0, i*}]G` (whose exact unknown scalar is `t * v_{i*} mod N`, uniformly distributed over `F_N`), solve `Q_eff` via `W = 16` negation Pollard rho, recover `t_rec = dlog_G(Q_eff) * v_{i*}^{-1} mod N`, reconstruct all `q + 1` keys `k_rec = k_0 + t_rec * v mod N`, and verify `[k_{rec, i}]G == Q_i` for all `i = 1..q+1` (`140/140` instances, `100.0%`) [pcc:unverified].
    - Measure exact `F_N` field operations in Gauss–Jordan elimination (`O(q^3)` scaling across `q in {1, 2, 4, 8, 16}`).

### 3.3 Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (Zero Cross-Key Leakage & Known-Key Pool Walk-Seeding Invariance)

- **3A. Zero Cross-Key Leakage (`28,000` Cold `(Q_1..Q_{16}, k_1..k_{16}) -> k_{17}` Trials):**
  - Across `28` cold prime-order curves x `1,000` trials (`28,000` cold trials), sample `16` solved pairs `(Q_1, k_1), ..., (Q_{16}, k_{16})` and a fresh `17`-th cold challenge `(Q_{17}, k_{17})` on the exact same curve `E(F_p)`.
  - Evaluate four coordinate-based cross-key predictors for both MSB (`2*k_{17} >= N`) and LSB (`k_{17} & 1`) of `k_{17}`:
    1. `nn_x`: nearest-neighbor `x`-coordinate lookup `k_{i*}`.
    2. `lin_reg`: OLS linear regression `a * x + b` over the `16` pairs evaluated at `x(Q_{17})`.
    3. `quad_reg`: OLS quadratic regression `c_2 x^2 + c_1 x + c_0` over the `16` pairs evaluated at `x(Q_{17})`.
    4. `diff_ratio`: nearest-pair coordinate-difference ratio interpolation `k_{i_1} + ((x_{17} - x_{i_1}) / (x_{i_2} - x_{i_1})) * (k_{i_2} - k_{i_1})`.
  - Compute exact ROC `AUC` and Miller–Madow bias-corrected mutual information `MI_bc` (`8` bins, in bits) across all `28,000` trials, alongside a calibrated affine-secret positive control (`k_i = (a * x_i + b) mod N` / ordered linear control) verifying `AUC >= 0.99` and `MI_bc >= 0.90` bits when cross-key structure exists [pcc:unverified].
- **3B. Known-Key Pool (`q = 64` Solved Keys) Walk-Seeding Test:**
  - Across `28` cold prime-order curves x `4` seeds (`112` solves per arm), compare standard `q = 0` `W = 16` `<-1>`-Pollard rho (`cold_rho_w16_q0`) against `known_64keys_seeded_rho`, where all `W = 16` step offsets and the starting point are constructed from `q = 64` pre-solved keys `(Q_1, k_1), ..., (Q_{64}, k_{64})` on the exact same curve `E(F_p)`.
  - Verify `112/112` (`100%`) `[k_rec]G == Q_{65}` on both arms, OLS scaling exponents (`~0.50`), mean normalized-step ratio `steps / sqrt(N)` (`~1.00x`), and two-sample Welch `Z` (`|Z| < 2.0`) [pcc:unverified].

### 3.4 Panel 4 — End-to-End Live Benchmarks (`28` Prime-Order Curves `12b..18b` & `24` Composite Curves `14b..22b`)

Compare five arms head-to-head on identical seeded instances (`100%` `[k_rec]G == Q` checked):
1. `composite_crt_1query_omdl_control`: `24/24` verified `4`-target solves from `1` oracle query (`O(1)`).
2. `cold_rho_w16_q0`: `112/112` verified solves (`OLS ~ 0.50`, `O(1)` RAM).
3. `cold_omdl_q16_after_elim_rho`: `112/112` verified full `17`-key recoveries (`1,904/1,904` target keys) after `16` adaptive oracle queries + `F_N` Gauss–Jordan elimination + `W = 16` negation Pollard rho on `Q_eff` (`OLS ~ 0.50`, `~1.00x` group-op work vs `q = 0`, plus exact `O(q^3)` elimination overhead).
4. `known_64keys_seeded_rho`: `112/112` verified solves (`OLS ~ 0.50`, `~1.00x` ratio vs `q = 0`).
5. `known_key_interp_probe`: `16`-point `x`-coordinate interpolation (`F_p` degree-15 Lagrange + OLS linear/nearest-neighbor) attempting cold recovery of `Q_{17}` on `28` curves (`0/28` exact recoveries) [pcc:unverified].

### 3.5 Panel 5 — Core Lean 4 Formalization

- File: `research/prime_field_one_more_dlog_omdl_wall_20261225/lean/OneMoreDlogRankRigidityWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, no custom `axiom`, no `native_decide`, `< 15 s` build.
- Proves: (i) Kernel-Translation Underdetermination & Coordinate Bijection (`F -> F`), (ii) Known-Key Generator-Collapse Theorem (`q + 2` generators collapse identically to `{G, Q_new}`), (iii) Dependent-Target `q -> q + 1` Collapse, (iv) Composite CRT `2`-way and `4`-way `1`-Query Packing vs Prime Indivisibility Dichotomy, and (v) OMDL Residual Entropy & `Omega(sqrt(N))` Accounting [pcc:unverified].

## 4. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen in Commit 1 and never modified thereafter.
- Any failed `[k_rec]G == Q` verification in Panels 1–4, any rank mismatch (`!= q`) or nullspace residual (`A * v != 0`) in Panel 2, or any failure of the composite CRT (`24/24`) or dependent-target (`84/84`) or Panel 3A affine positive controls invalidates the study.
- Every empirical number, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
