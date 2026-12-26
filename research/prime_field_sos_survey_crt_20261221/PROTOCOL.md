# Protocol: Exact Rational Sherali–Adams / SoS Moment Hierarchies, Survey Propagation Decimation, and Multi-Curve CRT Semaev (`SOS-SHERALI-ADAMS-AND-SURVEY-CRT-20261221`)

- **Study ID:** `SOS-SHERALI-ADAMS-AND-SURVEY-CRT-20261221`
- **Branch:** `research/prime-sos-survey-crt-20261221`
- **Directory:** `research/prime_field_sos_survey_crt_20261221/`
- **Leads Evaluated:** `LEAD-ICE-semaev-sos-lasserre` (`G33-008`), `IDEA-20261109-c6732a` (Sherali–Adams level growth on bit-blasted arithmetic / interval PDP gadgets), `LEAD-ICE-survey-propagation-semaev` (`G33-005`), and `LEAD-TRF-crt-semaev-joint` (`G33-011`) `[pcc:unverified]`.
- **Standing:** Public synthetic toy prime-field elliptic curves only (`p <= 4099`) `[pcc:unverified]`. Every empirical number, ratio, slope, count, or finding carries `[pcc:unverified]`. Zero `PCC-*` claims are minted `[pcc:unverified]`.

## 1. Research questions

This protocol closes the four remaining open/unexamined prime-field leads from `prime-field-lead-audit-20261214.md` and `PR #3183`:

1. **Part A (`G33-008` + `IDEA-20261109-c6732a`):**
   - Does exact rational Sherali–Adams (`SA_d`) refute bit-blasted mod-`p` carry-parity / bounded-box `S_3` decomposition instances across bit-widths `n in {5, 6, 7, 8, 9, 10, 11}` (`p in {31, 61, 127, 251, 347, 509, 1021}`, `10` UNSAT instances per bit-width) at bounded level `l*(n) <= 3`, or does the exact minimum refutation level `l*(n)` grow linearly with `n` (`l*(n) = Theta(n)`) `[pcc:unverified]`?
   - In the previously undecided `p = 347` (`9`-bit prime / `11`-bit carry-product register) bounded-box `m = 3` (`|V| in {6, 8, 10}`) UNSAT Semaev cell, when solved in exact rational arithmetic (`BigInt` / `i128` rational Simplex + exact rational `LDL^T` moment-cone PSD check, `0` floating-point solver censorship), do valid degree-4 and degree-6 Sherali–Adams / Boolean SoS pseudoexpectations `tilde{E}` exist on UNSAT targets across one-hot, binary, and unary domain encodings, and how does the moment-matrix size `C(N_{vars}, <= d)` compare against direct `C(|V| + 2, 3)` enumeration `[pcc:unverified]`?
2. **Part B (`G33-005` / `LEAD-ICE-survey-propagation-semaev`):**
   - Do Warning Propagation (WP), Belief Propagation (BP), and Survey Propagation (SP) message-passing with guided decimation recover planted witnesses without backtracking on CNF-encoded prime-field `m = 3` Semaev decomposition instances (`p in {101, 251, 347, 1009}`, `|V| in {8, 12, 16}`, `15` planted SAT + `15` random UNSAT per cell, calibrated against `30` planted random `3`-SAT positive controls at clause-to-variable ratio `alpha = 3.8`), and how do charged message-passing + residual CDCL operations compare against direct `S_3` enumeration `[pcc:unverified]`?
3. **Part C (`G33-011` / `LEAD-TRF-crt-semaev-joint`):**
   - Given `J in {2, 3}` independent prime-order elliptic curves `E_1/F_{p_1}, ..., E_J/F_{p_J}` (`r_1 < r_2 < r_3`, pairwise coprime orders) sharing the same unknown scalar `k` (`Q_j = [k] G_j`), does simultaneous multi-curve CRT Semaev (`joint_crt_semaev`) beat single-curve `independent_max_rho` (`min_j sqrt(min(W, r_j))`) in the non-wrapping regime `0 <= k < W <= r_1` or `sequential_crt_kangaroo_bsgs` (`sqrt(r_1) + sqrt(ceil(W / r_1))`) in the wrapped regime `W > r_1`, or does simultaneous smoothness decay as `prod_{j=1}^J p_{hit, j}` `[pcc:unverified]`?

## 2. Frozen experimental arms and cost accounting

### Part A: Exact rational Sherali–Adams (`SA_d`) & Boolean Lasserre/SoS (`SoS_d`)

All linear and semidefinite feasibility checks use exact reduced rational arithmetic (`Rat` with `i128` fast path and `BigInt` arbitrary-precision fallback; sparse exact RREF, exact rational cutting-plane Phase-I Simplex with exhaustive `d`-subset non-negativity certificate verification `mu_J(alpha) >= 0`, and exact rational `LDL^T` pivot decomposition checking positive semidefiniteness `M_r(tilde{E}) >= 0` with zero numerical tolerances) `[pcc:unverified]`.

- **Arm A1 (`IDEA-20261109-c6732a` Bit-Width Ladder, `n in {5, 6, 7, 8, 9, 10, 11}`):**
  - Paired ladder `(n, p) in {(5, 31), (6, 61), (7, 127), (8, 251), (9, 347), (10, 509), (11, 1021)}`, `10` deterministic seeded UNSAT curve/target pairs `(E_s / F_p, R_s)` per `(n, p)` (`70` UNSAT instances total) plus `2` planted SAT positive controls per `(n, p)` (`14` SAT controls) `[pcc:unverified]`.
  - Two paired bit-blasted sub-families evaluated on every `(n, p, s)` cell:
    1. `carry_parity_pdp`: `n`-bit modular carry-parity arithmetic gadget derived from `(E_s / F_p, R_s)` with balanced parity-carry windows of register half-width `k(n) = floor(n / 2) + 2` (`k(n) in {4, 5, 5, 6, 6, 7, 7}` for `n = 5..11`) and inconsistent global mod-`2` carry charge on UNSAT instances (consistent charge on planted SAT controls), together with a constant-width `3`-CNF Tseitin carry-graph ladder (`w = 3` clauses only) `[pcc:unverified]`.
    2. `bounded_box_s3_bitplane`: `n`-bit bounded-box `S_3` index space `(u_1, u_2, u_3) in {0, 1}^{n_1} x {0, 1}^{n_2} x {0, 1}^{n_3}` (`n_1 + n_2 + n_3 = n`) on `E_s / F_p`, encoded as the union over residue bit-planes `t in {0, ..., ceil(log_2 p) - 1}` of minimal prime-implicant CNF clauses for `bit_t(f_4(x_1(u_1), x_2(u_2), x_3(u_3), x_{R_s}) mod p) == 0` `[pcc:unverified]`.
  - Primary metric: exact minimum Sherali–Adams refutation level `l*(n) = min {d >= 1 : SA_d text{ is infeasible}}`, OLS slope of `l*(n)` vs `n`, and moment-basis size `C(n, <= l*(n))` vs `2^n` direct box evaluations `[pcc:unverified]`.

- **Arm A2 (`G33-008` Exact `p = 347`, `m = 3`, `|V| in {6, 8, 10}` Degree-4 / Degree-6 Pseudoexpectation Cell):**
  - `5` seeded UNSAT targets + `2` planted SAT controls per `|V| in {6, 8, 10}` on ordinary curves over `F_{347}` (`15` UNSAT + `6` SAT instances) across three domain encodings of `(x_1, x_2, x_3) in V^3`: `one_hot` (`N_x = 3 |V|`), `binary` (`N_x = 3 ceil(log_2 |V|)`), and `unary` (`N_x = 3 (|V| - 1)`) `[pcc:unverified]`.
  - Evaluated at degrees `d in {4, 6}` on:
    1. **Integer-quotient coupled Semaev polynomial system (`deg = 4`):** `f_3(x_1, x_2, z) - 347 Q_1 = 0` and `f_3(x_3, x_R, z) - 347 Q_2 = 0` (`9`-bit `z`, binary quotient witnesses `Q_1, Q_2`), testing exact rational `SA_4` / `SoS_4` (`M_2 >= 0` via exact `LDL^T`) and eliminated `f_4(x_1, x_2, x_3, x_R) - 347 Q = 0` (`deg = 12 > 6`, testing `SA_4`, `SoS_4`, `SA_6`, `SoS_6` with exact `LDL^T` on `M_2, M_3`) `[pcc:unverified]`.
    2. **Quotient-eliminated `9`-bit intermediate-`z` split-Semaev moment hierarchy (`d in {1, 2, 3, 4, 5, 6}`):** exact rational Simplex + exact `LDL^T` PSD check testing the minimum degree `d_z*` separating `Z_{12} = {z in F_{347} : exists x_1, x_2 in V, f_3(x_1, x_2, z) = 0 mod 347}` from `Z_3 = {z in F_{347} : exists x_3 in V, f_3(x_3, x_R, z) = 0 mod 347}` in `{0, 1}^9` `[pcc:unverified]`.
  - Cost comparison: exact moment dimension `C(N_{vars}, <= d)` and PSD matrix order `C(N_{vars}, <= d/2)` vs direct unordered `S_3` enumeration `C(|V| + 2, 3)` `[pcc:unverified]`.

### Part B: Survey Propagation, Belief Propagation & Decimation on Semaev-SAT CNF (`G33-005`)

- **Grid:** `p in {101, 251, 347, 1009}` x `|V| in {8, 12, 16}` (`12` cells); partitioned `3`-slot factor base `V = V_1 sqcup V_2 sqcup V_3` (`|V_1| + |V_2| + |V_3| = |V|`, sizes `(3,3,2)`, `(4,4,4)`, `(6,5,5)`); `15` planted SAT (`R = P_1^* + P_2^* + P_3^*`) + `15` random UNSAT (`R in E(F_p)` with zero `V_1 x V_2 x V_3` decompositions) per cell (`360` Semaev-CNF instances) `[pcc:unverified]`.
- **CNF compiler:** Bit-blasted `3`-CNF circuit encoding slot selection `(P_1, P_2, P_3) in V_1 x V_2 x V_3`, `b_p`-bit Weierstrass chord slope `lambda_1` (`lambda_1 (x_2 - x_1) = p q_1 + (y_2 - y_1)`), intermediate point `T = (z_x, z_y)` (`z_x = lambda_1^2 - x_1 - x_2 mod p`, `z_y = lambda_1 (x_1 - z_x) - y_1 mod p`), and cross-multiplied target addition `T + P_3 = R` via full-adder XOR/MAJ carry chains and odd-prime quotient witnesses `[pcc:unverified]`.
- **Positive control:** `30` planted random `3`-SAT instances (`N = 60` variables, `M = 228` clauses, `alpha = 3.80`) `[pcc:unverified]`.
- **Solvers & charged operations:**
  1. `wp` (Warning Propagation), `bp_decimate` (damped sum-product Belief Propagation + max-bias guided decimation + BCP, `0` backtracking), and `sp_decimate` (damped Survey Propagation computing cavity surveys `eta_{a -> i} in [0, 1]` + survey-guided decimation falling back to BP/WP when `max eta < 10^{-3}`, `0` backtracking) `[pcc:unverified]`.
  2. `residual_cdcl`: conflict-driven / watched-literal DPLL-CDCL finishing any decimated or undecimated Semaev-CNF instance to exact SAT witness verification (`P_1 + P_2 + P_3 == R`) or exact UNSAT refutation `[pcc:unverified]`.
  3. Charged ops: `1` message update per literal-clause edge visit + `1` BCP literal propagation / conflict check, compared against direct `S_3` enumeration ops (`|V_1| |V_2| |V_3|` and `C(|V| + 2, 3)` curve additions) `[pcc:unverified]`.

### Part C: Multi-Curve Shared-Scalar CRT Semaev vs Sequential CRT & Single-Curve BSGS/Rho (`G33-011`)

- **Grid:** `J in {2, 3}` pairwise-coprime prime-order curves `E_1/F_{p_1}, ..., E_J/F_{p_J}` (`r_1 < r_2 < r_3`) across `4` bit-scales (`9`-bit `r ~ 500`, `10`-bit `r ~ 1000`, `11`-bit `r ~ 2000`, `12`-bit `r ~ 4000`), `20` held-out seeded scalar challenges per cell across two range regimes (`4 x 2 x 2 = 16` cells, `320` multi-curve challenges total) `[pcc:unverified]`:
  1. **Regime C1 (non-wrapping `W <= r_1`):** `0 <= k < W` with `W = r_1` (and short-interval sub-check `W = floor(r_1 / 4)`) `[pcc:unverified]`.
  2. **Regime C2 (modularly wrapped `W > r_1`):** `0 <= k < W` with `W = 32 * r_1` (`r_1 < W < r_1 r_2`) `[pcc:unverified]`.
- **Charged algorithms (every solve verified by `[k_hat] G_j == Q_j` for all `j = 1..J`):**
  1. `joint_crt_semaev`: simultaneous `J`-curve random linear combinations `R_j = [a] G_j + [b] Q_j` tested for simultaneous `m = 2` Semaev smoothness `f_3(x_1, x_2, x(R_j)) = 0 mod p_j` over factor base `F_j` across all `j = 1..J`, followed by per-curve mod-`r_j` Gaussian elimination and CRT reconstruction. Charges every curve group step (`1` op) and every Semaev smoothness evaluation (`1` op per curve check), and records empirical single-curve hit rates `hat{p}_j` vs joint hit rate `hat{p}_{joint}` against `prod_{j=1}^J hat{p}_j` `[pcc:unverified]`.
  2. `sequential_crt_kangaroo_bsgs`: solves `k_1 = k mod r_1` on `E_1` in `O(sqrt(min(W, r_1)))` group ops, substitutes `k = k_1 + r_1 m` (`0 <= m < ceil(W / r_1)`) into `E_2` (`Q'_2 = Q_2 - [k_1] G_2 = [m] ([r_1] G_2)`), solves for `m` in `O(sqrt(ceil(W / r_1)))` group ops, and verifies across `E_1..E_J` `[pcc:unverified]`.
  3. `independent_max_rho`: single-curve BSGS / Pollard-rho baseline solving `k mod r_{best}` directly over `[0, W)` on a single curve (`O(sqrt(W))` ops, using `E_1` when `W <= r_1` and the largest-order curve `E_J` or direct `[0, W)` search when `W > r_1`) `[pcc:unverified]`.

## 3. Controls

- **Positive controls:**
  - Part A: `14` planted SAT bit-blasted `S_3` instances (`SA_d` feasible at every tested level `d`) and `6` planted SAT `p = 347` instances (`SA_4, SoS_4, SA_6, SoS_6` feasible) `[pcc:unverified]`.
  - Part B: `30` planted random `3`-SAT instances at `alpha = 3.80` (`bp_decimate` / `sp_decimate` witness recovery rate `>= 90%` without backtracking) `[pcc:unverified]`.
  - Part C: `100%` exact scalar recovery (`320 / 320` held-out challenges) across all three solvers `[pcc:unverified]`.
- **Negative / soundness controls:**
  - Part A: every feasible `SA_d` pseudoexpectation is checked against all `SA_d` equalities and `mu_J(alpha) >= 0`; every `SoS_d` moment matrix `M_{d/2}` is checked by exact rational `LDL^T` (`D_i >= 0` and exact `L D L^T == M`) `[pcc:unverified]`.
  - Part B: `180` UNSAT Semaev-CNF instances (`0` false-SAT witnesses accepted; `residual_cdcl` refutes `180 / 180`) `[pcc:unverified]`.
- **A/A replicate control:** paired disjoint seed streams (`replicate_0` vs `replicate_1`) on the headline multi-curve CRT and Semaev-SAT benchmarks (`<= 15%` A/A drift gate in Otto) `[pcc:unverified]`.

## 4. Decision rule and pre-registered falsifier

- **Falsifier (reopens the corresponding lead if fired with all controls passing):**
  1. `SA_d` / `SoS_d` refutes bit-blasted prime-field `S_3` / carry-parity instances at bounded degree `d <= 3` as `n` grows from `5` to `11` bits at lower cost than enumeration, **OR**
  2. SP/BP guided decimation recovers `>= 50%` of planted prime-field `S_3` witnesses without backtracking at sub-enumeration cost, **OR**
  3. `joint_crt_semaev` beats `min_j sqrt(min(W, r_j))` (for `W <= min_j r_j`) or `sequential_crt_kangaroo_bsgs` (for `W > r_1`) in mean charged operations on held-out multi-curve challenges `[pcc:unverified]`.
- **Closure for tested protocols:** none of (1)–(3) fires, all positive/negative/A-A controls pass, Otto `audit --reverify` exits `0`, and `lean/SosSurveyCrt.lean` compiles under `lake build` with `0 sorry` and standard axioms only `[pcc:unverified]`.

## 5. Lean 4 formalization obligation

`lean/SosSurveyCrt.lean` (`leanprover/lean4:v4.34.1`, core Lean 4 only, zero external dependencies, `0 sorry`, standard axioms only):
1. **Uniform Sherali–Adams pseudoexpectation on `k`-XOR / parity carry chains:** prove exact parity balance `2^{k-1}` on `k`-bit Boolean vectors, exact `< k`-subset marginal invariance (`2^{k - r - 1}` completions for every `r < k`, every `r`-bit local assignment, and both even/odd target parities), global unsatisfiability of even-incidence odd-RHS parity systems, and resulting necessity of Sherali–Adams level `d >= k` to refute width-`k` parity constraints `[pcc:unverified]`.
2. **Multi-curve CRT product-density & non-wrapping short-interval theorem:** prove that when `k < r_1` and `k < r_2`, `k mod r_1` uniquely determines `k` and `(k mod r_1, k mod r_2)` on `E_1` alone (`0` modular CRT reduction from `E_2` below `min(r_1, r_2)`), while independent smoothness predicates across `J` finite domains of sizes `N_1, ..., N_J` with hit counts `H_1, ..., H_J` yield exact joint hit count `prod_{j=1}^J H_j` out of `prod_{j=1}^J N_j` `[pcc:unverified]`.
