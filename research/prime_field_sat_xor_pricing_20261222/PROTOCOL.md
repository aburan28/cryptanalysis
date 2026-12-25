# Protocol: SAT-XOR-PDP-PRICING-20261222

- **Experiment ID:** `SAT-XOR-PDP-PRICING-20261222`
- **Lead / Hypothesis:** `LEAD-ICE-sat-xor-pdp-oracle` / `H-SATIC-5c526c`
- **Branch:** `research/prime-sat-xor-pricing-20261222`
- **Directory:** `research/prime_field_sat_xor_pricing_20261222/`
- **Date Frozen:** `2026-12-22`
- **Status:** Frozen prior to implementation and measurement.

## 1. Scientific Question

Raw group-operation counts for SAT/CDCL point-decomposition (PDP) oracles over prime-field elliptic curves `E/F_p` appear artificially cheap when solver conflicts and propagations are unpriced (`w = 0`).

This experiment directly calibrates host operation costs (`ns_per_ec_add`, `ns_per_conflict`, `ns_per_propagation`) and reprices external CDCL solvers (`/usr/bin/cadical`, `/usr/bin/kissat`) and algebraic Groebner-basis comparator (`~/.local/bin/msolve`) against exact direct `S_m` enumeration across:

- Arities: `m in {2, 3, 4}`
- Prime fields: `p in {4099, 16411, 65537}`
- Factor-base sizes: `|V| in {6, 8, 12, 16}`
- Instances per `(m, p, |V|)` cell: `15` planted SAT + `15` random UNSAT (`36` cells, `1080` total instances).

All empirical metrics are tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 2. Curve & Instance Construction

For each prime `p in {4099, 16411, 65537}`, we fix a non-singular short Weierstrass curve `E/F_p: y^2 = x^3 + a x + b` with `4 a^3 + 27 b^2 != 0 (mod p)` (selected deterministically from `SEEDS.json`, with `a = 1, b = 1` if non-singular).

For each cell `(m, p, |V|)` and instance index `r`:
1. Sample a factor base `V = [P_0, ..., P_{|V|-1}]` of `|V|` distinct non-identity points on `E/F_p` with distinct `x`-coordinates (so `P_i != +-P_j` for `i != j`), using a deterministic SplitMix64 PRNG seeded from `SEEDS.json`.
2. **Planted SAT instances (`r in 0..15`):**
   - Sample a non-decreasing index tuple `0 <= i_1 <= i_2 <= ... <= i_m < |V|` whose group sum `Q = P_{i_1} + ... + P_{i_m}` is non-identity.
   - Verify by exact exhaustive `S_m` enumeration that at least one valid tuple exists (true by construction) and record exact enumeration ground truth.
3. **Random UNSAT instances (`r in 15..30`):**
   - Sample candidate target points `Q in E(F_p) \ {O}` deterministically until exact exhaustive `S_m` enumeration finds **zero** sorted `m`-tuples `(i_1 <= ... <= i_m)` from `V` satisfy `P_{i_1} + ... + P_{i_m} = Q`.

## 3. Exact CNF Encoding (Direct EC-PDP Circuit)

Each instance is encoded into DIMACS CNF as an exact decision problem for the existence of sorted `0 <= i_1 <= ... <= i_m < |V|` with `P_{i_1} + ... + P_{i_m} = Q`:

- One-hot selector variables `sel[k][i]` for slot `k in 0..m`, index `i in 0..|V|`, with exact-one clauses and symmetry-breaking constraints `i_1 <= i_2 <= ... <= i_m`.
- Coordinate bit-vectors `(x_k, y_k)` of width `w = ceil(log_2 p)` bits linked by unit/binary implication clauses to `sel[k][i]`.
- Exact chained elliptic curve point addition over `F_p` using witnessed slope `lam in [0, p-1]`:
  - Supports both chord (`x_1 != x_2`: `lam * (x_2 - x_1) == y_2 - y_1 (mod p)`) and tangent (`x_1 == x_2, y_1 == y_2 != 0`: `lam * (2 y_1) == 3 x_1^2 + a (mod p)`), with `x_3 == lam^2 - x_1 - x_2 (mod p)` and `y_3 == lam * (x_1 - x_3) - y_1 (mod p)`.
  - Handles the point-at-infinity intermediate case cleanly via a per-step `is_inf` boolean flag and mux constraints.
- Final equality constraint asserting the accumulated sum equals `Q = (x_Q, y_Q)` (and `is_inf == false`).

This encoding is checked to match exact `S_m` enumeration 100% on unit tests and on every benchmark instance.

## 4. Solvers & Calibration

1. **Direct `S_m` enumeration (Rust `--release`, `#![forbid(unsafe_code)]`, zero deps):**
   - Exact baseline cost: `C_enum(|V|, m) = C(|V| + m - 1, m)` group-addition equivalents (GAE).
   - Sensitivity baseline also recorded: `C_enum_adds(|V|, m) = (m - 1) * C(|V| + m - 1, m)`.
2. **Host EC calibration (Rust `--release`):**
   - Measure `ns_per_ec_add_affine` (using modular inversion via extended Euclidean algorithm) and `ns_per_ec_add_jacobian` (no per-add inversion) across `p in {4099, 16411, 65537}` with warm-up and `>= 10^6` iterations (black-boxed).
   - Primary `ns_per_ec_add` for honest pricing: **Jacobian** EC add (the cheaper/stronger baseline, giving the most generous hurdle for SAT solvers) — affine EC add is also reported for full transparency.
3. **External CDCL solvers:**
   - `/usr/bin/cadical` (version logged at runtime).
   - `/usr/bin/kissat` (version logged at runtime).
   - Parse exact `s SATISFIABLE`/`s UNSATISFIABLE`, `c conflicts:`, `c propagations:`, `c decisions:`, and wall-clock time (`time.perf_counter_ns()`).
   - Measure empty/trivial CNF process startup overhead `t_startup_ns` (median of 50 runs) and compute both raw and startup-subtracted `ns_per_conflict` and `ns_per_propagation`.
4. **Algebraic comparator (`~/.local/bin/msolve`):**
   - Run `msolve` (`-P 2 -v 1`) on a stratified sample of `m in {2, 3}` Semaev/EC-PDP polynomial systems over `F_p` (with explicit wall-time cap per instance) to contextualize F4 Groebner-basis wall-time against direct `S_m` enumeration.
5. **Repricing grid:**
   - `C_total(w) = C_calls + w * C_solver_ops`, where `C_calls = 1` (plus `m - 1` witness-check EC adds on SAT).
   - Evaluated at `w in {0.0, 0.1, 1.0}` GAE per conflict (and per propagation), at the exact host-calibrated rate `w_host_conflict = ns_per_conflict / ns_per_ec_add` (Jacobian and affine), and via direct measured wall-time ratio `t_solver_net / t_ec_add`.
6. **Scaling exponent `alpha(m)`:**
   - OLS fit of `log_2(conflicts + 1) ~ alpha(m) * log_2(|V|) + beta(m)` across `|V| in {6, 8, 12, 16}` for each `m in {2, 3, 4}` (pooled across `p` and also per `p` and per SAT/UNSAT split as sensitivity).
   - 95% bootstrap confidence intervals using `10,000` deterministic resamples.
7. **Controls:**
   - **Exactness control:** 100% SAT/UNSAT agreement between `cadical`, `kissat`, and exact Rust `S_m` enumeration across all solved instances.
   - **A/A replicate control:** Re-run a fixed deterministic subset (`2` cells per `m`, `10` instances each) with independent replicate timing to verify host measurement stability (conflict counts identical, timing ratio within expected variance).

## 5. Per-Instance Timeout & Censoring Policy

- Per-instance wall-clock timeout: `5.0 s` for `cadical`/`kissat` (recorded as `TIMEOUT` with elapsed time and counted as censored in survival/median reporting; never silently dropped).
- Per-instance wall-clock timeout for `msolve`: `5.0 s` (recorded as `TIMEOUT`).

## 6. Pre-Registered Falsifier

The null/refutation claim (honest pricing eliminates the apparent SAT/CDCL advantage and conflict scaling does not beat enumeration exponent `m - 1`) is **falsified** if EITHER:
1. Either `cadical` or `kissat`, priced at the **honest host-calibrated `ns_per_conflict / ns_per_ec_add` rate** (using Jacobian `ns_per_ec_add`), achieves lower mean (or median) total charged cost than direct `S_m` enumeration `C(|V|+m-1, m)` across **`>= 2` factor-base sizes with `|V| >= 12`** for **`m in {3, 4}`**; **OR**
2. Either `cadical` or `kissat` achieves an OLS conflict-count scaling exponent **`alpha(m) < m - 1`** with the **upper bound of its 95% bootstrap CI strictly below `m - 1`** for `m in {3, 4}` (pooled across `p` for each `(m, solver)`).

## 7. Formal Verification (Lean 4)

A zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) module `lean/SatPricingBound.lean` formalizes (with `0 sorry` and standard axioms only) `[pcc:unverified]`:
- `repriced_cost_ge_enum`: if `w * C_solver_ops + C_calls >= C_enum`, then `repricedCost C_calls C_solver_ops w >= C_enum`.
- `repriced_cost_strict_mono_w`: for `C_solver_ops > 0` and `w1 < w2`, `repricedCost C_calls C_solver_ops w1 < repricedCost C_calls C_solver_ops w2`.
- `unpriced_illusion_gap`: for `w > 0` and `C_solver_ops > 0`, `repricedCost C_calls C_solver_ops 0 < repricedCost C_calls C_solver_ops w`.
- `domination_at_calibrated_rate`: rational-scaled dominance theorem for host-calibrated rate `w = num / den` (`den > 0`).
