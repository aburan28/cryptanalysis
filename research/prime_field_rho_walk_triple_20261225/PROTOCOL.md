# Protocol: PRIME-RHO-WALK-TRIPLE-20261225

**Status:** FROZEN (Commit 1 — do not edit `SEEDS.json`, `PROTOCOL.md`, or `PREDICTIONS.md` after Commit 1)
**Leads Resolved:**
1. `LEAD-RHO-best-of-candidates-indegree`
2. `LEAD-RHO-correlated-walks-shared-sums`
3. `LEAD-RHO-pool-class-quotient`

## 1. Mission & Scope
This study resolves all three open generic prime-field `E(F_p)` Pollard-rho / distinguished-point (DP) walk leads in one unified, rigorously calibrated zero-dependency Rust + Core Lean 4 benchmark on **public synthetic prime-order `E(F_p)` curves** (`16..28` bits). Every empirical figure is tagged `[pcc:unverified]` and zero `PCC-*` IDs are minted.

## 2. Public Synthetic Prime-Order `E(F_p)` Curve Suite
All curves are deterministically generated from `SEEDS.json` (`curve_selection_seed = 2026122500`) and checked by exact Hasse-interval BSGS point counting plus deterministic Miller–Rabin primality [pcc:unverified]:
- **Generic prime-order `E(F_p)`** (`16, 18, 20, 22, 24, 26, 28` bits): `y^2 = x^3 + a x + b`, `a != 0`, `b != 0`, `j != 0, 1728`, exact prime order `#E(F_p) = r` (`h = 1`), non-anomalous (`r != p`), `|Aut(E)| = 2` (negation).
- **`j = 1728` GLV-4 prime-subgroup `E(F_p)`** (`20, 22, 24, 26, 28` bits): `y^2 = x^3 + a x`, `p = 1 (mod 4)` with `i^2 = -1 (mod p)`, prime-order subgroup `<G>` of exact prime order `r` (minimal cofactor `h in {2, 4}`), checked endomorphism `psi(x, y) = (-x, i*y) = [lambda]P` with `lambda^2 = -1 (mod r)`, `|Aut| = 4` [pcc:unverified].
- **`j = 0` GLV-6 prime-order `E(F_p)`** (`20, 22, 24, 26, 28` bits): `y^2 = x^3 + b`, `p = 1 (mod 6)` with primitive cube root `beta^3 = 1 (mod p), beta != 1`, exact prime order `#E(F_p) = r` (`h = 1`), checked endomorphism `phi(x, y) = (beta*x, y) = [lambda]P` with `lambda^2 + lambda + 1 = 0 (mod r)`, `|Aut| = 6` [pcc:unverified].

## 3. Experimental Panels

### Panel 1: `LEAD-RHO-best-of-candidates-indegree`
- **Positive-control random-mapping simulator (`N = 65536`, `8` replicates):** For `k in {1, 2, 4, 8}`, construct explicit `best-of-k` mappings `f_k: [0..N) -> [0..N)` picking the minimum-score image among `k` candidates. Measure exact `Var(deg_in)` against theoretical `k^2 / (2k - 1)` (`1.000, 1.333, 2.286, 4.267`) [pcc:unverified], exact collision step ratio `E[steps_k]/E[steps_1]` against `sqrt((2k - 1)/k^2)` (`1.000, 0.866, 0.661, 0.484`), and net candidate-evaluation work `k * E[steps_k]/E[steps_1]` against `sqrt(2k - 1)` (`1.000, 1.732, 2.646, 3.873`) [pcc:unverified].
- **Full-graph exact `E(F_p)` in-degree census (`16b` curve):** Compute exact `Var(deg_in)` over all `r` curve points for both `best_of_k_indep` (`k in {1, 2, 4, 8}`) and shared-inversion `best_of_k_pm` (`k in {2, 4, 8}`, evaluating `P + R_j` and `P - R_j` from one shared denominator `(x_P - x_{R_j})^{-1}`).
- **End-to-end DP solves (`16, 18, 20, 22, 24` bits, `1,176` checked solves) [pcc:unverified]:** Measure `E[steps_k]/E[steps_1]`, exact field-op counts (`fmul`, `fsqr`, `finv`, `ops30 = fmul + fsqr + 30*finv`) and release wall-clock `ns/step` & net `ns/solve` under Montgomery simultaneous batched inversion at `W in {1, 16, 64}` (`131,072` batched steps per `(variant, W)` on the `24b` curve).

### Panel 2: `LEAD-RHO-correlated-walks-shared-sums`
On `18, 20, 22, 24` bit generic prime-order `E(F_p)` at `W = 16` parallel walks (`M = 64` addends):
1. **`plain_v2_rho`** (matched baseline + independent-seed `A/A` control within `+-2%` + exact bit-identical replay control),
2. **`shared_index_seq`**: all `W = 16` walks apply the identical step `R_{i_t}` at tick `t` (driven by walk 0). Verify exact pairwise difference invariance `P_{w,t} - P_{u,t} == P_{w,0} - P_{u,0}` across all checked ticks and count exact inter-walk collisions (`0` expected) plus total steps/ops30 solve cost,
3. **`pair_table_ri_rj`**: precomputed `64 x 64` pair sums `S_{i,j} = R_i + R_j` applied as a single EC addition per step,
4. **`epoch_rule_rotation`**: negation-class walk rotating canonical rule `min(y, p-y) <-> max(y, p-y)` every `64` steps,
5. **`batched_shared_sum_lookahead`**: deterministic batched shared-sum lookahead sharing lookup/batching while preserving deterministic point-only transitions.

### Panel 3: `LEAD-RHO-pool-class-quotient`
- **Part 3A — Production-Density DP Trap Audit (`162,000` trail starts):** Across `24, 26, 28` bit curves (`generic_neg2`, `j1728_glv4`, `j0_glv6`) and DP densities `2^{-10}, 2^{-11}, 2^{-12}, 2^{-13}` (`3000, 1500, 1000, 500` starts per cell x `27` cells = `162,000` starts), compare:
  - `raw` (no cycle escape): measure exact fruitless 2-cycle and short-cycle trap rate and cycle-length histogram,
  - `escape_1step` (stateless 2-cycle avoidance via deterministic doubling escape when `canon(P + R_i)` bounces back): measure residual `>= 3`-cycle trap rate,
  - `escape_full` (stateless 2-cycle avoidance + 16-entry ring-buffer deterministic doubling escape): measure residual trap rate and exact escape-step overhead fraction.
- **Part 3B — End-to-End DP-Replayed DLP Solves (`1,280` solves across `20, 22, 24, 26, 28` bits) [pcc:unverified]:** Run `plain_v2`, `negation_esc` (`|Aut|=2`), `glv4_esc` (`|Aut|=4`), and `glv6_esc` (`|Aut|=6`), checking `100%` `[k_recovered]G == Q`, measuring step ratios (`~0.707x`, `~0.500x`, `~0.408x`), net wall-clock `ns/solve` ratios, and OLS `log2(steps)` vs `log2(r)` scaling exponents (`~0.500`) [pcc:unverified].

### Panel 4: Core Lean 4 Formalization (`lean/PrimeRhoWalkTriple.lean`)
Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only), proving `32+` constructive/algebraic theorems covering shared-index difference invariance and period transfer, `best-of-k` Cauchy–Schwarz / in-degree concentration vs `k`-evaluation & Montgomery batched crossover bounds, and automorphism-orbit cardinality / fruitless 2-cycle / DLP recovery invariants.

## 4. Frozen Falsifiers & Decision Rules
1. **`LEAD-RHO-best-of-candidates-indegree`:** Closed as `closed_obstructed (cost_model)` for batched walks (`W >= 16`) if all `best-of-k` variants (`indep` and `shared_pm`, `k in {2, 4, 8}`) exhibit net `ops30` ratio `>= 1.00` AND net wall-time `ns/solve` ratio `>= 0.97` at `W in {16, 64}` while matching theoretical in-degree concentration `Var(deg_in) ~ k^2 / (2k - 1)`.
2. **`LEAD-RHO-correlated-walks-shared-sums`:** Closed as `closed_obstructed (proof)` if `shared_index_seq` has `0` inter-walk collisions with `100%` difference invariance, `pair_table_ri_rj` and `batched_shared_sum_lookahead` remain `>= 0.97x` (no sub-1 EC-addition-per-step gain), and `epoch_rule_rotation` suffers a determinism-loss penalty (`> 1.0x` vs deterministic negation walk) [pcc:unverified].
3. **`LEAD-RHO-pool-class-quotient`:** Resolved as `confirmed_constant_factor_with_escape` (ready to enable with `escape_full`, preserving `Omega(sqrt(N))`) if raw walks show substantial trapping at `2^{-10}..2^{-13}`, `escape_full` reduces traps to `< 0.1%` with `< 2%` escape overhead, `1,280/1,280` solves verify `100%`, net wall-time ratios land near `~0.71–0.78x` (negation), `~0.50–0.58x` (GLV-4), `~0.41–0.50x` (GLV-6), and all four OLS exponents lie in `[0.46, 0.54]`.

## 5. Governance & Hygiene
- `#![forbid(unsafe_code)]`, zero external Rust dependencies, strict bounded loop caps, total `benchrec` wall time `< 45 s` (target `< 25 s`), `cargo test --release < 3 s`, `cargo clippy --all-targets -- -D warnings` clean.
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`), `otto audit --reverify` (exit `0`), `otto lint-prose`, `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
- Delete `native/target/` and `lean/.lake/` prior to final commit and push.
