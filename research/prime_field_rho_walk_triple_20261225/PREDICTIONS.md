# Predictions: PRIME-RHO-WALK-TRIPLE-20261225

Frozen prior to implementation and measurement. All numeric expectations carry `[pcc:unverified]`.

## P1: Panel 1 (`LEAD-RHO-best-of-candidates-indegree`)
- **P1a (In-degree concentration):** Both the `N = 65536` random-mapping simulator and the `16b` `E(F_p)` full-graph census will match `Var(deg_in) ~ k^2 / (2k - 1)` (`1.000, 1.333, 2.286, 4.267` for `k = 1, 2, 4, 8`) within `+-5%` [pcc:unverified].
- **P1b (Monotonic step reduction, strict net loss for batched walks):** Step count ratios `E[steps_k]/E[steps_1]` will decrease monotonically with `k` (`~0.866, ~0.661, ~0.484`) [pcc:unverified]. For `best_of_k_indep`, net `k * steps_k / steps_1` will exceed `1.50x` for all `k >= 2` at every `W` [pcc:unverified]. For `best_of_2_pm` (shared inversion), `W = 1` will show a modest net gain (`~0.90–0.96x` `ops30`), while Montgomery batching at `W = 16` and `W = 64` will push both `ops30` and wall-time `ns/solve` strictly above `1.00x` (`~1.05–1.20x`), confirming `closed_obstructed (cost_model)` for batched walks [pcc:unverified].

## P2: Panel 2 (`LEAD-RHO-correlated-walks-shared-sums`)
- **P2a (Shared index sequence):** `100%` of checked steps will preserve exact pairwise differences `P_{w,t} - P_{u,t} == P_{w,0} - P_{u,0}`, yielding exactly `0` inter-walk collisions across all `84` instances (`18..24b`) and inflating total solve steps by `~W` (`~10x–20x` worse than `plain_v2_rho`) [pcc:unverified].
- **P2b (Pair table, epoch rotation, batched lookahead):** `pair_table_ri_rj` and `batched_shared_sum_lookahead` will both land near `1.00x` (`[0.95, 1.15]`) in steps and `>= 1.00x` in `ops30` (never beating the `1` EC-addition-per-step floor) [pcc:unverified]. `epoch_rule_rotation` will break cross-epoch merge determinism and suffer `> 1.15x` step/ops30 penalty relative to deterministic negation walk (and worse than or near `plain_v2_rho`) [pcc:unverified]. `A/A` control on `plain_v2_rho` will remain within `+-2%` on `ops/step` and deterministic replay will be bit-identical [pcc:unverified].

## P3: Panel 3 (`LEAD-RHO-pool-class-quotient`)
- **P3a (Production-density trap audit across `162,000` trail starts):** Raw quotient walks (`raw`) at `dp = 2^{-10}..2^{-13}` (`M = 64`) will suffer severe fruitless trapping (`> 80%` trapped at `dp = 2^{-10}` rising to `> 95%` at `dp = 2^{-13}`) [pcc:unverified]. Stateless `escape_1step` will eliminate `100%` of 2-cycles while exposing a nonzero residual short-cycle trap rate (`~2%–40%` at `M = 64`, growing with `1/dp`) [pcc:unverified]. Full `escape_full` will reduce the trap rate to `< 0.1%` across all `54,000` `escape_full` trails with `< 2%` escape-step overhead [pcc:unverified].
- **P3b (E2E verified solves & constant-factor scaling):** All `1,280/1,280` DP-replayed DLP solves (`20..28b`) will verify `100%` (`[k]G == Q`), achieving step ratios near `0.707x` (negation), `0.500x` (GLV-4), and `0.408x` (GLV-6), net wall-time speedups near `0.71–0.78x`, `0.50–0.58x`, and `0.41–0.50x`, and OLS `log2(steps)` vs `log2(r)` exponents in `[0.46, 0.54]` (confirming `Omega(sqrt(N))` unchanged) [pcc:unverified].

## P4: Panel 4 (Core Lean 4 Formalization)
- `lean/PrimeRhoWalkTriple.lean` will compile cleanly with `lake build` under `leanprover/lean4:v4.34.1`, proving `>= 32` theorems with `0 sorry` and standard axioms only [pcc:unverified].
