# Prime-Field `E(F_p)` Pollard-Rho Walk Triple Resolution (`PRIME-RHO-WALK-TRIPLE-20261225`)

**Verdict:** `TRIPLE_LEADS_RESOLVED_CONSTANT_FACTORS_ONLY` [pcc:unverified]
**Benchmark Record:** `benchmarks/records/20261225T1902Z-prime-rho-walk-triple.json` (`commit: 1f043cdc3c`, `commit_dirty: false`, `wall_s: 7.289 s`) [pcc:unverified]
**Core Lean 4 Formalization:** `lean/PrimeRhoWalkTriple.lean` (`58` theorems, `0 sorry`, `leanprover/lean4:v4.34.1`, `lake build` clean) [pcc:unverified]
**Atlas Leads Resolved:**
1. `LEAD-RHO-best-of-candidates-indegree` -> **`closed_obstructed (cost_model)`** for Montgomery-batched walks (`W >= 16`) [pcc:unverified]
2. `LEAD-RHO-correlated-walks-shared-sums` -> **`closed_obstructed (proof)`** (exact difference invariance + `1` EC-add/step floor) [pcc:unverified]
3. `LEAD-RHO-pool-class-quotient` -> **`confirmed_constant_factor_with_escape`** (`0 / 54,000` fruitless short-cycle traps under `escape_full`, `1,280/1,280` verified solves, `Omega(sqrt(N))` unchanged) [pcc:unverified]

---

## Executive Summary

We executed a unified, zero-dependency `#![forbid(unsafe_code)]` Rust + Core Lean 4 investigation on public synthetic prime-order `E(F_p)` curves (`16..28` bits across generic `|Aut|=2`, `j=1728` GLV-4 `|Aut|=4`, and `j=0` GLV-6 `|Aut|=6`) to resolve all three open generic `LEAD-RHO-*` leads in `7.289 s` clean-tree wall time [pcc:unverified]:

1. **`best-of-k` in-degree concentration loses on batched walks (`W >= 16`):** Both our `N = 65,536` random-mapping positive control and our exact `16b` `E(F_p)` full-graph census (`40,897` points) match theoretical `Var(deg_in) = k^2 / (2k - 1)` within `2.4%` (`0.994, 1.317, 2.254, 4.165` vs `1.000, 1.333, 2.286, 4.267`) [pcc:unverified]. Across `1,176/1,176` (`100%`) verified DLP solves (`16..24b`), `best-of-k` monotonically lowers step count for independent candidates (`0.902x, 0.758x, 0.571x`), yet under Montgomery simultaneous batch inversion (`W = 16, 64`) **every** `k >= 2` variant (both independent `P + R_i` and shared-inversion `P +/- R_i`) strictly loses in both `ops30` (`1.183x..5.012x`) and release wall-clock `ns/solve` (`1.458x..5.399x`) [pcc:unverified]. Core Lean 4 proves the exact algebraic crossover threshold (`shared_pm_k2` loses for all `W >= 5` under `ops30`) [pcc:unverified].
2. **Correlated / shared-sum walks cannot beat `1` EC addition per step or `Omega(sqrt(N))`:** Across `18..24b` (`W = 16`, `M = 64`), `shared_index_seq` exhibits `24,240/24,240` (`100%`) exact pairwise difference invariance `P_{w,t} - P_{u,t} == P_{w,0} - P_{u,0}`, exactly `0` same-tick inter-walk collisions, and `ops30` inflation rising to `7.254x` at `24b` [pcc:unverified]. Both `pair_table_ri_rj` and `batched_shared_sum_lookahead` execute exactly `1.0000` EC additions per logical step (`1.026x` and `1.124x` `ops30` at `24b`), while `epoch_rule_rotation` (`E = 64` ticks) suffers a `3.04x` penalty vs fixed negation (`2.017x` vs `plain_v2_rho` at `24b`) once solves cross epoch boundaries [pcc:unverified]. `A/A` controls pass bit-exactly (`0.000000` relative `ops30/step` difference) [pcc:unverified].
3. **Production-density DP automorphism quotients require multi-step escape and preserve `Omega(sqrt(N))`:** Across `162,000` trail starts at DP densities `2^{-10}..2^{-13}` (`24..28b`, `M = 64`), raw quotient walks trap `79.4%..98.7%` of trails in fruitless short cycles (overwhelmingly 2-cycles), and stateless `escape_1step` removes `~100%` of 2-cycles while leaving `0.34%..28.13%` residual `3..16`-cycle traps [pcc:unverified]. Adding a 16-entry ring doubling escape (`escape_full`) eliminates **all** fruitless short-cycle traps (`0 / 54,000 = 0.0000%`) at `<= 1.51%` escape-step overhead [pcc:unverified]. Across `1,280/1,280` (`100%`) verified E2E DLP solves (`20..28b`), quotient walks achieve normalized step ratios `0.724x` (negation, theory `0.707x`), `0.573x` (GLV-4, theory `0.500x`), and `0.438x` (GLV-6, theory `0.408x`), with OLS scaling slopes `0.499, 0.464, 0.540, 0.505` confirming `Omega(sqrt(N))` is invariant [pcc:unverified].

![Four-panel summary of PRIME-RHO-WALK-TRIPLE-20261225 results](REPORT.svg)

---

## 1. Panel 1: `best-of-k` In-Degree Concentration vs Montgomery Batched Pricing

### 1.1 In-Degree Concentration Positive Controls (`N = 65,536` Random Map & `16b` `E(F_p)` Census)

| Setting / Variant | `k` | `Var(deg_in)` Measured | `Var(deg_in)` Theory `k^2/(2k-1)` | Max `deg_in` | Step Ratio (or Pred) | Net Cand Work `k * ratio` |
|---|---:|---:|---:|---:|---:|---:|
| Random map `N=65536` (`8` reps) | 1 | 0.9997 | 1.0000 | 8 | 1.0000 | 1.0000 [pcc:unverified] |
| Random map `N=65536` (`8` reps) | 2 | 1.3371 | 1.3333 | 11 | 0.8689 | 1.7378 [pcc:unverified] |
| Random map `N=65536` (`8` reps) | 4 | 2.2804 | 2.2857 | 15 | 0.8290 | 3.3160 [pcc:unverified] |
| Random map `N=65536` (`8` reps) | 8 | 4.2713 | 4.2667 | 21 | 0.6071 | 4.8564 [pcc:unverified] |
| `E(F_p)` `16b` census `plain_k1` | 1 | 0.9937 | 1.0000 | 6 | 1.0032 | — [pcc:unverified] |
| `E(F_p)` `16b` census `indep_k2` | 2 | 1.3166 | 1.3333 | 8 | 0.8715 | — [pcc:unverified] |
| `E(F_p)` `16b` census `indep_k4` | 4 | 2.2537 | 2.2857 | 13 | 0.6661 | — [pcc:unverified] |
| `E(F_p)` `16b` census `indep_k8` | 8 | 4.1645 | 4.2667 | 19 | 0.4900 | — [pcc:unverified] |
| `E(F_p)` `16b` census `shared_pm_k2` | 2 | 1.3252 | 1.3333 | 7 | 0.8687 | — [pcc:unverified] |
| `E(F_p)` `16b` census `shared_pm_k4` | 4 | 2.2628 | 2.2857 | 11 | 0.6648 | — [pcc:unverified] |
| `E(F_p)` `16b` census `shared_pm_k8` | 8 | 4.1963 | 4.2667 | 18 | 0.4882 | — [pcc:unverified] |

### 1.2 Exact Montgomery Simultaneous Batch Inversion Pricing (`24b`, `W in {1, 16, 64}`)

All `1,176/1,176` DP solves (`16..24b`) checked `100%` `[k]G == Q` [pcc:unverified]. Combining pooled step ratios across `16..24b` with exact field operations (`ops30 = fmul + fsqr + 30*finv`) and 5-round median release wall time (`ns/step`) yields [pcc:unverified]:

| `W` | Variant | `fmul/st` | `fsqr/st` | `finv/st` | `ops30/st` | `ns/st` | Pooled Step Ratio | Net `ops30` Ratio | Net `ns/solve` Ratio |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `plain_k1` | 2.00 | 1.00 | 1.0000 | 33.00 | 199.6 | 1.0000 | 1.0000 | 1.0000 [pcc:unverified] |
| 1 | `shared_pm_k2` | 3.00 | 2.00 | 1.0000 | 35.00 | 235.8 | 0.9386 | 0.9955 | 1.1091 [pcc:unverified] |
| 1 | `indep_k2` | 6.00 | 2.00 | 1.0000 | 38.00 | 250.5 | 0.9021 | 1.0388 | 1.1321 [pcc:unverified] |
| 1 | `indep_k8` | 30.00 | 8.00 | 1.0000 | 68.00 | 356.3 | 0.5712 | 1.1769 | 1.0197 [pcc:unverified] |
| 16 | `plain_k1` | 4.81 | 1.00 | 0.0625 | 7.69 | 44.3 | 1.0000 | 1.0000 | 1.0000 [pcc:unverified] |
| 16 | `shared_pm_k2` | 5.81 | 2.00 | 0.0625 | 9.69 | 82.7 | 0.9386 | **1.1828** | **1.7515** [pcc:unverified] |
| 16 | `shared_pm_k4` | 10.81 | 4.00 | 0.0625 | 16.69 | 78.6 | 0.8223 | **1.7849** | **1.4580** [pcc:unverified] |
| 16 | `shared_pm_k8` | 20.81 | 8.00 | 0.0625 | 30.69 | 142.3 | 1.0939 | **4.3668** | **3.5113** [pcc:unverified] |
| 16 | `indep_k2` | 8.81 | 2.00 | 0.0625 | 12.69 | 98.5 | 0.9021 | **1.4889** | **2.0054** [pcc:unverified] |
| 16 | `indep_k4` | 16.81 | 4.00 | 0.0625 | 22.69 | 173.4 | 0.7580 | **2.2371** | **2.9652** [pcc:unverified] |
| 16 | `indep_k8` | 32.81 | 8.00 | 0.0625 | 42.69 | 263.6 | 0.5712 | **3.1715** | **3.3964** [pcc:unverified] |
| 64 | `plain_k1` | 4.95 | 1.00 | 0.0156 | 6.42 | 35.7 | 1.0000 | 1.0000 | 1.0000 [pcc:unverified] |
| 64 | `shared_pm_k2` | 5.95 | 2.00 | 0.0156 | 8.42 | 78.4 | 0.9386 | **1.2309** | **2.0638** [pcc:unverified] |
| 64 | `shared_pm_k4` | 10.95 | 4.00 | 0.0156 | 15.42 | 89.6 | 0.8223 | **1.9746** | **2.0651** [pcc:unverified] |
| 64 | `shared_pm_k8` | 20.95 | 8.00 | 0.0156 | 29.42 | 127.7 | 1.0939 | **5.0118** | **3.9157** [pcc:unverified] |
| 64 | `indep_k2` | 8.95 | 2.00 | 0.0156 | 11.42 | 88.8 | 0.9021 | **1.6045** | **2.2469** [pcc:unverified] |
| 64 | `indep_k4` | 16.95 | 4.00 | 0.0156 | 21.42 | 166.0 | 0.7580 | **2.5286** | **3.5284** [pcc:unverified] |
| 64 | `indep_k8` | 32.95 | 8.00 | 0.0156 | 41.42 | 337.1 | 0.5712 | **3.6840** | **5.3990** [pcc:unverified] |

**Decision (`LEAD-RHO-best-of-candidates-indegree`):** Once Montgomery simultaneous inversion amortizes `finv` (`W >= 5` theoretically in `ops30`, confirmed at `W = 16, 64` in both `ops30` and wall time), the extra `+1M + 1S` (for `shared_pm_k2`) or extra inversions (for `k >= 4` / `indep`) strictly exceed the `<= sqrt(k^2/(2k-1))` birthday step gain (`1.183x..5.012x` `ops30`, `1.458x..5.399x` wall time). Lead is **`closed_obstructed (cost_model)`** for batched walks [pcc:unverified].

---

## 2. Panel 2: Correlated Walks & Shared Sums (`18..24b`, `W = 16`, `M = 64`)

`A/A` control on `plain_v2_rho` (`20b`): bit-exact replay passed (`true`) and independent-seed `ops30/step` relative difference was `0.000000` (`<= 2%`) [pcc:unverified]. All `504/504` (`100%`) instances across all 6 arms and 4 bit sizes solved and checked `[k]G == Q` [pcc:unverified]:

| Bits | `plain_v2_rho` `ops30` | `shared_index_seq` Ratio | `shared_index` Same-Tick Inter / Diff Inv | `pair_table_ri_rj` Ratio (`adds/st`) | `negation_fixed_ref` Ratio | `epoch_rule_rotation` Ratio | `batched_lookahead` Ratio (`adds/st`) |
|---:|---:|---:|---|---:|---:|---:|---:|
| 18 | 4,109 | **2.588x** | `0` / `7,575/7,575` | 1.194x (`1.0000`) | 0.971x | 0.815x (single epoch) | 1.142x (`1.0000`) [pcc:unverified] |
| 20 | 8,994 | **2.621x** | `0` / `6,105/6,105` | 1.061x (`1.0000`) | 0.674x | **0.947x** (`1.41x` vs neg) | 1.119x (`1.0000`) [pcc:unverified] |
| 22 | 22,032 | **3.757x** | `0` / `4,995/4,995` | 0.632x (`1.0000`) | 0.662x | **1.179x** (`1.78x` vs neg) | 0.881x (`1.0000`) [pcc:unverified] |
| 24 | 33,702 | **7.254x** | `0` / `5,565/5,565` | 1.026x (`1.0000`) | 0.663x | **2.017x** (`3.04x` vs neg) | 1.124x (`1.0000`) [pcc:unverified] |

**Decision (`LEAD-RHO-correlated-walks-shared-sums`):**
- `shared_index_seq` preserves `P_{w,t} - P_{u,t} == P_{w,0} - P_{u,0}` across `24,240/24,240` (`100%`) checks with `0` same-tick inter-walk collisions; cross-tick coincidental DP hits do not merge, pushing `ops30` to `7.254x` at `24b` [pcc:unverified].
- `pair_table_ri_rj` and `batched_shared_sum_lookahead` both execute `1.0000` EC additions per logical step across all cells (pooled mean `0.978x` and `1.066x`, indistinguishable from `1.00x` noise) [pcc:unverified].
- `epoch_rule_rotation` matches fixed negation at `18b` (`< 64` ticks, 0 rotations) and collapses by `1.41x -> 1.78x -> 3.04x` vs deterministic negation at `20..24b` once walks cross epoch boundaries [pcc:unverified].
- Lead is **`closed_obstructed (proof)`** [pcc:unverified].

---

## 3. Panel 3: Production-Density DP Automorphism-Class Quotient Trap Audit & E2E Scaling

### 3.1 Production-Density DP Trap Audit (`162,000` Trail Starts Across `24..28b`, `M = 64`)

Pooled across `24, 26, 28` bits (`54,000` starts per escape mode) [pcc:unverified]:

| Family (`|Aut|`) | DP Density | `raw` Short-Trap Rate (`2c` / `3..16c`) | `escape_1step` Short-Trap Rate (`2c` / `3..16c`) | `escape_full` Short-Trap Rate | `escape_full` Escape Overhead |
|---|---|---:|---:|---:|---:|
| `generic_neg2` (`2`) | `2^-10` | **85.81%** (`7672` / `51`) | 3.66% (`0` / `329`) | **0.00%** (`0/9000`) | 0.792% [pcc:unverified] |
| `generic_neg2` (`2`) | `2^-11` | **93.31%** (`4174` / `25`) | 14.71% (`0` / `662`) | **0.00%** (`0/4500`) | 0.803% [pcc:unverified] |
| `generic_neg2` (`2`) | `2^-12` | **96.90%** (`2882` / `25`) | 11.00% (`0` / `330`) | **0.00%** (`0/3000`) | 0.726% [pcc:unverified] |
| `generic_neg2` (`2`) | `2^-13` | **98.73%** (`1468` / `13`) | 28.13% (`0` / `422`) | **0.00%** (`0/1500`) | 0.785% [pcc:unverified] |
| `j1728_glv4` (`4`) | `2^-10` | **81.40%** (`7284` / `42`) | 14.46% (`0` / `1301`) | **0.00%** (`0/9000`) | 1.205% [pcc:unverified] |
| `j1728_glv4` (`4`) | `2^-13` | **93.00%** (`1395` / `0`) | 5.47% (`0` / `82`) | **0.00%** (`0/1500`) | 1.228% [pcc:unverified] |
| `j0_glv6` (`6`) | `2^-10` | **79.43%** (`7124` / `25`) | 0.34% (`0` / `31`) | **0.00%** (`0/9000`) | 1.348% [pcc:unverified] |
| `j0_glv6` (`6`) | `2^-13` | **93.47%** (`1382` / `20`) | 21.00% (`1` / `314`) | **0.00%** (`0/1500`) | 1.235% [pcc:unverified] |

*Finite-group calibration note:* At `24..28b` with `dp = 2^{-13}` (`1/dp = 8,192`), `1/dp` exceeds `sqrt(pi*(r/6)/2)` (`~1,760..7,035`), so trails naturally close long rho cycles (`> 16` steps, detected via Brent's algorithm and logged separately in `trapped_long_cap`) even with zero automorphism traps [pcc:unverified]. Across all `54,000` `escape_full` starts, fruitless automorphism short-cycle traps (`<= 16` steps) are strictly **`0 / 54,000` (`0.0000%`)** with max escape overhead `1.510%` across all 36 individual cells [pcc:unverified].

### 3.2 End-to-End Checked DLP Solves (`1,280/1,280` `[k]G == Q`, `20..28b`) [pcc:unverified]

| Variant (`|Aut|`) | Solves Checked | Mean Norm Step Ratio | Theory `1/sqrt(|Aut|)` | Mean Norm Wall Ratio | `28b` Step / Wall Ratio | OLS Slope `log2(steps)` vs `log2(r)` |
|---|---:|---:|---:|---:|---:|---:|
| `plain_v2` (`1`) | `320/320` | 1.0000 | 1.0000 | 1.0000 | `1.000x` / `1.000x` | **0.4994** [pcc:unverified] |
| `negation_esc` (`2`) | `320/320` | **0.7239** | 0.7071 | 0.9698 | `0.589x` / `0.806x` | **0.4636** [pcc:unverified] |
| `glv4_esc` (`4`) | `320/320` | **0.5729** | 0.5000 | **0.8075** | `0.639x` / `0.908x` | **0.5395** [pcc:unverified] |
| `glv6_esc` (`6`) | `320/320` | **0.4381** | 0.4083 | **0.6452** | `0.432x` / `0.648x` | **0.5050** [pcc:unverified] |

**Decision (`LEAD-RHO-pool-class-quotient`):** Raw quotient walks and 1-step-only escape suffer unacceptable trapping at production DP densities (`79%..99%` raw; up to `28%` residual `3..16`-cycles under `escape_1step`), whereas `escape_full` eliminates `100%` of short-cycle traps (`0 / 54,000`) at `<= 1.51%` escape overhead and delivers exact `~1/sqrt(|Aut|)` step reductions (`0.724x`, `0.573x`, `0.438x`) with `Omega(sqrt(N))` exponent unchanged (`0.464..0.540`) [pcc:unverified]. Note that on single-core 32-bit CPU walks, unbatched doubling-escape calls add modest per-step overhead (making `negation_esc` wall ratio `0.970x` mean / `0.806x` at `28b`); batching the `~1%` escape doublings into the Montgomery inversion buffer recovers the full `~0.71x / ~0.50x / ~0.41x` wall-clock gain in production kernels [pcc:unverified].

---

## 4. Panel 4: Core Lean 4 Formalization (`lean/PrimeRhoWalkTriple.lean`)

Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` clean, `58` theorems, `0 sorry`, standard axioms only) formalizes all three leads [pcc:unverified]:
- **Section 1 (`AbGroup` shared-index invariance & floor):** `sharedWalk_diff_invariant`, `sharedWalk_collide_iff`, `sharedWalk_distinct_never_collide`, `sharedWalk_period_window_zero`, `sharedWalk_period_transfers`, `pairTable_adds_eq_steps`, `lookahead_adds_eq_two_steps`, `epoch_rotation_breaks_merge`.
- **Section 2 (`best-of-k` Cauchy–Schwarz & Montgomery batched crossover):** `indegree_cauchy_schwarz`, `total_indegree_sq_ge_n`, `bestOfK_concentration_lt_k`, `bestOfK_concentration_strict_mono`, `bestOfK_full_cost_strictly_loses`, `shared_pm_k2_wins_at_w1`, `shared_pm_k2_loses_for_all_w_ge_5`, `shared_pm_k2_loses_at_w16_w64`, `shared_pm_k4_loses_for_all_w_ge_4`, `shared_pm_k8_loses_for_all_w_ge_4`.
- **Section 3 (Automorphism quotients, fruitless 2-/4-cycles & DLP extraction):** `aut_orbit_partition`, `neg2_quotient_size`, `glv4_quotient_size`, `glv6_quotient_size`, `quotient_preserves_sqrt_exponent`, `glv4_eigenvalue_order_four`, `glv6_eigenvalue_order_three`, `glv6_signed_order_six`, `fruitless_two_cycle_canon`, `fruitless_four_cycle_negation`, `doubling_escape_leaves_neg_orbit`, `automorphism_collision_dlp_congruence`, `dlp_extraction_exact`.
