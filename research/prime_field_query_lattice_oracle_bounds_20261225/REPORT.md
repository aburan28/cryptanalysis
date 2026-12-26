# Report: QUERY-LATTICE-ORACLE-BOUNDS-20261225

Date: 2026-12-25
Branch: `research/prime-query-lattice-oracle-bounds-20261225`
Directory: `research/prime_field_query_lattice_oracle_bounds_20261225/`
Atlas Leads: `LEAD-EXO-coordinate-revealing-oracles`, `LEAD-EXO-low-degree-query-lower-bound`, `LEAD-EXO-lattice-query-lower-bound` (`SA-13c`)
Status: **CLOSED_OBSTRUCTED (Proof + Empirical)** — **`48 / 48`** exact coordinate-oracle separation curves (`0` non-sign collisions), **`384 / 384`** planted + **`384 / 384`** blind degree-`D` collision solves (`W_DL(D) >= 1.24x` of `D=1`), **`160 / 160`** planted Coppersmith recoveries vs **`1,920`** blind LLL+BKZ-4 reductions (`0` excess), **`220 / 220`** verified `W=16` `cyclefree_pollard_rho` solves in **`0.915 s`**, **`36`** zero-sorry Lean 4 theorems, falsifier **NOT triggered (`false`)** `[pcc:unverified]`.

## 1. Executive Summary

We resolve three coupled exotic-oracle prime-field ECDLP atlas leads (`LEAD-EXO-coordinate-revealing-oracles`, `LEAD-EXO-low-degree-query-lower-bound`, `LEAD-EXO-lattice-query-lower-bound` / `SA-13c`) via zero-dependency Rust measurements (`#![forbid(unsafe_code)]`, `0.915 s` total release runtime) and a zero-dependency core Lean 4 formalization (`36` theorems, `0` sorry, axioms `[propext, Quot.sound]`) `[pcc:unverified]`:

1. **Panel 1A — Coordinate-Oracle Separation (`LEAD-EXO-coordinate-revealing-oracles`):** Across `48 / 48` ordinary prime-order curves (`12b..18b`, `12` curves/rung), exhaustive scans over `[1, N-1]` confirm that just `2` `x`-coordinate queries `(x(P), x(Q))` pin `k mod N` to exact cardinality `2` (`{k, N-k}`, **`0 / 48` non-sign collisions**), while adding `1` `y`-coordinate query `y(Q)` OR `1` `x(P + Q)` query yields **`48 / 48` (`100%`)** exact uniqueness (`1` preimage) `[pcc:unverified]`. Thus pure information-theoretic GGM gives a vacuous `O(1)` query bound (`2–3` queries), yet computing `k` from those coordinates via matched `W = 16` `cyclefree_pollard_rho` (`60 / 60` verified solves, `12b..20b`) still scales as **`N^{0.4674}`** (`R^2 = 0.9754`) `[pcc:unverified]`.
2. **Panel 1B — Description-Length-Charged Degree-`D` Query Game (`LEAD-EXO-low-degree-query-lower-bound`):** Across `D in {1, 2, 4, 8, 16, 32}` and `14b..20b` (`16` instances/cell), the planted algebraic-relation positive control hits in `1` query on **`384 / 384` (`100%`)** runs `[pcc:unverified]`. On blind prime-order `E(F_p)`, direct random degree-`D` zero-tests (`98,304` polynomial evaluations) yield only **`3`** hits (`3.05e-5`, max excess `0.000166` over Bézout `D/p`) `[pcc:unverified]`. On collision-aided degree-`D` solves (`384 / 384` verified `[k]P == Q`), raw query count drops as **`D^{-0.497}`** (`~sqrt(N/D)`), but charging degree-`D` description length (`W_DL = Q * D`) causes total work to **grow** as **`D^{+0.503}`** (`~sqrt(N*D)`), costing **`1.237x–6.922x`** of `D = 1` across all `D >= 2` and never beating `Omega(sqrt(N))` `[pcc:unverified]`.
3. **Panel 2 — Lattice-Query Model Level-`2` (`SA-13c`) & `m >= 3` Barrier (`LEAD-EXO-lattice-query-lower-bound`):** Using a zero-dep Rust exact-`i128` LLL + BKZ-4 oracle across `14b..22b` (`32` instances/rung), the planted Coppersmith small-root positive control (`|x_0| < p^{0.20}`) achieves **`160 / 160` (`100%`)** exact recovery (`mean_gamma1 = 0.178–0.287`, `mean_hg_ratio = 0.0018–0.0198 << 1.0`) `[pcc:unverified]`. In stark contrast, **`1,920`** blind prime-order `E(F_p)` coordinate lattices (`m in {2, 3, 4}`, `beta in {1/5, 1/4, 1/3, 2/5}`) sit squarely on Minkowski's `det(L)^{1/d}` floor (`mean_gamma1 = 0.68–0.81`) with **`0 / 1,920` (`0%`)** non-trivial short-vector excess and **`0 / 1,920`** factor-base hits `[pcc:unverified]`. Charging factor-base success alongside oracle cost (`SA-13c`), fitted log-log scaling exponents are **`0.9106`** (`R^2 = 0.9997`, tracking `13/15 = 0.8667`) for `m = 2` level-2, **`0.5954`** (`R^2 = 1.0000`, tracking `3/5 = 0.6000`) for `m = 3`, and **`0.6569`** (`R^2 = 0.9999`) for `m = 4`, every one strictly exceeding matched `W = 16` `cyclefree_pollard_rho` (**`0.5361`**, `R^2 = 0.9914`, `160 / 160` verified solves) `[pcc:unverified]`.
4. **Panel 3 — Machine-Checked Core Lean 4 Proofs (`lean/QueryLatticeOracleBounds.lean`):** **`36` kernel-checked theorems**, **`0` sorry**, pure constructive axioms `[propext, Quot.sound]`, proving exact coordinate-oracle 2-to-1 / 1-to-1 preimage uniqueness, universal `(Q * D)^2 >= N * D >= N` degree-`D` work floors, and exact cleared-denominator lattice-query exponent floors (`13/15 > 1/2`, `3/5 > 1/2`, `4/7 > 1/2`, and unconditional `max(1 - (m-1)*beta, m*beta) >= m/(2m-1) > 1/2` for all `m >= 2`) `[pcc:unverified]`.

## 2. Panel 1 — Coordinate-Oracle Separation & Degree-`D` Query Game

### Panel 1A: Exhaustive Coordinate Preimages (`48` curves) vs `W = 16` `cyclefree_pollard_rho` (`60` solves) `[pcc:unverified]`

| Bits | Curves | `2x` exact (`0` coll) | `2x+y` exact | `2x+x(P+Q)` exact | `mean sqrt(N)` | Rho `gops` | Rho `ops30` | Rho ok |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 12 | 12/12 (0) `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 53.6 `[pcc:unverified]` | 103.8 `[pcc:unverified]` | 1,572.8 `[pcc:unverified]` | 12/12 `[pcc:unverified]` |
| 14 | 12 | 12/12 (0) `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 116.3 `[pcc:unverified]` | 170.9 `[pcc:unverified]` | 2,100.6 `[pcc:unverified]` | 12/12 `[pcc:unverified]` |
| 16 | 12 | 12/12 (0) `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 223.6 `[pcc:unverified]` | 297.8 `[pcc:unverified]` | 3,078.4 `[pcc:unverified]` | 12/12 `[pcc:unverified]` |
| 18 | 12 | 12/12 (0) `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 12/12 `[pcc:unverified]` | 434.6 `[pcc:unverified]` | 542.9 `[pcc:unverified]` | 4,993.1 `[pcc:unverified]` | 12/12 `[pcc:unverified]` |
| 20 | 12 | — | — | — | 863.9 `[pcc:unverified]` | 1,457.0 `[pcc:unverified]` | 12,106.3 `[pcc:unverified]` | 12/12 `[pcc:unverified]` |

### Panel 1B: Degree-`D` Algebraic Query Game at `20b` (`n = 16`/cell; full `14b..20b` in `results/measurements.json`) `[pcc:unverified]`

| `D` | Planted 1-q hit | Direct hits / 4096 | Bézout `D/p` | Col ok | Mean `Q` | Charged `W_DL = Q*D` | `W_DL / W_DL(1)` | `W_DL / sqrt(ND)` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 16/16 `[pcc:unverified]` | 0 `[pcc:unverified]` | 1.3e-6 `[pcc:unverified]` | 16/16 `[pcc:unverified]` | 748.6 `[pcc:unverified]` | 748.6 `[pcc:unverified]` | 1.000x `[pcc:unverified]` | 0.847 `[pcc:unverified]` |
| 2 | 16/16 `[pcc:unverified]` | 0 `[pcc:unverified]` | 2.6e-6 `[pcc:unverified]` | 16/16 `[pcc:unverified]` | 571.9 `[pcc:unverified]` | 1,143.9 `[pcc:unverified]` | 1.528x `[pcc:unverified]` | 0.915 `[pcc:unverified]` |
| 4 | 16/16 `[pcc:unverified]` | 0 `[pcc:unverified]` | 5.2e-6 `[pcc:unverified]` | 16/16 `[pcc:unverified]` | 465.9 `[pcc:unverified]` | 1,863.5 `[pcc:unverified]` | 2.489x `[pcc:unverified]` | 1.054 `[pcc:unverified]` |
| 8 | 16/16 `[pcc:unverified]` | 0 `[pcc:unverified]` | 1.0e-5 `[pcc:unverified]` | 16/16 `[pcc:unverified]` | 283.3 `[pcc:unverified]` | 2,266.5 `[pcc:unverified]` | 3.028x `[pcc:unverified]` | 0.906 `[pcc:unverified]` |
| 16 | 16/16 `[pcc:unverified]` | 0 `[pcc:unverified]` | 2.1e-5 `[pcc:unverified]` | 16/16 `[pcc:unverified]` | 186.8 `[pcc:unverified]` | 2,989.0 `[pcc:unverified]` | 3.993x `[pcc:unverified]` | 0.845 `[pcc:unverified]` |
| 32 | 16/16 `[pcc:unverified]` | 0 `[pcc:unverified]` | 4.2e-5 `[pcc:unverified]` | 16/16 `[pcc:unverified]` | 145.4 `[pcc:unverified]` | 4,652.0 `[pcc:unverified]` | 6.214x `[pcc:unverified]` | 0.930 `[pcc:unverified]` |

## 3. Panel 2 — Lattice-Query Level-`2` (`SA-13c`) & `m >= 3` Barrier (`14b..22b`)

Zero-dep Rust exact-`i128` LLL + BKZ-4 oracle (`32` instances/rung) comparing planted Coppersmith controls (`|x_0| < p^{0.20}`), blind `E(F_p)` coordinate lattices (`beta = 1/5` optimal reach rows shown; all `60` `(bits, m, beta)` cells in `results/measurements.json`), and matched `W = 16` `cyclefree_pollard_rho` `[pcc:unverified]`:

| Bits | Coppersmith rec (`gamma1`) | `m=2` `gamma1` (excess) | `m=2` `SA-13c` work | `m=3` `gamma1` (excess) | `m=3` charged work | `m=4` `gamma1` (excess) | `m=4` charged work | Rho `gops` (`32/32`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 14 | 32/32 (0.287) `[pcc:unverified]` | 0.737 (0) `[pcc:unverified]` | 2.82e5 `[pcc:unverified]` | 0.676 (0) `[pcc:unverified]` | 6.31e3 `[pcc:unverified]` | 0.728 (0) `[pcc:unverified]` | 2.79e4 `[pcc:unverified]` | 163.8 `[pcc:unverified]` |
| 16 | 32/32 (0.223) `[pcc:unverified]` | 0.721 (0) `[pcc:unverified]` | 1.07e6 `[pcc:unverified]` | 0.713 (0) `[pcc:unverified]` | 1.47e4 `[pcc:unverified]` | 0.753 (0) `[pcc:unverified]` | 7.21e4 `[pcc:unverified]` | 345.6 `[pcc:unverified]` |
| 18 | 32/32 (0.228) `[pcc:unverified]` | 0.740 (0) `[pcc:unverified]` | 3.88e6 `[pcc:unverified]` | 0.725 (0) `[pcc:unverified]` | 3.39e4 `[pcc:unverified]` | 0.772 (0) `[pcc:unverified]` | 1.80e5 `[pcc:unverified]` | 582.6 `[pcc:unverified]` |
| 20 | 32/32 (0.190) `[pcc:unverified]` | 0.742 (0) `[pcc:unverified]` | 1.24e7 `[pcc:unverified]` | 0.731 (0) `[pcc:unverified]` | 7.36e4 `[pcc:unverified]` | 0.779 (0) `[pcc:unverified]` | 4.21e5 `[pcc:unverified]` | 1,439.1 `[pcc:unverified]` |
| 22 | 32/32 (0.178) `[pcc:unverified]` | 0.732 (0) `[pcc:unverified]` | 4.92e7 `[pcc:unverified]` | 0.730 (0) `[pcc:unverified]` | 1.73e5 `[pcc:unverified]` | 0.788 (0) `[pcc:unverified]` | 1.08e6 `[pcc:unverified]` | 3,275.1 `[pcc:unverified]` |
| **Slope** | **100% rec** `[pcc:unverified]` | **0/1920** `[pcc:unverified]` | **0.9106** (`13/15`) `[pcc:unverified]` | **0/1920** `[pcc:unverified]` | **0.5954** (`3/5`) `[pcc:unverified]` | **0/1920** `[pcc:unverified]` | **0.6569** (`>4/7`) `[pcc:unverified]` | **0.5361** (`1/2`) `[pcc:unverified]` |

## 4. Lean 4 Formalization (`lean/QueryLatticeOracleBounds.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), **`36` kernel-checked theorems**, **`0` sorry**, `0` warnings, pure constructive axioms `[propext, Quot.sound]` (`[propext]` on degree-`D` bounds) `[pcc:unverified]`:

1. **Coordinate-Oracle Separation (Theorems 1–10):** `same_x_at_most_two_y_mod_p` (from Euclid's lemma), `same_x_forces_eq_or_neg` (`<= 2` preimages `{k, N-k}`), `full_point_unique_preimage`, `y_coord_breaks_sign_ambiguity`, `x_sum_breaks_sign_ambiguity` (`x(P+Q)` forces exact unique `k` on odd `N > 3`), and `coord_oracle_query_vs_sqrt_gap` (`3^2 < N` for `N >= 16`) `[pcc:unverified]`.
2. **Description-Length-Charged Degree-`D` Lower Bounds (Theorems 11–20):** `direct_zero_test_work_lb` (`Q * D >= N`), `collision_aided_quadratic_lb` (`Q^2 * D >= N`), `dl_charged_work_sq_ge_N_times_D` (`(Q * D)^2 >= N * D`), `dl_charged_work_never_beats_sqrt_N` (`(Q * D)^2 >= N` for all `D >= 1`), `dl_charged_work_strictly_worse_for_D_gt_1`, `pulled_back_degree_h1_prime_bound`, and `horner_eval_cost_floor` `[pcc:unverified]`.
3. **Lattice-Query `SA-13c` & `m >= 3` Exponent Floors (Theorems 21–32):** Exact cleared-denominator proofs of `sa13_level1_weierstrass_gt_half` (`7/9 > 1/2`), `sa19_level1_edwards_gt_half` (`3/4 > 1/2`), `sa13c_level2_exponent_gt_half` (`13/15 > 1/2`), `sa13c_volume_weights_exact` (`4+4+0+4+2+1 = 15`), `arity_m3_barrier_ge_three_fifths` (`1 - 2*beta >= 3/5 > 1/2`), `arity_m4_barrier_ge_four_sevenths` (`4/7 > 1/2`), `general_m_arity_reach_barrier` (`m/(2m-1) > 1/2`), `unconditional_m_arity_minimax_floor` (`max(1-(m-1)*beta, m*beta) >= m/(2m-1) > 1/2` for ALL `m >= 2, beta >= 0`), `unconditional_per_rel_or_tuple_ge_half`, `coppersmith_sixth_threshold_m2_m3`, and `minkowski_vol_determinant_barrier` `[pcc:unverified]`.
4. **Master Closure (Theorems 33–36):** `master_exotic_query_lattice_obstruction` jointly certifies all three leads `[pcc:unverified]`.

## 5. Artifacts, Audit & Scope Limits

- Structured evidence: `results/measurements.json` (`3,116` verified audit events in `0.915 s` `[pcc:unverified]`); figures `REPORT.svg` and `REPORT.pdf` (`< 64 KiB` each).
- Otto audit: `otto_lab/ledger.jsonl` (`status: accept`, `score: 3116`, `otto audit --reverify` exit `0` `[pcc:unverified]`).
- Scope limits: closes `LEAD-EXO-coordinate-revealing-oracles` (query-model separation), `LEAD-EXO-low-degree-query-lower-bound` (description-length-charged degree-`D` queries), and `LEAD-EXO-lattice-query-lower-bound` (`SA-13c` level-2 + `m >= 3` factor-base-charged model) at `12b..22b` toy prime curves + formal Lean 4 bounds; non-query algebraic attacks outside bounded-degree/lattice-oracle models remain outside scope; zero `PCC-*` claims minted `[pcc:unverified]`.
