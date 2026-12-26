# Unified Driven-Diffusion Rank-Growth Optimal Stopping and Correlated-Target Relation-Matrix Linear Algebra (`L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221`)

- **Study ID:** `L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221` `[pcc:unverified]`
- **Branch / Freeze / Implementation SHAs:** `research/prime-l4c4-diffusive-la-20261221` · Freeze `df4c44ad62d3ebf6ee49f6ad3309c1c98d944a71` · Implement `26f4d91cef1279f75fccc9f4ffb28853891d098f` `[pcc:unverified]`
- **Benchmark Record:** `benchmarks/records/20261221T1809Z-prime-l4c4-diffusive-la.json` (`commit_dirty: false`, `71.4754 s` wall on `wrx90`) `[pcc:unverified]`
- **Otto Lab:** `research/prime_field_l4c4_diffusive_la_20261221/otto_lab/` (`64` hash-chained ledger entries, `49 / 49` runs replayed with `0` mismatches, `V0-certificate` `lake build` and `V1-lean` `stopping_time_lower_bound` accepted, `otto audit --reverify` exit `0`) `[pcc:unverified]`
- **Verdict:** **Negative / closed for both leads (`joint_falsifier_fired = false`)** — all five pre-registered predictions (`P1`–`P5`) hold `[pcc:unverified]`.

## 1. Executive Summary

This study unifies and resolves two prime-field index-calculus (IC) leads under a frozen three-commit protocol with zero external Rust or Lean dependencies `[pcc:unverified]`:

1. **Arm 1 (`L4` Driven-Diffusion Rank-Growth & Optimal-Stopping Scheduler, `8` scaling cells x `200` primary + `200` A/A seeds = `3,200` trajectories across `n in {20, 22}` bits, `B in {256, 512, 1024}`, `m in {2, 3}`):**
   - **Hypergraph vs 1D Fokker-Planck calibration (`P1` confirmed):** True mod-`r` Semaev `S_2` and `S_3` relation rows agree with the occupancy-driven Erdős–Rényi `m`-sparse hypergraph rank profile at `t = B` hits within `0.0094%..0.3871%` (`<= 0.39% << 10%`) across all `8` cells `[pcc:unverified]`. By contrast, the naive 1D autonomous rank-closure Fokker-Planck ODE `dr/dc = 1 - r^m` (`r_2(1) = tanh(1) = 0.7616`, `r_3(1) = 0.8230`) sits at `8.98%..9.43%` deviation for `m = 2` (`<= 10%`) and trips the `> 10%` deviation gate at `m = 3` (`12.34%..12.93%`), proving that sparse `m = 3` rank evolution is non-Markovian in `R(t)` alone because it is governed by untouched-column occupancy and `2`-core topology `[pcc:unverified]`.
   - **Bellman SDP optimal stopping (`P2` confirmed):** Under zero-excess causal-slack feasibility (`1 <= delta <= (B - 1) - R`), backward-induction Bellman dynamic programming stops at exact rank `B - 1` with `0.0000` excess rows across all `1,600` primary trajectories (`1.000000x` exact query parity with per-step online pivot tracking) while reducing rank-verification invocations by `5.4x..7.1x` `[pcc:unverified]`. Against the nominal fixed over-collection budget `t_fixed = ceil(1.10 x E[tau_{B-1}])`, Bellman stopping achieves `0.9073x..0.9103x` queries (`8.97%..9.27%` savings, strictly `< 10%`; `0.8741x..0.8881x` or `11.19%..12.59%` when straggler `+10%` top-up batches are charged) `[pcc:unverified]`. Across `B in {256, 512, 1024}`, `E[tau_{B-1}^{(queries)}] / (B / p_hit)` grows monotonically (`2.5926 -> 2.9179 -> 3.3224` at `m = 2`; `1.6973 -> 1.9263 -> 2.1757` at `m = 3`) with fitted log-log slopes `1.024310` (`m = 2`) and `1.179795` (`m = 3`), both `>= 1.00` (`0` super-constant exponent reduction) `[pcc:unverified]`.

2. **Arm 2 (`C4 / SUBEXP-3` Correlated-Target Relation-Matrix Linear Algebra, `8` ladder cells x `16` paired seeds x `5` schedules = `640` full-rank `B x B` matrices across `n in {17, 19, 21, 23}` bits, `B in {64, 128, 256, 512}`, `m in {2, 3}`):**
   - **`100%` blind coordinate-only DLP recovery (`P3` confirmed):** Both Markowitz structured Gaussian elimination (SGE) and scalar Sparse Wiedemann (Berlekamp-Massey with multiplicative residual annihilator composition) solve `M^T y = w (mod r)` and recover exact `x_secret` verified on the curve by `[x_recovered] G == Q` on `640 / 640` (`100.0%`) instances with `0` disagreements `[pcc:unverified]`.
   - **Discrete-log scrambling invariance (`P4` confirmed):** Across all `8` cells, `correlated_ap` (`R_j = R_0 + [j] T`) never beats `iid_uniform` or `erdos_renyi_null` below the `0.80x` falsifier threshold (`min = 0.9226x` on Markowitz GE; `0.9843x..1.0025x` on Wiedemann Krylov minimal-polynomial degree; `0.9867x..1.0092x` on `M^T M` fourth spectral moment `mu_4`) `[pcc:unverified]`. Against `erdos_renyi_null`, `8 / 8` cells sit strictly inside `[0.80, 1.25]x` on Markowitz GE (`0.9648x..1.1636x`), Krylov degree (`0.9862x..1.0020x`), and `mu_4` (`0.9867x..1.0092x`) `[pcc:unverified]`.
   - **Positive & A/A controls (`P5` confirmed):** `planted_banded` (`8 x 8` periodic blocks, `bandwidth <= 7 <= 8`) achieves `7.96x..69.34x` Wiedemann Krylov degree reduction across all `8 / 8` cells (`deg 7.31..8.00` vs `63.44..511.75`) and up to `39.61x` Markowitz GE `F_r`-mul speedup at `m = 3, B = 512` (`6.63x` at `B = 128`, `16.33x` at `B = 256`, `39.61x` at `B = 512`; at `m = 2`, unicyclic graph elimination is closed under row weight `<= 2`, requiring only `3.44..4.25` non-unit `F_r` muls across all unbanded ensembles) `[pcc:unverified]`.

## 2. Arm 1 (`L4`) Empirical Results: Fokker-Planck Rank Growth and Bellman Stopping

Canonical prime-order curves selected by the frozen Hasse-interval BSGS rule are `E_{20} / F_{1046497}` (`y^2 = x^3 - 3x + b`, prime order `r_{20} = 1046701`) and `E_{22} / F_{4190189}` (prime order `r_{22} = 4188089`), with `0` Semaev `f_3` or `f_4` polynomial violations across all runs `[pcc:unverified]`.

| Cell | `B` | `m` | `p_hit` | `E[R(B)]` emp | `1D FP` (`err%`) | `ER hyp` (`err%`) | `E[tau_q]` | `tau_q / (B/p_hit)` | `t_opt / fixed_nom` | `t_opt / fixed_comp` | `A/A` ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `L4-N20-B256-M2` | `256` | `2` | `0.1171` | `214.43` | `194.21` (`9.43%`) | `215.26` (`0.39%`) | `5669.19` | `2.5926` | `0.9080x` | `0.8792x` | `0.9787x` `[pcc:unverified]` |
| `L4-N20-B512-M2` | `512` | `2` | `0.3936` | `428.14` | `389.17` (`9.10%`) | `429.67` (`0.36%`) | `3806.05` | `2.9261` | `0.9097x` | `0.8838x` | `1.0352x` `[pcc:unverified]` |
| `L4-N22-B512-M2` | `512` | `2` | `0.1174` | `428.80` | `389.17` (`9.24%`) | `429.67` (`0.20%`) | `12693.79` | `2.9097` | `0.9103x` | `0.8819x` | `1.0129x` `[pcc:unverified]` |
| `L4-N22-B1024-M2` | `1024` | `2` | `0.3935` | `855.96` | `779.11` (`8.98%`) | `859.00` (`0.36%`) | `8645.13` | `3.3224` | `0.9090x` | `0.8881x` | `1.0005x` `[pcc:unverified]` |
| `L4-N20-B256-M3` | `256` | `3` | `1.0000` | `240.74` | `209.88` (`12.82%`) | `240.70` (`0.02%`) | `445.51` | `1.7403` | `0.9073x` | `0.8741x` | `0.9631x` `[pcc:unverified]` |
| `L4-N22-B256-M3` | `256` | `3` | `0.9949` | `241.04` | `209.88` (`12.93%`) | `240.70` (`0.14%`) | `436.74` | `1.6973` | `0.9089x` | `0.8786x` | `1.0122x` `[pcc:unverified]` |
| `L4-N22-B512-M3` | `512` | `3` | `1.0000` | `480.96` | `420.57` (`12.56%`) | `480.92` (`0.01%`) | `986.28` | `1.9263` | `0.9090x` | `0.8836x` | `0.9939x` `[pcc:unverified]` |
| `L4-N22-B1024-M3` | `1024` | `3` | `1.0000` | `960.45` | `841.97` (`12.34%`) | `962.54` (`0.22%`) | `2227.93` | `2.1757` | `0.9090x` | `0.8872x` | `1.0075x` `[pcc:unverified]` |

- **Variance & threshold comparative statics:** Empirical `Var[R(B)]` matches Erdős–Rényi hypergraph variance (`17.48` vs `18.73` at `B=256, m=2`; `22.33` vs `21.73` at `B=512, m=3`) while 1D linear-noise Fokker-Planck variance (`v_2(1) B = 0.07174 B`) tracks `m = 2` (`18.29` at `B=256`, `36.66` at `B=512`) and overpredicts `m = 3` (`28.68` vs `22.33` at `B=512`) `[pcc:unverified]`. Unconstrained Bellman sweeps across `c_check in {0, 20, 200, 2000}` confirm non-decreasing optimal batch thresholds `delta_opt(B - 8, c_check)` in every cell (e.g. `[5, 43, 64, 64]` on `L4-N22-B256-M3`) `[pcc:unverified]`.

## 3. Arm 2 (`C4 / SUBEXP-3`) Empirical Results: Correlated-Target Linear Algebra

Canonical ladder curves are `E_{17}/F_{130307}` (`r = 130303`), `E_{19}/F_{522811}` (`r = 523801`), `E_{21}/F_{2094233}` (`r = 2093893`), and `E_{23}/F_{8382797}` (`r = 8380453`) `[pcc:unverified]`. Every matrix (`640 / 640`) achieved exact blind `[x_recovered] G == Q` parity between Markowitz GE and Sparse Wiedemann `[pcc:unverified]`.

| Cell (`n, B, m`) | `AP` GE muls (fill) | `IID` GE muls | `ER` GE muls | `AP / ER` GE | `AP / IID` GE | `AP / ER` Krylov (`deg`) | `AP / ER` `mu_4` | `Banded` GE speedup | `Banded` Krylov speedup |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `C4-N17-B64-M2` | `4.00` (`4.0`) | `3.56` | `3.44` | `1.1636x` | `1.1228x` | `0.9862x` (`62.56`) | `1.0074x` | `0.29x` | `8.46x` `[pcc:unverified]` |
| `C4-N19-B128-M2` | `4.19` (`5.4`) | `4.06` | `3.75` | `1.1167x` | `1.0308x` | `0.9971x` (`127.31`) | `0.9950x` | `0.17x` | `17.46x` `[pcc:unverified]` |
| `C4-N21-B256-M2` | `4.06` (`11.6`) | `4.00` | `3.56` | `1.1404x` | `1.0156x` | `0.9993x` (`255.25`) | `0.9976x` | `0.10x` | `33.78x` `[pcc:unverified]` |
| `C4-N23-B512-M2` | `3.94` (`9.3`) | `4.06` | `3.75` | `1.0500x` | `0.9692x` | `0.9999x` (`511.31`) | `1.0054x` | `0.06x` | `69.34x` `[pcc:unverified]` |
| `C4-N17-B64-M3` | `52.25` (`105.3`) | `49.06` | `48.06` | `1.0871x` | `1.0650x` | `1.0020x` (`63.81`) | `1.0092x` | `2.95x` | `7.96x` `[pcc:unverified]` |
| `C4-N19-B128-M3` | `162.94` (`248.2`) | `150.06` | `158.69` | `1.0268x` | `1.0858x` | `1.0020x` (`127.88`) | `0.9867x` | `6.63x` | `16.08x` `[pcc:unverified]` |
| `C4-N21-B256-M3` | `806.12` (`763.7`) | `632.75` | `788.81` | `1.0219x` | `1.2740x` | `0.9993x` (`255.75`) | `0.9933x` | `16.33x` | `32.76x` `[pcc:unverified]` |
| `C4-N23-B512-M3` | `4604.38` (`2186.1`) | `4990.69` | `4772.50` | `0.9648x` | `0.9226x` | `1.0001x` (`511.81`) | `1.0025x` | `39.61x` | `66.57x` `[pcc:unverified]` |

- **Note on `C4-N21-B256-M3` `AP / IID` (`1.2740x`):** On `16` seeds, `iid_uniform` happened to sample a low-fill draw (`632.75` vs `iid_uniform_aa = 776.12`, giving `A/A` ratio `1.2266x` and `erdos_renyi_null = 788.81`), whereas `correlated_ap = 806.12` matches `erdos_renyi_null` at `1.0219x` and `iid_uniform_aa` at `1.0387x` — confirming statistical equivalence and zero speedup (`min = 0.9226x >> 0.80x` falsifier floor) `[pcc:unverified]`.

## 4. Core Lean 4 Formalization (`lean/DiffusiveStopping.lean`) and Otto Audit

- **Core Lean 4 (`leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`, axioms `[propext, Quot.sound]` only):**
  1. `rank_increment_drift_partition`, `rank_increment_drift_positive_absorbing`, `rank_increment_drift_lower_bound`, and `rank_increment_drift_strict_decay`: prove `q^k + (q^B - q^k) = q^B`, `0 < q^B - q^k` for `2 <= q` and `k < B`, `(q - 1) q^k <= q^B - q^k`, and strict drift decay with `k` `[pcc:unverified]`.
  2. `stopping_time_lower_bound` and `causal_slack_zero_overshoot_bound`: prove `B - 1 <= tau` and `(B - 1) - R(t_0) <= tau - t_0` for every valid sequential arrival process `R(0) = 0, R(t + 1) <= R(t) + 1` `[pcc:unverified]`.
  3. `bellman_value_monotone_in_check_cost`, `bellman_single_crossing_preference`, and `bellman_optimal_threshold_monotone`: prove single-crossing comparative statics and non-decreasing optimal batch thresholds `optBatchSize` in `c_check` `[pcc:unverified]`.
- **Otto Verification (`otto_lab/`):** Both preregistered hypotheses (`9da0e3e7da15` for `L4`, `4c71987479b5` for `C4`) judged `refuted`, replayed (`49 / 49` runs, `0` mismatches), backed by accepted `V0-certificate` (`lake build`) and `V1-lean` claims, distilled into observed `dead_end` fact `106c7b849bb0`, and audited via `otto audit --reverify` (`64` entries, exit `0`) `[pcc:unverified]`.

## 5. Artifacts and Scope Limits

- **Committed files:** [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json), [results-summary.json](results-summary.json), [DiffusiveStopping.lean](lean/DiffusiveStopping.lean), [main.rs](native/src/main.rs), [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf), and `otto_lab/ledger.jsonl` `[pcc:unverified]`.
- **Limits:** Toy prime-order curves (`17..23` bits) establish structural equivalence of Semaev IC relation matrices to Erdős–Rényi hypergraphs and constant-factor limits of rank-stopping schedulers; no sub-rho ECDLP claim is made `[pcc:unverified]`.
