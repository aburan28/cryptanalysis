# Tropical Initial-Ideal & Weighted-Order Search for the Kummer/QRS Semaev F4 Fall-Degree Slope (`L2-STAIRCASE-SLOPE-20261221`)

## Executive summary

We executed the frozen Cross-Math L2 study (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`) on the Petit-Kosters-Messeng (PKM) Kummer squaring-chain tower (`y_{i,1} = x_i^2, ..., y_{i,t-1}^2 = 1`, `|V| = 2^t`) coupled with Semaev `S_3` (`m = 2`, `t in {2, 3, 4, 5, 6}`) and chained `S_4` (`m = 3`, `t in {2, 3, 4}`) over `F_p` at `p in {12289, 40961}` (`E_{12289}: y^2 = x^3 + 3 x + 9`, prime order `12143`; `E_{40961}: y^2 = x^3 + 3 x + 39`, prime order `40699`), evaluating `35` tropical weight schedules (`1,120` exact pure-Rust weighted tower-quotient Macaulay filtrations across `32` planted and random instances) alongside `7` `msolve` 0.11.0 schedules (`224` first-Groebner-basis runs) `[pcc:unverified]`.

- **Decision: Falsifier did NOT fire (`falsifier_fired = false`); closed as an exact algebraic staircase-floor obstruction for tropical weight cones `[pcc:unverified]`.** Across `t = 3, 4, 5, 6` at `m = 2`, no tropical weight vector lowers weighted quotient-Macaulay columns below `degrevlex` (`global_min_vs_uniform_ratio_m2_t3_6 = 1.0000x`, vs the `<= 0.50x` breakthrough threshold) `[pcc:unverified]`.
- **P1 confirmed (`1,120 / 1,120` weighted solves, `0` failures):** Even though the `35` weight vectors traverse `17` to `32` distinct Groebner cones of `I_tower` per cell (including monomial cones, pole-weighted tropical walls with `m (t - 1)` binomial initial forms `x_i^2 - y_{i,1}`, and super-doubling mixed-radix cones collapsing bottom squaring levels), `|Std_{<_w}(I_tower)| = dim_{F_p}(R_tower / I_tower) = 2^{m t}` holds in `1,120 / 1,120` runs (`16, 64, 256, 1024, 4096` at `m = 2`; `64, 512, 4096` at `m = 3`), and `|Std_{<_w}(I_full)| = dim_{F_p}(R / I_full)` matches the exact Chinese-Remainder-Theorem closure oracle and `msolve` 0.11.0 `-g 1` (`128 / 128` DRL checks) with `0` disagreements `[pcc:unverified]`.
- **P2 confirmed at `m = 2` (`4.0000x >= 3.5x`), missed at `m = 3` (`8.0000x` floor vs `12.0x` band):** At `m = 2`, every single one of the `35` tropical weight vectors requires all `4^t` quotient staircase columns (`16, 64, 256, 1024, 4096`) at minimal solving degree `W_solve(w, t)`, giving an exact per-level ratio of `4.0000x` (`log_2` slope `2.0000`, confirming P2's `>= 3.5x` bound) `[pcc:unverified]`. At `m = 3`, `pole` (`2^k`) grows by `11.37x-13.12x` per level (geometric mean `12.23x`), `uniform` grows by `8.42x-9.50x` (geometric mean `9.16x`), `reverse_tower` grows by `8.13x-8.57x` (geometric mean `8.31x`), and the global minimum step ratio across all `35` schedules is `8.0000x` (`search_07`) `[pcc:unverified]`. P2's preregistered `>= 12x` threshold at `m = 3` is missed because the invariant `m = 3` Kummer quotient staircase grows by `2^m = 2^3 = 8.0x` per tower level `t` (times weak linear growth in the auxiliary chain degree `deg(u)`), establishing an unbroken `>= 8.0000x` exponential floor rather than `12x` `[pcc:unverified]`.
- **Auxiliary-abscissa `u`-weighting effect at `m = 3`:** Weighting the internal chain variable `u` heavier than tower variables (`search_11` with `w(x_i) = 2, w(u) = 7, w(y_{i,1..3}) = (2, 6, 2)`) trims redundant `u^r` layers from `10.0` layers (`40,960 / 4,096` in `uniform`) down to `5.85` layers (`23,966 / 4,096`, `0.5455x-0.5851x` of `uniform`), but still grows by `8.42x-9.26x` per level `t` because the `8^t` tower base is untouched `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before initializing benchmark record `20261222T0419Z-prime-l2-tropical-staircase-r1`.

![Weighted quotient-Macaulay and msolve 0.11.0 column scaling across tower depth t](REPORT.svg)

## 1. Exact pure-Rust tropical staircase & weighted Macaulay measurements

Table 1 reports the exact metrics from `results-summary.json` for `p = 12289` (`E: y^2 = x^3 + 3 x + 9`, `r = 12143`; `p = 40961` agrees identically in all `m = 2` column counts and all `m = 3` `uniform`, `pole`, and `reverse_tower` column counts) `[pcc:unverified]`. `cones` counts distinct leading-monomial cones of `G_w(I_tower)` traversed by the `35` weight vectors `[pcc:unverified]`.

| `m` | `t` (`size V`) | Target (`d_sol`) | Cones | `uniform` (`W / d_fall / cols / rk`) | `pole` `2^k` (`W / d_fall / cols / wall`) | `reverse_tower` (`W / d_fall / cols`) | Best of `32` searched (`sched: cols`) | Worst searched `cols` |
|---:|---|---:|---:|---|---|---|---|---:|
| 2 | 2 (`4`) | planted (`2`) | 17 | `5 / 4 / 16 / 14` | `9 / 6 / 16 / 2` | `9 / 6 / 16` | `search_00: 16` (`1.000x`) | 16 |
| 2 | 2 (`4`) | random (`0`) | 17 | `6 / 4 / 16 / 16` | `10 / 6 / 16 / 2` | `10 / 6 / 16` | `search_00: 16` (`1.000x`) | 16 |
| 2 | 3 (`8`) | planted (`2`) | 25 | `7 / 4 / 64 / 62` | `17 / 10 / 64 / 4` | `21 / 12 / 64` | `search_00: 64` (`1.000x`) | 64 |
| 2 | 3 (`8`) | random (`0`) | 25 | `8 / 4 / 64 / 64` | `18 / 10 / 64 / 4` | `22 / 12 / 64` | `search_00: 64` (`1.000x`) | 64 |
| 2 | 4 (`16`) | planted (`2`) | 30 | `9 / 4 / 256 / 254` | `33 / 18 / 256 / 6` | `45 / 24 / 256` | `search_00: 256` (`1.000x`) | 256 |
| 2 | 4 (`16`) | random (`0`) | 30 | `10 / 4 / 256 / 256` | `34 / 18 / 256 / 6` | `46 / 24 / 256` | `search_00: 256` (`1.000x`) | 256 |
| 2 | 5 (`32`) | planted (`4`) | 32 | `11 / 4 / 1024 / 1020` | `64 / 34 / 1024 / 8` | `93 / 48 / 1024` | `search_00: 1024` (`1.000x`) | 1024 |
| 2 | 5 (`32`) | random (`0`) | 32 | `12 / 4 / 1024 / 1024` | `66 / 34 / 1024 / 8` | `94 / 48 / 1024` | `search_00: 1024` (`1.000x`) | 1024 |
| 2 | 6 (`64`) | planted (`4`) | 32 | `13 / 4 / 4096 / 4092` | `128 / 66 / 4096 / 10` | `188 / 96 / 4096` | `search_00: 4096` (`1.000x`) | 4096 |
| 2 | 6 (`64`) | random (`0`) | 32 | `14 / 4 / 4096 / 4096` | `130 / 66 / 4096 / 10` | `190 / 96 / 4096` | `search_00: 4096` (`1.000x`) | 4096 |
| 3 | 2 (`4`) | planted (`6`) | 20 | `10 / 4 / 512 / 467` | `12 / 6 / 544 / 3` | `17 / 8 / 448` | `search_11: 299` (`0.584x`) | 1792 |
| 3 | 2 (`4`) | random (`0`) | 20 | `10 / 4 / 512 / 473` | `13 / 6 / 608 / 3` | `18 / 8 / 480` | `search_11: 320` (`0.625x`) | 1792 |
| 3 | 3 (`8`) | planted (`6`) | 25 | `13 / 4 / 4864 / 4568` | `22 / 10 / 6400 / 6` | `38 / 16 / 3840` | `search_31: 2743` (`0.564x`) | 16128 |
| 3 | 3 (`8`) | random (`0`) | 25 | `13 / 4 / 4864 / 4574` | `23 / 10 / 6912 / 6` | `39 / 16 / 3968` | `search_31: 2889` (`0.594x`) | 16640 |
| 3 | 4 (`16`) | planted (`6`) | 30 | `15 / 4 / 40960 / 38666` | `42 / 18 / 83973 / 9` | `80 / 32 / 31744` | `search_11: 23966` (`0.585x`) | 147456 |
| 3 | 4 (`16`) | random (`0`) | 30 | `16 / 4 / 45056 / 42768` | `43 / 18 / 88065 / 9` | `81 / 32 / 32256` | `search_11: 24576` (`0.545x`) | 147456 |

### Algebraic mechanism of the `2^{m t}` staircase floor

At `m = 2`, `R_tower / I_tower` is isomorphic via Chinese Remainder Theorem to `prod_{(v_1, v_2) in mu_{2^t}^2} F_p` of dimension `4^t` `[pcc:unverified]`. In every Groebner cone `<_w`, `Std_{<_w}(I_tower)` is a finite Cartesian box `prod_j {0 .. c_j - 1}` of cardinality `4^t` with a unique maximum-weight corner monomial `M_top(w)` (under `uniform`, the multilinear product of degree `2 t`, giving `W_solve = 2 t + 2` for `random` and `2 t + 1` for `planted`; under `pole`, `wdeg = 2 (2^t - 1)`, giving `W_solve = 2^{t+1} + 2` for `random`) `[pcc:unverified]`. Eliminating both summands over `mu_{2^t}^2` requires reaching `M_top(w)`, sweeping `100%` of the `4^t` staircase under every positive weight vector `w` `[pcc:unverified]`. Under `pole` (`w(y_{i,k}) = 2^k`), `in_w(G_w(I_tower))` explicitly exhibits all `m (t - 1)` tropical-wall binomials `x_i^2 - y_{i,1}, ..., y_{i,t-2}^2 - y_{i,t-1}` alongside `y_{i,t-1}^2`, whereas `uniform` and `reverse_tower` sit in strict monomial cones `[pcc:unverified]`.

## 2. `msolve` 0.11.0 first-GB matrix columns & rounds across `7` schedules

Table 2 summarizes `msolve` 0.11.0 (`first_gb_max_cols` and `[rounds, D]`) across variable orderings, 2-block elimination orders, and `h`-homogenization on planted targets (`p = 12289`; `p = 40961` agrees within `<= 3.2%` on all DRL/top-`y`/homog columns) `[pcc:unverified]`.

| `m` | `t` (`size V`) | `drl_x_first` | `drl_y_top_first` | `drl_level_interleaved` | `drl_random_perm` | `elim_x_block` | `elim_top_y_block` | `homog_drl` |
|---:|---|---|---|---|---|---|---|---|
| 2 | 2 (`4`) | `37 [8, D=6]` | `37 [8, D=6]` | `37 [8, D=6]` | `37 [8, D=6]` | `35 [6, D=4]` | `21 [6, D=6]` | `31 [4, D=7]` |
| 2 | 3 (`8`) | `127 [11, D=6]` | `133 [11, D=6]` | `127 [11, D=6]` | `126 [11, D=6]` | `140 [10, D=5]` | `76 [10, D=6]` | `75 [6, D=9]` |
| 2 | 4 (`16`) | `282 [13, D=6]` | `301 [13, D=6]` | `278 [13, D=6]` | `287 [13, D=6]` | `440 [14, D=6]` | `193 [14, D=6]` | `206 [8, D=11]` |
| 2 | 5 (`32`) | `597 [16, D=6]` | `614 [16, D=6]` | `572 [16, D=6]` | `597 [16, D=6]` | `1598 [19, D=8]` | `512 [18, D=6]` | `477 [10, D=13]` |
| 2 | 6 (`64`) | `2005 [20, D=6]` | `2474 [20, D=6]` | `1749 [20, D=6]` | `2333 [20, D=6]` | `7037 [19, D=7]` | `1427 [20, D=6]` | `2915 [26, D=16]` |
| 3 | 2 (`4`) | `368 [19, D=7]` | `369 [19, D=7]` | `368 [19, D=7]` | `368 [19, D=7]` | `397 [18, D=7]` | `151 [24, D=7]` | `337 [7, D=10]` |
| 3 | 3 (`8`) | `3130 [26, D=7]` | `3154 [25, D=7]` | `3015 [25, D=7]` | `3073 [25, D=7]` | `6479 [19, D=9]` | `1431 [28, D=7]` | `2376 [10, D=13]` |
| 3 | 4 (`16`) | `12908 [29, D=8]` | `12659 [29, D=8]` | `12316 [29, D=8]` | `12327 [29, D=8]` | `100810 [26, D=13]` | `11806 [35, D=8]` | `17713 [12, D=15]` |

Permuting variable order within unweighted DRL changes `first_gb_max_cols` by at most `12.8%` at `m = 2, t = 6` (`1,749` vs `2,005`) and `4.6%` at `m = 3, t = 4` (`12,316` vs `12,908`), because `y_{i,k}^2` has higher unweighted total degree than `y_{i,k+1}` under every variable permutation `[pcc:unverified]`. Eliminating `(x, u)` first (`elim_x_block`, tropical limit `w(x, u) >> w(y)`) inflates `first_gb_max_cols` by `3.51x` at `m = 2, t = 6` and `7.81x-9.06x` at `m = 3, t = 4` (`100,810-116,883` cols), while collapsing only the top `y_{i,t-1}` block (`elim_top_y_block`) yields a modest `0.71x-0.91x` constant factor by trading one tower variable for a quartic top equation (`y_{i,t-2}^4 = 1`) without lowering the per-level growth slope `[pcc:unverified]`.

## 3. Core Lean 4 formalization, Otto audit, and controls

- **Core Lean 4 (`lean/TropicalInitial.lean`):** Zero external dependencies on `leanprover/lean4:v4.34.1`, `lake build` exits `0` with `0 sorry` and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), proving `wdeg_add` (`wdeg w (m1 + m2) = wdeg w m1 + wdeg w m2`), `wdeg_scale` (`wdeg (scale c w) m = c * wdeg w m`), `wdeg_scale_lt_iff` (`0 < c -> (wdeg w m1 < wdeg w m2 <-> wdeg (scale c w) m1 < wdeg (scale c w) m2)`), `wdeg_scale_eq_iff`, `wdeg_poleWeights`, `kummer_pole_wall_tie`, and `kummer_staircase_dim`.
- **Otto lab (`otto_lab/`):** `35` ledger entries (`question`, `hypothesis` across `6` arms x `5` paired seeds = `30` runs, `decision` = `refuted`, `replay` audit with `0` mismatches, and distilled `dead_end` fact); `otto audit --reverify` passes with intact Merkle/hash chain and every decision re-derived `[pcc:unverified]`.
- **Controls & claim limits:** `24 / 24` ray-scaling `scale(3, pole)` invariance checks pass (`0` failures), `6 / 6` release Rust unit tests (`#![forbid(unsafe_code)]`, `clippy -D warnings` clean) cross-check extracted `G_w(I_full)` term-for-term against direct multivariate Buchberger, and `128 / 128` `msolve` `-g 1` DRL leading-ideal staircase dimensions match `oracle_d_sol` `[pcc:unverified]`. All results are stage diagnostics on toy prime fields (`p <= 40961`, `t <= 6`); no cryptographic-size or sub-rho ECDLP claim is made `[pcc:unverified]`.
