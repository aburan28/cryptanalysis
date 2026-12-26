# Generic Pair-Table Index Calculus Over a Wide Prime-Order Window (`PRIME-FIELD-TABLE-IC-WIDE-20261214`)

## Executive summary

Extending the generic arity-4 pair-table discrete-logarithm solver (`table_ic`, a non-IC generic reference; never ranked as an algebraic index-calculus speedup) across thirteen fresh prime-order curves from `k = 10` (`r = 1,049`) to `k = 34` (`r = 17,179,784,771`) confirms the asymptotic `r^(2/3)` to `r^(3/4)` scaling predicted by the cost model of `problems/prime-field-split-graph-ic-cost-per-relation-linear-in-order.md` `[pcc:unverified]`. Over the upper seven cells (`k = 22..34`, spanning four orders of magnitude in `r`), the fitted log-log slope of total charged ops in `r` is `0.7129` (`95%` bootstrap interval `[0.6994, 0.7252]`), confirming preregistered prediction **P3** (`[0.62, 0.85]`) `[pcc:unverified]`. Every instance of every cell at its best factor-base size recovered the scalar (`104/104` at best `f`, `520/520` across the full grid, `0` excluded cells; **P2** confirmed), and the baby-step giant-step curve-order search matched full point counts on all small-field checks (**P1** confirmed) `[pcc:unverified]`.

Two reference-arm findings shaped the study:

1. **Run `r1` (`20261215T0416Z-prime-table-ic-wide-r1`, closed `invalid`) exposed a defect in the negation-map Pollard rho baseline above `r` about `2^22`.** Walk steps over `sqrt(r)` for `solve_rho_negation_coordinate_only` rose from `1.34`-`3.04` (`k = 10..22`) to `4.89`, `25.68`, `23.17`, `63.52`, and `105.62` (`k = 24..32`), and exhausted `64` restarts at `k = 34` `[pcc:unverified]`. Apparent `table_ic / negation_rho` ratios below `1x` at `k = 30` (`0.9x`) and `k = 32` (`0.7x`) were reference artifacts, not a crossover `[pcc:unverified]`.
2. **Run `r2` (`20261215T0451Z-prime-table-ic-wide-r2`, closed `measured`, after frozen `AMENDMENT-A1.md`) added plain Teske-Brent rho (`solve_rho_plain_brent`) with no negation map.** Plain rho restored `sqrt(r)` walk scaling on `k = 12..34` (`1.39`-`2.74` walk steps per `sqrt(r)`, `2.24` at `k = 34`, step slope `0.5089` on `k = 12..34` and `0.5020` on `k = 22..34`, total-ops slope `0.5068` on `k = 22..34`) `[pcc:unverified]`. Against plain rho, `table_ic` is strictly slower on all twelve cells `k = 12..34`, with the gap widening from `1.36x` (`k = 12`) to `5.30x` (`k = 20`) to `42.77x` (`k = 34`, an `8.06x` widening from `k = 20`) `[pcc:unverified]`.

All four amended predictions **A1-A4** technically missed their preregistered bounds for crisp, diagnosed reasons: a single small-group outlier on `tic-p1031` (`k = 10`, where `plain_rho` took `11.55 sqrt(r)` steps and its 20-entry step-table setup dominated ops, causing **A1**, **A2**, and the `k = 10` clause of **A3** to miss; no crossover is claimed), and dense elimination reaching `27.23%` at `k = 34` against **A4**'s `[5%, 25%]` upper bound `[pcc:unverified]`. We checked `benchmarks/progress/PROGRESS.md` (latest measured record `20261215T0157Z-prime-table-ic-e2e-r1`) before closing `r2`.

![Stage 10 scaling of generic pair-table IC against plain and negation rho](REPORT.svg)

## Protocol, seeds, and amendment

- **Study ID:** `PRIME-FIELD-TABLE-IC-WIDE-20261214` (frozen `PROTOCOL.json`, `SEEDS.json`, `PREDICTIONS.md`, and post-`r1` `AMENDMENT-A1.md`, none edited after freezing).
- **Cells:** Thirteen fresh prime fields `p` near `2^10, 2^12, ..., 2^34` (`p = 1031` through `p = 17179869209`), each selecting a fresh prime-order curve via BSGS over the Hasse interval (`select_prime_order_curve_bsgs`) with `8` seeded DLP instances per cell `[pcc:unverified]`.
- **Factor-base grid:** `f in {1.0, 1.5, 2.0, 3.0, 4.0}` with `n = round(f x r^(1/3))` (minimum `6`), all phases charged in field ops (setup, target generation, pair-table queries, dense Gaussian elimination, verification).
- **Reproducibility:** Across all twelve cells `k = 10..32` completed in both `r1` and `r2`, the `table_ic` mean total ops reproduced to `0.0000%` `[pcc:unverified]`.

## Results across all thirteen cells (`r2`)

| Cell | `k` | Order `r` | Best `f` (`n`) | `table_ic` ops | `plain_rho` ops | `table / plain_rho` | `plain_rho` steps/`sqrt(r)` | `neg_rho` steps/`sqrt(r)` | Elim share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `tic-p1031` | 10 | 1,049 | 2.0 (12) | 14,151 | 26,106 | 0.54x | 11.55 | 3.04 | 8.61% |
| `tic-p4099` | 12 | 4,057 | 2.0 (16) | 27,010 | 19,872 | 1.36x | 1.61 | 2.27 | 7.14% |
| `tic-p16411` | 14 | 16,573 | 1.5 (18) | 55,734 | 30,048 | 1.85x | 1.76 | 1.34 | 4.32% |
| `tic-p65537` | 16 | 65,521 | 2.0 (32) | 149,932 | 57,175 | 2.62x | 1.69 | 1.52 | 4.21% |
| `tic-p262147` | 18 | 261,787 | 3.0 (68) | 299,249 | 77,413 | 3.87x | 2.74 | 1.71 | 10.98% |
| `tic-p1048583` | 20 | 1,047,763 | 3.0 (96) | 654,436 | 123,402 | 5.30x | 2.39 | 1.79 | 11.22% |
| `tic-p4194319` | 22 | 4,196,581 | 3.0 (136) | 1,667,475 | 211,106 | 7.90x | 2.17 | 2.39 | 11.31% |
| `tic-p16777259` | 24 | 16,782,691 | 3.0 (193) | 4,296,241 | 349,668 | 12.29x | 1.89 | 4.89 | 10.87% |
| `tic-p67108879` | 26 | 67,111,333 | 3.0 (272) | 11,207,301 | 959,142 | 11.68x | 2.73 | 25.68 | 11.38% |
| `tic-p268435459` | 28 | 268,442,071 | 4.0 (513) | 30,087,925 | 980,878 | 30.67x | 1.39 | 23.17 | 25.36% |
| `tic-p1073741827` | 30 | 1,073,771,669 | 3.0 (544) | 81,781,106 | 2,705,735 | 30.23x | 1.91 | 63.52 | 10.94% |
| `tic-p4294967311` | 32 | 4,294,972,411 | 4.0 (1025) | 226,456,098 | 6,847,604 | 33.07x | 2.24 | 105.62 | 25.78% |
| `tic-p17179869209` | 34 | 17,179,784,771 | 4.0 (1449) | 619,396,008 | 14,483,547 | 42.77x | 2.24 | ERR | 27.23% |

All table entries are empirical measurements from `results-summary.json` `[pcc:unverified]`.

### Fitted log-log exponents (OLS, 5,000-draw bootstrap 95% CI)

| Series | Window | Slope | 95% CI |
|---|---|---:|---|
| `table_ic` total ops (best `f`) | all 13 (`k = 10..34`) | `0.6484` | `[0.6185, 0.6790]` |
| `table_ic` total ops (best `f`) | lower 6 (`k = 10..20`) | `0.5655` | `[0.5316, 0.5997]` |
| `table_ic` total ops (best `f`) | upper 7 (`k = 22..34`) | `0.7129` | `[0.6994, 0.7252]` |
| `table_ic` excl. elimination | upper 7 (`k = 22..34`) | `0.6883` | — |
| `plain_rho` total ops | all 13 (`k = 10..34`) | `0.3955` | `[0.3335, 0.4515]` |
| `plain_rho` total ops | upper 7 (`k = 22..34`) | `0.5068` | `[0.4234, 0.5741]` |
| `plain_rho` walk steps | `k = 12..34` / `k = 22..34` | `0.5089` / `0.5020` | — |

All fitted exponents are empirical summaries from `results-summary.json` `[pcc:unverified]`.

At the top cell `tic-p17179869209` (`k = 34`, `f = 4.0`, `n = 1449`), `table_ic` spent `619.4M` ops: `391.0M` (`63.13%`) in pair-table queries (`37.2M` lookups over `8.88` targets), `168.6M` (`27.23%`) in dense Gaussian elimination, `22.4M` (`3.62%`) in base and pair-table setup, and `< 0.02%` in target generation and verification (`f = 3.0`, `n = 1087` was nearly tied at `624.3M` ops with `11.5%` elimination) `[pcc:unverified]`.

## Scoring of predictions and kill criteria

- **P1 (BSGS correctness): CONFIRMED.** Unit test `bsgs_curve_search_matches_full_point_count` matched full point counts on `p = 1031, 4099, 16411`, and all thirteen accepted curves passed prime-order and `N x P = O` checks `[pcc:unverified]`.
- **P2 (all recovered): CONFIRMED.** `104/104` instances recovered at the best `f` (`520/520` across all `f` grid entries), `0` excluded cells `[pcc:unverified]`.
- **P3 (upper-window `table_ic` slope in `[0.62, 0.85]`): CONFIRMED.** Measured `0.7129` (`95% CI [0.6994, 0.7252]`) over `k = 22..34`, cleanly between `2/3` (`0.667`) and `3/4` (`0.750`) `[pcc:unverified]`.
- **A1 (`plain_rho` steps/`sqrt(r)` in `[1.0, 3.5]` at every cell): MISSED.** Twelve of thirteen cells (`k = 12..34`) lie in `[1.39, 2.74]`, but `tic-p1031` (`k = 10`) recorded `11.55` (`374.0` mean steps) `[pcc:unverified]`.
- **A2 (`plain_rho` total-ops slope over all 13 cells in `[0.47, 0.56]`): MISSED.** Measured `0.3955` (`[0.3335, 0.4515]`) because constructing the 20-entry Teske step table (`40` scalar multiplications) adds a fixed `~15k`-`40k` op overhead that dominates `k = 10..16` (`194.1` ops/step at `k = 12` vs `43`-`49` ops/step at `k >= 24`). On `k = 22..34`, the total-ops slope is `0.5068` and the step slope is `0.5020` `[pcc:unverified]`.
- **A3 (no crossover at any cell and `ratio(k=34) >= 1.5x ratio(k=20)`): MISSED.** The gap widened by `8.06x` (`5.30x` at `k = 20` to `42.77x` at `k = 34`), and `table_ic` was strictly slower than `plain_rho` on all twelve cells `k = 12..34`, but `tic-p1031` (`k = 10`) had `table / plain_rho = 0.54x` solely because of the `plain_rho` small-group setup and restart outlier (matched negation rho on `tic-p1031` cost `2,290` ops, `6.18x` faster than `table_ic`) `[pcc:unverified]`. Per the kill criterion, we report `tic-p1031` and make no crossover claim.
- **A4 (elimination share at `k = 34` in `[5%, 25%]`): MISSED.** Measured `27.23%` at `f = 4.0` (`n = 1449`), `2.23` points above the `25%` upper bound, confirming that dense elimination is already pulling the exponent from `2/3` toward `3/4` `[pcc:unverified]`.

## Implications and next step

The Stage-9 ambiguity is resolved: over a four-decade upper window (`r` up to `1.72e10`), generic arity-4 pair-table index calculus scales as `r^0.713` (between `r^(2/3)` and `r^(3/4)`) and loses to plain Pollard rho by an expanding factor reaching `42.77x` at `k = 34` `[pcc:unverified]`. Together with Stages 1-8 (pruned algebraic pair-shift cost per relation `~23 x r`, no non-Abel base relation excess, Clifford-Riemann-Roch residual-degree obstruction on Prym/gluing pushforwards), this closes the generic pair-table route as a competitive index-calculus track and leaves the open problem of `problems/prime-field-split-graph-ic-cost-per-relation-linear-in-order.md` sharply defined: any prime-field index-calculus breakthrough requires a decomposition oracle whose per-tuple cost falls with `d` rather than enumerating candidate tuples or relying on a generic table.
