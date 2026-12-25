# Predictions: `GLV-BESTOF2-STACK-20261222`

**Status:** FROZEN (Commit 1). Do not edit after Commit 1.
All predictions below are pre-registered expectations to be checked against Stream A and Stream A' measurements (`[pcc:unverified]`).

- **P1 (GLV-6 baseline speedup):** `rho_glv6_only / rho_plain_no_aut` in `steps/sqrt(n)` lands near `1 / sqrt(6) ≈ 0.408` (within `[0.34, 0.50]` at `20–22` bits) with `< 0.5` mean restarts/solve.
- **P2 (Negation baseline speedup):** `rho_neg_only / rho_plain_no_aut` in `steps/sqrt(n)` lands near `1 / sqrt(2) ≈ 0.707` (within `[0.60, 0.85]` at `20–22` bits) with `< 0.5` mean restarts/solve.
- **P3 (`best_of_2_shared_pm` safe escape):** Without DP-first bias, `rho_bestof2_no_aut / rho_plain_no_aut` in `steps/sqrt(n)` lands near `sqrt(3/4) ≈ 0.866` (within `[0.75, 0.95]` at `20–22` bits) with `< 1.0` mean restarts/solve (avoiding the `2.10–15.89` restart trap of DP-first).
- **P4 (Multiplicative stacking of GLV-6 + `best_of_2`):** `rho_glv6_bestof2 / rho_glv6_only` in pooled `{20, 22}`-bit `steps` and wall-clock `ns/solve` is `< 0.95` (upper 95% CI `< 0.98`), with stacking interaction ratio `stack_ratio` in `[0.90, 1.15]` (near `1.0`).
- **P5 (Exactness & cycle freedom):** `8,000 / 8,000` (`100%`) blind solves verify `[x_hat]G == Q`, with zero cycle stalls and `< 1.0` mean restarts/solve on `rho_glv6_bestof2`.
- **P6 (Falsifier outcome expectation):** Expected `CONFIRMED` on `steps`, with wall-clock `ns/solve` potentially tighter because `best_of_2` adds `+1 mul + 1 sqr` and extra canonicalization per step while saving `~13%` of steps and batch inversions.
