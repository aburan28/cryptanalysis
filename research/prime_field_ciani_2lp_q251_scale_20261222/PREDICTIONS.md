# Predictions: CIANI-2LP-Q251-SCALE-20261222

Frozen prior to implementation and measurement.

## P1: Higher-Prime Reach & Pure IC Budget
- Dropping `native_s3` will allow pushing Ciani descent well past PR `#3355`'s `q = 83` ceiling (at least through `q = 127`, and targeting `q = 151, 199, 251` within `< 90 s` total compute).
- Every `1`-LP and `2`-LP cell will strictly satisfy `|B U L| / sqrt(r) < 0.45`.

## P2: Low-Variance `cyclefree_pollard_rho` Slope
- With `n = 20` independent blind targets per prime across a wider `log2(r)` span (`q >= 67..251`), the OLS slope of `log2(mean rho FPM)` vs `log2(r)` will tighten sharply around `0.50` (`0.43–0.57`) with `R^2 > 0.95`.

## P3: `2-LP` Cycle Closing & Secondary Falsifier
- As `q` grows past `83`, the `2-LP` signed gain-graph edge count will grow substantially and begin closing balanced cycles before `0-LP + 1-LP` finishes.
- Whether `ciani_2lp_gain_2core` reduces cold single-target `total_fpm` by `>= 10%` relative to `ciani_1lp_2core` at the largest `q >= 127` is an open test governed by the frozen secondary falsifier.

## P4: Cold Single-Target vs Amortized Multi-Target Crossover
- In cold single-target mode (`K = 1`), Ciani's routing + FB build + full-rank linear algebra overhead is expected to trail `cyclefree_pollard_rho` at small/medium `q`, though its slope may be below `0.50`.
- In amortized multi-target mode (`K = 10, 50`), Ciani's per-target cost (`precomp / K + mean_online`) will drop dramatically relative to cold `K = 1` because factor-base discrete logs are reused across targets.
