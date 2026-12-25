# Predictions: CIANI-1LP-2LP-SCALE-20261222

Frozen prior to implementation and measurement.

## P1: Exact Pure IC Budget & Curve Validity
- Every prime `q in {31, 47, 67, 83, 103, 127}` will produce a strictly ordinary (`t_E mod q != 0`), `j != 0, 1728` curve `E / F_{q^3}` with rational 2-torsion and large prime subgroup `12 * r >= q^3`.
- Every `1`-LP and `2`-LP cell will strictly satisfy `|B U L| / sqrt(r) < 0.45`.

## P2: Speedup vs `ciani_full_only` and `native_s3`
- Adding `1`-LP and `2`-LP signed gain-graph relations with `2`-core pruning will increase the effective relation yield per trial over `ciani_full_only`, reducing `total_fpm` and/or `trials` relative to `ciani_full_only` as `q` grows from `31` to `127`.
- All three fast-routed Ciani methods (`ciani_full_only`, `ciani_1lp_2core`, `ciani_2lp_gain_2core`) will beat `native_s3` in `total_fpm` across all 6 primes.

## P3: Scaling Exponent & Crossover vs `cyclefree_pollard_rho`
- We predict `cyclefree_pollard_rho` will exhibit empirical `log2(FPM)` vs `log2(r)` slope near `0.50` (`0.40–0.60`).
- We predict `ciani_2lp_gain_2core` and `ciani_1lp_2core` will exhibit a lower empirical slope than `ciani_full_only` at the top primes, but whether they cross below `cyclefree_pollard_rho` in both `total_fpm` and wall-clock `ns/solve` by `q = 127` (`r ~ 2^20`) under strict `|B U L| < 0.45 * sqrt(r)` is an open empirical test governed by the frozen falsifier.

## P4: Exact Recovery & Controls
- 100% of runs across Stream A, Stream A', and all 5 methods will recover `[x_recovered]G == Q`.
- Planted positive control (`x_secret = 7`) and A/A determinism controls (`q = 47`) will pass 100%.
