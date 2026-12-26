# Pre-Registered Predictions (`B4-GAP-20261220`)

Frozen before any code execution or measurement on branch `research/prime-b4-joint-equidistribution-20261220` `[pcc:unverified]`.

- **P1 (square-root cancellation for non-degenerate `t = 2` and `t = 3` families):** For every non-degenerate tuple family — Arm A (`random_t2`), Arm B1 (`adaptive_doubling_t2`), Arm B2 (`adaptive_shifted_t2`), Arm D (`random_t3`), and Arm E (`adaptive_t3`) — the normalized maximum character sum `sqrt(r) * max |S|` stays bounded `<= 6.0` across all three primes `p in {1009, 4099, 16411}` on both A/A curves, with OLS log-log decay slope in `r` within `[0.42, 0.58]` `[pcc:unverified]`. In addition, `t = 2` `8 x 8` box discrepancy `D_box` decays with `r` (`sqrt(r) * D_box <= 2.0`) and diagonal box fraction sits near `0.125` (`[0.10, 0.15]`) `[pcc:unverified]`.
- **P2 (degenerate positive control power):** For Arm C (`degenerate_t2`, `(a_2, b_2) = -(a_1, b_1)`) and Arm F (`degenerate_t3`, `x(T_1) = x(T_2) = x(T_3)`), cancellation breaks completely with `max |S| = 1.000000` (`sqrt(r) * max |S| = sqrt(r)`), and Arm C exhibits `diag_frac = 1.000000` and `D_box >= 0.10`, confirming instrument power `[pcc:unverified]`.

## Falsifier

Any non-degenerate tuple family exhibiting `max |S| >= 0.10` or log-log decay slope `< 0.30` across all 3 primes (`p in {1009, 4099, 16411}`) fires the falsifier and is immediately flagged as an **OPEN BREAKTHROUGH LEAD** (`B4-GAP` counterexample tuple family).
