# Predictions: `HYBRID-DP-IC-20261222`

Frozen prior to implementation and measurement (Commit 1).

1. **P1 (Falsifier — expected `negative-for-this-protocol`):** No hybrid arm
   (`|B|/sqrt(n) in {0.02, 0.05, 0.10}`) achieves `< 0.90x` pooled `total_ops30`
   AND `< 0.92x` wall-clock `ns/solve` vs `pure_rho` at `20–22` bits. Because
   the combined birthday-plus-FB hazard obeys $(T + B)^2 \ge T^2 + 2BT$, even
   an oracle known-log factor base shifts the total cost constant by zero or
   positive amount once build cost is included.
2. **P2 (Ops ratio):** Across `16–22` bits, pooled `total_ops30` ratio
   (`hybrid / pure_rho`) will lie in `[0.99x, 1.15x]` for all three `2`-core
   hybrid arms, increasing slightly with `|B|/sqrt(n)`.
3. **P3 (Wall-clock overhead):** Extra hash-table lookup on every rho step will
   push wall-clock `ns/solve` ratios strictly above `1.00x` (expected
   `1.03x–1.30x`) for all hybrid arms at `20–22` bits.
4. **P4 (FB solve share):** In the unknown-log `2`-core hybrid arms, the
   fraction of solves closed by a factor-base collision/cycle will be small
   (`<= 5%` at `|B|/sqrt(n) = 0.02`, `<= 15%` at `0.10`), while in the
   diagnostic `known_log_0.10` ceiling arm it will be higher (`~10%–20%`).
5. **P5 (Exactness):** `100%` of solves across all arms, bit sizes, and both
   streams (A and A') will satisfy `[x]G == Q`.
6. **P6 (Scale invariance):** Because `|B| = c * sqrt(n)`, the ratio
   `hybrid / pure_rho` will remain essentially flat across `16, 18, 20, 22` bits
   (no improving asymptotic slope).
