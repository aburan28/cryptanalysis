# Pre-Registered Predictions (`L8-REP-FREE-20261220`)

Frozen before any implementation or measurement on branch `research/prime-l8-repetition-free-20261220` `[pcc:unverified]`.

- **P1 (density ratio):** The mean exact density ratio `|S_m| / |S_m^rep|` lies in `[0.95, 1.00]` at `m = 3` (`B = round(r^{1/3}) ~ 46..58`) and in `[0.85, 1.00]` at `m = 4` (`B = round(r^{1/4}) ~ 18..21`, accounting for the finite-`B` `O(m^2 / B)` repeated-tuple gap at `B ~ 18`) across `p in {100003, 131071, 199999}` `[pcc:unverified]`.
- **P2 (charged MITM decoder cost ratio):** The charged MITM decoder `group_ops` cost ratio `T_D(S_m) / T_D(S_m^rep)` on identical targets and factor bases lies in `[0.90, 1.10]` on all 6 `(p, m)` cells `[pcc:unverified]`.
- **P3 (controls and exactness):** `0` invalid decoded relations, `0` MITM-vs-exhaustive smoothness mismatches across all `6,000` `(cell, seed, target)` evaluations per arm, A/A baseline-vs-baseline cost ratio within `[0.95, 1.05]`, and byte-identical deterministic replay `[pcc:unverified]`.

## Falsifier

If the repetition-free smooth set `S_m` is `>= 2x` cheaper to decode than `S_m^rep` (`T_D(S_m) / T_D(S_m^rep) <= 0.50`) on any `(p, m)` cell with all controls passing, the falsifier fires: stop and flag as an **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`.
