# Pre-Registered Predictions (`KUMMOB-20261220`)

Frozen before any measurement on branch `research/prime-kummer-mobius-20261220` `[pcc:unverified]`.

- **P1 (first-GB width and advantage over `random-qrs`):** Across `p in {12289, 786433, 5767169}` and `|V| in {8, 16, 32}`, the 4 `mobius-kummer-qrs` conjugates match `kummer-qrs`'s `first_gb_max_cols` within `+-10%` (or stay within a small constant linear-substitution offset) and sit strictly below `random-qrs` in `first_gb_max_cols` at `|V| = 16, 32` `[pcc:unverified]`.
- **P2 (independent relation rank per charged op):** Across `p in {12289, 786433}` and `4N in {64, 128}` (10 seeds per cell), the 4-conjugate union (`four-conjugates`) achieves independent relation rank per `10^6` charged field multiplications within `+-10%` of the single Kummer coset (`single-coset`) of matched total size `4N` `[pcc:unverified]`.
- **P3 (controls and exactness):** `0` bijection mismatches against exhaustive `V x V` ground truth across all uncensored `msolve` cells, `0` invalid elliptic-curve relations in Part 2, and A/A control within `+-10%` `[pcc:unverified]`.

## Falsifier

A falsifier fires (flag as **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`) if, with all controls passing:
1. Any Mobius conjugate achieves `>= 25%` fewer `first_gb_max_cols` than `kummer-qrs` at all 3 sizes `|V| in {8, 16, 32}` (on any prime), OR
2. `four-conjugates` achieves `>= 2x` independent relation rank per `10^6` charged ops over `single-coset` (on either `p = 12289` or `p = 786433`).
