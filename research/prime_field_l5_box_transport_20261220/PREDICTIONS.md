# Pre-Registered Predictions (`L5-BOX-TRANSPORT-20261220`)

Frozen before any measurement on branch `research/prime-l5-box-transport-20261220` `[pcc:unverified]`.

- **P1 (no low-cover translation):** Across all three primes `p in {100003, 131071, 199999}` and all `220` non-identity translations (`200` random + `20` structured small-`x`), `min_S c_1(S) >= 0.50` for `W_1 = floor(p^{1/3})` `[pcc:unverified]`.
- **P2 (random-subset null match):** Across all three primes, the median `c_1(S)` of both the random translation arm and the structured small-`x` translation arm matches the size-matched random-subset null median within `+-5%` (`|median(c_1) - median_null(c_1)| / median_null(c_1) <= 0.05`) `[pcc:unverified]`.
- **P3 (controls pass):** On every prime, the positive control `S = O` satisfies `cov(X(O), W_1) = 1` (`c_1(O) = 1 / B <= 0.05`), the A/A null control median gap is `<= 0.02`, and negation symmetry `X(S) == X(-S)` has `0` violations `[pcc:unverified]`.

## Falsifier

Any non-identity translation `S != O` achieving `c_1(S) <= 0.10` (with all controls passing) fires the falsifier, flags **OPEN BREAKTHROUGH LEAD**, and triggers the iterated transport follow-up `V + kS` (`k = 1..10`) `[pcc:unverified]`.
