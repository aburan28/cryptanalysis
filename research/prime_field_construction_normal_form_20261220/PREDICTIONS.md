# Pre-Registered Predictions (`CONSTR-NF-20261220`)

Frozen before any measurement on branch `research/prime-constr-nf-20261220` `[pcc:unverified]`.

- **P1 (normal-form collapse):** Under `PGL_2(F_p)` on `x`, curve scaling `(x, y) -> (u^2 x, u^3 y)`, and sign `(x, y) -> (x, -y)`, the `7` structured factor-base constructions collapse into `<= 4` distinct equivalence classes — `{interval, shifted-interval}`, `{kummer, kummer-coset, mobius-kummer}`, `{dickson}`, and `{split-graph}` — with `kummer`, `kummer-coset`, and `mobius-kummer` lying in one exact `PGL_2(F_p)` orbit (`10/10` seeds per parameterized family on both `p = 12289` and `p = 65537`) `[pcc:unverified]`.
- **P2 (arity-3 yield parity):** All distinct normal-form classes exhibit identical exact arity-3 decomposition yield `yield_3` within `+-5%` of the `10`-seed `random` baseline at matched on-curve size `B` on both `p = 12289` and `p = 65537` `[pcc:unverified]`.
- **P3 (controls):** Curve-scaling positive control produces `0` discrepancy in `j`-invariant, `NF(S)`, and `yield_3`; `0` group-law violations; random A/A half-split gap `<= 2%` `[pcc:unverified]`.

## Falsifier

Two distinct normal-form classes differing in exact arity-3 decomposition yield by `>= 25%` at matched on-curve size `B` on both primes (`p = 12289` and `p = 65537`) fires the falsifier and must be flagged as an **OPEN LEAD**.
