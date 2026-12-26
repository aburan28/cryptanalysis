# Development decision: full 4+2 table is cold-cost dominated

The frozen two-curve development panel measures a **natural full-point relation mechanism**, not an end-to-end ECDLP gain. The complete table returns every canonical six-distinct-index witness, but cold four-sum construction and N-row querying dominate. This is a toy-only scoped negative; no exponent is fitted from these sizes. [pcc:unverified]

| `(p,a,b,r)` | B | Exact `p_rel` | Sample hits / 256 | Cold base + 4-table `F_p` ops | Mean query `F_p` ops | Optimistic B-row cold `F_p` floor | 3+3 floor | 4-table retained bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(5003,3,343,5011)` | 11 | 438/4988 | 15/256 | 11,132 | 1508.44 | 200,093.1 | 567,606.8 | 83,096 |
| `(10009,5,478,10093)` | 12 | 912/10068 | 19/256 | 19,403 | 2013.20 | 286,098.4 | 890,035.0 | 130,040 |

Exact support is computed over all `binom(B,6)` distinct-index tuples and excludes the base, its negatives and infinity from the denominator. The target sample uses 256 coordinate-only points per curve; every 4+2 and 3+3 answer agrees with exact full-point support. The optimistic floor charges base construction, four-sum table and `B·mean_query_cost/p_rel`, but grants every accepted row independent rank and makes linear algebra and descent free. It is therefore an **underestimate** of a cold solver. Target sampling root costs, exact-support audit, hash/compare operations, pair-table build peak and 3+3 memory are separately recorded in the raw summary, never silently counted as zero in an attack claim. [pcc:unverified]

For this exact full-table algorithm, `C(B,4)=Theta(B^4)` setup field work and space plus `Theta(B^2)` query work lead to `Omega(B^4+r/B^3)` optimistic cold B-row cost when `B≤r^(1/6)`. Its minimum is `Omega(r^(4/7))` at `B=Theta(r^(1/7))`; larger B makes setup at least `Omega(r^(2/3))`. This is above both the desired cube-root target and rho square-root exponent. The 3+3 precomputed-table control is also charged and does not rescue this candidate. These terms are limited to this routine and independent-row idealization. [pcc:unverified]

FactorDB 2026-12-24 UTC: p/r fids `5003,5011,10009,10093` each status `P`. Verification counted exact full group order, nonsingularity and nonanomalous order, separately from the candidate cost. [pcc:unverified]
