# Family-disjoint cold held-outs

The final families were first run after source and development decision commit `05241ea05d`. They use 32 fresh coordinate-only targets each, selected independently of any logarithm. Every target log was recovered and verified by both cold plain rho and negation-canonical rho with underlying `F_p` A+M+S and `F_r` work charged. The candidate computed all scores before rho and froze their SHA-256 roots in `final.json`: `2a811bac72fac5155ad508785cbc1575b98dc94b61ea03bcca484dc1676f7825` and `fa59d60076cb41b935fccbd519915e3661f400365f2f9d6cc32a162bed9b402b`. The target law and score-root order are fixed in `PROTOCOL.md`. [pcc:unverified]

| `(p,a,b,r)` | Base `N` | True six-sums / 32 | Score flags / useful | Median score `F_p` ops | Median plain rho `F_p` ops | Median negation rho `F_p` ops | Median candidate plus rho fallback `F_p` ops |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(8849,2,13,8713)` | 10 | 1 | 0 / 0 | 735 | 13,498 | 44,500 | 15,063 |
| `(17669,2,14,17909)` | 11 | 0 | 0 / 0 | 777 | 20,318.5 | 129,366 | 21,929.5 |

The candidate fallback includes its cold base construction, one score, and plain rho after a negative flag; the rho control independently charges generator root recovery. Since no target was flagged, there was no witness recovery on final targets; an actual relation producer would have to pay for one. Direct squared-minor recomputation and full-point six-sum membership agreed for all 64 targets. Peak process RSS was 24.7 MB in the development run and 24.1 MB in the first final run, below the 128 MiB cap; the deterministic replay omitted variable RSS from JSON. This panel measures a scoped negative, not an end-to-end ECDLP improvement or an asymptotic exponent. [pcc:unverified]

FactorDB was rechecked 2026-12-24 UTC: fids `8849,8713,17669,17909` each have status `P`. Exact point counts gave `#E(F_p)=r` on both nonsingular curves, with `r≠p`. [pcc:unverified]
