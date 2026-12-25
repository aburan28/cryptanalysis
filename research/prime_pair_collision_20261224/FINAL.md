# Final cold holdout: 4+2 pair collision table

This is a **toy-only scoped negative** for the explicit full-table 4+2 mechanism, not an empirical exponent claim. The two family-disjoint final curves and 64 coordinate-only target outputs were frozen at commit `ade5027439` before rho log recovery. Three six-point witnesses were found, but base-point logs were unknown, so a witness alone could not recover a target log. [pcc:unverified]

| `(p,a,b,r)` | B | Exact support / eligible | Final witnesses / 32 | Median cold candidate `F_p` ops | Median plain rho `F_p` ops | Median negation rho `F_p` ops | Retained 4-table bytes |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(20011,7,387,19979)` | 13 | 1557/19952 | 2/32 | 47,430.5 | 20,415.5 | 94,668.5 | 173,272 |
| `(40009,9,740,40111)` | 14 | 2953/40082 | 1/32 | 68,162 | 25,984 | 278,167.5 | 259,504 |

The candidate cold total rebuilds the base and full four-sum table on **each target**, runs the complete pair query, and uses charged plain-rho fallback to recover and verify that target log. The median setup components were fixed per curve: base 885 plus table 23,790 `F_p` operations at p=20011; base 4,322 plus table 34,944 at p=40009. Median query costs were 2,340 and 2,912. All failed x/root candidates, table collision buckets, overlap rejections, inversion exponentiations, rho restarts, scalar-field operations and generator roots are retained in raw counters. Target-generation root costs of 2,315 and 9,767 `F_p` ops for 32 points are separately recorded as benchmark input preparation, not charged to a solver given Q. [pcc:unverified]

Both cold plain and negation-canonical rho controls recovered and independently verified all 64 same-target logs, for 128 recoveries. The candidate cold median exceeds matched plain rho on both curves even though it uses that rho as fallback. Negation rho is reported as a separate same-target control; its high finite-size restart cost is retained, not discarded. The full run took 1.94 s and peaked at 24,395,776 bytes RSS under the 180-second-per-curve and 128 MiB caps; no censoring occurred. [pcc:unverified]

The independent affine-group audit re-enumerated bases, six-sum support, 4+2 maps, the target law, all query matches and overlaps, and checked 128 final logs against its own scalar multiplication. It verified 512 development rows, 64 frozen rows, 64 final rows and three witnesses. Five directed tests cover infinity, 2-torsion, inverse points, wrong signs/maps, duplicate overlap, multimap collisions and both square-root paths. Development, freeze and final JSON/JSONL replayed byte-identically. These are independent implementation checks, not a PCC signed verdict. [pcc:unverified]

Exact cold asymptotic obstruction is in `NEGATIVE_RESULTS.md`. Neither a full factor-base log solve, certified rank, sparse linear algebra, nor target descent was executed; the optimistic floor explicitly grants those for free and is already above the requested exponent. No gain over direct resultant/quotient-Horner, current IC or rho is claimed. [pcc:unverified]

FactorDB fids `20011,19979,40009,40111` had status `P` on 2026-12-24 UTC. The independently counted full group orders are prime and not p, so these toy curves are ordinary and nonanomalous. [pcc:unverified]
