# Development decision: growing-denominator rational lifts

Frozen 2026-12-24 UTC after protocol commit `88db6d3e13`. This is a **natural mechanism with a dominated explicit routine**, toy-only. The three development bases each reached their intended size, with 9/9, 10/10 and 8/10 nonintegral rational points respectively. The rational-lift target test retained many true six-sums and rejected most unrelated points, but cold exhaustive bounded-height enumeration dominates the cost. A passed rational lift is not a certified six-point witness or recovered logarithm. [pcc:unverified]

| `(p,a,b,r)` | D | B/N | Rational candidates checked | True six-sums | Lift passes | Useful passes | Mean test `F_p` / integer ops | Optimistic cold N-row proxy floor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(4421,-13,4,4297)` | 8 | 9/9 | 2,056 | 70 | 20 | 12 | 21.95 / 35.98 | 233,306.5 |
| `(8713,-12,25,8779)` | 9 | 10/10 | 2,925 | 106 | 20 | 15 | 23.96 / 38.33 | 458,559 |
| `(10009,14,1,10093)` | 10 | 10/10 | 4,010 | 115 | 16 | 15 | 25.97 / 43.15 | 557,449.3 |

Eligible full-point census sizes are 4,278, 8,758 and 10,072. Exact `p_useful` is respectively `12/4278`, `15/8758`, `15/10072`; `p_true` is `70/4278`, `106/8758`, `115/10072`. The lift test therefore has substantial precision at these deliberately favorable toy sizes, but misses 58, 91 and 100 true six-sum targets. The proxy floor counts every cold setup `F_p` and integer primitive operation plus `N·mean_test_cost/p_useful`, while giving six-subset witness recovery, rank, factor-base log solving, sparse linear algebra and target descent for free. It cannot be counted as an end-to-end solver. [pcc:unverified]

Cold setup alone charged 328+47,109, 367+94,454, and 404+92,888 `F_p`+integer primitive operations. Integer square-root calls were 714, 1,480 and 1,263, with 6,843, 15,579 and 13,718 iterations; failed gcd, negative-radicand, nonsquare and height candidates are retained separately in the raw records. The denominator test measured a mean of roughly D trials per unrelated target, with every field multiplication and integer gcd/equality charged. No integer operation is silently treated as free `F_p` work: the proxy is a favorable count of one integer primitive per one field primitive, and bit complexity can only be higher. [pcc:unverified]

For this enumerator, `D=Θ(p^(1/4))`, `U=Θ(p^(1/2))`, hence `(2U+1)D=Θ(p^(3/4))=Θ(r^(3/4))` cold candidate checks when `r=Θ(p)`. On any fixed rational E of Mordell–Weil rank ρ, polynomial naive height admits only `O_E((log p)^(ρ/2))` rational points; the six-sum support probability is at most `r^(-1+o(1))`. Thus neither the explicit enumeration nor its fixed-family supply can instantiate an `O(r^(1/3+o(1)))` cold oracle. This does **not** rule out a different representation or a family with coefficients/rank growing with p. The three toy sizes are not used to fit an exponent. [pcc:unverified]

FactorDB rechecked 2026-12-24 UTC: development p/r fids `4421,4297,8713,8779,10009,10093` each status `P`. The harness counted full group orders, checked nonsingularity and `r≠p`. [pcc:unverified]
