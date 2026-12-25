# Development decision: bounded-height integral lifts

Frozen 2026-12-24 UTC after protocol commit `bdb6d5f03c`. This is a **scoped negative**, toy-only. Three integral-point-rich development models were chosen to favor base supply. Each supplied the intended N distinct, noninverse full base points at these small sizes, but the larger target lift box retained only 2 of 65 true six-sum targets. The filter pass is not a certified relation, and no matrix rank or logarithm follows from the counts. [pcc:unverified]

| `(p,a,b,r)` | `B/N` | Eligible full targets | True six-sums | Integral-lift passes | Useful passes | Mean charged `F_p` ops/test | Mean charged integer ops/test | Cold optimistic `N`-row screen floor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(1231,-16,1,1259)` | 7/7 | 1,244 | 7 | 6 | 1 | 6 | 4.15 | 88,841 proxy ops |
| `(2477,-7,10,2473)` | 8/8 | 2,456 | 13 | 4 | 1 | 6 | 4.10 | 198,936 proxy ops |
| `(4951,-1,25,4937)` | 9/9 | 4,918 | 45 | 2 | 0 | 6 | 4.04 | infinite/undefined |

The proxy counts one integer addition/product/square/comparison as a unit alongside one `F_p` A/M/S. Every integer square-root iteration is expanded into these charged operations; its calls and iterations remain in raw setup counts. Cold base costs were respectively 42+445, 48+488, and 54+1,163 `F_p`+integer primitive ops, with 13, 14 and 30 integer root calls. The screen floor is `setup+N·mean_test_proxy/p_useful` and gives explicit six-subset witness recovery, factor-base log solving, rank, sparse linear algebra and target descent for free. It is a lower bound for this candidate, not an ECDLP solver cost. [pcc:unverified]

At `p=1231`, the true six-sum target `R=(77,904)` from base indices `(0,1,2,4,5,6)` misses the integral-lift filter. At `p=4951`, 45 true targets existed but none passed. Distinct full-point subset sums were verified by direct affine addition in the development harness. The first false pass at `p=1231` was `R=(11,34)`. Raw coordinates and cost vectors are in GCS evidence. [pcc:unverified]

The exact asymptotic failure term is scoped to **fixed** nonsingular integral coefficient pairs `(a,b)`: Siegel’s theorem bounds the total set E(Z), so this explicit reduction base is `B=O_E(1)` on any growing sequence of good prime reductions. Consequently its six-sum support has at most `binom(B,6)=O_E(1)` points and arbitrary-target relation yield `O_E(1/r)`; a hypothetical `N=Θ(r^(1/6))` independent-row demand would need `Ω(r^(7/6))` target trials even with free witness finding, while the actual base cannot supply N independent columns at all. This does not rule out rational lifts with growing denominators or varying coefficient height. No finite toy exponent is fitted. [pcc:unverified]

FactorDB rechecked 2026-12-24 UTC: development p/r fids `1231,1259,2477,2473,4951,4937` each have status `P`. Exact group orders were counted; all curves are nonsingular with `r≠p`, hence ordinary and nonanomalous. [pcc:unverified]
