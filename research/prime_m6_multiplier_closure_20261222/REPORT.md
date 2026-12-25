# Scalar-multiplier closure of a prime-field six-sum base

## Decision

The explicit 3+3 lookup built over `S_m={ [k]B_j : 1<=k<=m }` is a **scoped dominated mechanism** for cold single-target prime-field ECDLP. Multiplier closure raises exact six-sum geometric support on these toys, while retaining N log unknowns, but the charged cold cost of even one found relation is hundreds of times `sqrt(r)`. For a uniform independent source and a materialized table of K triple sums, the architecture has an optimistic `Omega(K+r/K)=Omega(sqrt(r))` one-relation cost, before independent-rank, sparse linear algebra, descent and verification. This does not rule out an implicit, target-adaptive, or compressed algebraic decomposition oracle. [pcc:unverified]

The proof boundary is explicit. Each inspected triple `X` can match at most K stored complementary triple keys for a given uniformly sampled source `R`; across independent uniform sources, K setup entries plus at least order `r/K` inspected triple lookups are needed for one match in the best case. Early stopping, a larger multiplier set, and many distinct six-sum representations cannot remove the cold `K+r/K` tradeoff for this lookup procedure. The statement concerns point matches, not certified logarithm rank. At N growing with r, N useful independent rows, linear algebra and target descent only add work. [pcc:unverified]

## Frozen microbenchmark

The [protocol](PROTOCOL.md) and [minimal harness](harness.py) were pushed before outcomes. Its [dated correction](CORRECTION_PROTOCOL.md) raised the first rung from N=5 to N=6 after a pre-output division by zero; no result was produced before that correction. The [candidate output](candidate.json.gz) was frozen at `2026-12-22T11:58:22.812343+00:00`, SHA-256 of uncompressed bytes `d6dc36409c7ac5c249e0e2f3b03bb44fc87e3379ee761ce5207ef03cc9d009c9`, before rho ran. Q was chosen from coordinates outside the factor base, and 64 SHA-derived `(a,b)` source pairs were identical across the three multiplier arms. No target scalar was input to the candidate. [pcc:unverified]

| r | m | N | effective points | triple entries K | exact six-sum support | hits / 64 | setup Fp ops | Fp ops/test | optimistic cold one-hit Fp ops | one-hit / sqrt(r) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 1 | 6 | 6 | 20 | 1 | 0 | 1,276 | 1,253.5 | 5,106,782 | 80,018 |
| 4,073 | 2 | 6 | 12 | 220 | 844 | 17 | 10,632 | 4,959.9 | 34,568 | 542 |
| 4,073 | 3 | 6 | 18 | 816 | 3,909 | 62 | 38,182 | 3,046.7 | 41,357 | 648 |
| 65,831 | 1 | 7 | 7 | 35 | 7 | 0 | 3,422 | 3,075.2 | 28,924,097 | 112,731 |
| 65,831 | 2 | 7 | 14 | 364 | 2,975 | 3 | 28,713 | 15,590.0 | 373,689 | 1,456 |
| 65,831 | 3 | 7 | 21 | 1,330 | 35,191 | 35 | 102,416 | 33,388.0 | 164,874 | 643 |
| 131,009 | 1 | 8 | 8 | 56 | 28 | 0 | 5,446 | 4,328.9 | 20,259,788 | 55,974 |
| 131,009 | 2 | 8 | 16 | 560 | 7,944 | 7 | 47,126 | 24,028.8 | 443,399 | 1,225 |
| 131,009 | 3 | 8 | 24 | 2,024 | 80,865 | 38 | 167,526 | 49,579.3 | 247,849 | 685 |
| 524,497 | 1 | 9 | 9 | 84 | 84 | 0 | 8,609 | 6,294.4 | 39,310,761 | 54,280 |
| 524,497 | 2 | 9 | 18 | 816 | 17,410 | 2 | 74,921 | 38,814.2 | 1,244,246 | 1,718 |
| 524,497 | 3 | 9 | 27 | 2,925 | 191,439 | 25 | 265,166 | 97,528.9 | 532,372 | 735 |

The exact geometric probability is support/r; the quoted cold one-hit calculation is setup plus `(mean Fp ops/test)/(support/r)` and grants that every point hit yields one useful relation. It omits no candidate setup, rejected lookup, field square root or inversion exponentiation; the exhaustive support census is separately recorded as an **auditor** cost and is not credited to the candidate. The candidate scanned 1,280–132,311 triple lookups per 64-arm run, including failed and overlapping candidates. Its measured rows have no repeated effective-point tags in this panel, but distinct representations and canonical coefficient rows exceed distinct support points; neither count is a rank certificate. Process peak RSS and phase operation counters are in the raw output. [pcc:unverified]

## Held-out correctness and scope

The [deterministic repeat](candidate-repeat.json.gz) matched all discrete supports, source points, hit rows and operation counters; its [timed command receipt](repeat-command.json) is a repeatability check, not an independent replicate. [pcc:unverified]

The [cold same-target negation-aware rho control](rho.py) used Q coordinates and an independent public seed, charged setup, restarts, failed collisions, walk and verification, and recovered all four target logs: `2,984`, `6,531`, `11,451`, `233,849` at 54,102; 176,679; 205,157; and 5,410,610 underlying Fp operations. The [rho receipt](rho.json) includes all four verified `[d]G=Q` checks. The [independent direct-law audit](audit.py) recomputed curve orders, all 12 exact support sets and hashes, effective tags, canonical rows, every source and hit, and all four rho collision equations and scalars; its [receipt](audit.json) passed. [pcc:unverified]

These are reused ordinary prime-order toy families, one instance per rung. No natural-target end-to-end candidate log was solved, no certified common relation rank was measured, and no growing-size or security claim follows. The explicit architecture fails before solver plumbing, so a new mechanism would need a genuinely sub-`sqrt(r)` cold target decomposition routine that prices root recovery, sparse linear algebra, descent and memory, then family-disjoint arbitrary-target solves against the best direct evaluator, existing IC implementation and matched rho. FactorDB returned status `P`, fid equal to each integer, for `p,r = (4099,4073), (65519,65831), (131071,131009), (524287,524497)` on 2026-12-22 at 11:50 UTC. [pcc:unverified]
