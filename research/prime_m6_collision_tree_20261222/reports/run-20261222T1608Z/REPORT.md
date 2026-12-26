# Untouched holdout: signed three-sum collision tree

## Frozen order and curve

The [protocol](../../PROTOCOL.md) pinned the four fields, exact `N` rule, eight source shifts, coordinate-only targets, count boundary, and development/holdout split before outcomes. The [source and binary freeze](../../source-freeze.json) preceded all candidate runs; the [development-output freeze](../../development-freeze.json) preceded three development audits; the [holdout-output freeze](../../holdout-freeze.json) committed the fourth candidate JSON at `2026-12-22T16:08:21Z` before its audit or target-log recovery. The [curve-selection trail](../../selection.json) was also frozen. No private planted scalar determined a target. [pcc:unverified]

The untouched curve was `E/F_64007: y²=x³+1285x+28846`, full prime order `r=63773`, with `G=(62210,100)` and coordinate-only `Q=(8817,15128)`. The candidate JSON exposed no target scalar. The audit later recovered `log_G(Q)=57820` by cold rho and independently checked `[63773]G=O`. The Hasse interval has no other positive multiple of `63773`, so the selected curve has full order `r`. [pcc:unverified]

The [FactorDB recheck](../../factordb-final-recheck.json) at `2026-12-22T16:09:40Z` returned status `P` for every field and selected group order: [1019](https://factordb.com/index.php?id=1019), [1009](https://factordb.com/index.php?id=1009), [4007](https://factordb.com/index.php?id=4007), [4027](https://factordb.com/index.php?id=4027), [16067](https://factordb.com/index.php?id=16067), [16057](https://factordb.com/index.php?id=16057), [64007](https://factordb.com/index.php?id=64007), and [63773](https://factordb.com/index.php?id=63773); each displayed number is also its FactorDB fid. These toy curves are ordinary prime-field curves with no transfer, extension-field, or batch reduction used. [pcc:unverified]

## Holdout component screen

The candidate retained `K=8*C(13,3)=2288` signed, distinct-label triple witnesses in `U=2242` full-point sum buckets. It observed eight hits in eight shifts. The independent exact enumerator found eligible-source support `53319/63771=0.836101...`, agreed on all eight hit booleans, and cross-checked 169 base-point pair additions through a separate Euclidean-inverse group law. The [candidate](../../candidate-64007.json), [audit](../../audit-64007.json), and [derived row](../../screen-holdout.json) retain raw and derived values. [pcc:unverified]

| Holdout measure | Value |
|---|---:|
| `N`, witness edges `K`, full-point keys `U` | 13; 2,288; 2,242 |
| Base construction plus table setup, Fp `M+S+A` | 151,522 |
| Eight-query total and mean, Fp `M+S+A` | 661,714; 82,714.25 |
| Preregistered optimistic `N`-row work | 1,437,592.93 Fp `M+S+A` |
| Same-`Q` cold rho | 30,712 Fp `M+S+A`; 879 steps, one restart |
| Optimistic screen / rho | 46.81 |
| Peak RSS; allocated payload | 2,818,048; 392,640 bytes |

Fp counts charge rejected factor-base x candidates, Legendre/square roots, generator verification, pair/triple additions, all source shifts, failed queries, full-point bucket probes, disjoint-label checks and witness replay; inversions are charged by constituent exponentiation operations once. Hash draws/probes, allocated payload and peak RSS are separately recorded. The optimistic cost is `setup + N*(eight-query Fp/8)/p_rel` and **grants** `N` independent rows without measuring matrix rank. No sparse linear algebra, descent, or target solve was performed by this mechanism. The rho audit recovered the same held-out target log, but the screen is a component diagnostic and its ratio is not an end-to-end speedup comparison. [pcc:unverified]

## Development comparison and decision

| Panel | `r` | `N` | `K` | `U` | Exact `p_rel` | Optimistic `N` rows Fp | Matched rho Fp | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Development | 1,009 | 8 | 448 | 371 | 825/1,007 | 204,014 | 2,550 | 80.01 |
| Development | 4,027 | 8 | 448 | 446 | 1,482/4,025 | 382,558 | 9,908 | 38.61 |
| Development | 16,057 | 11 | 1,320 | 1,278 | 13,901/16,055 | 673,708 | 29,186 | 23.08 |
| **Untouched holdout** | **63,773** | **13** | **2,288** | **2,242** | **53,319/63,771** | **1,437,593** | **30,712** | **46.81** |

The retained-witness representation stores and scans `K=Theta(N³)` triples per query. Even if every attempted source succeeds and each successful relation is independent, collecting `N` rows requires `Omega(N⁴/p_rel)` scan work and `Omega(N³)` table space. Setting `N=Theta(r^(1/6))` leaves `Omega(r^(2/3))` scans and `Omega(r^(1/2))` space. This exceeds the sought `O(r^(1/3+o(1)))` cold complexity before algebraic solving, linear algebra, descent or verification. It is a proof about this explicit representation, not a lower bound for all six-summand decomposition methods. The [negative-results ledger](../../NEGATIVE_RESULTS.md) records the exact failure term. [pcc:unverified]

**Dated implementation correction (2026-12-22).** Although the frozen protocol proposed sharing pair prefixes, the Rust candidate recomputed the pair addition for each `k` and sign pattern. `pair_prefix_nodes` counts possible nodes only. The reported setup cost therefore overstates a version with cached pair sums. Even granting a hypothetical shared table *zero* setup, the holdout's query-only optimistic `N`-row work is 1,286,071 counted Fp operations, 41.88 times the same-Q cold rho count. The `Omega(N⁴/p_rel)` witness-scan obstruction holds with or without cached pair additions. No frozen candidate output or audit was changed. [pcc:unverified]

This is a **toy-only dominated mechanism**. The run supplies no common certified relation rank, no natural-target end-to-end ECDLP gain, no growing-size exponent, and no general-curve security conclusion. Stronger automorphism-aware rho and existing IC implementations remain necessary controls for any future end-to-end candidate; the present routine already fails the component screen. The [diagram](diagram.svg), [quantitative graph](graph.svg), and [PDF](REPORT.pdf) are source-linked views of the frozen rows. [pcc:unverified]

The research gate's coordinate-input PCC rule is not met by this component screen: no exhaustive `eval_point(E,G,Q)` test was built. The measured and asymptotic assertions remain **unverified**, with no new PCC ledger claim. [pcc:unverified]
