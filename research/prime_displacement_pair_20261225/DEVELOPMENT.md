# Development gate: rank-four identity, full-matrix extraction dominated

The exact second-displacement generator had rank **four** on a 12×12 generic submatrix of each development curve, with all 144 generic cells independently checked against the direct group law. This is a component algebraic result. The explicit row-batched full-point witness extractor retained the same six-distinct support as direct 4+2 lookup but used much more field work. The result is toy-only and no exponent is fitted. [pcc:unverified]

| `(p,a,b,r)` | B, pair M | Exact `p_rel` | Sample hits / 128 | Mean candidate `F_p` ops / test | Mean direct 4+2 `F_p` ops / test | Candidate optimistic B-row floor | Direct floor |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(5003,15,9,5011)` | 11, 55 | 450/4988 | 10/128 | 40,003.59 | 1,630.38 | 4,879,660.8 | 209,767.8 |
| `(10009,16,237,10093)` | 12, 66 | 891/10068 | 16/128 | 57,914.78 | 2,296.41 | 7,857,591.3 | 330,814.4 |

The first row-batched candidate scanned 189,955 generic and 125 exceptional cells across its 128 targets; the second scanned 274,495 generic and 65 exceptional cells. Every candidate/direct hit flag matched the exact full-point six-subset support, and every returned witness was six-distinct and verified by group addition. Base/root cost, pair construction, all row inversions, failed cells, hash lookups, overlaps and memory are in the raw summary/rows. Peak development RSS was 23,461,888 bytes. [pcc:unverified]

The optimistic floor is `base + pair_build + B·mean_candidate_query/p_rel`; the direct floor adds its complete four-sum table construction and uses the same exact p_rel and targets. These floors grant successful rows independent rank, free sparse linear algebra and free target descent. They cannot support an end-to-end solver claim. The candidate full-matrix query is `Theta(B^4)` cells, so even with sparse support upper bound `O(B^6/r)`, B optimistic rows cost `Omega(r/B)` for B≤r^(1/6), minimized at `Omega(r^(5/6))`; larger B costs `Omega(B^5)`. The rank-four second displacement does not make this **explicit materialization** subquadratic in its M×M cell output. An implicit exact sparse 3SUM extractor remains open. [pcc:unverified]

FactorDB rechecked 2026-12-25 UTC: development p/r fids `5003,5011,10009,10093` each status `P`. The harness checked exact full group order, nonsingularity and r≠p. [pcc:unverified]
