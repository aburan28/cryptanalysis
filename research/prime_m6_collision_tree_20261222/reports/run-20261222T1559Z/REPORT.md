# Development run: collision-compressed three-sum tables

## Question and frozen inputs

Test whether full-point collision buckets remove the direct `3+3` six-summand table/query bottleneck. The [protocol](../../PROTOCOL.md), [source and binary freeze](../../source-freeze.json), [curve selection and FactorDB trail](../../selection.json), and [candidate-output freeze](../../development-freeze.json) were committed before any post-freeze support enumeration or target-log recovery. The code used Rust `sha2 0.10.9`, public domain-separated SHA-256 draws, and the committed release binary. Three development fields were run; `p=64007` remained untouched at this stage. [pcc:unverified]

| Curve `y²=x³+ax+b`, full prime order `r` | Generator `G` | Coordinate-only `Q` | FactorDB selected-order fid/status |
|---|---|---|---|
| `p=1019, a=554, b=58, r=1009` | `(130,28)` | `(403,272)` | `1009 / P` |
| `p=4007, a=2172, b=680, r=4027` | `(3615,1590)` | `(1530,174)` | `4027 / P` |
| `p=16067, a=13138, b=4477, r=16057` | `(2890,6036)` | `(6736,5910)` | `16057 / P` |

FactorDB field fids `1019,4007,16067` had status `P` at `2026-12-22T15:23:19Z`; selected-order fids equal the displayed `r` and had status `P` by `2026-12-22T15:55:20Z`. The selected `r` lies near `p`, and independent audit verified `[r]G=O` with `G!=O`; the Hasse interval contains no other positive multiple of `r`, so each selected full group has order `r`. No anomalous, supersingular, transfer, extension-field, or batch setting is used. [pcc:unverified]

## Measured component screen

The candidate built `K=8*C(N,3)` canonical signed three-label witnesses, grouped by **full point**, and kept every witness edge for the disjoint-label check. `U` is the number of distinct full-point sums. Every query scanned all `K` triples, looked up the complementary full point, rejected overlapping labels, and replayed accepted six-sums. The audit separately enumerated all signed six-distinct-label sums to obtain exact eligible-source support and recovered each same-Q log with cold rho. All 24 observed source hit booleans agreed; the audit checked 64, 64, and 121 base-point pair additions through an independent Euclid-inverse group-law path. [pcc:unverified]

| `r` | `N` | `K` | `U` | exact `p_rel` | eight hits | setup Fp | mean query Fp | optimistic `N` rows Fp | cold rho Fp | peak RSS |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,009 | 8 | 448 | 371 | 825/1,007 | 7/8 | 24,828 | 18,350 | 204,014 | 2,550 | 2.24 MB |
| 4,027 | 8 | 448 | 446 | 1,482/4,025 | 6/8 | 27,065 | 16,362 | 382,558 | 9,908 | 2.24 MB |
| 16,057 | 11 | 1,320 | 1,278 | 13,901/16,055 | 6/8 | 82,653 | 46,523 | 673,708 | 29,186 | 2.52 MB |

Fp means counted field `M+S+A`, with each inversion charged through its exponentiation operations once; factor-base rejected x-values, Legendre tests, roots, generator check, all table additions, source shifts, query scans and accepted-witness replay are included. Hash draws/probes and allocated payload bytes are separately in [candidate JSON](../../candidate-1019.json), [candidate 4007](../../candidate-4007.json), and [candidate 16067](../../candidate-16067.json). Exact support and rho costs are in [audit 1019](../../audit-1019.json), [audit 4007](../../audit-4007.json), and [audit 16067](../../audit-16067.json). The [derived rows](../../screen-development.json) retain exact rational numerators and denominators. No wall-time or weighted field-multiplication speed claim is made. [pcc:unverified]

The preregistered optimistic diagnostic is `setup + N*(eight-query Fp/8)/p_rel`; it grants `N` independent rows without demonstrating any matrix rank or descent. Its ratios to same-Q plain rho were 80.0, 38.6, and 23.1. A stronger automorphism-aware rho or the best existing IC implementation would be a stricter end-to-end control, but this architecture is already the direct signed `3+3` enumeration plus bucket bookkeeping. No end-to-end gain, equivalence, or growing-size exponent is inferred from these toy ratios. [pcc:unverified]

**Dated implementation correction (2026-12-22).** The protocol proposed sharing pair-prefix additions, but the frozen Rust loop recomputes each pair inside the `k` and sign loops. Its `pair_prefix_nodes` field counts possible nodes, not cached additions. Reported setup costs are therefore for the unshared implementation. Granting *zero* setup to a hypothetical optimally shared direct table still leaves query-only optimistic `N`-row work of 179,186, 355,493, and 591,055 Fp operations, respectively 70.27, 35.88, and 20.25 times same-Q cold rho. The retained-witness scan bound below does not depend on pair-prefix reuse. [pcc:unverified]

## Development decision and exact failure term

For this **explicit-witness collision tree**, `K=8*C(N,3)=Theta(N³)` edges are stored and scanned for each source. Grouping equal sums can reduce `U` hash keys but cannot discard witness edges while preserving disjoint-label correctness. Thus setup/space are `Omega(N³)` and the optimistic `N`-row scan is `Omega(N⁴/p_rel)` field work, before sparse linear algebra, target descent, or verification. At `N=Theta(r^(1/6))`, the setup/space term is `Omega(r^(1/2))` and even `p_rel=1` leaves `Omega(r^(2/3))` relation scans. This is an architectural lower bound for the implemented representation, not a lower bound for every algebraic decomposition algorithm. [pcc:unverified]

Under independent uniformly sampled base points in a prime-order group, each nonidentical canonical signed triple-pair collision has probability `1/r`, so the expected accidental collision-pair count is `Theta(K²/r)=Theta(1)` at `N=Theta(r^(1/6))`; this reference model does not cover specially structured bases. The finite observed excess `K-U` was 77, 2, and 42, and does not change the retained `K` edge count. The development decision is **dominated mechanism**: retain the exact negative in the persistent ledger after the untouched holdout, and pursue representations that never enumerate `Theta(N³)` witnesses. [pcc:unverified]

## Scope and sources

The audit recovered logs only after candidate-output freeze. No relation matrix, common certified rank, sparse LA, or target descent was built. Planted witnesses were not used. These are toy, cold single-target component measurements, not a security claim. The [diagram](diagram.svg), [quantitative graph](graph.svg), and [PDF](REPORT.pdf) render these rows. No end-to-end canonical graph changes are supported by this negative component result. [pcc:unverified]

Prior art checked: [Amadori, Pintore and Sala, prime-field ECDLP index calculus](https://pure.tue.nl/ws/files/91158650/609.pdf) for decomposition framing and [Petit et al., algebraic approaches for prime-field ECDLP](https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf) for structured factor bases. Local atlas entries and the unavailable knowledge-base CLI are recorded in the protocol. [pcc:unverified]
