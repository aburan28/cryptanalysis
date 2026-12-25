# Deduplicated triple-sum materialization on ordinary prime-field toys

**Status:** scoped negative for a fully materialized, one-row-per-successful-query six-summand interface; no ECDLP attack or rho speed claim. The [frozen protocol](PROTOCOL.md), [panel](PANEL.json), [raw record](raw.csv), [Rust replay](audit.csv), [benchmark record](../../benchmarks/records/20261222T0121Z-prime-m6-triple-sum-gate.json), and [source harness](../../suite/examples/prime_m6_triple_sum_gate.rs) make the finite check reproducible. The starting conditional oracle is [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354). [pcc:unverified]

## Mechanism and theorem

```text
N distinct full-point labels ── choose 3 ──> A3: distinct triple sums + all masks
                                                │
uniform R ──> for each a in A3, look up R-a ─────┤ disjoint masks?
                                                ▼
                                      one six-distinct relation row
```

Let `S6` contain every sum of six distinct labels and `p_rel=|S6|/r` for a uniform point in the full prime-order group. Each six-label subset partitions into two triples, so `S6 ⊆ A3+A3` and `|A3|² ≥ |S6| = r p_rel`. Any explicit complete table holds at least `|A3|` point words, regardless of how many colliding masks it also holds. If the interface returns at most one useful row per successful independent source query, `q=N+1` rows require at least `q/p_rel` trials in expectation even at one word operation per trial. Therefore

```text
T_cold ≥ max(sqrt(r p_rel), q/p_rel) ≥ (r q)^(1/3).
N = Θ(r^(1/6)), q = Θ(N)  =>  T_cold = Ω(r^(7/18)).
```

The explicit hash scan tests `|A3|` complements per query, hence `T_query ≥ q|A3|/p_rel ≥ q sqrt(r/p_rel) ≥ Ω(r^(2/3))`. Both are above the desired cube-root exponent. The first bound is favorable to the proposal: it omits factor-base construction, rejected candidates, field inversion, square roots, matching, masks, linear algebra, descent, and verification. Those terms cannot rescue this architecture. The proof does not cover a compressed symbolic index or several independent rows from one source. It also does not prove a general ECDLP lower bound. [pcc:unverified]

## Exact support and charged micro-benchmark

The panel reuses four public prime-order ordinary full-group curves, with p and r FactorDB status P as fetched 2026-12-22 UTC; each pair of fids is in [PANEL.json](PANEL.json). Flat bases take the first N even-y low-third x points excluding the first even-y generator. Progression controls take `[i]G`, `1≤i≤N`, and have known base logarithms. Exact support, not sample frequency, defines `p_rel`. [pcc:unverified]

| r | N | arm | distinct A3 | distinct S6 | p_rel | table Fp ops | 32-query Fp ops | expected query Fp for N+1 rows |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 9 | flat | 84 | 84 | 0.020624 | 2,553 | 61,044 | 924,971 |
| 4,073 | 9 | progression | 19 | 19 | 0.004665 | 2,608 | 13,984 | 936,790 |
| 65,831 | 14 | flat | 363 | 2,926 | 0.044447 | 16,796 | 441,370 | 4,654,791 |
| 65,831 | 14 | progression | 34 | 49 | 0.000744 | 16,880 | 41,344 | 26,036,832 |
| 131,009 | 15 | flat | 455 | 4,972 | 0.037952 | 22,386 | 596,960 | 7,864,756 |
| 131,009 | 15 | progression | 37 | 55 | 0.000420 | 22,484 | 48,544 | 57,815,463 |
| 524,497 | 19 | flat | 967 | 26,007 | 0.049585 | 50,490 | 1,392,435 | 17,551,236 |
| 524,497 | 19 | progression | 49 | 79 | 0.000151 | 50,652 | 70,560 | 292,788,832 |

The chart [SVG](cost_vs_yield.svg) and [PNG](cost_vs_yield.png) plots the frozen endpoint against subgroup order. It is a component operation ledger and **not** a rho comparison or exponent estimate. The generic progression table builder is not its best specialized implementation; the support law and theorem are its relevant controls. [pcc:unverified]

The harness counts Fp multiplies, squares, additions and inversions, the inverse exponentiation's M/S only once, Legendre tests, square roots, rejected x candidates, point additions, hash probes, mask comparisons, and retained point and mask words. It separates 32-target selection, diagnostic six-subset construction, and order validation from operational table and query costs. The largest flat row retains 967 point words and 969 masks; operational field cells are 1,974 before hash allocator overhead. The scan has 30,944 hash probes there. Peak memory cannot be inferred solely from point words; hashmap allocations and support diagnostics are separately identified in raw columns. [pcc:unverified]

The independent [Rust replay](audit.rs) uses a separate affine group law with Euclidean inversion and enumerates every triple, six-subset, and 32 target flags per arm; all eight counts and 256 flags agree. In the coordinate arm, 32 target-panel hits are `1,3,1,3`; in the progression arm they are zero. Those upper-third points are deterministic and not uniform samples, so the flags validate implementation only. All repeated-sum masks are retained, zero sums are represented by infinity, and overlapping masks are rejected. All-equal triples and repeated labels are excluded by construction. The panel has no end-to-end cold target solves, sparse linear algebra or matched automorphism-aware rho, and supports no performance claim. [pcc:unverified]

## Boundary and next test

This exact argument excludes fully materialized triple-sum tables under the one-row source interface. A structure-exploiting **implicit** sparse 3SUM index remains a distinct open route. Its next gate is a coordinate-only construction and query micro-benchmark with all mask collisions and source failures charged, then an independence check of output rows. The four toy rungs are correctness controls, not evidence of an asymptotic attack. [pcc:unverified]

The checked graph sources `experiments/ic-candidate-catalog/curves.yaml`, `experiments/ic-candidate-catalog/isogeny_routes.json`, and `experiments/volcano-ic/figures/` describe curve/route results; this component-level table mechanism adds no graphable curve or route, so they remain current. The explanatory diagram above and the quantitative figure carry this report's new relationship. Lean formalization of the finite-set inclusion and cost minimax is still open: this repository has no pinned local Lean toolchain in the sparse checkout, and neither a checked theorem module nor `#print axioms` output is claimed. [pcc:unverified]
