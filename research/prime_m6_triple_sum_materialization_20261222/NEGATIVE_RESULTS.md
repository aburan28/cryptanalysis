# Negative-results ledger: explicit deduplicated triple sums

## 2026-12-22: one-row materialized six-summand lookup

**Mechanism.** Materialize each distinct full-point sum of three distinct factor-base labels, retain every three-label mask, and seek a six-distinct relation by matching two disjoint triples against a uniform source point. This is a concrete attempted replacement for the uninstantiated six-summand decomposition oracle in [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354). [pcc:unverified]

**Exact failure term.** Write `A3` for triple-sum support, `S6` for six-distinct support, `p_rel=|S6|/r`, and `q=N+1`. Because `S6 ⊆ A3+A3`, a fully materialized table retains at least `|A3| ≥ sqrt(r p_rel)` point words. Under the frozen one-useful-row-per-successful-uniform-source-query interface, at least `q/p_rel` trials are needed in expectation. Thus `T_cold ≥ max(sqrt(r p_rel), q/p_rel) ≥ (r q)^(1/3) = Ω(r^(7/18))` when `N=Θ(r^(1/6))`. A full hash scan costs `q|A3|/p_rel ≥ q sqrt(r/p_rel) ≥ Ω(r^(2/3))` complement tests. If `p_rel=0`, the expected trials are infinite. These are lower bounds in word operations; implementation costs more Fp operations and memory. [pcc:unverified]

**Finite falsification.** The four coordinate bases have `|A3|=84,363,455,967` and `|S6|=84,2926,4972,26007`. The progression controls have `|A3|=3N-8` and `|S6|=6N-35`; their smaller table is offset by `p_rel=O(N/r)`, hence `q/p_rel=Ω(r)`. The full [raw ledger](raw.csv), [independent Rust replay](audit.csv), and [report](REPORT.md) identify the exact toy instances and operation counts. The progression uses known factor-base scalars and supplies no independent logarithm rank. The 32 coordinate-only targets per arm are membership and cost controls, not held-out discrete-log solves. [pcc:unverified]

**Scope.** This rules out the one-row explicit materialized-table architecture at the claimed cube-root cold boundary. It does not rule out implicit sparse 3SUM, symbolic compression, extracting several useful independent rows from a successful query, or a different source law with its own fully charged sampler. No end-to-end ECDLP performance claim or comparison with rho is made. [pcc:unverified]

**Next discriminating mechanism.** A nonmaterialized sparse 3SUM design would need a coordinate-input index with construction and query below these floors while retaining disjoint masks, and a proof that it can issue independent natural rows. Measure its cost and exact natural `p_rel` before solver plumbing; otherwise leave it open. [pcc:unverified]
