# Persistent negative-result ledger: modular chord-slope height sieve

| Date UTC | Mechanism | Evidence | Exact asymptotic failure term | Scope / next discriminating action |
|---|---|---|---|---|
| 2026-12-21 | `m6-modular-slope-height/v1`: enumerate reduced rational-height residues, recover full-point chord pairs by residual quadratic, then lookup pair plus one point in a three-sum table | [Frozen protocol](PROTOCOL.md), [raw rows](raw.csv), [report](REPORT.md) | For N base points, explicit triple-table setup `Ω(N³)` plus uniform-source collection `Ω(r/N²)` for N+1 needed rows, so the optimized cold exponent is at least `3/5`; at `N≈r^(1/6)` the collection term is `Ω(r^(2/3))`. Slope/root setup adds `Ω(N*|S_H|)`. | Scoped negative for this exact root-enumerated height sieve and sequential full-point lookup. It does not exclude algebraic elimination that avoids explicit triples or probes. Next test such an elimination with root and rank costs frozen before solver work. [pcc:unverified] |

Zero selected-pair arms are finite-basis censored outcomes. Raising H from 32 to 100 on the largest curve increased setup without adding a pair or relation support. Do not repeat this sieve as a cube-root oracle without a genuinely different way to remove its explicit three-sum/probe floor. [pcc:unverified]
