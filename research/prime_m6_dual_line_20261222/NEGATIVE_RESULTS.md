# Negative-results ledger: explicit dual-line collinearity

| Mechanism | Exact failure term | Scope and evidence |
| --- | --- | --- |
| Reduce six distinct base labels to three pair sums and, for each target-conditioned third pair, intersect two full chord-slope lists (or their factorized degree-K polynomial GCD) | With `K=Theta(N^2)` pair sums, the literal per-third-pair route performs `Theta(K^2)=Theta(N^4)=Theta(r^(2/3))` slope tests per source at `N=Theta(r^(1/6))`. Conditional on constant natural yield and at most one independent row per hit, `Theta(N)` rows cost `Theta(N^5)=Theta(r^(5/6))` query tests; guarded 3+3 uses `Theta(N^3)=Theta(r^(1/2))` per source. On the frozen toy panel, the same 19/128 verified natural hits cost 14.74–48.56 times the direct arm's literal cold Fp operations. | [Report](REPORT.md), [frozen raw](candidate.json.gz), [independent audit](audit.json). This is a scoped negative for the explicit per-C slope/GCD architecture, not for implicit batched-incidence data structures or all finite-field 3SUM methods. [pcc:unverified] |

The general ordinary prime-field cold single-target cube-root goal remains open. [pcc:unverified]
