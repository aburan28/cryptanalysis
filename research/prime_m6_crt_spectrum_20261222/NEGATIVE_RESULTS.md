# Negative-results ledger: symmetric CRT spectrum

| Mechanism | Exact failure term | Scope and evidence |
| --- | --- | --- |
| Adjoin exact base-vanishing equations, then materialize the symmetric five-distinct-coordinate CRT vector of specialized `S_6` values; use its multiplication spectrum or a recurrence after enumerating the values | `M=C(N-1,5)=Theta(N^5)=Theta(r^(5/6))` field words per explicit source state. With constant yield and at most one independent row per source, `Theta(N/p_rel)` fresh sources for `Theta(N)` useful rows make source-by-source vector output/visits `Omega(N*M/p_rel)=Omega(r/p_rel)` word operations even if evaluations are free. The four toy spectra had `D/M=0.9603..0.9694`, so no short recurrence was observed there. | [Report](REPORT.md), [frozen exact values](candidate.json.gz), [full Sage replay](symbolic.json), [independent support audit](audit.json). The state/work bound covers full CRT materialization and recurrences built from the listed eigenvalues, not compressed implicit circuits, source-update formulas, or all algebraic solvers. No DLP attack-performance claim. [pcc:unverified] |

The general ordinary prime-field cold single-target cube-root objective remains open. [pcc:unverified]
