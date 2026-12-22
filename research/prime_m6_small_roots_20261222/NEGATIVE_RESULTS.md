# Negative-results ledger: modular small roots after explicit pinning

| Mechanism | Exact failure term | Scope and evidence |
| --- | --- | --- |
| Pin four signed base points, then recover two bounded abscissae as roots of the residual `S_3`; or materialize all four-sums and query with two-sums | At `N=Theta(r^(1/6))`, independent per-source pinning takes `Theta(N^4)=Theta(r^(2/3))` trials before root work. With constant yield and at most one independent row per source, `Theta(N)` rows cost `Theta(N^5)=Theta(r^(5/6))`. Materialized 4+2 instead costs `Theta(N^4)=Theta(r^(2/3))` cold setup and space, even if queries and root recovery are free. Pinning two still costs `Theta(N^3)=Theta(r^(1/2))` for N rows; a cube-root pinning route must pin at most one and solve at least five free abscissae. | [Report](REPORT.md), [frozen output](candidate.json.gz), [independent audit](audit.json). This is a scoped negative for explicit pinning and materialization, not for a genuinely batched five-variable small-root algorithm. The 4+2 toy constant gain is a component observation only. [pcc:unverified] |

The general ordinary prime-field cold single-target cube-root goal remains open. [pcc:unverified]
