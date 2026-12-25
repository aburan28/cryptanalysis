# Negative-results ledger

| Date (UTC) | Mechanism | Exact failure term | Scope | Evidence |
| --- | --- | --- | --- | --- |
| 2026-12-25 | Implicit Karatsuba/Newton rational row moments of the rank-four elliptic x-addition kernel, followed by complete exact six-label witness scan | On each miss, \(\binom{\binom{B}{2}}{2}=\Theta(B^4)\) checked pair cells. With \(B=c r^{1/6}\), \(c<720^{1/6}\), the combinatorial yield bound leaves constant miss probability, so even optimistic \(B\) relations cost \(\Omega(r^{5/6})\) field operations; rank and descent only add cost. | Scoped negative for the complete-scan selector. The fast moment identity remains valid; a different exact selector is open. No general ECDLP security inference. | [Report](REPORT.md), [raw GCS evidence](ARTIFACTS.md), [frozen source](freeze.json) [pcc:unverified] |
