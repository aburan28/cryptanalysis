# Negative-results ledger: multiplier-closed six-sum lookup

| Mechanism | Exact asymptotic failure term | Scope and evidence |
| --- | --- | --- |
| Materialized 3+3 table over scalar-multiplier-closed base `S_m` for a uniform independent full-point relation source | With K stored triple sums, one inspected triple addresses at most K source group values. Cold one-match work is `Omega(K+r/K)=Omega(r^(1/2))`; N useful rows, linear algebra and descent add cost. | Scoped to the explicit triple-table lookup and uniform-source law, even with early stopping and variable multiplier count. The [frozen screen](PROTOCOL.md), [raw panel](candidate.json.gz), [independent audit](audit.json), and [report](REPORT.md) show positive geometric support but no sub-sqrt cold path. It does not bound implicit compressed or adaptive target-dependent decomposition. [pcc:unverified] |

The broader classical single-target general ordinary prime-field `O(r^(1/3+o(1)))` ECDLP objective remains open. [pcc:unverified]
