# Negative-results ledger: canonical integer-coordinate height window

| Mechanism | Exact asymptotic failure term | Scope and evidence |
| --- | --- | --- |
| Require all seven points in the no-wrap signed-coordinate window `5040 H^12<p`, then use integer zero of the `L(7O)` determinant as an exact six-sum relation test | `H=O(p^(1/12))`; uniform prime-subgroup target eligibility is at most `(2H+1)^2/(r-1)=O(p^(1/6)/r)`. For full-prime-order `r~p`, even one eligible source needs `Omega(r^(5/6))` uniform cold tests in expectation at one Fp operation per test. `Theta(r^(1/6))` independent rows would cost `Omega(r)` only under the extra condition of at most one row per eligible source. The frozen useful yield was `0/256` at each of four toy rungs, so empirical `cost_per_trial/p_useful` is undefined/infinite. Explicit six-subset enumeration costs `Theta(N^6)=Theta(r)`; guarded 3+3 remains `Theta(r^(1/2))`. | Exact determinant/height argument in [report](REPORT.md); [frozen raw output](candidate.json.gz), [independent audit](audit.json), and [same-Q rho control](rho-reference.json). This does not rule out other non-height implicit six-sum methods or rational lifts with a different height model. [pcc:unverified] |

No cube-root algorithm or security inference follows from this toy-only scoped negative. [pcc:unverified]
