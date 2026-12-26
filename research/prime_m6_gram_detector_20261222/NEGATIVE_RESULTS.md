# Negative-results ledger: RR Gram contraction

| Mechanism | Exact failure term | Scope and evidence |
| --- | --- | --- |
| Target-conditioned `g_R=det(H_R H_R^T)` over the six-dimensional `L(7O-R)` evaluation matrix | Cauchy–Binet sums squared maximal minors, so one zero minor does not force `g_R=0`. The proposed `O(N)` detector is incomplete; it has no certified positive useful-row yield. On the frozen toy panel, `p_useful=0/256` at every rung, hence empirical `cost_per_trial/p_useful` is undefined/infinite. Explicitly testing all minors as a repair costs `Theta(C(N,6))=Theta(r)` tests at `N=Theta(r^(1/6))`; N=6 makes the Gram test exact but leaves at most one support point and `Omega(r)` uniform attempts. | Exact genus-one divisor/minor identity and Cauchy–Binet expansion in [report](REPORT.md); 158/158 natural relation misses, 63/64 support-derived counterexamples, projective-infinity and 2-torsion/coincident counterexamples in [raw output](candidate.json.gz) and [independent audit](audit.json). Does not rule out other algebraic contractions or implicit sparse-3SUM routines. [pcc:unverified] |

The classical cold single-target general ordinary prime-field `O(r^(1/3+o(1)))` ECDLP goal remains open. [pcc:unverified]
