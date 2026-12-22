# Negative-results ledger: degree-elevated RR sampler

Entry `prime-m6-rr-degree-20261222`, 2026-12-22 UTC, PR #3269. Mechanism: uniformly sample projective functions in `L(dO)`, `d>=8`, conditioned on `-Q` and k distinct uniform base pins, `1<=k<=5`; accept only a full-point six-base sum Q. This tests whether allowing extra residual zeros improves the degree-seven sampler. [pcc:unverified]

**Exact failure term:** Let `U_d=(p^(d-7)-1)/(p-1)` and `T_(d,k)=(p^(d-k-1)-1)/(p-1)`. Under the uniform full-group natural-source law, `p_rel<=M_eligible*C(6,k)*U_d/(r*C(N,k)*T_(d,k))`, with equality for d=8. Since `T_(d,k)>p^(6-k)U_d` and `M_eligible<=C(N,6)`, `p_rel=O(r^(-6+5k/6))` at `N=Theta(r^(1/6)),p=Theta(r)`. Even granting one Fp operation per trial, N relation rows cost `Omega(r^(37/6-5k/6))`; best k=5 costs **Omega(r²)**. This term includes source failures for `Q=O` and `-Q` in the base. It does not lower-bound nonuniform, target-adaptive distributions. [pcc:unverified]

The [frozen protocol](PROTOCOL.md), [40 source-linked micro-benchmark rows](results.jsonl), [independent Sage audit](sage_audit.jsonl), [report](REPORT.md) and [PDF graph](REPORT.pdf) retain the evidence. d=8,k=5 exact optimistic costs are 3.507e5–4.556e8 times the sqrt(r) scale across four toy rungs; d=9 rows are union upper bounds. No cold logarithm solve or attack-performance claim is made. [pcc:unverified]
