# Negative-results ledger: target-dependent separable resultant table

## 2026-12-22 — exact value-table separation

**Mechanism.** For pair sums S and coordinate-only Q, evaluate `H_Q(U,X)=Res_Z(F_Q(Z),S3(U,X,Z))` on the distinct pair-sum x coordinates. Represent this target-dependent grid exactly as `sum_(i=1)^k f_i(U)g_i(X)` so rows can share factors. The matrix rank is the minimum such k. [pcc:unverified]

**Frozen gate and observation.** [PROTOCOL.md](PROTOCOL.md) requires `rank<m/2` and an optimistic N-relation factor-word cost below `sqrt(r)` on every rung. The four ordinary prime-field toys have `m=28,66,91,153`; all four matrices have rank exactly m. The optimistic cost ratios are 28,528, 29,309, 28,131 and 34,284 times `sqrt(r)`. An independent Sage implementation confirms ranks 28 and 66, exact support, and sample actual resultant values. See [results.jsonl](results.jsonl) and [sage_audit.jsonl](sage_audit.jsonl). [pcc:unverified]

**Exact failure term for this architecture.** If the observed full-rank pattern persists for a family with `m=Theta(N^2)` and `N=Theta(r^(1/6))`, a stored exact separable value table needs `2m*rank=Theta(N^4)=Theta(r^(2/3))` field words per Q. Because `p_rel<=min(1,M^3/(r-1-N))=O(1)`, the optimistic N-success storage/work count is `Omega(N^5)=Omega(r^(5/6))`. The actual Horner grid evaluation and elimination cost on the largest toy is 20,668,721 Fp operations per Q before relation verification. This fails the required below-`r^(1/2)` relation gate. The exponent statement is conditional on full rank at growing size, not inferred as a theorem from four toys. [pcc:unverified]

**Scope.** This rules out the proposed exact separable *value-table* route on the frozen panel. A zero-pattern-only structure, implicit subresultant circuit, or Q-adaptive early-stop procedure could avoid this table and remains open. Full-point sign recovery, duplicate masks, exceptional branches, sparse linear algebra and target descent were not implemented; granting them free only favors the failed gate. No cold ECDLP solve or security claim is made. [pcc:unverified]
