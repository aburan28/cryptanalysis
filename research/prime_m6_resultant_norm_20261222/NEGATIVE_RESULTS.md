# Negative-results ledger: symmetric-power norm

## Explicit specialize-and-multiply norm, 2026-12-22

**Mechanism.** Pin one base point, specialize `S6` at a natural source, and multiply all factors in the five-variable symmetric quotient modulo the exact squarefree factor-base polynomial. This computes a single scalar zero detector for the ordered iterated resultant, allowing repeated coordinates. Each zero receives rational sign and full-point verification. [pcc:unverified]

**Failure term.** This implementation visits `M=C(N+3,5)=Theta(N^5)` field factors per source, even though its output is one scalar. For `Theta(N/p_rel)` source trials and at most one independent row per successful source, its cold factor-visit floor is `Omega(N^6/p_rel)`. At `N=Theta(r^(1/6))`, the distinct pinned signed support bound `p_rel<=32*C(N-1,5)/(r-2)=O(r^(-1/6))` makes the optimistic floor `Omega(r^(7/6))`; granting constant yield still leaves `Omega(r)`. Measured per-source Fp and exact yield are in [REPORT.md](REPORT.md). [pcc:unverified]

**Scope.** The bound applies only to enumerating every specialized factor. It is not a lower bound for an implicit iterated resultant, determinant/norm circuit, trace formula, or root-label extractor that avoids factor visits. Raw norm zeros include repeated labels and have not been promoted to certified rank. The first frozen candidate used an invalid quadratic specialization at repeated abscissae; [AMENDMENT.md](AMENDMENT.md) preserves the failure and the corrected v2 replay. [pcc:unverified]
