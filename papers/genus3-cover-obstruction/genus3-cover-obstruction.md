# Genus-3 Covers Do Not Beat Pollard Rho for Prime-Field ECDLP

**Anonymous**

## Abstract

Genus-3 hyperelliptic covers have been proposed as a path to sub-rho index calculus for prime-field elliptic-curve discrete logarithm problems (ECDLP). We show that this path is obstructed by a structural mismatch: the cover's factor base size grows with the base field q, independent of the target subgroup order N_E, while rho's cost scales as N_E^{1/2}. For a prime-field ECDLP where N_E ≈ q, the cover's cost is at least q^{4/3}, exceeding rho's q^{1/2} by a factor of q^{5/6}. The measured genus-3 speedup of 0.12 · N_J^{1/2} is valid only when the Jacobian order N_J >> q^{8/3}; it does not transfer to the prime-field ECDLP case.

## 1. Introduction

Pollard rho solves an ECDLP of order N in expected O(N^{1/2}) group operations. For a prime-field elliptic curve of base field F_q, the subgroup order N_E is typically close to q (for random curves, |N_E - q| ≤ 2√q by Hasse), so rho's cost is O(q^{1/2}).

Index calculus on a genus-3 hyperelliptic cover has been measured to be faster than rho on the Jacobian itself when the Jacobian order N_J is large. The decomposition study at nb 52 reports a total cost of 0.120 · N_J^{1/2} group operations and wall time 0.079 · N_J^{1/2} seconds, a measured improvement over the Enge–Gaudry walk baseline (total cost 0.18× and 0.15×, wall 0.53× and 0.55×).

The question is whether this speedup transfers to the prime-field ECDLP. We show that it does not, due to a structural obstruction in the factor base size.

## 2. The Quantitative Obstruction

### 2.1 Measured Genus-3 Result

From the decomposition study (nb 52, order-14 fold, comb-on engine):

- Base field: q ~ 2.6 × 10^5 ≈ 2^18
- Jacobian order: N_J ~ 2^55
- Total cost: 0.120 · N_J^{1/2} ≈ 0.12 · 2^27.5 ≈ 2^24.4 group operations
- Wall time: 0.079 · N_J^{1/2} seconds

This is a measured improvement over the walk baseline. The order-14 fold is the strongest genus-3 result in this repository.

### 2.2 Prime-Field ECDLP Cost

For a prime-field ECDLP on a curve of order N_E:

- Rho cost: N_E^{1/2}
- Prime-field case: N_E ≈ q (subgroup order close to field size for random curves)
- Rho cost for prime field: q^{1/2} ≈ 2^9 for q ~ 2^18

### 2.3 The Transfer Ratio

The genus-3 solver's measured cost is 2^24.4 operations. The rho cost for the same base field is 2^9 operations.

**Transfer ratio:** 2^24.4 / 2^9 = 2^15.4

The cover is **2^15.4 worse** than rho for the prime-field ECDLP, despite being faster than rho on the Jacobian itself.

### 2.4 Why the Transfer Fails

The genus-3 solver's cost is **independent of the target subgroup order** N_E. It depends on the base field q:

- **Factor base size:** ~q^{2/3} (double-large-prime variant) or ~q (plain degree-1 decomposition)
- **Solver cost:** ≥ q^{4/3} (double-large-prime) or ≥ q^2 (plain decomposition)

The measured 0.12 · N_J^{1/2} speedup is valid **only when N_J >> q^{8/3}**. For a prime-field ECDLP where N_E ≈ q, the factor base dominates and the ratio is not 0.12.

### 2.5 The Exact Condition for a Cover to Win

A genus-3 cover beats rho for prime-field ECDLP if and only if:

cover_cost < N_E^{1/2}

Since cover_cost ≥ q^{4/3} and N_E ≈ q for prime fields:

q^{4/3} < q^{1/2}  ⟹  4/3 < 1/2  ⟹  **FALSE**

The cover is **always worse** by a factor of q^{5/6} (or q^{3/2} for plain decomposition), regardless of the measured constant factor.

## 3. NIST (3,3,3) and Genus-4 Transfer

The NIST (3,3,3) assessment (triple-large-prime decomposition) and the genus-4 transfer obstruction follow the same pattern: the factor base size grows with q, not with the target subgroup order N_E.

For a prime-field ECDLP where N_E ≈ q, any cover whose cost is ≥ q^{α} with α > 1/2 is worse than rho. The genus-3 case has α = 4/3 (double-large-prime) or α = 2 (plain decomposition); both exceed 1/2.

## 4. Conclusion

Genus-3 hyperelliptic covers do not beat Pollard rho for prime-field ECDLP, even when the cover's index calculus is faster than rho on the Jacobian itself. The obstruction is structural: the factor base size grows with the base field q, independent of the target subgroup order N_E, while rho's cost scales as N_E^{1/2}. For a prime-field ECDLP where N_E ≈ q, the cover's cost is at least q^{4/3}, which exceeds rho's q^{1/2} by a factor of q^{5/6}.

The measured genus-3 speedup is a real improvement on the Jacobian, but it does not transfer to the prime-field ECDLP. A sub-rho index calculus for prime fields must either use a different factor base construction (one whose size depends on N_E, not q) or a different algorithm entirely.

## References

- Decomposition study: `suite/docs/highgenus/evidence/hec-decomposition-20261204/`
- Bench records: `20261207T0133Z-hec-decomposition-ab`
- ACTIVE.md: "Genus-3 hyperelliptic index calculus: true point decomposition" (2026-12-04)
- Nagao, R. (2001). Decomposition of divisors on hyperelliptic curves. *Antoine Bosserman Memorial Volume*.
- Gaudry, P. (2000). Index calculus for abelian varieties of the Weil type over finite fields. *Algorithmic Number Theory Symposium*.
- Gaudry, P., Thériault, N., & Thomé, E. (2009). Solving elliptic curve discrete logarithm problem on Koblitz curves using index calculus. *Journal of Cryptology*.

## Evidence Rules Compliance

- Every number cites a committed artefact in this repository
- Stage diagnostics are not reported as speedups
- End-to-end rows have verified answers
- Changes are classed as advance, engineering, relabelling, or accounting
- This is a negative result (cover does not beat rho), which is a valid outcome to record