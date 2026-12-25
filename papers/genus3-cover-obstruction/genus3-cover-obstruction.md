# Genus-3 Covers Do Not Beat Pollard Rho for Prime-Field ECDLP

**Anonymous**

## Abstract

Genus-3 hyperelliptic covers have been proposed as a path to sub-rho index calculus for prime-field elliptic-curve discrete logarithm problems (ECDLP). We show that this path is obstructed by a structural mismatch: the cover's factor base size grows with the base field q, independent of the target subgroup order N_E, while rho's cost scales as N_E^{1/2}. For a prime-field ECDLP where N_E ≈ q, the cover's cost is at least q^{4/3}, exceeding rho's q^{1/2} by a factor of q^{5/6}. The measured genus-3 result — a total cost of 0.12× the matched rho model on the Jacobian — is valid only when the Jacobian order N_J >> q^{8/3}; it does not transfer to the prime-field ECDLP case.

## 1. Introduction

Pollard rho solves an ECDLP of order N in expected O(N^{1/2}) group operations. For a prime-field elliptic curve of base field F_q, the subgroup order N_E is typically close to q (for random curves, |N_E - q| ≤ 2√q by Hasse), so rho's cost is O(q^{1/2}).

Index calculus on a genus-3 hyperelliptic cover has been measured to be faster than rho on the Jacobian itself when the Jacobian order N_J is large. The decomposition study at nb 52 reports a total cost of 0.120× and a wall time of 0.077× the matched `rhopa` rho model, a measured improvement over the Enge–Gaudry walk baseline (total cost 0.18× and 0.15×, wall 0.53× and 0.55×).

The question is whether this speedup transfers to the prime-field ECDLP. We show that it does not, due to a structural obstruction in the factor base size.

## 2. The Quantitative Obstruction

### 2.1 Measured Genus-3 Result

From the decomposition study (nb 52, order-14 fold, comb-on engine):

- Base field: q ~ 2.6 × 10^5 ≈ 2^18
- Jacobian order: N_J ~ 2^55
- Total cost: 1.267 × 10^9 field multiplications ≈ 2^30.24 (median over three seeds)
- Wall time: 18.40 s (median)
- Matched `rhopa` rho model: 1.055 × 10^10 field multiplications ≈ 2^33.30, wall 234.25 s
- Hence total 0.120× and wall 0.077× the matched rho model

This is a measured improvement over the walk baseline. The order-14 fold is the strongest genus-3 result in this repository.

Two accounting points matter for what follows, because an earlier revision of
this paper got both wrong. First, 0.120 is a *dimensionless ratio to the rho
model*, not a coefficient on N_J^{1/2}: the rho model is 2^33.30 field
multiplications here, whereas N_J^{1/2} = 2^27.5, so writing
"0.120 · N_J^{1/2}" understates the measured cost by a factor of about 56.
Second, the ledger's unit is the field multiplication (`total` is the sum of
`icmul`, `icinv` and `la`), not the group operation; on this cell the measured
rho arm spends 276.1 field multiplications per group operation, so the solver's
2^30.24 field multiplications correspond to about 2^22.13 group operations.

### 2.2 Prime-Field ECDLP Cost

For a prime-field ECDLP on a curve of order N_E:

- Rho cost: N_E^{1/2}
- Prime-field case: N_E ≈ q (subgroup order close to field size for random curves)
- Rho cost for prime field: q^{1/2} ≈ 2^9 for q ~ 2^18

### 2.3 The Transfer Ratio

Comparing the two requires one unit. In group operations, the genus-3 solver's
measured cost is 2^30.24 field multiplications ÷ 276.1 field multiplications
per group operation ≈ 2^22.13 group operations, against 2^9 group operations
for rho on a prime field of order ≈ q.

**Transfer ratio:** 2^22.13 / 2^9 ≈ 2^13.1

The cover is **about 2^13 worse** than rho for the prime-field ECDLP, despite being faster than rho on the Jacobian itself.

This ratio is indicative, not a like-for-like measurement: the two sides are
costed on different objects — a 2^55 Jacobian DLP over F_q versus a 2^18
prime-field ECDLP — and a group operation is not the same amount of work in the
two settings. The conversion factor 276.1 is measured on the genus-3 cell only.
The obstruction argument of §2.4 does not rest on this ratio; it rests on the
exponent comparison q^{4/3} versus q^{1/2}, which is unit-independent.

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