# Persistent negative result: uniform four-pin Semaev pencils

## 2026-12-22: search density defeats row-reduced certificates

**Mechanism.** Fix four distinct full factor-base points, then sample the projective pencil of target-conditioned sections in `L(5O+Q)` vanishing at those points. Crypto PR #7886 can lower the maximum coefficient degree of the associated universal remainder certificate *on a chosen pencil*. That improvement does not raise the number of pencil parameters whose remaining two zeros are factor-base points. [pcc:unverified]

**Exact failure term.** For uniform `Q in E(Fp)`, uniform four-point pin set, and uniform projective pencil parameter, the six-distinct hit probability is exactly

`p_rel = 15*C(N,6)/(r*C(N,4)*(p+1)) = C(N-4,2)/(r*(p+1))`.

Every successful section has exactly six distinct base zeros, and each unordered six-word yields one target `Q`, 15 choices of four pins, and one projective section. At `p=Theta(r)` and the fixed six-summand optimum `N=Theta(r^(1/6))`, `p_rel=Theta(r^(-5/3))`. A single uniform section evaluation costs at least one field operation, so `N_relations=Theta(N)` makes the cold relation work `Omega(r^(11/6))`, before factor-base setup, rejected candidate work beyond the one-operation floor, root recovery, matching, sparse linear algebra, target descent, and verification. Its memory can remain `O(N)` during sampling; saving memory does not repair the operation exponent. Conditioning the parameter on an added fifth base point entails enumerating fifth points/pin choices and recovers the direct five-point completion cost rather than a free hit. [pcc:unverified]

**Measured scope.** The committed harness evaluates actual section norms and residual quadratic roots on four ordinary prime-order toys. Its 129 deterministic projective controls per rung had zero full-base hits; this is expected at the exact natural rate and is censored empirical evidence, not an absence proof. The fixed-Q per-trial `Fp` operation counts and Sage replay are in `results.jsonl` and `sage_audit.jsonl`. A planted six-root section is a correctness control only. No growing-size security conclusion or solver speed claim follows. [pcc:unverified]

**Exit criterion.** A distinct, explicit *nonuniform* pencil-selection algorithm that finds factor-base-rich pencils from coordinates at charged cold cost `O(r^(1/3+o(1)))`, with root recovery, rank and target descent included, would bypass this uniform-sampling obstruction. It must be tested on arbitrary target coordinates against direct quotient-Horner, best IC and matched automorphism-aware rho. A smaller row degree alone does not meet that criterion. [pcc:unverified]
