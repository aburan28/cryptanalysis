# Quotient-algebra null-vector selector: component screen

The frozen black-box quotient-algebra route fails its selector-precision and one-matvec cost gates on four ordinary prime-field toys. Its x-only zero condition marks most eligible targets while valid full-point six-distinct-label relations remain sparse. The result is a scoped negative for this dense-vector architecture; no general implicit-circuit impossibility or ECDLP speed claim is made. [pcc:unverified]

## Mechanism

Let S be the distinct full-point two-distinct-label pair sums, `m=|x(S)|` on nonidentity points, `P_S(T)=prod_(u in x(S))(T-u)`, and `F_Q(Z)=prod_(z in x(Q-S) finite)(Z-z)` for coordinate-only Q. In the split quotient algebra `A=Fp[U,X]/(P_S(U),P_S(X))`, multiplication by `H_Q(U,X)=Res_Z(F_Q(Z),S3(U,X,Z))` is diagonal under evaluation at the `m^2` root pairs. It is singular if any x-only S3 cell vanishes. Algebraically such a cell corresponds to `Q=c±a±b` for full pair sums a,b,c with nonidentity signed intermediate. It does not assert the correct signs or six disjoint base labels. [pcc:unverified]

The exact natural law is uniform full-group Q excluding identity and B. The toy scalar map enumerates the public generator solely to audit all eligible Q; candidate cost does not use it. Exact six-distinct-label support yields `p_rel=D6/(r-1-N)`. The fixed Q law is coordinate-only and provides a separate actual resultant/matvec correctness control, not a planted success rate. [pcc:unverified]

| r | N | d=m² | Valid D6 | X-only selected | True / false positives | Precision | One matvec / sqrt(r) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4,073 | 8 | 784 | 28 | 3,612 | 28 / 3,584 | 0.775% | 14,264 |
| 65,831 | 12 | 4,356 | 915 | 53,011 | 915 / 52,096 | 1.726% | 14,655 |
| 131,009 | 14 | 8,281 | 2,983 | 111,850 | 2,983 / 108,867 | 2.667% | 14,066 |
| 524,497 | 18 | 23,409 | 17,801 | 448,336 | 17,801 / 430,535 | 3.970% | 17,142 |

All four panels have zero false negatives, but the protocol explicitly allows the identity-intermediate branch to produce one; no general completeness theorem is claimed. The four fixed-Q targets are valid six-sum misses yet have 3, 90, 238 and 196 zero H_Q grid cells. The operator's distinct eigenvalue counts are 386, 2,124, 3,989 and 11,562, so a scalar minimal-polynomial computation may need many matvecs. The gate charges only one. [pcc:unverified]

## Cost and decision

The harness charges rejected x candidates, Legendre/square-root exponentiation, pair construction, target translation, construction of both P_S and F_Q, quadratic-Horner H evaluation, one full dense Fp matvec, and inversion exponentiation once. It reports peak vector words and RSS. Exact six-sum and selector support censuses are labelled audit-only. The measured cold-Fp query costs are 124,893, 1,518,106, 3,876,211 and 18,322,568; after dividing by exact natural `p_rel` and multiplying by N, these are 2.27–13.42 million times `sqrt(r)`. The frozen one-matvec-only gate, granting free setup, H evaluation, basis transforms, further Krylov steps, root/sign/mask recovery, sparse linear algebra, descent and verification, already fails. [pcc:unverified]

If `m=Theta(N^2)` and `N=Theta(r^(1/6))` persist at growing size, this dense operator requires `Theta(r^(2/3))` field words and one-step operations per Q, and `Omega(r^(5/6))` operations for N successful relations given `p_rel=O(1)`. This is conditional on this representation and scale. It does not constrain a genuinely compressed operator or an early-stop membership circuit that avoids an `m^2` vector. [pcc:unverified]

## Evidence and limits

The [protocol](PROTOCOL.md), [inputs](INPUTS.json), [source](harness.py), [raw rows](results.jsonl), [independent Sage audit](sage_audit.jsonl), [run receipt](reports/run-20261222T0751Z/RUN.md) and [negative ledger](NEGATIVE_RESULTS.md) pin the result. Source head `ecf769f2a3a26498957e540792ca38d1997629e5`; raw SHA-256 `d714ac728cabd788f8d784d7496db2882a4dc3c3e70506152aad2996a8ea4fc6`; Sage SHA-256 `955df22b5aa99aa56a3d1ee74f4716cb1579b1e0d8923620c865fdceca7dc16d`. FactorDB on 2026-12-22T07:46:39Z returned status P for p/r fids 4099/4073, 65519/65831, 131071/131009 and 524287/524497. Sage independently checked the first two curve orders and ordinary status, exact natural selector support, six-sum support digests, fixed-Q zero counts, distinct eigenvalue counts and six actual resultants. [pcc:unverified]

This is toy-only. There are no held-out cold arbitrary-target log recoveries, common certified relation rank, sparse-LA solve, descent or same-target rho comparison. A positive future route would need all of those with the best direct quotient-Horner and IC controls and complete Fp/memory costs. [pcc:unverified]
