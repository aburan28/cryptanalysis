# Cross-row resultant separability: component screen

The frozen low-rank route fails on four ordinary prime-field toys. The target-dependent bivariate resultant grid has full rank on every rung, so its exact separable value-table representation is not small on these instances. This is a scoped negative result, not a lower bound on every compressed resultant circuit or an end-to-end ECDLP comparison. [pcc:unverified]

## Mechanism and cost boundary

For N base points, let S be the distinct full-point two-sum set (size M), and use the distinct finite x coordinates of S as m row and column nodes. For coordinate-only Q form `F_Q(Z)` from distinct x values of `Q-S`, and `H_Q(U,X)=Res_Z(F_Q(Z),S3(U,X,Z))`. Any representation of the m-by-m value grid as `sum_(i=1)^k f_i(U)g_i(X)` requires `k>=rank(H_Q grid)`. The proposed algorithm stores two m-by-k factor matrices for each Q; its optimistic storage is `2mk` field words. The harness charges rejected point candidates, Legendre and square-root exponentiation, pair construction, translation, F_Q construction, all grid evaluations via quadratic Horner products, rank elimination and inversion exponentiation exactly once. Exact six-subset support is an audit, excluded from the attack ledger. Root recovery, sign recovery, sparse linear algebra, descent and verification are free in the optimistic bound, which still fails. [pcc:unverified]

| Prime subgroup r | N | M=m | Exact six-sum support D6 | rank | Optimistic N-relation factor words / sqrt(r) | Measured cold Fp / Q |
|---:|---:|---:|---:|---:|---:|---:|
| 4,073 | 8 | 28 | 28 | 28 | 28,528 | 138,305 |
| 65,831 | 12 | 66 | 915 | 66 | 29,309 | 1,701,412 |
| 131,009 | 14 | 91 | 2,983 | 91 | 28,131 | 4,364,426 |
| 524,497 | 18 | 153 | 17,801 | 153 | 34,284 | 20,668,721 |

The natural relation source is uniform full-group Q excluding identity and B, with exact `p_rel=D6/(r-1-N)`; the fixed coordinate-only Q only defines the matrix, and is not a planted performance target. All four rank deficiencies are zero. Sage independently checked curve orders and ordinary status, the exact six-sum support digest, first two ranks, and three actual polynomial resultants per audited rung. No fitted exponent is taken from toy sizes. [pcc:unverified]

At the intended `N=Theta(r^(1/6))`, the observed full-rank pattern, if it persists with `m=Theta(N^2)`, implies `Theta(r^(2/3))` factor words per Q and optimistic `Omega(r^(5/6))` factor-word work for N successes; exact support has `p_rel<=M^3/(r-1-N)=O(1)`. This is a conditional architecture cost, not an asymptotic rank proof. The exact separable value-table mechanism therefore does not instantiate the `N^(1+o(1))` six-summand oracle. The next useful test is an implicit zero-pattern/subresultant circuit that never materializes this value grid. [pcc:unverified]

## Evidence and limits

The [protocol](PROTOCOL.md), [inputs](INPUTS.json), [harness](harness.py), [raw rows](results.jsonl), [Sage audit](sage_audit.jsonl), [run receipt](reports/run-20261222T0736Z/RUN.md) and [negative ledger](NEGATIVE_RESULTS.md) pin the screen. Frozen source head `2494bc92cfd2be024fa771b4576fa929950c4e5e`; raw SHA-256 `8c89198bf77829d279a9c2f16411f2747f40c4ca77608056bb4018cfab7d054b`; Sage SHA-256 `2d29f48e43a4f6c7ec2d36d24df989c6d1c3e7ec9e9824ad350a12e6a393929c`. FactorDB on 2026-12-22T07:34:55Z returned P for p/r fids 4099/4073, 65519/65831, 131071/131009 and 524287/524497. [pcc:unverified]

The panel is toy-only. No held-out natural-target logs were recovered, so no speedup or attack-performance claim is made. A future positive route must charge all cold work and compare matched same-target automorphism-aware rho, the best direct resultant/quotient-Horner evaluator and the current IC implementation, with full-point and rank certificates. [pcc:unverified]
