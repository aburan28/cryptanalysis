# Development decision: six-minor Gram moment

Frozen source and census, 2026-12-24 UTC. This is a **dominated mechanism**, toy-only, with no exponent inference. The candidate computes one Cauchy-Binet Gram determinant per coordinate-only point. Its `M₂=0` flag is not a sound or complete six-summand selector. Exact raw census and direct-minor audits will be stored as immutable GCS artifacts with hashes in `ARTIFACTS.md`. [pcc:unverified]

| Curve `(p,a,b,r)` | Base `N` | Eligible points | True six-sums | Score-zero flags | Verified useful flags | Mean charged `F_p` A+M+S per score | Perfect-selector floor, `N` rows |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(1091,1,7,1061)` | 7 | 1,053 | 7 | 0 | 0 | 548.84 | 578,308 |
| `(2203,3,9,2113)` | 8 | 2,104 | 28 | 1 | 0 | 614.95 | 370,185 |
| `(4421,1,11,4447)` | 9 | 4,437 | 84 | 2 | 0 | 668.96 | 318,845 |

`p_true` is respectively `7/1053`, `28/2104`, `84/4437`; observed `p_useful=0` in every exact population, so the primary setup plus `N·cost_per_trial/p_useful` endpoint is infinite/undefined. The perfect-selector column includes cold factor-base setup and is an unattainable lower bound that gives the candidate the true relation membership for free. It already exceeds a square-root-scale operation count on these toy curves, but the panel does not justify an asymptotic fit. The score also has positive/negative collisions: at `p=1091`, score `226` belongs both to negative `R=(74,287)` and positive `R=(1035,703)`. A true relation at `R=(29,784)` has nonzero score `911`; at `p=2203`, score zero at `R=(1040,1141)` is a false positive. Independent direct-minor sums agreed with every positive, flagged, and first 32 diagnostic point per curve, totaling 216 audits. [pcc:unverified]

The exact structural failure is `M₂=Σ_I d_I²`: a zero relation minor contributes nothing, while the other minors remain, and nonzero squares can cancel in `F_p`. Thus `M₂=0` has no implication in either direction about a witness. As an explicit fallback, testing all `binom(N,6)=Θ(N⁶)` minors on each arbitrary target and requesting `N=Θ(r^{1/6})` independent rows at optimistic constant relation density gives `Θ(N⁷)=Θ(r^{7/6})` field work, before factor-base logarithms, sparse linear algebra, descent, or verification. A three-plus-three group meet-in-the-middle fallback instead needs `Θ(N³)` stored triples and `Θ(N³)` work per query, hence `Θ(N⁴)=Θ(r^{2/3})` for `N` queries; that is a **memory-assisted fallback bound**, not a lower bound on every decomposition algorithm. The zero-useful-score result is scoped to these exact factor bases and target populations. [pcc:unverified]

FactorDB status rechecked 2026-12-24 UTC before this report: `p,r` fids `1091,1061,2203,2113,4421,4447`, each status `P`. The harness separately counted `#E(F_p)=r`, checked nonsingularity and `r≠p`, so these are ordinary, nonanomalous prime-field instances. [pcc:unverified]
