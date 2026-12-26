# Target-dependent row-resultant root reporter for six-summand decomposition

**Classification:** an exact algebraic identity control, a toy-only Fp-counted component gate, and a scoped negative for full row-by-row root extraction. The [frozen protocol](PROTOCOL.md), [inputs](INPUTS.json), [harness](harness.py), [raw rows](results.jsonl), [separate Sage audit](sage_audit.jsonl), [PDF](REPORT.pdf), [negative ledger](NEGATIVE_RESULTS.md), [run report](reports/run-20261222T0721Z/RUN.md) and [benchmark record](../../benchmarks/records/20261222-prime-m6-row-root-reporter-gate.json) pin the evidence. A compressed cross-row common-root algorithm remains open. [pcc:unverified]

## Mechanism and exact output bound

Let S be the M distinct full sums of unordered two-distinct-label factor-base points, with a witness mask retained at each full point. For coordinate-only Q, translate S to `D_Q=Q-S` and form its finite-x polynomial `F_Q(Z)`. For every nonidentity a in S, the row polynomial `R_(a,Q)(X)=Res_Z(F_Q(Z),S_3(x(a),X,Z))` has the rational roots `x(a+z)` and `x(a-z)` for each finite z in D_Q, except when the corresponding point is O. Factoring each row and hashing all roots against S is a target-dependent six-summand locator; a full-point and six-distinct-label check is required after an x hit. [pcc:unverified]

Every translated D_Q has M distinct full points. Excluding at most one O and one row sum O, and using the at-most-two-to-one x map, each nonidentity row has at least `ceil((M-2)/2)` finite rational roots. At most one pair sum is O, so **every** full reporter query emits at least `L_min=(M-1)ceil((M-2)/2)` roots. This output bound holds for any base, target and pair-sum collisions in a prime-order subgroup. Six-distinct source support is contained in `S+S+S`, giving `p_rel<=M^3/(r-1-N)` under the exact eligible uniform source law. Thus even at one Fp operation per root and free construction/factoring, `N*L_min/p_rel=Omega(Nr/M)=Omega(r^(5/6))` for `N=Theta(r^(1/6))`, `M<=C(N,2)`. This is a scoped lower bound for full row-root output, not for compressed cross-row evaluation or early stopping. [pcc:unverified]

## Frozen ordinary prime-field panel

FactorDB returned status P on 2026-12-22 UTC for p fids [4099](https://factordb.com/index.php?id=4099), [65519](https://factordb.com/index.php?id=65519), [131071](https://factordb.com/index.php?id=131071), [524287](https://factordb.com/index.php?id=524287), and r fids [4073](https://factordb.com/index.php?id=4073), [65831](https://factordb.com/index.php?id=65831), [131009](https://factordb.com/index.php?id=131009), [524497](https://factordb.com/index.php?id=524497). Sage independently checked each curve order equals r and each curve is ordinary. The toy N=8,12,14,18 exceeds a unit-multiplier r^(1/6); no exponent is fitted from these rows. [pcc:unverified]

| r | N | M | exact eligible D6 | p_rel | fixed-Q row roots | formal L_min | optimistic N*L_min/p_rel / sqrt(r) | direct root Fp M+S+A |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 8 | 28 | 28 | 0.006890 | 1,551 | 351 | 6,386.1 | 36,045 |
| 65,831 | 12 | 66 | 915 | 0.013902 | 8,706 | 2,080 | 6,997.7 | 331,056 |
| 131,009 | 14 | 91 | 2,983 | 0.022772 | 16,363 | 4,050 | 6,879.1 | 679,042 |
| 524,497 | 18 | 153 | 17,801 | 0.033940 | 46,807 | 11,552 | 8,459.4 | 2,106,810 |

The direct-root column counts actual elliptic additions used to output rational row roots and their underlying Fp operations, with inversion exponentiation included once. It **does not** time or charge an actual resultant construction or factorization; the formal lower bound grants both for free. Pair construction cost 644,2,508,3,731,6,885 Fp M+S+A; target translation cost 700,2,640,3,913,7,191. Base scans, rejected x, Legendre/square roots, candidate checks, support audit and peak Python RSS are separate in raw rows. All four fixed upper-half coordinate-only Q were misses, so no target scalar or planted witness entered the micro-cost. The measured `N*(translation_Fp+direct_root_Fp)/p_rel` ratios to sqrt(r) are merely fixed-query proxies, not expected attack costs. [pcc:unverified]

The first-rung fixed query had one infinity branch. Its actual Sage resultant had degree 56 and 55 distinct Fp roots, exactly the predicted group-law root set; one root had multiplicity. Sage also recomputed all four full-point pair sets, six-subset support digests, root totals and fixed-query hit flags, agreeing with the Python raw rows. The x-only predicate generated wrong-sign or overlapping candidates on later rungs, and the full-point/disjointness gate rejected them. These controls are algebraic and component evidence, not certified relation rank. [pcc:unverified]

## Decision and open mechanism

The favorable root-output and natural-yield gate is already thousands of square-root-scale field-op units on every frozen rung, with an exact `r^(5/6)` asymptotic failure term for this full-output architecture. No full solver plumbing was built. No held-out arbitrary-target logarithm was recovered from cold start, and no matched same-target automorphism-aware rho, best quotient-Horner or IC attack comparison was run; there is no end-to-end speedup or security claim. The next viable mechanism must **avoid emitting the row roots**, for example through a cross-row compressed resultant or quotient-algebra common-root operator with charged setup, query and memory and independently useful full-point relations. [pcc:unverified]
