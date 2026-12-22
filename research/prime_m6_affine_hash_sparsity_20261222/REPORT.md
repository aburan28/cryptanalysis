# Affine Semaev substitution: cold six-summand component screen

The tested affine recoding does not supply the missing explicit `N^(1+o(1))` six-summand decomposition routine. On the same public ordinary prime-field toy curves and identical base/query inputs, the expanded sparse `S3` evaluator costs 95 underlying `F_p` M/S/A per grid cell; the direct formula costs 17. The optimistic full-grid gate fails on every rung before charging relation recovery or linear algebra. This is a scoped negative for the explicit grid method, not a growing-size security conclusion. [pcc:unverified]

## Mechanism and algebra

Pair six distinct base labels into three two-point sums. If their finite abscissae are `x,y,z`, the x-only compatibility condition is `S3(x,y,z)=0`. The candidate uses the invertible public maps `u_i=alpha_i*x_i+beta_i` from [INPUTS.json](INPUTS.json) and expands `S3((u_i-beta_i)/alpha_i)`. It enumerates all `m^2*t` grid triples, where `m` is the count of distinct nonidentity pair-sum x values and `t` is the count of distinct finite x values in `Q-S`. The control uses the direct `S3` formula on the same triples. The fixed Q is selected by coordinates only. The exact natural relation probability comes from the uniform full-group Q law excluding identity and the N base points; a six-distinct-index full-point sum counts as a relation. [pcc:unverified]

[Akshima et al. (2026)](https://eprint.iacr.org/2026/3187) use affine hashes to define factor-base membership in a conditional subexponential proposal. The algebraic sparsification tested here is an additional hypothesis; their paper does not establish it. Its contraction complexity also depends on an external conditional solver, so this screen cannot instantiate that solver. [pcc:unverified]

For a polynomial `P` and nonzero `alpha`, the leading coefficient in variable `u` after `x=(u-beta)/alpha` is its original leading coefficient times `alpha^(-deg_x P)`, so `deg_u P=deg_x P`. This applies separately to all six base variables. The usual `S7` has individual degree 32, and no invertible affine map lowers it. The source contains no six-variable solver; this degree fact alone cannot rule out coefficient-specific shortcuts. In the directly measured `S3` core, Sage confirms multidegree `(2,2,2)` for both arms. [pcc:unverified]

## Frozen panel and measured costs

The four tuples `(p,a,b,r,N)` and deterministic base/query laws are frozen in [INPUTS.json](INPUTS.json); the [protocol](PROTOCOL.md) and [producer](harness.py) were pushed at commit `02bee50bed91c8b87f6762c571dca69f2dd67bbd` before the run. `p_rel` is the exact count of eligible full-point six-subset sums divided by `r-1-N`; no planted target or inferred witness was used. A toy public-generator enumeration checks order and counts support but is audit-only and gives the candidate no scalar map. [pcc:unverified]

| `r` | `N` | `m`, `t` | grid triples | natural `p_rel` | native / affine monomials | native / affine `F_p` per cell | native / affine full-grid `F_p` | best `N*cost/(p_rel*sqrt(r))` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4,073 | 8 | 28, 28 | 21,952 | 28/4,064 = 0.689% | 13 / 23 | 17 / 95 | 396,857 / 2,109,550 | 7.22 million |
| 65,831 | 12 | 66, 66 | 287,496 | 915/65,818 = 1.390% | 13 / 23 | 17 / 95 | 5,181,304 / 27,606,702 | 17.43 million |
| 131,009 | 14 | 91, 90 | 745,290 | 2,983/130,994 = 2.277% | 13 / 23 | 17 / 95 | 13,424,204 / 71,557,691 | 22.80 million |
| 524,497 | 18 | 153, 153 | 3,581,577 | 17,801/524,478 = 3.394% | 13 / 23 | 17 / 95 | 64,484,657 / 343,848,916 | 47.22 million |

The one-cell operation counts are exact for the implemented input-independent circuits. The full-grid figures charge all cells, one product multiplication per cell, base/target scanning with failed candidates and Legendre/square-root exponentiation, pair construction, target translations, affine inverses, polynomial expansion and mapped-coordinate setup. The first rung ran and cross-checked all 21,952 cells. The other rungs cross-checked the lexicographically first 128 cells and multiplied the exact constant circuit count by the full grid size; those full-grid figures are **projections**, not elapsed full-grid executions. The four Qs had no valid six-subset witness. Audit-only exact support and order enumeration is excluded from candidate costs; its memory is included in observed RSS, so RSS is not a candidate-space claim. [pcc:unverified]

**Conditional on** `m,t=Theta(N^2)`, this architecture makes a full query `Theta(N^6)` operations and `N` successful relations `Theta(N^7/p_rel)`. For `N=Theta(r^(1/6))` and constant `p_rel`, that is `Theta(r^(7/6))` before root/sign/label recovery, sparse linear algebra, target descent and verification. Four toys do not establish either scaling assumption. Those omitted stages are granted free in the gate; they can only increase a real solver's cost. Under the same assumption the pair and root lists require `Theta(N^2)` storage; peak observed process RSS was 21.5, 32.2, 45.1 and 123.6 MB, respectively, with audit sets resident. This term is specific to enumerating the entire grid. The already studied direct resultant/quotient-Horner path and current prime-field IC are stronger applicable controls; a future positive claim must beat their cold Fp costs and same-target automorphism-aware rho with recovered held-out logs. [pcc:unverified]

## Independent checks and exceptions

The [Sage verifier](independent_sage.py) uses Sage's own curve and polynomial arithmetic and imports no producer module. It confirms exact curve cardinalities, ordinary traces, base/pair/root and six-sum counts, coefficient support, all 21,952 first-rung evaluations and 128 second-rung evaluations. It checks 25 signed Semaev zeros per rung, repeated abscissae and all-equal triples, the leading-degree drop/projective-infinity branch, inverse-point and identity-translation handling, and a deliberately wrong affine map. The panel's odd prime group orders contain no 2-torsion; it does not exercise cofactor, multimap-collision or six-variable solver branches. No solver is implemented, so no complete exceptional-branch claim is made. [pcc:unverified]

The [raw producer rows](results.jsonl) have SHA-256 `4bb6a880e9f6f8803962bcc1d86693dff2ae06241e4db159dc6efec90c275155`; the final [Sage rows](sage_audit.jsonl) have SHA-256 `601e8a910eabdea7ce6524f2a09d1584499415814762d804d09a872cb1e49227`. The initial narrower Sage replay is retained as [v1](sage_audit_v1.jsonl). FactorDB API returned status `P` on 2026-12-22T08:14:28Z for p/r fid pairs `4099/4073`, `65519/65831`, `131071/131009`, `524287/524497`; each `P` is a proved-prime status. The [run receipt](reports/run-20261222T0811Z/RUN.md) records commands and limits. [pcc:unverified]

## Decision

Stop this explicit sparse-expansion route before solver plumbing. The result is toy-only and uses a reused panel; no exponent is fitted, no end-to-end ECDLP performance is claimed, and no general ordinary-curve security conclusion follows. The target goal remains open: an explicit classical cold six-summand decomposition routine with fully charged `O(N^(1+o(1)))` cost has not been obtained. [pcc:unverified]
