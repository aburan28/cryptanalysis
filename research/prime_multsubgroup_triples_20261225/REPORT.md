# Multiplicative-subgroup x bases and compressed triple sums

Status: scoped negative for this explicit triple-table relation finder. The data are toy component checks, not an end-to-end candidate ECDLP solve or a security claim. [pcc:unverified]

## Mechanism and prior work

Choose the smallest divisor \(D\mid p-1\), with \(B\le D\le8B\), whose multiplicative subgroup \(H_D\subset\mathbb F_p^*\) supplies \(B\) rational elliptic x-coordinates. Keep one deterministically signed point over each of the first \(B\) accepted x-values. Construct all unordered triples of distinct labels, grouping equal **full points** in a hash table. A query for coordinate-only \(Q\) scans the unique triple sums \(T\) in fixed order and looks up \(Q-T\). A hit is accepted only after finding six distinct labels and recomputing their full sum. The hypothesis is that the x-subgroup structure might collapse the unique triple table \(U\ll\binom B3\) without losing six-sum support. [pcc:unverified]

This tests a coordinate-structured base rather than the generic 3+3 baseline of [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354). [Cryptanalysis PR #3345](https://github.com/isogeny-labs/cryptanalysis/pull/3345) tested scalar progressions, and [PR #3302](https://github.com/isogeny-labs/cryptanalysis/pull/3302) tested a squared-Cauchy first-pin score; neither tested subgroup-x triple-key compression. The new source was frozen before development, then the stronger direct 4+2 and rho controls were frozen before the untouched final families. [pcc:unverified]

Each \(p-1\) factorization is taken from FactorDB, not recomputed. The routine charges primitive-root search, every candidate subgroup order, rejected or nonsquare x, Legendre tests, Tonelli–Shanks iterations, inversions through their multiplication/squaring exponentiation, pair and triple construction, target-root recovery, failed queries, full-point verification and retained labels. The same-size random-coordinate base uses the same triple construction and the identical target coordinates. The direct 4+2 relation control has its own charged four-sum setup. [pcc:unverified]

## Exact cost obstruction for the tested scanner

Write \(T=\binom B3\), \(U\le T\) for unique full-point triple sums, and \(m=r-O(B)\) for eligible target points. A six-distinct hit is a sum of two triple keys, hence the exact uniform yield obeys \(p_{\rm rel}\le\min(1,U^2/m)\), regardless of subgroup structure. The fixed-order scan's first \(k\) probes can cover at most \(kU\) target points. Therefore its expected probes on a uniform target are \(\Omega(\min(U,m/U))\). For \(B=\Theta(r^{1/6})\), \(U\le T=O(\sqrt r)\), and the expected probes **per successful one-row relation** are \(\Omega(\sqrt r)\), whether the table compresses or not. Even the optimistic \(B\) useful rows cost \(\Omega(B\sqrt r)=\Omega(r^{2/3})\) query work. [pcc:unverified]

This concrete builder also enumerates all \(T=\Theta(B^3)=\Theta(r^{1/2})\) triple labels in cold setup and retains \(\Omega(B^3)\) label words. These are exact architecture terms above the requested \(r^{1/3+o(1)}\) total. If subgroup construction fails under the frozen \(D\le8B\) rule, \(p_{\rm rel}=0\) for this candidate and its cost-to-yield gate is infinite. The argument concerns this fixed-order, one-relation-per-hit table scan; it leaves open an implicit exact selector with different cost or multiple certified rows per trial. Sparse linear algebra, rank deficiency, target descent, and verification of a final logarithm add nonnegative costs and were not run for the candidate. [pcc:unverified]

## Frozen development and final checks

Development curves were \((p,a,b,r)=(4099,2231,777,4073)\) and \((5003,3239,581,5011)\). On the first, no subgroup order in the frozen range provided enough rational x-values. On the second, \(D=41\) gave only \(U/T=218/220\), exact \(p_{\rm rel}=1/6\), and an optimistic cold \(B/p_{\rm rel}\) cost 5,563 times \(\sqrt r\). Both are development observations, not exponent estimates. [pcc:unverified]

The final curves were \((40009,1424,25718,40111)\), \((65519,2776,11967,65831)\), and \((131071,57600,14428,131009)\), with fresh curve coefficients, factor bases and 32 distinct coordinate-only out-of-base targets per family. Independent replay recounted each curve order. FactorDB fids equal the ten listed field/order values and had status `P`; fids for \(p-1=4098,5002,40008,65518,131070\) had status `FF`, fetched 2026-12-25 00:55 UTC. All groups are ordinary, nonanomalous, prime order; no extension field, transfer, or multi-target amortization is used. [pcc:unverified]

| Final \(r\) | \(B\) | Subgroup \(D\) | Unique / all triples | Exact subgroup \(p_{\rm rel}\) | Natural hits / 32 | Subgroup setup Fp ops | Mean full trial Fp ops | Optimistic subgroup total Fp ops | Same-target random-base triple total | Same-target direct 4+2 total |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 40,111 | 17 | unavailable | — | 0 | 0 | 3,715 failed search | — | infinite | 1,203,496 | 339,613 |
| 65,831 | 18 | 41 | 813 / 816 | 0.2512 | 12 | 40,450 | 20,571 | 1,514,320 | 1,985,438 | 488,140 |
| 131,009 | 20 | 51 | 1,135 / 1,140 | 0.2532 | 10 | 59,360 | 35,404 | 2,855,850 | 2,895,412 | 677,939 |

At \(r=40{,}111\), the only candidate order in range was \(D=24\), which supplied 11 rational x-values versus required \(B=17\). The next subgroup order exceeds the cap. At the favorable final orders, deduplication saves just 3/816 and 5/1,140 triple keys; all labels still occupy memory. Exact \(p_{\rm rel}\) comes from measurement-only full six-combination census, never from the relation finder. The optimistic total uses \(B/p_{\rm rel}\) one-row trials, without claiming matrix rank. Full-process peak RSS in the three-curve final run was 32,686,080 bytes; retained candidate triple structures were 229,336 and 305,312 bytes at the two favorable orders, excluding interpreter and measurement-only census space. [pcc:unverified]

The 96 final targets were also cold-solved by plain and negation-aware Pollard rho with underlying \(\mathbb F_p\) operation counts. Mean plain rho costs were 27,904, 43,614 and 72,670 Fp operations for the three final orders; the tested negation-aware walk was slower on these panels. Independent arithmetic replay verified all 96 logarithms, 72 full six-label witnesses across the three relation arms, exact triple-key multiplicities, and exceptional infinity, 2-torsion, opposite, repeated-abscissa and wrong-sign branches. These controls do not turn the candidate relation stage into a cold DLP solver. [pcc:unverified]

## Limit

The finite panel cannot show an exponent change or rule out other multiplicative bases. The unconditional failure terms above come from the explicit builder and fixed-order scanner, not from extrapolating the 17–20 point factor bases. See [NEGATIVE_RESULTS.md](NEGATIVE_RESULTS.md) and [ARTIFACTS.md](ARTIFACTS.md). [pcc:unverified]
