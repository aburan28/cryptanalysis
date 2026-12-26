# Moment/Padé locator for triple-sum support

**Classification:** exact rational-function and Hankel-rank identities, toy-only component checks, and a scoped negative for a materialized Padé denominator with an explicit right-triple scan. This is neither an end-to-end ECDLP gain nor a security claim. The [frozen protocol](PROTOCOL.md), [panel](PANEL.json), [Rust harness](../../suite/examples/prime_m6_pade_locator.rs), [raw counts](results.jsonl), [independent Sage audit](sage_audit.jsonl), [resource trace](resource.txt), [graph](degree_cost.svg), [source-linked PDF](REPORT.pdf), [negative ledger](NEGATIVE_RESULTS.md), [run report](reports/run-20261222T0548Z/RUN.md), and [benchmark record](../../benchmarks/records/20261222T0548Z-prime-m6-pade-locator-gate.json) pin the result. [pcc:unverified]

## Exact mechanism

Let `T` be the multiset of full-point sums of the `M=C(N,3)` unordered three-distinct-label base words. Exclude infinity from the x-list but handle it separately. Write `w_x` for the multiplicity of each finite abscissa and `D` for the number of distinct x-values. The candidate encodes `T` by

`R(z)=sum_x w_x/(z-x)=sum_{k>=0} s_k z^(-k-1)`, `s_k=sum_x w_x x^k`.

All measured `w_x` are nonzero in Fp. Therefore every x-value remains a pole and the reduced denominator `F(z)=prod_x(z-x)` has **degree D**. The D-by-D Hankel matrix `H_ij=s_(i+j)` factors as `V diag(w_x) V^T`; the Vandermonde matrix V is invertible because the abscissae are distinct. Hence the moment sequence has minimal linear recurrence order **D**, and an exact materialized Padé denominator needs D+1 coefficients. This identity concerns the specified representation; it does not lower-bound every implicit circuit or membership algorithm. [pcc:unverified]

To seek a six-summand relation for coordinate-only source Q, the specified locator evaluates F at `x(Q-S)` for each right triple S. A zero is only an x-only candidate: full-point sign, six-label disjointness, and a fresh group sum must be checked. A dictionary from full points to left label triples makes recovery explicit but retains O(M) tuple state; recomputing labels instead adds work. Infinity residuals are checked as full points. [pcc:unverified]

## Frozen natural-support and operation panel

FactorDB returned status `P` on 2026-12-22 UTC for p fids [4099](https://factordb.com/index.php?id=4099), [65519](https://factordb.com/index.php?id=65519), [131071](https://factordb.com/index.php?id=131071), [524287](https://factordb.com/index.php?id=524287) and r fids [4073](https://factordb.com/index.php?id=4073), [65831](https://factordb.com/index.php?id=65831), [131009](https://factordb.com/index.php?id=131009), [524497](https://factordb.com/index.php?id=524497). Sage independently checked each curve order and the candidate's triple, pole, sign, overlap and full-point-hit counts. The reused bases are coordinate-defined, not seeded by known logarithms. `p_rel` is the exact full-group uniform-source support of six-distinct words divided by r. No scalar of the coordinate-selected query Q enters the locator. These toys do not support an exponent fit. [pcc:unverified]

| r | N | M triples | D finite poles | D/M | max weight | p_rel | optimistic N-row scans N M/p_rel | measured Horner M per Q |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 20 | 1,140 | 888 | 0.779 | 4 | 4,073/4,073 | 22,800 | 1,012,320 |
| 65,831 | 24 | 2,024 | 1,975 | 0.976 | 3 | 58,121/65,831 | 55,020 | 3,997,400 |
| 131,009 | 28 | 3,276 | 3,213 | 0.981 | 2 | 123,902/131,009 | 96,990 | 10,522,575 |
| 524,497 | 30 | 4,060 | 4,030 | 0.993 | 2 | 353,682/524,497 | 180,625 | 16,361,800 |

The first rung had two infinity triples; the others had none. The four coordinate-selected out-of-base sources yielded respectively 486, 132, 83 and 79 x-only hits. Wrong-sign hits were 186, 82, 57 and 27; overlapping-label hits were 112, 30, 6 and 12; independently checked full-point hits were 220, 20, 20 and 40. These are relation words, **not** independent logarithm rows or recovered target logs. Sage reproduced all 14 compared count/coordinate fields on every rung. The Rust unit control covers inverse, infinity, doubling, rational 2-torsion and label overlap. [pcc:unverified]

The harness built F directly from its D distinct roots. That naïve construction used 394,716; 1,951,300; 5,163,291; and 8,122,465 Fp multiplications across the four rungs. One candidate source scan used respectively 1,012,320; 3,997,400; 10,522,575; and 16,361,800 Fp multiplications **and the same number of additions** for Horner evaluation, plus separately recorded group additions, inversions, roots, rejected x candidates, matching and verification. This is measured per-test arithmetic, not the best possible multipoint evaluator. Inversion exponentiation is already included in M/S. Peak process RSS was 29,409,688 bytes. The raw record separates support-census work from candidate work so it is not double-charged. [pcc:unverified]

## Cost decision

On this panel, the Padé denominator stores 888–4,030 coefficients plus O(M) label tuples. The **specified materialized representation** has an exact D-coefficient memory floor. The **specified explicit right-triple scan** processes M points per query even if a faster product-tree multipoint evaluator replaces Horner. With at least N favorable successful rows, its query count is `N M/p_rel`; at fixed six-summand `N=Theta(r^(1/6))` and `M=Theta(N³)`, this is `Theta(r^(2/3)/p_rel)`. For random independent factor-base points in a prime group, two different triples have equal or opposite sums with probability at most `2/r`; expected x-collisions are `O(M²/r)=O(1)` at this scale, so `D=M-O_p(1)`. That distributional calculation does **not** establish the same bound for every coordinate-defined base. The measured D/M values are toy observations. [pcc:unverified]

Even granting `p_rel=1` and a quasi-linear multipoint evaluator, the explicit scan exceeds the `r^(1/3+o(1))` cold target. When `D=Theta(M)`, a materialized denominator also occupies `Theta(r^(1/2))` field elements, above the cube-root memory budget. Root/sign recovery, label storage or recomputation, failed attempts, certified rank, sparse linear algebra, target descent and verification add nonnegative cost. This closes the **materialized moment/Padé plus explicit-triple architecture**. An implicit circuit that tests the intersection without listing triples remains open. No arbitrary-target logarithm was recovered, so matched Fp-counted rho, direct quotient-Horner and best IC attack comparisons are not claimed. [pcc:unverified]

## Sources checked

The directly related [Cauchy membership-filter ledger](https://github.com/isogeny-labs/cryptanalysis/blob/codex/prime-m6-cauchy-displacement-20261221/experiments/prime-m6-cauchy-displacement-20261221/NEGATIVE_RESULTS.md), [quadratic-displacement PR #3262](https://github.com/isogeny-labs/cryptanalysis/pull/3262), and [full-rank translated-kernel PR #3260](https://github.com/isogeny-labs/cryptanalysis/pull/3260) were inspected. This Padé pole-reconstruction route is distinct from their direct Cauchy filter and explicit triple table. The shared research-kb CLI was unavailable because its executable was absent from this host layout. The canonical `experiments/ic-candidate-catalog/curves.yaml` and `experiments/volcano-ic/figures/` graph set was checked at upstream/main; no curve identity or isogeny edge changed. [pcc:unverified]
