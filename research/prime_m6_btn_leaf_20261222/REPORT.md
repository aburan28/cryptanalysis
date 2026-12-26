# Fixed-six Boolean tensor leaf at the cold relation boundary

## Decision

The existing native Boolean tensor route does not presently instantiate the requested fixed-six cold relation oracle at `O(r^(1/3+o(1)))`. Its recursive backend is unreachable for every network representable by the implementation's `usize` graph size: `lambda <= usize::BITS = 64`, while its admission requires `u=floor(lambda/131072) >= 1`. The code therefore selects an exact fallback. This is an implementation boundary, not a refutation of the external contraction theorem. [pcc:unverified]

The minimal exact six-subset functional-leaf control visits `C(N,6)=Theta(N^6)=Theta(r)` candidates at `N=Theta(r^(1/6))` before relation rank, root recovery or target descent. Its cold setup alone exceeds the permissive `r^(1/2)` relation ceiling; the measured Fp work is still larger. This conclusion applies to this exhaustive leaf and does not bound a different symbolic contractor. [pcc:unverified]

## Frozen component panel

The [protocol](PROTOCOL.md) and [harness](harness.py) were pushed before the run. The base is the first N even-y full points of each ordinary prime-order curve. The exact target law is uniform over all r points, so `p_rel=|{sum of six distinct base points}|/r` requires no planted witness, target scalar or sampling estimate. The harness increments full-point sums through canonical six-subsets, charging Fp M/S/A, exponentiation inside inversions, Legendre tests, square roots and rejected base candidates. Inversion exponentiation is included once in M/S. `I` is an informational call count. The table-building support lookup is granted free target probes in the optimistic cold floor. [pcc:unverified]

| p | r | N | six-subset visits | exact support/r | cold Fp M+S+A | visits / sqrt(r) | Fp ops / sqrt(r) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,099 | 4,073 | 11 | 462 | 439/4,073 | 21,576 | 7.2 | 338.1 |
| 65,519 | 65,831 | 17 | 12,376 | 11,480/65,831 | 706,275 | 48.2 | 2,752.7 |
| 131,071 | 131,009 | 19 | 27,132 | 24,255/131,009 | 1,590,128 | 75.0 | 4,393.2 |
| 524,287 | 524,497 | 24 | 134,596 | 117,433/524,497 | 7,971,059 | 185.8 | 11,006.4 |

The exact natural `p_rel` values are 0.107783, 0.174386, 0.185140 and 0.223896. Even if every successful target produced an independent useful row, the table cost is paid cold once and the expected *free* target probes for N useful rows are 102.1, 97.5, 102.6 and 107.2. Measured base construction used 485, 1,564, 1,583 and 2,456 Fp M+S+A; enumeration used 21,091, 704,711, 1,588,545 and 7,968,603. The process peak RSS grew from 21.6 MB to 62.3 MB on this panel; it is not a projected memory bound. Raw counts, branch counts, wall times and hashes are in [results.json](results.json). [pcc:unverified]

For the user-specified independent-trial diagnostic, taking one complete enumeration as `cost_per_trial` gives `(cost_per_trial/p_rel)*N_relations` of 2,201,981, 68,851,169, 163,186,993 and 854,437,141 counted Fp M+S+A for `N_relations=N` on the four rungs. These values exceed `sqrt(r)` by 34,503x, 268,347x, 450,853x and 1,179,801x. Its exact architecture term is `Theta(N^7/p_rel)=Omega(r^(7/6))` because `p_rel<=1`. Reusing one support table is stronger: the optimistic cold term is `C(N,6)+N/p_rel=Theta(r)+N/p_rel` candidate visits and free probes, with measured one-time Fp setup as in the table. The independent-trial expression is a diagnostic, not an additional cost added to the reusable-table total. [pcc:unverified]

An [independent direct-combination audit](audit.py) recomputed every curve order and all six-subset supports with a separate affine law. It matched all four support sizes and SHA-256 set digests in [audit.json](audit.json). It checked nonsingularity, even-y bases and inverse branches. The measured DFS encountered one inverse and one doubling branch; it did not turn a zero-hit or resource cap into mathematical failure. The ordinary traces are 27, -311, 63 and -209. [pcc:unverified]

## Cost boundary and limits

The `Theta(N^6)` term is exact for enumerating all canonical six-subsets, even with incremental partial-sum reuse. Table memory is at least the number of distinct outputs stored; on this panel it is 439 to 117,433 full-point keys. The code's functional leaf is more general and can prune Boolean assignments, so these measurements are an *optimistic explicit control*, not measured operation counts for every tensor graph. The recursive algorithm in the cited manuscript was not independently proved or executed here. [pcc:unverified]

No full-rank verified relation system, cold held-out logarithm, sparse linear algebra, target descent or same-target Fp-counted automorphism-aware Pollard rho was run. Accordingly these are toy component and implementation-boundary findings, not an ECDLP speedup, equivalence result or security claim. The next positive gate remains an independently audited contractor with a finite, fully charged sub-`r^(1/2)` cold relation cost plus held-out end-to-end solves and matched controls. [pcc:unverified]

Prior work: [the native tensor implementation](../../docs/hashed-ecdl.md) and [flat six-point chain screen](https://github.com/isogeny-labs/cryptanalysis/pull/3239). No novelty claim is made for exhaustive enumeration. FactorDB returned status `P`, with fid equal to the integer, for p and r in every row at `2026-12-22T11:14:01Z` and again at `2026-12-22T11:18:46Z`. [pcc:unverified]
