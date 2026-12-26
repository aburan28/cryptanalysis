# Modular small-root pinning: the free-variable threshold

## Decision

The explicit Coppersmith-style route that first pins four signed factor-base
points cannot instantiate the cold near-linear six-summand oracle. After
those pins, the two unknown abscissae satisfy a bivariate `S_3` equation
for the residual point. Even a free exact small-root solver must be called
for `Theta(N^4)` four-pin choices per natural source. Alternatively,
materializing all four-sums takes `Theta(N^4)` cold setup and space, then
pair queries are cheap. At `N=Theta(r^(1/6))`, either explicit architecture
has an `Omega(r^(2/3))` cold floor for `Theta(N)` required relation rows,
conditional on constant yield and at most one independent row per source.
This is a scoped architectural negative, not a lower bound on a batched or
un-pinned multivariate lattice. [pcc:unverified]

The threshold is sharper than merely beating a 3+3 lookup. If `k` signed
base points are independently pinned for every relation source, the pin
count alone is `Theta(N^k)` per source and, conditionally, `Theta(N^(k+1))`
for `Theta(N)` rows. For `k=2`, this is `Theta(N^3)=Theta(r^(1/2))`,
already at the strict sub-square-root screen. To reach the requested
`O(r^(1/3+o(1)))=O(N^(2+o(1)))` cold budget by this route, at most one
point may be pinned before a near-linear or sublinear root routine handles
the remaining five. The present work does **not** provide that routine.
[pcc:unverified]

## Frozen coordinate-only toy screen

The [protocol](PROTOCOL.md) and [harness](harness.py) were pushed at
`11d29a4bc9` before outcomes. The [candidate output](candidate.json.gz)
was [frozen](candidate-freeze.json) at
`2026-12-22T13:15:17.744787Z`, uncompressed SHA-256
`50653d670bc309b775cd0a6ee5535ac35a5ef5b120f4527545b420ba2e0234d2`.
Four reused ordinary full-prime-order toy curves had **fresh** low-x bases,
coordinate-selected out-of-base Q points, and 16 public-shift sources per
rung. No Q logarithm entered the candidate. These are component diagnostics
on reused curve families, not a natural-target performance panel or a
security extrapolation. [pcc:unverified]

| r | N | max base x | hits/16, all arms | cold pin4 Fp | cold 4+2 Fp | cold 3+3 Fp | 4+2 / 3+3 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 11 | 19 | 2 | 139,088 | 48,352 | 67,674 | 0.714 |
| 65,831 | 17 | 35 | 3 | 1,651,348 | 366,150 | 446,634 | 0.820 |
| 131,009 | 19 | 35 | 2 | 2,825,968 | 601,718 | 672,279 | 0.895 |
| 524,497 | 24 | 50 | 1 | 8,723,204 | 1,656,269 | 1,581,839 | 1.047 |

The 8/64 relation flags were identical in all three arms. Pair, triple and
quad setup entries were respectively `(55,165,330)`, `(136,680,2380)`,
`(171,969,3876)` and `(276,2024,10626)`. Quad setup alone cost 22,680;
271,320; 476,748; and 1,434,510 counted Fp M+S+A. Per 16 sources, the
pin-four scan made 4,722; 35,755; 56,701; and 161,207 residual probes;
the 4+2 orientation made 776; 1,934; 2,451; and 4,164; direct 3+3 made
2,342; 9,968; 14,033; and 30,616. All hits were checked as six distinct
full points. The 4+2 table shows a toy component constant gain in three
rungs, then loses it in the fourth. Its `Theta(N^4)` setup remains above
the requested exponent. [pcc:unverified]

The protocol's optimistic `setup+(mean_source+mean_query)/p_rel*(N+1)`
projection, with observed `p_rel` of `2/16`, `3/16`, `2/16`, `1/16`, gives
4+2/direct 3+3 costs in counted Fp operations of about
`0.168M/0.366M`, `0.806M/2.413M`, `1.648M/5.993M` and
`6.619M/35.113M`. This projection assumes independent future rows at the
toy hit rate and is **not** a rank estimate, exponent fit, confidence
interval or DLP solve. The full ledger includes base rejection, Legendre
and square-root exponentiation, inversions once within M/S, addition
exceptions, setup, source generation and witness checks. Hash probes and
label collisions are raw counters; peak process RSS was 22.0-27.8 MB.
[pcc:unverified]

## Independent algebra and correctness checks

The [independent affine-law audit](audit.py) reconstructed every base,
coordinate-selected Q and public source from the frozen hashes. It
enumerated the complete six-distinct-label support on each curve, checked
all 64 hit flags and every emitted witness, and rejected a wrong-sign
witness. Support sizes were `452`, `11,510`, `24,483`, `117,202` for the
four groups. Its [receipt](audit.json) passed, including explicit
2-torsion, same-abscissa inverse, doubling, infinity and all-equal-triple
controls on a separate p=101 curve. The [deterministic repeat](candidate-repeat.json.gz)
matched all discrete outputs and counters; its [timed receipt](repeat-command.json)
is a repeatability check, not an independent replicate. [pcc:unverified]

Fresh 16-way plain rho, with jump setup, failed paths and final verification
charged, recovered the four same-Q logarithms as `3950`, `57175`,
`129059`, `392829` at 13,641; 62,888; 75,449; and 167,379 counted Fp
M+S+A. The candidate arms did not recover logarithms, so these are
same-target correctness controls only. The rho arm is not the strongest
negation-aware baseline, and no end-to-end speed comparison follows.
[pcc:unverified]

As a secondary algebraic check, [Sage source](symbolic.sage) constructed
the bivariate resultants for specialized `S_4` and `S_5` at p=101,
`a=2`, `b=3`, checked a true four-point sum and a wrong tuple, and found
degree eight in each of four free abscissae with 6,495 nonzero monomials
for that specialization. The [receipt](symbolic.json) is one toy
specialization, not a lattice solver, a Gröbner certificate or growing-size
evidence. A one-pin route would face `S_6` with five free abscissae and
degree 16 in each; no valid small-root cost or completeness bound is known
from this screen. [pcc:unverified]

The polynomial route follows [Semaev's summation-polynomial
construction](https://eprint.iacr.org/2004/031.pdf); general multivariate
small-root lattices require a separate root-finding and elimination proof,
as emphasized in the [2024 Coppersmith-method study](https://eprint.iacr.org/2024/1577.pdf).
[pcc:unverified]

The [negative ledger](NEGATIVE_RESULTS.md) records the exact pinning floor.
There is no certified common rank, sparse linear algebra, factor-base log
recovery, target descent, family-disjoint holdout or complete cold ECDLP
solve. FactorDB p/r fids equal each panel integer, all status `P` at
`2026-12-22T13:12:17Z`; p=101 was `P`, fid 101, at 13:10:21Z.
Recheck before final reporting. [pcc:unverified]
