# Dual-line collinearity: exact relations, dominated explicit cost

## Decision and algebraic boundary

The target-conditioned dual-line slope/GCD architecture is exact on the
frozen six-distinct full-point screen, but its literal per-pair scan is
dominated by guarded 3+3 matching. Three pair sums `A,B,C` satisfy
`A+B+C=T` precisely when `A,B,C-T` lie on a line on the elliptic cubic,
with tangent, vertical and projective cases treated separately. For each
`C`, the proposed routine intersects the line-slope sets from `C-T` to all
pair sums `A` and `B`, then verifies distinct labels and the full group
equation. A per-`C` polynomial-GCD representation has the same two
degree-`K` factor lists. This is a scoped negative for that explicit
architecture, not a lower bound on an unbuilt implicit batched-incidence
algorithm. [pcc:unverified]

With `N=Theta(r^(1/6))` base points, the pair list has
`K=Theta(N^2)` entries. Building pairs costs `Theta(N^2)`, while a
target-conditioned scan of K choices of `C` against K slopes costs
`Theta(K^2)=Theta(N^4)=Theta(r^(2/3))` elementary slope tests per query.
Guarded 3+3 builds and scans `Theta(N^3)=Theta(r^(1/2))` triples. If a
constant natural per-source relation yield and one independent row per hit
are additionally granted, collecting `Theta(N)` rows would cost
`Theta(N^5)=Theta(r^(5/6))` for this dual-line architecture; the direct
3+3 architecture has `Theta(N^4)=Theta(r^(2/3))` query work. No rank or
yield exponent is inferred from the toy panel. Any true end-to-end solver
would also charge factor-base logs, rank, sparse linear algebra, descent and
verification. [pcc:unverified]

## Frozen coordinate-input screen

The [protocol](PROTOCOL.md) and [minimal harness](harness.py) were pushed
before outcomes. The [candidate output](candidate.json.gz) was
[frozen](candidate-freeze.json) at `2026-12-22T12:51:59.944427Z`, with
uncompressed SHA-256
`6259a1db484c13c21685160c65fc549df4f062ccfa3e82181e930096b1406831`.
Four previously audited ordinary full-prime-order toy curves received
**fresh** SHA-256-selected factor bases and 32 public-multiplier sources
`T=Q+[u]G` per rung. The candidate used only Q coordinates, never its
logarithm. Reused curve families and Q values make this a component screen,
not a natural-target performance or security claim. [pcc:unverified]

| r | N | pair K | triple entries | natural hits/32, both arms | dual Fp/query | direct Fp/query | cold dual/direct ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 11 | 55 | 165 | 2 | 64,901.9 | 3,767.3 | 14.74 |
| 65,831 | 17 | 136 | 680 | 5 | 813,805.6 | 23,897.2 | 30.81 |
| 131,009 | 19 | 171 | 969 | 7 | 1,362,415.4 | 34,811.2 | 35.58 |
| 524,497 | 24 | 276 | 2,024 | 5 | 4,415,719.1 | 83,961.4 | 48.56 |

The 19/128 natural hit flags were identical and full-point verified in
both arms; this is relation mechanism parity, not recovered logarithms or
certified common rank. The dual arm performed 119,842; 809,119; 1,240,146;
and 3,613,927 slope tests across its four 32-source cells. Pair setup used
1,912; 6,600; 9,026; and 14,756 counted Fp M+S+A including base selection;
direct triple setup used 8,237; 53,112; 81,473; and 184,496. Source
generation was charged to both. Literal full cold totals were 2,091,931
versus 141,947; 26,077,055 versus 846,497; 43,637,420 versus 1,226,532;
and 141,357,430 versus 2,910,924 Fp operations. Inversion, Legendre and
square-root exponentiation enter M/S exactly once; hash probes, rejected
labels and field exceptions are separate raw counters. Process peak RSS
ranged from 22.1 to 23.3 MB. [pcc:unverified]

The predeclared optimistic `setup+(mean_source+mean_query)/p_rel*(N+1)`
component projection, using each cell's observed `p_rel=hits/32`, gives
dual/direct Fp costs about 12.54M/0.81M, 93.86M/2.91M,
124.66M/3.35M, and 706.73M/13.82M. It presumes future independent
rows at the toy hit rate and is **not** a confidence interval, an exponent
fit, or an end-to-end DLP estimate. No `p_rel=0` cell was silently dropped.
[pcc:unverified]

## Independent checks and limits

The [independent affine-law audit](audit.py) rebuilt every fresh base and
all 128 source points from the frozen hashes, recomputed exact six-distinct
support via direct group addition, checked all 19 dual and direct witnesses,
verified the four same-Q rho logs, and exercised explicit projective,
inverse-abscissa, 2-torsion/fixed-orbit and all-equal controls on a separate
`p=101` curve. Its [receipt](audit.json) passed. The [deterministic
repeat](candidate-repeat.json.gz) matched each discrete point, hit flag,
witness, exception and Fp count; its [timed command](repeat-command.json)
is a repeatability check, not an independent replicate. No projective
branch occurred naturally in the full-prime-order panel; tangent and
vertical slope branches were counted, and the 1,806,908 rejected label
overlaps on the largest rung were retained. [pcc:unverified]

The byte-identical [prior same-Q cold rho receipt](rho-reference.json)
recovered and verified four logs at 26,394; 116,913; 546,145; and
6,990,283 Fp operations. Because the Q values were already known to the
producer, this is only a matched correctness control. The dual-line arm
produced no candidate ECDLP solve, independent rank certificate, sparse
linear algebra or descent. Full cold memory remains a constraint for any
future algorithm, not inferred from this small process-RSS panel.
FactorDB status `P`, fid equal to each panel p/r integer, was fetched at
2026-12-22T12:48:25Z; the exceptional p=101 was `P`, fid 101, at
12:52:34Z. Recheck before final reporting. [pcc:unverified]

The [negative ledger](NEGATIVE_RESULTS.md) records this route's exact
failure term so it will not be repeated. The required near-linear
non-indexed six-summand oracle for the cold single-target cube-root goal
remains uninstantiated. [pcc:unverified]
