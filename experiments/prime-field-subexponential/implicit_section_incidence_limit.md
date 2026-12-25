# Pair-line hashing compresses section queries, not seed-log coverage

For a genus-two target `T=(a,b)`, put

`z_T(P)=(y+b)/(x-a)` for `P=(x,y)` and `x != a`.

At the conjugate point `(a,-b)` with `b != 0`, the regular limit is
`-f'(a)/(2*b)`.  The normalized arity-four section equation becomes

`z_T(P)=-c*x-d`.

Thus its four children are exactly four distinct-abscissa points whose
transformed `(x,z_T(P))` coordinates lie on one affine line.  Hashing the line
defined by every seed-point pair recovers all seed-contained sections in
`O(B^2)` field operations and state for a seed of `B` explicit points.  It
does not enumerate the `p^2` choices of `(c,d)`.

## Exact control

The retained control compares pair-line hashing with exhaustive normalized
sections for every affine target and every height threshold.

| `p` | affine points | accepted relations | using tangent limit | full-seed pair probes | unique line keys |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 18 | 178 | 48 | 2,304 | 1,058 |
| 31 | 38 | 1,968 | 228 | 24,624 | 13,304 |
| 53 | 50 | 3,726 | 346 | 57,600 | 36,770 |
| 61 | 67 | 11,442 | 732 | 141,570 | 79,764 |

All full-universe relation sets agree.  All 76 retained height-seed panels
also agree, and no four-point line bucket is rejected.  The comparison covers
1,354 relations using the conjugate tangent limit and the single Weierstrass
target at `p=61`; neither exceptional case is silently discarded.
[pcc:unverified]

The first nonempty seed panels are:

| `p` | height `H` | seed points `B` | seed-contained relations |
| ---: | ---: | ---: | ---: |
| 11 | 2 | 10 | 6 |
| 31 | 2 | 10 | 2 |
| 53 | 7 | 16 | 26 |
| 61 | 3 | 10 | 2 |

These are the same first bridges that drove the finite closure cascades.  The
operator finds them without scanning sections, but it does not create more
bridges.

## Charged end-to-end boundary

There are at most `O(B^4)` distinct-abscissa four-words, while a
genus-two Jacobian has `Theta(p^2)` classes. Under the frozen mixing
reference, a fixed target therefore has mean relation count

`lambda = Theta(B^4/p^2)`.

Writing `B=p^alpha`, constant or `p^-o(1)` coverage requires
`alpha >= 1/2-o(1)`.  At that point both pair-line hashing and standard sparse
seed-log linear algebra have exponent at least one.  For `B=p^o(1)`, the
query itself is subexponential but the mixing mean is `p^(-2+o(1))`, far below
the individual-target requirement. [pcc:unverified]

This capacity calculation is not an unconditional lower bound: a correlated
target distribution or a different implicit set can evade the mixing model.
There is, however, an exact bound for a uniform group target. Let `S` be a
fixed set of `B` rational point classes, chosen independently of a uniform
`U` in a subgroup `H` of order `r`. Each ordered four-word of `S` has one
sum, so for any fixed known offset `A`,

`Pr[U in A+S+S+S+S] <= min(1,B^4/r)`.

Requiring four distinct abscissae only reduces the count. More precisely, if
`m_x` is the number of seed points over abscissa `x`, the bound is
`min(1,e_4((m_x)_x)/r)`, where `e_4` is the fourth elementary symmetric
polynomial. It holds with arbitrary correlations among section relations and
even if all seed logarithms are supplied for free. For `r=p^(2+o(1))`, a
`p^-o(1)` success probability requires `B>=p^(1/2-o(1))` for this one-step
explicit-seed method. Repeated independently rerandomized tries multiply
their success bound by the number of trials. [pcc:unverified]

The finite cascade controls choose targets from the degree-one curve image,
which has only `Theta(p)` points. The uniform-subgroup bound does not apply to
that conditional distribution; those observed bridges remain exactly as
reported. Nor does the bound cover a seed constructed after seeing `U`, an
implicit set with more than `B` represented points, or a recursive descent
with new atoms. These are separate constructive obligations. [pcc:unverified]

The exact advance is narrower and constructive.  The missing operator from
the bootstrap ledger now exists for an explicit small seed, including its
exceptional fibers.  What remains is harder: represent a sufficiently large
logged set and its log functional in `p^o(1)` space, and evaluate/extract a
target relation without expanding either its points or its linear system.

No such compressed log functional is provided here, so no subexponential or
faster DLP algorithm is claimed. [pcc:unverified]
