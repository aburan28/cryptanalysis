# Arity four gives relations, not a stable height descent

For a genus-two target `T=(a,b)`, the normalized sections

`(y+b)/(x-a) + c*x + d`,  `(c,d) in F_p^2`,

give a complete explicit family of nondegenerate divisors in
`|T+3*infinity|`.  Every accepted split quartic in the control has four
distinct rational roots, and the four reconstructed point classes sum back to
the target in the source Jacobian.  Unlike arity three, genuine rewrites are
abundant.

| `p` | affine targets | sections tested | split relations | targets with a strict contraction | first full seed `H` | `H/sqrt(p)` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 18 | 2,178 | 178 | 6 | 2 | 0.603 |
| 31 | 38 | 36,518 | 1,968 | 22 | 2 | 0.359 |
| 53 | 50 | 140,450 | 3,726 | 32 | 7 | 0.962 |
| 61 | 67 | 249,307 | 11,442 | 49 | 3 | 0.384 |

Here `H` is the least least-residue abscissa height whose seed points generate
every rational point under the least fixed point of all accepted four-child
relations.  The frozen falsifier required both independent larger fixtures to
have `H < 0.5*sqrt(p)`.  It fails because `p=53` needs `H=7`.

The small thresholds at `p=31` and `p=61` are real but not a stable monotone
law.  At each of those thresholds only two direct relations leave the seed;
once those bridge relations appear, the dense global relation hypergraph
causes a complete cascade.  In contrast, the `p=53` base has no outgoing
relation through height six, at capacity load 0.088, and first bridges at
height seven, with load 0.412.  The onset therefore behaves like a finite
first-hit event and varies across fields.  Only 32 of 50 and 49 of 67 targets
on the larger fixtures admit even one relation whose four children all have
strictly lower height. [pcc:unverified]

This family does give a useful exact primitive: a random `(c,d)` has a
constant-scale chance to produce a split quartic, so an arbitrary degree-one
target has a random four-child rewrite in expected field-polynomial work.  It
does not give individual-logarithm descent.  Without a decreasing invariant,
on-demand recursion is the flat constant-branching search already bounded by
the birthday and coverage ledger.  Alternatively, materializing the global
closure touches `Theta(p)` degree-one unknowns and loses the requested
`p^o(1)` setup and linear-algebra bound.

Thus coordinate height is closed as a uniform arity-four descent invariant on
this control.  What survives is not another fixed-arity interval: it is a
growing-arity inverter or a different algebraic invariant that decreases
without first constructing the `Theta(p)` point-relation hypergraph.  The
finite census is not an asymptotic lower bound, and no faster DLP algorithm is
claimed.
