# Small-coordinate descent: exact arity-three obstruction

The fixed genus-two control did not merely track the mixing reference.  It
found no degree-one sum at all.  With pairwise distinct abscissae, every
unordered triple of available rational affine points was added exactly.  The
largest panels covered almost every other Jacobian class, but zero triple sums
landed back on the embedded curve.

| `p` | `#J(F_p)` | affine points | maximum triple load | maximum distinct sums | degree-one hits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 233 | 18 | 2.884 | 214 | 0 |
| 31 | 1,253 | 38 | 6.187 | 1,214 | 0 |
| 53 | 2,719 | 50 | 6.767 | 2,668 | 0 |
| 61 | 4,166 | 67 | 10.984 | 4,098 | 0 |

This zero is explained exactly.  Embed the genus-two hyperelliptic curve by
`P -> [P-infinity]`, with `infinity` its rational Weierstrass point.  A
relation

`[P1-infinity] + [P2-infinity] + [P3-infinity] = [T-infinity]`

would give `P1+P2+P3 ~ T+2*infinity`.  Riemann--Roch gives
`l(T+2*infinity)=2`, while the constants and the hyperelliptic coordinate
already give the two-dimensional subspace `L(2*infinity)`.  Hence these spaces
are equal.  The point `T` is a fixed base point of the complete linear system,
and the residual degree-two divisor lies in `|2*infinity|`; it is a
hyperelliptic pair `P+iota(P)`.  Thus every three-to-one rewrite is only target
reuse padded by an inverse pair.  Requiring distinct abscissae removes exactly
those tautologies. [pcc:unverified]

Coordinate height therefore cannot turn arity three into a recursive
genus-two descent.  More generally, a degree-one base of size `B=p^alpha` has
at most `B^k` length-`k` words, so positive-density coverage of a
`p^(g+o(1))` Jacobian requires `k*alpha >= g-o(1)`.  Every fixed arity retains
a positive base exponent.  A subexponential base forces `k` to grow.

At the ledger's `L_p(1/2)` scale,
`alpha=sqrt(log log p/log p)` and
`k=ceil(g/alpha)`.  A hypothetical complete circuit inverter costing
`exp(O(k^2))` would still be `p^o(1)`, whereas an `exp(Theta(k^3))` solver
would not.  No such inverter is supplied here.  The surviving question is
therefore sharply scoped: invert a growing-arity, underdetermined modular
addition circuit with all endpoint coordinates bounded, with `p^-o(1)`
success and at most `exp(O(k^2))` total work.  Capacity and a small-root
encoding alone do not meet that requirement. [pcc:unverified]

The finite census is an exact arithmetic control on four fields.  The
linear-system argument proves the arity-three degeneracy for the stated
genus-two hyperelliptic model class.  Neither establishes a lower bound for
growing arity, non-hyperelliptic curves, or a different representation-specific
inverter.  No faster DLP algorithm is claimed.
