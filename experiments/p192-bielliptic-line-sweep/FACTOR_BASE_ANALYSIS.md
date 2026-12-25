# Factor-base embedding for the P-192 bielliptic quartic

Let `E/F_p: y^2=f(x)=x^3-3x+b` be NIST P-192 and
`C/F_p: v^4=f(x)`, with degree-two map
`pi(x,v)=(x,v^2)`. The quartic is smooth of genus three.
Its Jacobian admits the standard pullback and norm maps
`pi*: E -> J(C)` and `pi_*: J(C) -> E`, with
`pi_* pi* = [2]`. Because the P-192 subgroup order is odd,
`pi*` is injective on that subgroup. This gives a genuine
embedding of the elliptic discrete-log instance in `J(C)`;
it is not by itself a faster algorithm. [pcc:unverified]

## Rational-point factor base

Here `p = 3 mod 4`. For each nonzero elliptic point
`P=(x,y)`, exactly one of `y` and `-y` is a square in
`F_p`, since `-1` is a nonsquare. The liftable sign has
two quartic points `(x,v)` and `(x,-v)`, both projecting
to the same `P`. P-192 has odd prime order, so it has no
nonidentity `y=0` point. Thus rational quartic points modulo
the deck involution give exactly one representative of every
nonidentity `{P,-P}` pair, plus infinity. This is a
constant-factor identification, not a small factor base.
[pcc:unverified]

A quartic factor-base class `[R-R_infinity]` pushes to
`[pi(R)-O]` on `E`. Deck-conjugate quartic points have the
same elliptic image, although their classes in `J(C)` need
not coincide. A complete quartic line section gives a valid
principal relation before projection; its elliptic norm is
the direct parabola `y=(mx+t)^2`.

## Cost boundary and the measured panel

[Diem's plane-quartic algorithm](https://www.math.uni-leipzig.de/MI/diem/preprints/small-degree-exact.pdf)
solves the *full quartic Jacobian* DLP in expected
`O-tilde(p)` field-size time and constructs a factor base
on the order of `sqrt(p)` for degree four. At P-192,
`sqrt(p)` is about `2^96` elements. This does not improve
on generic elliptic rho's `O-tilde(sqrt(p))` time for an
order-`p` elliptic subgroup. This comparison concerns the
published algorithms, not a lower bound on all possible
cover methods. [pcc:unverified]

In our fixed 10,000-pair panel, the chosen projected seed
base contains 4,946 points. Every one of the 3,664 unique
split-line rows has two private off-base residual points.
The residual-only matrix has rank 3,664 and left nullity
zero, so exact large-prime elimination produces no closed
row. The high raw split rate therefore supplies no
factor-base logs or target descent on this panel.
[pcc:unverified]

The next candidate would need a *specific* line or divisor
family whose residual images occupy a much smaller set or
repeat often enough to create a nonzero residual left kernel.
For any proposed family, measure the residual matrix rank,
verified recombined closed-row rank, and total collection
cost before attempting target descent. Merely enlarging the
base by each new residual point does not meet that gate.

The [cover-attack literature](https://arxiv.org/abs/2012.07173)
gets its advantage from elliptic curves over proper extension
fields and transfer to a genus-three Jacobian over a *smaller*
ground field. P-192 is already over a prime field, so this
particular descent in field size is unavailable.

## Geometric closure control over F103

The paired `toy_quartic_factor_base_graph.py` enumerates lines on
`v^4=x^3-3x+15` over F103 and verifies their projected sums on the
prime-order (113) elliptic quotient. With the first 12 liftable x values
as the fixed base, 56 unique projected rows include one directly closed
row and seven one-residual rows. Exact residual elimination has rank 42
and nullity 14; the 14 recombined closed rows have rank 11, satisfying
the 12-column base rank gate. With a base of 20 projected points, the
residual nullity is 87 and closed rank is 19. The full relation matrix
has rank 55 on all 56 signed elliptic representatives, and the log of
`(102,29)` is 20 relative to anchor `(0,18)`. Every recovered log is
checked by scalar multiplication. An independent incidence-graph rank
formula agrees with exact modular elimination for all eight fixed base
sizes. [pcc:unverified]

This positive control shows the recombination and solve gates can open
when the residual pool is small and rows overlap. It does not change the
P-192 panel's zero residual nullity. Its deterministic JSONL and source
are generated and stored by the dedicated GitHub Actions artifact
workflow described in [PROTOCOL.md](PROTOCOL.md).

## Coordinate-selected base and chord-closure cost (P-192)

The horizontal and antipodal constructions above reduce after projection
to ordinary elliptic equations `A+B=T`. If a fixed projected base
`F` is to supply a closed row, all three points must belong to `F`
(up to explicitly charged, previously resolved large-prime columns).
There are two different limits on trying to make this automatic.
[pcc:unverified]

**Exact closure constraint.** Let `F` contain a nonidentity point and
suppose `F ∪ {O}` is closed under every elliptic sum of its members.
Because it is a finite additive subsemigroup, it is a subgroup. P-192
has prime group order `r`, so that subgroup is all of `E(F_p)`.
The same conclusion holds for a factor base of sign classes if its
signed union is closed under every sum. Thus a small base cannot be
universally closed under the chord operation. This statement does not
exclude selective closure or a special coordinate-dependent family.
[pcc:unverified]

**Uniform-sum null estimate.** For a coordinate-selected base of size
`B` with pair sums behaving uniformly over the `r` group elements,
`M` distinct pair trials produce `M·B/r` expected direct chord hits
in the base. This is a model assumption, not a theorem about the
specific small-`x` base. At the measured `B=4,946`, trying *every*
`C(B,2)=12,228,985` distinct unordered pair would give
`C(B,2)·B/r = 9.635746298171801×10^-48` expected hits.
A hypothetical 10,000 independent chord-sum tests give
`7.879432592461109×10^-51`; those are not the original quartic
secant trials. To obtain order `B` direct rows under this model needs
`B` of order `sqrt(r)≈7.922816251426434×10^28≈2^96`, with order
`r≈6.277101735386681×10^57` pair tests before matrix work or target
descent. Row count alone would still not certify rank. [pcc:unverified]

The exact P-192 pilots are consistent with this bottleneck: 3,647
antipodal rows forced their first two endpoints to recur, yet all
7,294 new intersections were private and fixed-base closed rank stayed
zero. This is a measured result for the frozen schedule, not a
validation of the uniform-sum model. A factor base built from known
scalar multiples can have deliberate additive relations, but their
logs are already supplied by construction; an arbitrary target still
needs a coordinate-input descent. The next candidate must specify a
coordinate-dependent concentration of *new* intersections and measure
its residual nullity, closed rank, and complete cost. [pcc:unverified]

[Diem's plane-curve construction](https://www.numdam.org/article/JTNB_2012__24_3_639_0.pdf)
uses a staged large-prime tree and an expanding factor base, with
`O~(p)` expected time for a genus-three quartic Jacobian. The
[generic-group lower bound of Shoup](https://www.shoup.net/papers/dlbounds1.pdf)
concerns algorithms that ignore coordinate encodings; it is context
for group-only chord sampling, not a proof against cover methods that
use field coordinates. [pcc:unverified]
