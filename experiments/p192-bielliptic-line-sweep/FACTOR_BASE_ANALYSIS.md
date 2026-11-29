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
