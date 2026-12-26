# Review of the positive genus calculation

[pcc:unverified] This is a self-audit of [POSITIVE.md](POSITIVE.md),
especially the branch bounds, the order 1440 reduction and the finite
group search. It does not replace independent mathematical review.

## Branch bounds

The point stabilizer calculation uses Riemann–Hurwitz for each order
three subgroup and local ramification jumps. I rederived the listed
positive-genus partitions from `2g+4=6h+2d`. The step excluding
cyclic order nine uses the cited inequality for upper jumps. The
elementary abelian order nine calculation then leaves the genus four
and genus seven rows stated in the proof.

The single tame orbit equation is equivalent to
`(de-qm)L=e(2g-2)`. Its positive integral denominator gives
`e<=qm(2g-1)` and `L<=qm(2g-1)(2g-2)`. The independent
[Python replay](positive-audit.py) enumerates the orbit length first
using this finite bound and computes `e` as an exact fraction. Its
17 rows agree with [the GAP replay](positive.g). The separate equality
case with two tame orbits gives order 60, making 18 rows in total.

## Order 1440 reduction

The genus four order nine subgroup has one fixed point, and the ten
Sylow subgroups yield ten distinct points. The action kernel has no
element of order three because such an element fixes at most three
points by the quotient table. It embeds into the cyclic tame part of
a point stabilizer. Riemann–Hurwitz bounds its order by two.

For the order 1440 row the involution in the complement of order 16
centralizes the order nine subgroup. It acts on the rational quotient
with two fixed values. One is the wild branch value. The other is
unramified and its nine-point fiber is fixed pointwise, since a
commuting involution cannot translate a regular group of order nine.
Together with the wild point this gives ten fixed points. The
involution is hyperelliptic and central, so the kernel has order two.
The ten Sylow subgroups of the quotient of order 720 correspond to
the original ten because a preimage of a subgroup of order nine has
order 18 and a unique subgroup of order nine.

For completeness, the kernel of `Aut(G) -> Aut(G/K)` has exponent two.
An automorphism in that kernel sends each `g` to `g k(g)` with
`k(g)` in the central subgroup `K=C2`. It fixes `K` pointwise.
Applying the automorphism twice therefore fixes every `g`. An
element of order 15 in `Aut(G)` maps to one of order 15 in the
quotient automorphism group. This supplies the necessary condition
used when replacing order 1440 by order 720.

## Finite group search

GAP enumerates all SmallGroups at the nine orders in its row set
after omitting 1440. For each it checks the Sylow count and the
necessary order 15 in `Aut(G)`. An independent calculation of the
two hits gives center `C2 x C2` and `C7` respectively, and derived
subgroup `[60,5]`, namely `A5`. Their orders multiply and their
intersection is trivial, so each is the direct product claimed.
The factor argument excludes both hits. These checks support the
group conclusion conditional on the row coverage and the order
1440 reduction.

## Status

The numerical coverage and the two group identifications replayed.
The order 1440 reduction follows with the central-kernel argument
made explicit. The proposed genus-eight lower bound still awaits
independent review of the geometric reductions. The genus-eight
construction gives the upper bound.
