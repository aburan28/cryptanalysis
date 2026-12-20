# Audit of the characteristic-five and characteristic-seven exclusions

[pcc:unverified] This is a self-audit of [SMALL-WILD.md](SMALL-WILD.md)
and [SEVEN-WILD.md](SEVEN-WILD.md). It checks the coverage and the
decisive local and group reductions. Independent mathematical review
remains pending.

## Characteristic five

For a ramified subgroup of order five, Riemann–Hurwitz gives the six
jump rows in SMALL-WILD.md. If it sits inside a group of order 25,
the latter is abelian. Its quotient acts on the line or elliptic
quotient. The elliptic case cannot fix a branch point. On the line
two poles cannot be preserved by an order-five translation. In the
one-pole cases the reduced polynomial has degree three or four, and
its translate differs by a polynomial of degree two or three. A
nonconstant expression `H^5-H` cannot have either degree. This
supports the claim that the subgroup is Sylow.

With one wild orbit and at most one tame orbit, its budget is
`(2g−2)e=fn((4j−1)e−5m)`. The positive denominator bounds
`e≤65m`. Exact rational arithmetic over the five uniform-jump
families reproduces all 16 displayed rows. Their group orders are
60, 120, 180, 240, 360, 480, 720 and 840. The three exceptional
Sylow counts are 1, 21 and 36. The other rows have count 6.

For count 6, conjugation embeds the quotient by the action kernel
into `S6`. An automorphism fixing all six Sylow subgroups acts
trivially on each subgroup of order five, since it commutes with
their faithful permutations of the six letters. The kernel of this
automorphism action has no element of order 15 by the cyclic tame
complement calculation in SMALL-WILD.md. As `S6` has no element of
order 15, neither does `Aut(G)`. This checks the exclusion used for
those rows. The count 1, 21 and 36 arguments use respectively a
cyclic complement, the ten branch points of a hyperelliptic map,
and the fixed points of an involution on an elliptic quotient.

## Characteristic seven

The order-seven quotient equation gives three rows. An order-49
group would force an order-seven automorphism on the quotient
fixing the branch values. The line has one fixed value, and the
elliptic curve has no such origin-preserving automorphism. In the
remaining one-pole line case the translated cubic differs in
degree two, which cannot be `H^7-H`. Thus the order-seven subgroup
is Sylow.

The full quotient budget and Sylow congruences leave exactly the
four rows `(g,f,m,e,N)` equal to `(6,2,2,3,420)`,
`(6,2,6,9,1260)`, `(7,1,3,5,315)` and `(7,1,6,10,630)`.
The genus-six curves have a degree-two map to the `y` line, so
quotienting by the central hyperelliptic involution gives order
210 or 630. The genus-seven groups have order 315 or 630. In all
four cases the number of Sylow-seven subgroups remains 15.

For an even reduced order, the regular sign character has an odd
kernel of index two. Every subgroup of order seven lies in it.
Burnside's normal complement theorem for a subgroup of order five
in that odd group yields a normal subgroup of order 21 or 63.
Each has a unique Sylow-seven subgroup, and the index-five quotient
forces all seven-subgroups into it. Thus the odd group has one
Sylow-seven subgroup. The original group can have at most two,
contradicting 15. The odd order 315 case uses the same argument
directly. This checks the group reduction without relying on a
SmallGroups entry at order 1260.

## Replay and scope

The integer enumeration above was repeated with exact fractions,
independently of the JavaScript loop in SMALL-WILD.md and the Lean
arithmetic lemmas for characteristic seven. The existing GAP
transcripts cover the reduced groups. This audit found no missing
numerical row or contradiction in the selected reductions. It
does not certify the entire theorem. The geometric classifications,
the local ramification facts and the genus-eight example still need
review by a mathematician independent of this work.
