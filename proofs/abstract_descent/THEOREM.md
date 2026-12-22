# Exact isomorphism periods three and five

[pcc:unverified] Proposed theorem and proof guide for draft #3010.
The proof combines written geometric reductions and finite group
computations. Self-audits have passed. External review is pending.

For a pair of smooth projective geometrically connected curves over
an odd finite field, say the pair has exact periods three and five
if it becomes isomorphic over the degree n extension precisely when
three or five divides n. The proposed minimum genus, allowing the
base field to vary, is eight. Hyperelliptic curves are allowed in
the lower bound. The example giving the upper bound is nonhyperelliptic.

## The explicit upper bound

Over F_31 take the smooth projective models of

    C: y^3 = (x^5-1)/(x^5-3),
    D: y^3 = (3x^5-1)/(3x^5-3).

The ten simple zeroes and poles make these geometrically connected
cyclic cubic covers. Their only ramification consists of ten points
of index three. Riemann–Hurwitz gives genus eight. Two distinct
degree-three pencils would give a birational model of bidegree
(3,3), of arithmetic genus four. Thus the pencil is unique. The
same bidegree argument with degrees two and three excludes a
hyperelliptic map.

The branch binary form after geometric scaling is
`X^10-4X^5Z^5+3Z^10`. Its Hessian is
`X^3 Z^3 (23X^10+23X^5Z^5+7Z^10)` modulo 31. The quadratic in
`X^5/Z^5` has nonzero constant and leading coefficients and
discriminant nine. Hence its ten roots are simple and nonzero.
The two coordinate axes are the only multiple Hessian roots.
Covariance forces every base identification to preserve this pair.

All identifications from C to D therefore have one of the forms

    x' = λx,    λ^5=1/3,    y'=μy,    μ^3=1;
    x' = λ/x,   λ^5=1,      y'=μ/y,   μ^3=1/3.

Indeed scaling and inversion must preserve the branch values
{1,3} in the fifth-power coordinate. Their only possibilities are
the identity and t maps to 3/t. The identity
`R(3/t)=1/(3R(t))` supplies the second lift. Each base map already
has three lifts, and two lifts differ by a deck transformation.
Thus there are exactly fifteen maps in each row.

The cube and fifth roots of unity are rational over F_31. On a
fifth root of 1/3, Frobenius multiplies by `3^(-6)`, of order five.
On a cube root it multiplies by `3^(-10)`, of order three. Every
map in the first row has period five, every map in the second has
period three. A map descends to the degree n extension exactly
when its Frobenius orbit length divides n. This gives the stated
upper bound, conditional on the written geometric facts above.

## Lower bound dependency map

| Step | Source | Verification scope |
|---|---|---|
| Genera zero through two and group divisibility | GGHZ, cited in AMBIGUITY §7 | Published results |
| Genus three excluded, including characteristic five | [AMBIGUITY.md](AMBIGUITY.md#general-lower-bound-including-wild-characteristic) | Written ramification argument |
| Order 30 excluded below genus eight | [SEVEN.md](SEVEN.md#1-is-eight-minimal-for-periods-3-and-5) | Written group and local arguments, arithmetic Lean checks |
| Tame actions | [TAME.md](TAME.md) | Written reductions and GAP enumeration |
| Wild characteristics restricted | [TAME.md](TAME.md#remaining-characteristics) | Order-p quotient equation and group arguments |
| Characteristic seven | [SEVEN-WILD.md](SEVEN-WILD.md) | Written proof, GAP cross-check, arithmetic Lean checks |
| Characteristic five | [SMALL-WILD.md](SMALL-WILD.md#characteristic-five) | Written proof and finite numerical enumeration |
| Rational order-three quotient in characteristic three | [SMALL-WILD.md](SMALL-WILD.md#no-rational-quotient-by-an-order-three-subgroup) | Written pencil and local arguments |
| Positive-genus quotients in characteristic three | [POSITIVE.md](POSITIVE.md) | Written reductions, GAP enumeration, arithmetic Lean checks |

The [positive-genus audit](POSITIVE-AUDIT.md) and the
[earlier wild-case audit](SMALL-WILD-AUDIT.md) document self-review.
Each arrow in this proof guide depends on the preceding group
divisibility and descent hypotheses. The group enumerations depend
on completeness of the SmallGroups library at their listed orders.

## Reproduction and limits

Run from the repository root with Python, SymPy 1.14.0, GAP 4.14.0,
SmallGrp 1.5.4 and the Lean version pinned in this directory.

The combined replay checks the dependency versions, completion markers
and stored GAP transcripts as well as the Python and Lean checks.
Set `GAP_COMMAND` to a GAP executable path if it is absent from PATH.

    bash proofs/abstract_descent/check-periods.sh

Individual components can also be run as follows.

    python3 proofs/abstract_descent/construction-audit.py
    python3 proofs/abstract_descent/positive-audit.py
    bash proofs/abstract_descent/check-ambiguity.sh

The GAP instructions and completion markers are in TAME.md,
SEVEN-WILD.md and POSITIVE.md. The construction replay checks exact
polynomials and finite orbit arithmetic. It assumes the geometric
classification of identifications above. Lean checks 29 arithmetic
and finite algebra declarations. The full theorem remains outside Lean.
The active review obligation is to validate the geometric reductions
and the applications of published results in this dependency map.
