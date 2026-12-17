# How much can the Frobenius sign tell us?

[pcc:unverified] [Draft #3010](https://github.com/isogeny-labs/cryptanalysis/pull/3010)
continues [the sign and fields audit](FIELDS.md). The example over the
field of three elements is geometric. The last two sections concern
finite groups, with no assertion that a curve realizes the group action.

## 1. When a trace identifies the central sign

Fix a smooth geometrically connected nonhyperelliptic projective curve C
of genus at least three over a finite field of odd characteristic.
Use the q-power Frobenius operator T on a rational Tate module away from
the characteristic. By [Milne, Jacobian Varieties, Theorems 11.1 and 12.1](https://www.jmilne.org/math/xnotes/JVs.pdf),
the curve trace is q+1 minus its point count and the origin-preserving
polarized geometric automorphisms split as curve automorphisms times
central inversion. The uniqueness of the sign uses nonhyperellipticity.
As in #2984, the projection to the sign is unchanged by changing
identification. It is positive for curve forms. A negative sign excludes
every Jacobian model over the base field by Torelli and descent.

Let S consist of traces of hT for the allowed curve cocycles h. Use the
same set of curve components for each sign. Transporting Frobenius by a
geometric identification gives hT or −hT, so an observed value determines
the sign for all candidates exactly when S and −S are disjoint.
In particular |u−t| < t for every u in S and a common positive t suffices.
The strict endpoint matters since zero is its own negative.

For a rational involution h and candidates with curve component 1 or h,
write a and b for traces on the positive and negative eigenspaces.
Then S = {a+b, a−b}. Disjointness is equivalent to

    a ≠ 0,    a ≠ b,    a ≠ −b.

Indeed a cross collision requires a = 0 and a self collision requires
a = ±b. This works even if the two positive-sign traces have different
signs. With other components present one must also compare those traces.
The first priority was to test the a = 0 boundary geometrically, since
an abstract matrix example alone leaves this case open.

## 2. A smooth example with nonzero opposite traces

Over F₃ take the plane curves

    Cₛ : (sX² + Z²)² + Z⁴ = Y⁴,    s = 1 or −1.

The Y derivative forces Y = 0 at a singularity. The X derivative then
forces X = 0 or sX² + Z² = 0. In the first case 2Z⁴ = 0. In the
second case Z⁴ = 0 and then X = 0. Neither gives a projective point,
even geometrically. Smoothness and Bézout imply geometric integrality.
Adjunction gives genus three and the canonical plane embedding.

The map from C₋ to C₊ multiplying X by a square root of −1 has
Frobenius conjugate differing by h, the sign change on X. Thus C₋
is a curve twist. Count by normalizing (Y,Z) as below. The excluded
point (1,0,0) is on neither curve.

| (Y,Z) | C₊ | C₋ | B |
| --- | ---: | ---: | ---: |
| (1,0) | 2 | 2 | 2 |
| (0,1) | 0 | 0 | 0 |
| (1,1) | 0 | 2 | 1 |
| (−1,1) | 0 | 2 | 1 |

At infinity X⁴ = 1 for either sign. At Y = ±Z one
needs sX² = −1, which has two solutions only for s = −1.
The totals are 2, 6 and 4. Thus the two curve traces are 2 and −2.
The negative central twist of Jac(C₊) has trace −2 too. Its Torelli
sign is negative, while Jac(C₋) has positive sign. These polarized forms
cannot be isomorphic over F₃.

## 3. Successor question from the collision: does the full polynomial help?

The first priority after counting was to compare all powers. The quotient
B of C₊ by h has equation U² = Y⁴ − Z⁴ with U = X² + Z² of weight two.
The invariant function field follows by adjoining X/Z via its square.
The four distinct branch values give genus one by Riemann–Hurwitz.
Both points above infinity are rational. The last column counts U.

On divisor classes, pullback after pushforward is 1+h (including
multiplicity two at ramification), while pushforward after pullback is
multiplication by two. Thus over the rational Tate module the positive
eigenspace is the image of the quotient Jacobian. Its Frobenius trace
is zero and its determinant is 3 by the elliptic Weil pairing. Its
characteristic polynomial is X²+3. If P is the degree-four polynomial
on the other eigenspace, the two candidate polynomials are

    Jac(C₋)                  (X²+3) P(−X)
    central twist of Jac(C₊) ((−X)²+3) P(−X).

Consequently **all** power traces agree, although the Torelli signs
differ. This concerns polarized descent and does not contradict isogeny
invariance. For this comparison with an involution, the exact general
criterion is evenness of the positive-block polynomial, by cancellation
of the common negative block. A nonzero odd power trace on the positive
block suffices to separate the two candidates. In characteristic zero
Newton identities give the converse if all odd powers vanish. A single
first trace may miss this distinction in higher dimension, for example
the abstract diagonal block (1,1,1,−3) has trace zero and cube trace −24.

## 4. Affine actions need not have a least orbit under divisibility

The next priority was the outstanding orbit question of #2984, since
a permutation example did not establish an affine example. Take
H = (C₃ × C₅) ⋊ C₂ with inversion action. Write elements as (b,i,j)
with b a parity bit. Set u = (0,1,1), v = (0,2,1).
The permutation x ↦ uxv is affine because it equals left translation
by uv after conjugation by v⁻¹. In parity zero it adds (0,2) to
(i,j), and in parity one it adds (2,0). These are periods 5 and 3.
This yields a continuous procyclic action, since the permutation and
the linear part have orders dividing 15. No orbit length divides both.

With positive central sign, the degrees admitting fixed labels are the
multiples of 3 or 5. In a finite-field torsor with this action the fields
of degrees 3 and 5 intersect in the base field, which has no fixed label.
With negative sign use 6 and 10 instead. Their intersection has degree
two and still has no fixed label. Thus a smallest numerical degree and
a least field by inclusion answer different questions.

## 5. Successor from the counterexample: the finite abelian case

The first structural question is whether noncommutativity was necessary.
It was. Let f be affine on a finite abelian group. Suppose fᵐ fixes x
and fⁿ fixes y. Put d = gcd(m,n), g = fᵈ, r = m/d and s = n/d.
Choose integers a,b with ar+bs = 1. The point

    a Σ(0 ≤ i < r) gⁱ(x) + b Σ(0 ≤ j < s) gʲ(y)

is fixed by g. Indeed the weights sum to one, so an affine map passes
through the combination, and g cycles each sum. No division in the group
is required. Induction over the finite list of orbit lengths gives a
point fixed at their gcd. Its period divides that gcd and is itself on
the list, forcing equality. This also covers the extra central sign by
taking the product with C₂. This last argument is a written proof.

### Extension to finite nilpotent groups

The averaging argument suggests first removing the prime-to-p part
of an affine permutation on a finite p-group. An affine permutation g
of order m coprime to p has a fixed point. Induct on the group order,
starting with the trivial group. Modulo the characteristic center the
induced affine map has order dividing m, so induction gives a stable
central coset. In coordinates z ↦ xz on this coset the restriction
is affine on the abelian center: if g(x) = xc and the linear part is
σ then g(xz) = xcσ(z). Average an m-term orbit there with a common
integer weight inverse to m modulo the exponent of the center. The
total weight acts as one, so the average is fixed.

Now write the permutation order as pᵃm with m prime to p. Raising the
map to pᵃ yields a fixed point by the preceding paragraph. Its original
period is a p-power. Apply the same argument to a power indexed by
the p-part of an arbitrary period as follows. For a point of period
pᵇr, take the fixed locus of the pᵇr-th iterate. It is a coset of the
fixed subgroup of its linear part, by translating a fixed point to
the identity. It is stable under the original permutation, whose
restriction in coset coordinates is again affine. On this coset the
pᵇ-th power has order dividing r, so it fixes a point. Thus the least
period divides every period: the smallest p-power period divides
the p-part of each one.

Finally the Sylow factors of a finite nilpotent group are characteristic
and form a direct product. An affine map acts componentwise. Combining
least-period points gives the least common multiple of their periods,
which divides every product period. This extends the abelian conclusion
without requiring the affine permutation itself to have prime-power order.

## Replay and scope

Run `bash proofs/abstract_descent/check-ambiguity.sh` using the
Lean 4.35.0 pin inherited from #2984. The script imports only Init through
[Ambiguity.lean](Ambiguity.lean), compares nine axiom reports and runs
fresh kernel replay. The initial unused positivity hypothesis and deprecated
rewrite were removed before the strict build.

* smallVariation and twoBlocks handle integer trace separation.
* counts checks the three finite totals by normalized coordinates.
* evenFactor checks the polynomial evaluation identity. higherTrace
  checks odd-power sign separation.
* affine, formula, orbit and noLeast check the group coordinate formula,
  iteration for every natural n and the divisibility obstruction.

The geometric identifications, the quotient argument, the group laws,
Newton identities and the abelian and nilpotent proofs remain outside Lean.
The original records and workspace pins are unchanged. Review is pending.

Remaining questions in order are whether a smooth curve realizes the
two incomparable affine periods and which nonnilpotent groups still
have the divisibility property for every affine map.
