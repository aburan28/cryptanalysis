# Structural escape hatches inside an isogeny class

Let `A` be an absolutely simple abelian variety of dimension `g`. If a nonzero
homomorphism `A -> B` has positive-dimensional image, the connected component
of its kernel is an abelian subvariety of `A`. Simplicity forces that kernel to
be finite, so the image has dimension `g`. There is therefore no nonzero map
from `A` to an abelian variety of dimension strictly between zero and `g`.

If a genus-`g` curve `C` admits a nonconstant map to a curve `D` of genus
`1<=h<g`, pullback and norm give nonzero homomorphisms between `J_D` and
`J_C`. Hence an absolutely simple `J_C` admits no such lower-genus cover or
quotient. Absolute simplicity is invariant under isogeny, so moving to another
Jacobian in the isogeny class cannot create one.

An isogeny identifies rational endomorphism algebras by conjugation in the
isogeny category. A finite-order curve automorphism acts as a root of unity in
that algebra. Thus navigation cannot create extra symmetry unless the common
endomorphism algebra already contains the required torsion unit. If its only
roots of unity are `+1,-1`, Torelli leaves only the identity and, in the
hyperelliptic case, the ordinary hyperelliptic involution. Extra roots of unity
are necessary but not sufficient for an automorphism of a particular curve
model.

Finally, base-field isogenies preserve the Frobenius polynomial. They preserve
the group order and the embedding degree of every fixed prime subgroup, so
they cannot repair the pairing obstruction either.

These facts close three proposed exceptional-model mechanisms on absolutely
simple generic-looking inputs:

- a lower-genus DLP quotient;
- a lower-genus cover with a cheaper Jacobian;
- newly acquired large curve symmetry when the common endomorphism algebra
  has no corresponding roots of unity.

They do not settle coordinate-dependent smoothing. Different curve or divisor
models in one simple isogeny class might conceivably have different
small-factor-base decomposition probabilities without exposing a structural
quotient. The model-count union bound in `isogeny_smoothing_limit.md` shows
that blind search cannot exploit a polynomially rare anomaly; a positive route
would need a theorem that recognizes a high-smoothness model directly.
[pcc:unverified]
