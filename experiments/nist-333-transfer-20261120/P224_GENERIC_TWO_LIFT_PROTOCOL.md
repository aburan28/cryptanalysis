# P-224 generic Tian two-lift protocol

Frozen 2026-12-08 before producer execution. Standing:
producer-unverified.

## Question

Does the retained level-2 destination bridge imply, independently of the
producer-supplied Groebner root census, that the localized symmetric Tian
fiber is generically exactly the two inverse divisor classes `{D,-D}`?

This protocol addresses the unordered generic fiber only. It does not derive
a rational signed section, a translated-Kummer formula, an exceptional chart,
the polarized transpose, either multiplier-three composition, or a DLP
reduction.

## Frozen inputs

- `artifacts/evidence.json`: the selected P-224 order-27 maximal isotropic
  kernel;
- `artifacts/p224_descended_quartic.json`: the accepted nonsingular plane
  quartic;
- `artifacts/symmetric_lift_space.json`: Tian's rank-112/nullity-eight
  symmetric function space;
- `artifacts/p224_destination_weil_bridge.json`: the retained invertible
  change from destination level-2 Kummer coordinates to Tian's eight good
  functions;
- `artifacts/p224_symbolic_tian_graph.json`: the factorized localized graph
  and a nonempty main-chart source image;
- `artifacts/p224_tian_sign_obstruction.json`: the finite two-orbit artifact,
  admitted only as a consistency control, not as proof of generic degree;
- `artifacts/p224_translated_kummer_replay.json`: the fresh finite translated
  replay, also admitted only as a consistency control.

All inputs and this protocol are bound by SHA-256 in the output.

## Exact argument to certify

Work over an algebraic closure of the accepted odd-characteristic P-224
coefficient field. Let `C` be the nonsingular plane quartic and write a
degree-three effective divisor on the current chart as

```text
U(X)=X^3-s1*X^2+s2*X-s3,
V(X)=v0+v1*X+v2*X^2.
```

For ordered roots `x1,x2,x3` of `U`, set `yi=V(xi)`. Exact symbolic expansion
must verify

```text
omega = det((xi,yi,1)_i)
      = -v2*(x1-x2)*(x1-x3)*(x2-x3),
omega^2 = v2^2*disc(U).
```

Consequently `disc(U)*v2 != 0` is precisely the distinct-support,
non-collinear part of this affine divisor chart.

For a non-collinear effective divisor `D` of degree three on a smooth plane
quartic, Riemann--Roch gives

```text
l(D)-l(K-D)=deg(D)+1-g=1.
```

If `l(D)>1`, then the degree-one divisor `K-D` is effective, so `D` is
contained in a canonical line section, contradicting non-collinearity. Hence
`l(D)=1`: `D` is the unique effective degree-three representative of its
Jacobian class on this open set.

The retained eight destination coordinates form an invertible level-2 Weil
basis, and Tian's eight good functions are related to it by the exact rank-eight
bridge. The classical Kummer morphism associated to `|2 Theta|` is the quotient
of the principally polarized Jacobian by inversion. Therefore equal Tian
projective coordinates on the bridge chart imply equality of Jacobian classes
up to sign. Intersecting the divisor-chart open with its inverse and removing
the finite two-torsion locus leaves a dense open on which the two signs are
distinct and both have unique degree-three representatives.

Thus the generic symmetric divisor-coordinate fiber has cardinality two and
is `{D,-D}`. Before quotienting the three support-point permutations, the
ordered Tian system has `2*3! = 12` roots.

The argument may use the retained bridge and polarization certificates, but it
must not use the 23 finite root counts to infer generic degree.

## Executable acceptance

The producer must:

1. reject characteristic two, a singular quartic, a non-maximal or non-isotropic
   kernel, a non-eight-dimensional lift space, a singular bridge matrix, or an
   empty localized graph sample;
2. recompute the bridge rank over the accepted degree-six field;
3. prove the determinant/discriminant identity by exact symbolic expansion;
4. record the Riemann--Roch and Kummer-quotient implications as separate proof
   steps with all hypotheses named;
5. report generic symmetric fiber size two and ordered fiber size twelve;
6. keep `generic_sign_selected`, `rational_translated_kummer_formula_verified`,
   `exceptional_atlas_constructed`, `selected_kernel_in_signed_backend_verified`,
   `polarized_dual_composition_verified`, and
   `complexity_reduction_established` false;
7. reject mutations making the bridge singular, the kernel non-isotropic, or
   either `disc(U)` or `v2` unavailable as a chart factor.

## Interpretation boundary

Passing this protocol certifies the generic *unordered* `{D,-D}` fiber only,
conditional on the retained producer-unverified level-2 bridge. It does not
choose a sign as a rational function of source coordinates. It says nothing
about `disc(U)*v2*h0*G0=0`, addition-law poles, the identity, the selected
27-element kernel in a signed backend, `pi^dagger`, P-256, point counts, or any
complexity change.

## References

- Song Tian, *Explicit isogenies of prime degree between Jacobians of curves
  of genus 2 and 3*, arXiv:2012.07173.
- D. Mumford, *On the equations defining abelian varieties. I*, Inventiones
  Mathematicae 1 (1966), 287--354, for the level-2 Kummer quotient.
- Riemann--Roch and the canonical plane model of a non-hyperelliptic genus-3
  curve for uniqueness of a non-collinear effective degree-three divisor.
