# P-224 symbolic Tian graph protocol

Frozen 2026-12-08 after the third preregistered low-degree interpolation
rejection and before any generic graph elimination. Standing:
producer-unverified.

## Goal

Replace empirical degree escalation by an exact symbolic certificate for the
P-224 correspondence. Work over the accepted degree-six coefficient field and
the source coordinate ring

```text
F[x1,y1,x2,y2,x3,y3] /
  (y1^2-f1(x1), y2^2-f2(x2), y3^2-f3(x3)).
```

Use the retained level-2 Weil-basis bridge and Tian's saturated eleven-equation
divisor system to define the graph of the source-to-Jacobian correspondence.
Quotient the six ordered-root permutations by eliminating to the invariant
divisor coordinates `(s1,s2,s3,v0,v1,v2)`.

## Main-chart acceptance

On the current chart

```text
disc(U) * v2 * good_pivot != 0,
```

produce one of these two exact outcomes:

1. rational coordinate formulas with an explicit common denominator and a
   proved weighted-degree bound; or
2. a certified lower bound excluding every formula family tested so far.

An accepted formula certificate must include:

- a saturated graph ideal with the saturation factors named explicitly;
- elimination identities for all six invariant divisor coordinates;
- exact substitution into the source curve equations and all eleven Tian
  equations;
- exact destination-curve incidence and Kummer re-encoding;
- a proof that the generic graph has one selected sign rather than the inverse
  class; and
- mutation controls changing a source equation, Tian coefficient, bridge
  entry, and selected sign.

Finite fixtures may test the certificate but cannot establish it.

## Exceptional atlas

Treat `disc(U)=0`, `v2=0`, and `good_pivot=0` as separate projective/closed-point
obligations. For each component, either provide a second divisor chart and
exact transition maps or prove that the component does not meet the relevant
NIST subgroup image. Record intersections of exceptional components rather
than assuming they are disjoint.

## Downstream gate

Only after the symbolic forward graph and exceptional atlas pass may the
polarized transpose be attached to the same divisor representation. Then test
the selected 27-element kernel, homomorphism identities, and executable
`pi^dagger*pi=[3]` and `pi*pi^dagger=[3]` on actual group laws.

No further empirical interpolation rung is admissible without a symbolic
degree bound derived from this graph. This protocol cannot establish a DLP
reduction or speedup; the same-field destination remains asymptotically worse
than Pollard rho absent a complexity-changing mechanism.
