# P-224 rational translated-Jacobian chart protocol

Frozen 2026-12-08 before any P-224 fixed-minor chart execution. Standing:
producer-unverified.

## Question

Can the passing finite candidate-plus-anchor computation be promoted to an
explicit rational main-chart algorithm, without expanding enormous flattened
coordinate polynomials?

The desired algorithm takes a Tian divisor candidate in invariant coordinates

```text
U=X^3-s1*X^2+s2*X-s3,  V=v0+v1*X+v2*X^2
```

and returns the Khuri--Makdisi matrix for its class translated by the fixed
oriented anchor `pi(P)`. Comparing that matrix to the source-predicted neighbor
orients the generic pair `{D,-D}` certified by
`P224_GENERIC_TWO_LIFT_PROTOCOL.md`.

This is a rational formula on the localized Tian graph `(source,D)`. It is not
a source-only formula for `D`, and it does not remove the Tian image-recovery
or root-solving stage.

## Frozen inputs

- the accepted quartic, canonical origin, conic residual, and degree-eight
  Khuri--Makdisi base divisor;
- the retained 23 Tian divisor pairs and their orientation receipts;
- `artifacts/p224_generic_two_lift.json`;
- `artifacts/p224_translated_kummer_replay.json`;
- the signed anchor `+pi(P)` and all twelve retained edges that use it.

All inputs, this protocol, and the producer source are bound by SHA-256.

## Rational chart construction

Replace every data-dependent row reduction in the large-model group law by a
fixed-minor operation.

For a row-space computation of generic rank `r`, select `r` input rows and `r`
columns whose square minor is nonzero at the deterministic reference fixture
`Q`. Return those selected rows as a basis. For a kernel computation, use the
same kind of nonzero minor to solve the pivot variables in terms of the free
variables by fixed-order Gauss--Jordan inversion. No later search for a pivot
is allowed.

The selected rows and columns, in call order, are the straight-line formula.
Every output entry is obtained from the six divisor coordinates and frozen
field constants by addition, subtraction, multiplication, and inversion of
the recorded minors. A minor nonzero at the reference point is not the zero
rational function, so the schedule defines a nonempty Zariski-open chart on
that orientation component. Record separate schedules for the selected and
inverse Tian components.

The schedule must cover:

1. divisor-space construction for `D + residual_5`;
2. every product-space basis selection;
3. every division-space kernel;
4. both add-flip stages used by the exact large-model addition; and
5. the final rank-14 translated class matrix.

## Reference and held-out policy

Use `Q` with anchor `+P` as the deterministic schedule reference for both Tian
orientations. `Q` is chosen prospectively because neither `Q+P` nor `-Q+P` is
the identity.

Strictly replay each orientation's frozen schedule on both candidates of all
twelve retained `+P` edges. For every replay:

- every recorded square minor must remain nonzero;
- the schedule must be consumed exactly;
- the output must have rank 14;
- the fixed-minor output must equal the ordinary Khuri--Makdisi addition in
  the destination group; and
- for the selected orientation, it must equal the frozen selected neighbor.

The reference rows count in the twelve-edge total but must be identified
separately. Retain all failures and operational caches; caches are not evidence.

## Mutations

The certificate must reject:

1. changing one recorded pivot column to duplicate another column;
2. swapping the selected and inverse schedules, recording whether the
   schedules differ and whether the swapped schedule remains defined and
   correct on the reference overlap (this is diagnostic, not a mandatory
   rejection: two different nonzero-minor schedules can encode the same
   rational map on their common domain);
3. changing the fixed anchor from the selected `+P` class to `-P` while holding
   the `X+P` neighbor fixed; and
4. changing one divisor coefficient before the fixed schedule is evaluated.

At least the duplicate-column schedule mutation and the anchor-sign mutation
must reject. A coefficient mutation may land inside the rational chart but
must fail the frozen ordinary-result/neighbor equality.

## Acceptance

Pass only if both orientation schedules are explicit, all 24 candidate
translations on the twelve `+P` edges replay strictly, every fixed-minor result
equals the ordinary backend result, every selected result equals its frozen
neighbor, and the mandatory mutations reject.

The output must record schedule sizes, every row/column minor choice, reference
minor-value digests, held-out nonzero-minor counts, exact operation timings,
and boundaries.

## Boundaries

Passing certifies a rational straight-line translated-class formula on the
nonempty open domains defined by the recorded minors, conditional on the
retained producer-unverified inputs. It does not flatten a common denominator,
prove that one schedule covers all of the certified generic chart, solve the
Tian pair from source coordinates, cover a zero minor, cover
`disc(U)*v2*h0*G0=0`, addition poles or the identity, verify the selected
27-element kernel in the signed backend, construct `pi^dagger`, prove a
multiplier-three composition, or establish a DLP speedup.
