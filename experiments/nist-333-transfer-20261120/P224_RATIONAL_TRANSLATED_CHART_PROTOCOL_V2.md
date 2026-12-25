# P-224 rational translated-Jacobian chart protocol v2

Frozen 2026-12-08 after the v1 evaluator failed and before any v2 P-224
execution. Standing: producer-unverified.

## Disclosed v1 outcome

The protocol in `P224_RATIONAL_TRANSLATED_CHART_PROTOCOL.md` was frozen in
commit `51276a8ff`. Its exact run derived and ordinary-backend checked a
14-entry schedule for each Tian orientation at `Q`. The subsequent strict
panel stopped at the first worker exception:

```text
product_space_0: fixed minor pivot 23 vanished
```

No worker cache receipt or result artifact was written. This falsifies the v1
*fixed-order Gaussian evaluator* on the panel. It does not establish that the
selected square minor had zero determinant: a nonsingular matrix may require
a row exchange even though a leading Gaussian pivot vanishes.

## Corrected rational-inverse semantics

Keep every v1 row and column selection fixed. A selected square minor `M` is
inverted as the rational matrix

```text
M^-1 = adj(M) / det(M).
```

The exact evaluator may search for and exchange a nonzero row *inside this
already fixed square minor*. This changes neither the selected input rows nor
the selected columns and is only an evaluation algorithm for the unique
rational inverse above. It must accumulate the determinant sign, record the
number of evaluator row exchanges, and reject exactly when `det(M)=0`.

Thus the chart domain is the intersection of the nonvanishing loci of the 14
recorded determinants, rather than the smaller undocumented intersection of
all leading-principal-pivot loci imposed by v1.

## Inputs and panel

All v1 frozen inputs, the v1 protocol, this v2 protocol, and the v2 producer
source are bound by SHA-256. Derive separate schedules at `Q` for the selected
and inverse Tian components. Strictly evaluate both schedules on both
candidates of the same twelve retained `+P` edges (24 translations total).

For every defined evaluation require a rank-14 output equal to the ordinary
Khuri--Makdisi backend; for all twelve selected candidates also require
equality to the frozen selected neighbor. Record every determinant status and
the evaluator row-exchange count.

If any recorded determinant is zero, retain a failure row naming the fixture,
orientation, operation, and minor position. Do not silently derive a schedule
from that held-out row. Such a result falsifies the single-reference-chart
coverage claim and triggers a separately frozen multi-chart-atlas experiment.

## Controls and acceptance

Retain the v1 duplicate-column, divisor-coefficient, anchor-sign, and schedule
swap controls. The duplicate-column, coefficient, and anchor-sign mutations
must reject. Schedule swap remains diagnostic because distinct nonzero-minor
schedules can encode the same rational map on an overlap.

Pass only if both 14-entry schedules are explicit, all 24 panel translations
have every fixed determinant nonzero, all outputs agree with the ordinary
backend, all twelve selected outputs agree with their frozen neighbors, and
the three mandatory mutations reject. Always write the result artifact,
including named failure rows, before returning a failing exit status.

Operational reference and worker caches may be used only when their state
digest binds every input hash, both protocols, and the producer source. They
are restart aids, not independent evidence.

## Boundaries

A pass has exactly the v1 scientific scope: an explicit candidate-consuming
rational translated-class formula on two recorded nonempty opens. It is not a
source-only signed divisor recovery formula and does not cover a zero
determinant, `disc(U)*v2*h0*G0=0`, addition poles, the identity, the selected
kernel in the signed backend, the transpose, either multiplier-three
composition, or any DLP speedup.
