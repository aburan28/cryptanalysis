# Pre-outcome amendment: unit-pivot savings

Date: 2026-12-26, before any smoke or ladder outcome.

The first RREF differential rejected the original claim that every independent insertion saves exactly one
scalar operation. A unit pivot already takes the cancelling path's `1*a` shortcut, so reciprocal assignment
saves zero there. The follow-up direct control also identified pivot `-1`, whose baseline self-product is
already removed by signed negation. Only a leading pivot outside `{1,-1}` incurs a generic baseline
reciprocal self-product and saves exactly one operation; dependent insertions save zero.

The protocol is corrected accordingly. The end-to-end control now requires equal scalar and total-work
savings, a positive smoke saving, exact documents/replay, and correct recovery. Explicit `{1,-1}`, generic
nonunit, and dependent controls are mandatory. These are pre-outcome corrections discovered by the
prescribed controls; no result or completed cell is changed or discarded.
