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

## Pre-ladder orchestration correction

Independent review found that a missing first candidate report was excluded from the reproduction map and
could abort all analysis instead of remaining a censored row. The analyzer now limits historical
reproduction to baseline arms, retains all work-bearing rows separately for candidate parity, and admits
remaining mutually admitted pairs when a candidate report is missing. A first-invocation timeout test was
added. The corrected analyzer passes all six analysis tests and reproduces the smoke analysis byte-for-byte;
the recorded smoke result is unchanged.
