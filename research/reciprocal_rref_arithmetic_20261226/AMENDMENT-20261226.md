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
remaining mutually admitted pairs when a candidate report is missing. Re-review identified the symmetric
baseline-arm case; available baseline reports must reproduce exactly, while missing baseline reports also
remain censored without suppressing unrelated admitted comparisons. First-invocation timeout tests now
cover both candidate and baseline arms. The corrected analyzer passes all seven analysis tests and
reproduces the smoke analysis byte-for-byte; the recorded smoke result is unchanged.

## Outer-task timeout and guarded resume

The first full-panel outer task timed out after five minutes with 90 complete cells and 180 complete
invocations. No per-cell timeout or mathematical failure occurred. One additional D0BR cell completed its
first invocation but had no repeat or row; five other cells were unstarted. The partial log and replay are
preserved as `b26-s23-d0br.interrupted.{log,replay.json}` with hashes in `INTERRUPTION.json`. A guarded
`--resume` mode verifies the identical binary, protocol, seeds, and repeat policy; skips only rows with two
clean reports; refuses incomplete rows and every pending-cell filename collision before manifest mutation;
retains the original manifest and git head; and records the resume git head and count. A copied-smoke control
skipped all four complete cells with byte-identical rows. A collision control preserved the pending artifact
and manifest and rejected resume before checkpoint or cell execution. The original 90 cells are retained and
all six missing rows will run with two fresh invocations each. This is orchestration recovery, not a change
to arithmetic, admission, inputs, or outcomes.
