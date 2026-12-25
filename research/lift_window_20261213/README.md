# Does the lift window pay? The `lift-bounded` oracle at `shift = 1`

Date: 2026-12-13. Branch `claude/lift-window-179712948523800`, PR #2735; trunk
PR workspace#747 holds the preregistered lead spec, the run and the note.
Iteration 2 of the point-lifting work (iteration 1: `research/lift_bounded_oracle_20261212/`,
merged as 697043a4f and 7adbb23d2). Every number is producer-side `[pcc:unverified]`.

## What was built

- `lift_exact_certified_naive`, a counter for a certified lift whose shift
  tuple is zero, and naive-first ordering of the window enumeration, so a run
  at `shift = J` reports how many of its certified relations the naive lift
  already had. Seven module tests, twelve bench CLI tests, clippy clean.
- `validation/eval_point.py`: the coordinate-input evaluator of iteration 1
  with a `shift` parameter. It imports the arithmetic, control curve and
  parsing from the pinned file rather than copying them, and `--exhaust` runs
  every nonzero scalar of the 10-bit control curve at both windows.

## What was measured

Phase 1 of the trunk lead-sweep protocol for `LIFT-02` (`shift = 1`: 729
prescribed lifts per candidate) on the pinned fields, paired against the
recorded `shift = 0` census of `LIFT-01` on the same fields, seeds and trial
budget. Evidence in `evidence/` (verdict, manifest, every `ic bench` report,
the paired `comparison.json` and the control-curve record).

**At m = 2 the lift arm now recovers the logarithm on both fields** (6/6
repeats, verified), where `shift = 0` never did. Every relation behind those
solves was certified exact in `E^(Q)` and re-checked modulo p. The candidate
search still sieves modulo p, so this is not a cheaper way to find relations;
the pure `sieve = aux` arm is not run.

| | 16 bits (p = 65,003) | 18 bits (p = 261,673) |
|:--|--:|--:|
| realization rate, `shift = 0` | 6.410e-04 | 0 of 46,827 |
| realization rate, `shift = 1` | 1.055e-02 | 1.262e-03 |
| yield ratio | 16.5 | >= 19.7 (rule of three) |
| lift cells per candidate | 723.4 | 728.4 |
| counted cost per certified lift | x43.9 | x37.0 |
| lift arm S vs the baseline arm | 329x | 996x |
| lift arm S vs matched rho | 3,754x | 14,356x |
| baseline S vs matched rho | 10.12x | 12.33x |

From m = 3 both windows certify nothing: 729 cells per candidate, zero yield,
on censuses that are identical per repeat between the two runs. Phase verdict
**FAIL** at both windows; the window is a measured negative and is not carried
to phase 2.

The control curve adds the small-p point of the same law: at p = 1,019 the
rate rises from 2.006e-02 to 2.175e-01, a factor of 10.8 for 603 times the
work, and the wider window is 1.14x cheaper end to end there because the
target walk, not the lift work, dominates at that size.

## Records

- Bench record: `benchmarks/records/<stamp>-lift-window-phase1.json`
  (raw by SHA-256; no AWS credentials in this session, so `uploaded: false`).
- pcc claim: `PCC-20261213-16b9c3`, superseding `PCC-20261213-81b9b3`. The first
  claim cited the run verdicts under the `recompute` proof kind, which reads a
  validator report, so its proofs came back `fail` rather than uncovered. The
  superseding claim cites `validation/validator_report.json`, written by
  `validation/validate.py`: it recomputes thirteen headline numbers, the zero
  counts included, from the 33 raw `ic bench` reports and shares no code with the
  trunk note's layout scripts. All thirteen match.
- Trunk note and results-index record: `workspace:docs/notes/lift-window-20261213/`,
  `RES-lift-window-20261213`.
