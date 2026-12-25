# Stage B baseline report: the Lemma 6.1 table-weight denominators (run 1)

Study `zhang-stage-b-dens`, run 2026-12-17 from the protocol frozen in
`PROTOCOL.md` (amended once before the run: P2, see below). Instrument
`suite/src/cryptanalysis/zhang_table_denominators.rs`, runner
`suite/examples/zhang_table_denominators.rs`. Raw data `results.jsonl`
(9 lines), bench record `20261217T0608Z-zhang-stage-b-dens`, entry
`benchmarks/20261217-zhang-stage-b-dens/`. Everything below is
`[pcc:unverified]`: one session, one host, no independent validator yet.

## Outcome word: confirmed

Every measured cell solves the Lemma 6.1 identity exactly over Q, verifies
on every orbit-multiset row with exact integer arithmetic, and uses a
minimal length that agrees with ZS-1a's modular test.

| cell (A, h, B) | H_min | paper H_h | den bits | underdetermined | verified | wall |
|---|---|---|---|---|---|---|
| (2, 1, 5)   | 1  | 33   | 1 | no  | yes | <0.01s |
| (4, 1, 17)  | 5  | 385  | 1 | yes | yes | <0.01s |
| (6, 1, 37)  | 13 | 1825 | 1 | yes | yes | <0.01s |
| (8, 1, 65)  | 29 | 5633 | 1 | yes | yes | <0.01s |
| (2, 2, 5)   | 2  | 66   | 1 | no  | yes | <0.01s |
| (4, 2, 17)  | 10 | 770  | 1 | no  | yes | <0.01s |
| (6, 2, 37)  | 40 | 3650 | 3 | no  | yes | 0.02s |
| (2, 3, 5)   | 3  | 100  | 1 | no  | yes | <0.01s |
| (4, 3, 17)  | 31 | 1156 | 6 | no  | yes | 0.03s |

## Findings

- **P1 (control).** 9/9 cells verify on every row; zero violations.
- **P2 (control).** The rational minimal length equals ZS-1a's modular
  minimum on every measured cell. The amendment's example — a divergence
  at `(4, 3, 17)` — did not materialize: the earlier failed verification
  there was a bug in the first subsystem solver (a square subsystem chosen
  by modular rank whose solution did not extend to the remaining rows),
  fixed before the official run by the RREF-plus-escalation restructure.
  At `(4, 3, 17)` the exact solution at the modular minimum H=31 verifies
  on every row.
- **The h=1 weights are integers.** Every measured `h=1` cell (B = 5, 17,
  37, 65) has an integer weight solution: denominator 1 bit.
- **Rational denominators start at h=2**: 3 bits at `(6, 2, 37)`, 6 bits
  at `(4, 3, 17)`. Both are small; neither approaches a `2^{O(sqrt n)}`
  contribution at these sizes.
- **The table component of D\* is tiny here.** At the measured toy sizes
  the Lemma 6.1 table cannot be the binding part of the hidden `D*`; the
  binding contribution must come from the later pipeline components (the
  net-side weights over Q, the interpolation nodes, the Gaussian sums) or
  from the larger `(B, h)` regime the paper's schedule actually uses.

## The obstruction, named

The growth regime — the sizes where a `D*` constant would show — is not
measured, and the current exact solver does not reach it in reasonable
time:

- the RREF path on `(10, 2, 101)` (351 rows x 250 columns, intermediate
  rationals of ~2500 bits) takes tens of minutes per cell;
- the Bareiss path on `(12, 2, 145)` (a 468 x 468 subsystem, entries
  growing to ~5600 bits) is estimated at 30-90 minutes per cell;
- an extension run covering `(8..12, 2)` and `(6, 3)` was still in flight
  when this report was written; its results land as run 2 with their own
  record, not folded into run 1.

**What would unblock it**: a modular + CRT + rational-reconstruction
solver — solve the system modulo several 61-bit primes with u64
elimination (the ZS-1a machinery already does elimination for rank), CRT
the solutions, and reconstruct each rational with a Hadamard denominator
bound. That scales to `H ~ 2000` cells at seconds each. Acceptance: the
reconstructed weights verify on every row with exact arithmetic, and the
denominator bits match the exact solver's on the cells both reach.

## What this does and does not license

Licensed: on the nine measured cells, the exact rational common-weight
table of Lemma 6.1 exists at or below the modular minimal length, its
weights have denominators of at most 6 bits, the `h=1` weights are
integers, and the instrument verifies every solution on every row.

Not licensed: the full `D*` of the cost model (the table is one component
and the smallest one at these sizes), anything about the paper's algorithm
beyond the table component, any exponent conclusion, the growth regime,
and any curve or ECDLP run. The assessment's cost table stands.