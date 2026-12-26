# Stage B baseline protocol: the Lemma 6.1 table-weight denominators

Study `zhang-stage-b-dens`, run planned 2026-12-17 from this frozen protocol.
Instrument `suite/src/cryptanalysis/zhang_table_denominators.rs`, runner
`suite/examples/zhang_table_denominators.rs`.

## Question

The paper's cost model charges `D* = 2^{O(sqrt n)}` with **no stated
constant** for every exact-rational object of the evaluator (schedule 10.5).
The assessment gates GPU work on measuring that constant. The first
self-contained component is the denominator of the Lemma 6.1 common-weight
table: rational weights `c_0, ..., c_H` with `sum_j c_j a_j(z) = 1` on
every `z in (Z/B)^h`, `B = A^2 + 1`. ZS-1a (`zs1a-weight-tables/`) found the
minimal table length by modular rank; this run extracts the exact solution
over Q and measures its denominator bits.

## Predictions (frozen before the run)

- **P1 (control).** Every measured cell's weight vector satisfies the
  identity on every orbit-multiset row with exact integer arithmetic
  (`verified == true`). A cell that fails verification is a bug, not a
  result.
- **P2 (control).** The rational minimal length is at least ZS-1a's modular
  minimal length; agreement is expected but not assumed. (Amendment,
  2026-12-17, pre-outcome: the smoke run found cells whose modular minimum
  has no rational solution — e.g. `(A=4, h=3)` at `H=31` — so the run
  escalates `H` until an exact solution verifies on every row, and reports
  any disagreement as a finding rather than a failure.)
- **P3 (measurement, no prediction).** `D*_table(A, h)` = bits of the lcm of
  the weight denominators (and the per-weight maximum, recorded alongside).
  Reported as a table over the cell family; growth against `h` and `B` is
  descriptive only. For underdetermined cells (fewer orbit rows than
  unknowns, the `h = 1` regime) the reported denominator is the RREF
  particular solution's (free variables zero), an upper bound on the
  minimal one; the table marks these cells.

## Cell family

`A` even, `B = A^2 + 1`; `h in {1, 2, 3}`; `hmax` cap 64 per cell (the
search doubles from the row count up to 64x, then the paper bound
`H_h = floor(h (4B)^2 / 12)`, as in ZS-1a). Cells whose Bareiss elimination
would exceed the time budget are reported as skipped with the reason, not
dropped silently.

## Controls and determinism

- No randomness: the run is a deterministic function of the cell list; no
  seed manifest is needed (the experiment-seeds rule applies to randomized
  experiments; this is exact arithmetic).
- Every solution is re-checked against the identity on every row with exact
  integer arithmetic before it is recorded.
- Cross-check: `H_min` per cell against `zhang_weight_tables::min_h_mod`.
- The run writes `results.jsonl` (one JSON object per cell: `a`, `h`, `b`,
  `h_min`, `h_paper`, `den_bits`, `common_den_bits`, `verified`,
  `underdetermined`, `wall_s`) and a bench record via `tools/benchrec.py`.

## What this does and does not license

Licensed: the exact denominator bits of the Lemma 6.1 table weights on the
measured cells — the first measured component of the hidden `D*`. Not
licensed: the full `D*` of the cost model (the net-side weights over Q, the
interpolation nodes and the Gaussian sums contribute too), anything about
the paper's algorithm beyond the table component, any exponent conclusion
change, and any curve or ECDLP run.