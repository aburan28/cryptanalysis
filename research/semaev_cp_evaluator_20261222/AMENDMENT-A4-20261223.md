# Pre-r5 amendment A4 — solver-internal keys and live-state upper bounds

Date: 2026-12-23, before any r5 outcome and after the r4 re-review of `e5be167faf`.

R4 and its raw output remain immutable. R5 is a new preserved record for these accounting corrections:

- `f4_fp::FieldOpCounts` now carries `key_inserts`. Every internal `normalise` BTreeMap `entry` is charged once, including recursive specialization. The evaluator adds this to `key_inserts` and exposes `f4_solver_key_inserts` as a diagnostic so charged totals can be reconciled exactly.
- Per-cell F4 logical memory is the maximum payload over all left pairs, never the final pair's value.
- Expanded-S5 construction tracks the maximum simultaneously live `d` coefficients, products, `out`, and `scaled` polynomials.
- Recursive solving tracks the maximum live recursion-path basis payload, including parent and child bases simultaneously instead of `max(parent, child)`.
- Regression tests require nonzero solver-internal key work and exact charged-total reconciliation, per-cell maximum equality, construction lower bounds including `out`/`scaled`, and parent+child recursion basis bounds.

All other protocol terms, cells, gates, and ratio orientations remain unchanged. Actual RSS remains unmeasured. R5 publishes corrected totals under a new record with independent raw and artifact custody.
