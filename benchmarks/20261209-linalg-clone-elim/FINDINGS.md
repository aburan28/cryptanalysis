# Incremental-Gauss LA: per-row clone elimination (tuning iteration 3)

Pure-speed tuning loop, iteration 3. Change: remove the two per-row `.clone()`
allocations in `ic_framework/linalg.rs::add_row` (incremental Gaussian
elimination, run in every IC solve):

- **pivot-reduction loop** — `let pivot_row = self.rows[i].clone()` → borrow
  `&self.rows[i]` directly. The subtraction only reads `self.rows[i]` and
  writes the disjoint field `self.row_ops`, so no clone is needed.
- **back-substitution loop** — `let before = self.rows[i].clone()` →
  `std::mem::take(&mut self.rows[i])` (O(1) move). The slot is overwritten with
  `after` at the end of the iteration and is not read in between.

Both are strictly fewer heap allocations per inner-loop step (the tuned path
does 1 alloc + 1 free per back-sub row vs 2 + 2), with identical results.

## Correctness

- `row_ops`, `nonzeros`, rank and the full integer-count fingerprint are
  **byte-identical** to baseline (`34e44f9b61d5778f` on the mitm harness;
  `row_ops = 18556` identical at size 512).
- `verified` true. Linalg unit tests 6/6 (incl. `structured_and_dense_agree_
  row_by_row`, `an_inconsistent_row_is_reported`).

## Wall result: NEUTRAL at measurable scales (allocation reduction, not a
## measured speed win)

Interleaved LA-phase-wall A/B (`la_ab.py` / `la_ab2.py`, seed 20260922):

| config | median ratio tuned/base |
|---|--:|
| mitm size256 bits20 | 0.996 |
| subtract size128 bits18 | 0.998 |
| mitm size512 bits20 | 1.013 (min 0.999) |

All within the run-to-run noise floor. The LA matrices here are small
(rank ≈ 90–260 rows); the regime where removing per-row clones clearly pays off
is thousands of rows, which the ≤20-bit prime analogues cannot reach. So this
is landed as a **correctness-preserving allocation reduction** that benefits the
larger-matrix scaling regime, not as a measured wall win at these scales.

## Reproduce

```
cargo build --release --bin ca-icx    # from suite/
python3 benchmarks/20261209-linalg-clone-elim/la_ab.py  <base-bin> <tuned-bin> 30
python3 benchmarks/20261209-linalg-clone-elim/la_ab2.py <base-bin> <tuned-bin> 60
```
Both print `row_ops` per arm; a valid change keeps them identical.
