# Frozen predictions — `SEMAEV-CP-EVALUATOR-20261222`

All predictions are `[pcc:unverified]` and were fixed before evaluator outcomes.

- **P1 exactness:** the split and direct grid produce identical values and relation maps; Secant and completed F4 produce the same maps; independent replay accepts every emitted witness.
- **P2 controls:** every planted relation is found, and every coefficient/witness/target/wrong-field mutation is rejected.
- **P3 enumeration:** the CP split still visits the full direct grid. It therefore fails the enumeration-avoidance gate even if its contraction uses fewer field operations per cell.
- **P4 charged total:** preprocessing, roots, signs, key matching, and verification erase any sub-0.90 cold advantage of the CP split over direct grid on at least one development or held-out cell.
- **P5 Secant:** the keyed Secant join avoids the polynomial grid and has lower complete work than both polynomial-grid arms on the frozen small-base cells.
- **P6 F4:** expanded F4 is the costliest complete arm on at least one cell; any undetermined F4 cell is retained and invalidates a claimed exact-comparison win rather than being discarded.
- **Decision:** P3 alone kills the route as an enumeration-avoiding evaluator. P4 or any exactness/control failure kills the practical CP relation-engine route under this protocol. A reversal requires every primary gate, both held-out replicates, and a concrete sub-enumeration mechanism.
