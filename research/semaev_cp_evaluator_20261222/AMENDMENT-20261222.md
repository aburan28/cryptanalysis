# Pre-outcome amendment A1 — expanded-F4 resource censoring

Date: 2026-12-22, before any frozen evaluator result or performance measurement.

The first combined development control was stopped after more than five minutes in the B=3 expanded-F4 case. No output or cell result was retained. The direct/CP/Secant parity control is now separate from the F4 control so this implementation issue cannot hide their results.

Each expanded-F4 left-pair solve retains the frozen grevlex maximum pair degree 12 and receives a five-second cooperative deadline. `f4_fp::solve` returns `Undetermined`/timeout where it cannot complete; the arm preserves those errors and marks the cell incomplete. A complete F4 cell must still match exact relation maps. Planted controls require the planted key from every completed arm and preserve, rather than silently skip, censored F4 outcomes.

This amendment adds a resource/censoring rule only. It does not alter cells, seeds, the algebraic decomposition, charged-work formula, 0.90 gate, enumeration gate, or any result. Wall-based F4 censoring is host-dependent and is never converted into an F4 speed comparison.
