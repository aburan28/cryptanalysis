# Pre-r3 amendment A2 — expanded-F4 candidate filtering

Date: 2026-12-23, after preserving r2 and before any r3 outcome.

The r2 run showed that `f4_fp::solve` substitutes into its degree-truncated basis and can return a strict superset of the original system's roots. In r2, every such candidate was treated as a cell error, so all 27 F4 cells were incomplete. R2 and its raw output are preserved without rewriting.

For r3, each `Verdict::Solutions` assignment is a candidate, not automatically an original root. The expanded-F4 arm evaluates the original expanded S5 equation and both original factor-base membership polynomials at every candidate. It counts `f4_candidates` and `f4_candidate_rejections`, discards only candidates that fail an original equation, and independently checks the direct resultant at every accepted candidate. An expanded/direct value mismatch remains an implementation error and makes the cell incomplete. A timeout or `Undetermined` verdict remains inconclusive.

This filtering is complete whenever the solver returns candidates without timeout: the truncated basis consists of consequences of the original equations, so every original root remains a candidate, while original-equation filtering removes supersets. It does not shrink the relation comparison or use another arm's output. All four arms must still return identical canonical maps, and candidate-generation plus filtering arithmetic is charged.

A2 changes only candidate semantics and diagnostics. It does not change the frozen cells, seeds, degree bound, timeout, charged-work formula, 0.90 gate, or enumeration gate. R2 remains an honest supersets-as-errors outcome; r3 is required for the candidate-filtered four-arm comparison.
