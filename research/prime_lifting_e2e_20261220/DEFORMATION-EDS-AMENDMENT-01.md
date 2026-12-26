# Deformation–EDS protocol amendment 01

Date: 2026-12-21. Frozen paired reports have not been run.

The development control exposed a wording error in the rank convention. The implemented invariant is

`target_relation_count = 6 - (R_full - R_public)`.

Consequently **zero** means that all six target monomials are independent modulo the public span (no
relation), while a positive value counts target-involving dependencies. The planted quadratic correctly
returns one and the full-random/actual full-rank matrices return zero.

Amend the protocol so the random control requires 0, a positive mechanism signal requires a value above 0,
and the bounded null requires 0 for both actual arms. The formula, matrices, planted polynomial, input,
features, deformation identity and all acceptance thresholds for arithmetic correctness are unchanged. This
is a control-semantics correction, not a response to a frozen candidate outcome.
