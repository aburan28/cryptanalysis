# Frozen predictions — `TROPICAL-SEMAEV-20261223`

All predictions are `[pcc:unverified]` and were fixed before candidate outcomes.

- **P1 ideal exactness:** full and tropical shift generators define the same ideal because the unshifted S5 polynomial is retained and all additional generators are multiples of it. Completed F4 maps therefore match direct grid; timeouts or undetermined cells remain failures `[pcc:unverified]`.
- **P2 target dependence:** p-adic holes from zero coefficients change the bounded integral tropical-compatible shift set on at least one pair of distinct valid targets. The all-zero-valuation null arm separates this effect from support-only filtering.
- **P3 nonconvexity:** at least one selected set has a midpoint-hole witness. If P3 fails, the result is `no_nonconvex_family_observed`, even if some rows disappear.
- **P4 matrix/work:** graph, support, shift, saturation, and extraction overhead prevents the simultaneous 10% realized-matrix and strict complete-work gates on at least one cell. Pre-elimination row reductions without realized F4 matrix reductions are insufficient.
- **P5 cell-screen barrier:** the diagnostic tropical cell screen loses at least one exact finite-field root on the planted or natural panel, demonstrating that valued-lift tropical compatibility cannot be used as an exact finite-field root filter without an additional lift theorem.
- **P6 controls:** direct and completed shift arms retain the planted relation; off-curve, wrong-field, and invalid-valuation mutations are rejected; the synthetic nonconvex and singleton-minimum controls are decided.
- **Decision:** P1/P2/P3/P6 are construction and instrument checks, not a speedup `[pcc:unverified]`. Escalation additionally requires the full matrix/work gate on every realized-matrix cell and both held-out replicates. Any root mismatch, missing censor, absent nonconvex witness, or complete-work increase blocks escalation.
