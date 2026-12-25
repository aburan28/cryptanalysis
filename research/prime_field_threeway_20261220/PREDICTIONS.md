# Pre-Registered Predictions (`THREEWAY-20261220`)

Frozen before any measurement on branch `research/prime-threeway-20261220` `[pcc:unverified]`.

- **P1 (Generic k-SUM vs structural algebraic per-relation cost):** Family 3 (generic non-IC k-SUM / MITM pair table at `B = 2d = 12, m = 4`) is cheaper per exact decomposition (`cold_ops_per_target` and `amortized_ops_per_target`) than Family 1 (structural algebraic split-graph `m = 4` pair-shift `qq-horner-pseudogcd`) on `10/10` ordinary prime-order instances, under both unweighted `charged_field_ops` and inversion-weighted `weighted_field_ops` `[pcc:unverified]`.
- **P2 (Descent / cover / weak-class applicability):** Family 2 (descent / cover / weak-class eligibility screen) fires on `0/10` ordinary prime-order instances (`10/10` ineligible), while flagging `100%` of planted weak-class control curves in unit tests `[pcc:unverified]`.
- **P3 (End-to-end Pollard rho vs decomposition-based arms):** Matched plain Teske-Brent Pollard rho (`solve_rho_plain_brent`, 20-partition additive walk, no negation map) is cheaper end-to-end (`rho_ops_per_target`) than all decomposition-based arms (`ic_e2e_lower_bound` and even single-target `cold_ops_per_target` of Family 1) on `10/10` ordinary prime-order instances `[pcc:unverified]`.
- **P4 (Controls & A/A parity):** `0` witness verification failures, `100/100` exact Pollard rho scalar recoveries, `0` algebraic-vs-table bijection mismatches on small `d`, and exact A/A parity (`aa_ratio = 1.0000`) between Family 3 and Family 3 A/A `[pcc:unverified]`.

## Falsifier

Family 1 (structural algebraic) or Family 2 (descent/cover) achieving lower `cold_ops_per_target` than Family 3 (generic k-SUM) on `>= 2` of the 10 ordinary instances fires the falsifier and must be reported as an open lead.
