# Pre-Registered Predictions (`M5-MOLIEN-SLOPE-20261221`)

Frozen before any measurement on branch `research/prime-m5-molien-slope-20261221` `[pcc:unverified]`.

- **P1 (`100%` three-way SAT/UNSAT bijection):** Across all `384` `(p, rep, stratum, m, |V|, target)` cells (`768` msolve runs), the unquotiented `point_level` system, the `S_m`-symmetric `molien_sym` quotient, and the exhaustive `binom(|V|, m)` distinct-abscissa Semaev oracle achieve `100%` (`384/384`) SAT/UNSAT agreement (`0` disagreements) `[pcc:unverified]`.
- **P2 (`S_m` Molien intercept reduction without special-stratum slope drop):** Passing from `point_level` to `molien_sym` lowers the first-Gröbner-basis maximum column count (`first_gb_max_cols`) by an intercept factor whose geometric mean sits in `[2.0, 12.0]` across `m in {2, 3}` (specifically `[2.0, 8.0]` averaged over `(m = 2, m = 3)`), while the OLS log-column growth slope `beta_col = d ln(first_gb_max_cols) / d |V|` over `|V| in {6, 12, 18, 24}` for each special stratum (`j0`, `j1728`, `full_e2`) agrees with `generic` within `+-15%` (`|beta_col(stratum) - beta_col(generic)| / beta_col(generic) <= 0.15`) at both `m = 2` and `m = 3` `[pcc:unverified]`.
- **P3 (solving-degree slope parity and controls):** The OLS solving-degree slope `beta_deg = d D / d |V|` over `|V| in {6, 12, 18, 24}` for `j0`, `j1728`, and `full_e2` agrees with `generic` within `+-15%` (`<= 10%` expected), all `Gamma`-orbit invariance checks pass with `0` violations, A/A replicate log-column slope differences are `<= 10%`, and the `32`-cell deterministic replay matches `sat`, `D`, and `first_gb_max_cols` in `32/32` cells `[pcc:unverified]`.

## Falsifier

Any special-`j` or 2-torsion stratum (`j0`, `j1728`, or `full_e2`) exhibiting a **`> 15%` lower** log-column growth slope (`beta_col`) **or** solving-degree growth slope (`beta_deg`) relative to `generic` under `molien_sym` (or `point_level`) at **both `m = 2` and `m = 3` across at least `2` primes** fires the falsifier and flags that curve stratum as an open **`WEAK-CLASS BREAKTHROUGH LEAD`** for prime-field index calculus `[pcc:unverified]`.
