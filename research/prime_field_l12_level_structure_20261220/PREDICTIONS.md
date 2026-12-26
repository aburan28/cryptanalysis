# Pre-Registered Predictions (`L12-LEVEL-STRUCTURE-20261220`)

Frozen before any measurement on branch `research/prime-l12-level-structure-20261220` `[pcc:unverified]`.

- **P1 (level-structure independence under Bonferroni correction):** Across all `M = 56` `(curve, N_div, feature)` chi-square tests (`4` ordinary prime-order curves over `p in {100003, 131071}`, `N_div in {3, 5, 7}`, `4,000` sampled targets per curve), no cell deviates from independence at Bonferroni-corrected `p_bonf < 0.01` (`[pcc:unverified]`).
- **P2 (planted positive control power):** Replacing `1_{S_3}(R)` by the mod-3 parity predicate `1_{x(R) mod 3 == 0}` on the same `4,000` targets per curve triggers `p_chi2 < 1e-6` (and `p_perm <= 0.001`) on `coord_mod_3` for all 4 curves, proving detection power (`[pcc:unverified]`).
- **P3 (calibration & verification):** Division-polynomial unit tests (`psi_3, psi_5, psi_7`) match exact `[3]P = O`, `[5]P = O`, `[7]P = O` with `0` mismatches; meet-in-the-middle `S_3` oracle matches brute-force triples with `0` mismatches; Otto harness `otto audit` passes with negative control inside band (`[pcc:unverified]`).

## Falsifier

A Bonferroni-significant (`p_bonf < 0.01`) deviation from independence replicating on `>= 2` curves for the same `(N_div, feature)` fires the falsifier and flags `L12` as an **OPEN BREAKTHROUGH LEAD** (`[pcc:unverified]`).
