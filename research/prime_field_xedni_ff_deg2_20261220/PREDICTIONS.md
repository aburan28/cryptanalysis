# Pre-Registered Predictions (`XEDNI-FF-DEG2-20261220`)

Frozen before any measurement on branch `research/prime-xedni-ff-deg2-20261220` `[pcc:unverified]`.

- **P1 (baseline & nonlinear deg-2 prescribed-fibre exponent):** Arm A (`linear-prescribed`) and Arm B (`deg2-bounded-b`, prescribed `t_0 = 0`) both have exact probability `p^-3` at every prime `p in {5, 7, 11, 13}`, giving `alpha_hat` in `[2.99, 3.01]` `[pcc:unverified]`.
- **P2 (existential single-parameter fibre exponent):** Arm A (`linear-existential`) and Arm B (`deg2-bounded-b`, existential `t_0 in F_p`) both have `alpha_hat` in `[1.80, 2.20]` over `p in {5, 7, 11, 13}` `[pcc:unverified]`.
- **P3 (two-section Xedni degree-1 and degree-2 exponents):** Arm C (`two-section-deg1`, `p in {5, 7, 11, 13, 17, 19, 23, 29}`) and Arm D (`two-section-deg2`, `p in {5, 7, 11, 13, 17, 19, 23}`) both have `alpha_hat` in `[0.80, 1.25]` (consistent with derived codimension `1`) `[pcc:unverified]`.
- **P4 (two-parameter dimension-surplus surface):** Arm E (`two-param-surplus`, `p in {5, 7, 11, 13}`) has `alpha_hat` in `[2.99, 3.01]` for prescribed `(0, 0)` and in `[0.85, 1.15]` for existential `(t_0, s_0) in F_p^2` `[pcc:unverified]`.
- **P5 (no sub-1/2 family & all controls pass):** Every arm has `alpha_hat >= 0.85` (never `< 0.5`), `0` identity violations, positive control `alpha_hat` in `[0.95, 1.05]`, A/A gap `<= 0.15` on every arm, and `0` mismatches against brute-force cross-checks `[pcc:unverified]`.

## Falsifier

Any arm achieving `alpha_hat < 0.5` with all controls passing fires the falsifier and reopens `LEAD-TRF-function-field-xedni-lift` as an open lead.
