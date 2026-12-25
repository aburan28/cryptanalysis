# Pre-Registered Predictions (`L10-DECODER-TRANSPORT-20261220`)

Frozen before any implementation or measurement on branch `research/prime-l10-decoder-transport-20261220` `[pcc:unverified]`.

- **P1 (Group-op bijection invariance):** Across all curve models (`mont_e0`, `ed_e0`) and across the 2-isogeny chain (`sw_e1`, `sw_e2`), the charged `m = 3` MITM group-operation cost ratio `group_ops(arm) / group_ops(sw_e0)` is exactly `1.000` (`1.000000`) on every `(p, curve_idx)` cell `[pcc:unverified]`.
- **P2 (Field-op constant-factor bound):** Across all curve models (`mont_e0`, `ed_e0`) and 2-isogenous curves (`sw_e1`, `sw_e2`), the end-to-end charged `weighted_fops` ratio `weighted_fops(arm) / weighted_fops(sw_e0)` reflects only the known constant-factor addition-formula cost and stays within `[0.55, 1.50]` on every `(p, curve_idx)` cell — no `>= 2.0x` end-to-end breakthrough `[pcc:unverified]`.

## Falsifier

Any curve model or 2-isogenous curve that is `>= 2.0x` cheaper (`weighted_fops(arm) / weighted_fops(sw_e0) <= 0.50`) in charged field operations end-to-end, with all homomorphism and decomposition-parity controls passing, fires the falsifier and must be flagged as an **OPEN LEAD**.
