# Predictions — `PRIME-FIELD-CENTENNIAL-20261222`

Frozen prior to writing the Lean 4 proofs, Rust checker, and synthesis report. All empirical quantities are tagged `[pcc:unverified]`.

- **P1 (Exponent Hierarchy):** Rational exponent arithmetic proves strictly `1/2 < 3/5 < 2/3 < 1`, placing birthday/rho (`1/2`) strictly below `m=5` 3-sum table build (`3/5`), Ciani (`2/3`), and linear scan (`1`) `[pcc:unverified]`.
- **P2 (secp256k1 `W`-Threshold):** Under the additive per-step cost model `t_step(k, W) = a + b/W`, if step-saving ratio `r < 1` and extra candidate cost `delta_a > 0`, there is a sharp batch-width threshold beyond which `r * t_step(k, W) >= t_step(1, W)` — matching the empirical `W=16` (`0.9875x`) vs `W=1024` (`1.2637x`) reversal in `#3368` `[pcc:unverified]`.
- **P3 (Completing-the-Square Hybrid Penalty):** In a hybrid DP+IC solver, splitting step effort across DP walk and factor-base lookup strictly incurs a quadratic-sum / completing-the-square penalty whenever lookup overhead is positive, matching the `#3366` negative result `[pcc:unverified]`.
- **P4 (Sub-Rho Count):** Across the entire audited campaign window `#3135–#3374` (`240` PRs `[pcc:unverified]`), the count of verified sub-rho prime-order ECDLP algorithms is exactly `0` `[pcc:unverified]`.
- **P5 (Audit & Lean Integrity):** `22/22` `research/*` PRs in `#3350–#3374` report passing Otto audit status, and the `18` PR bodies stating explicit Lean 4 theorem counts sum to `184` theorems `[pcc:unverified]`.
