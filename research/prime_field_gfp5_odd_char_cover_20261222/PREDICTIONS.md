# PREDICTIONS — GFP5-ODD-CHAR-COVER-20261222

**Status:** FROZEN before implementation and measurement (Commit 1)
**Standing:** `[pcc:unverified]` (zero `PCC-*` IDs minted)

## Primary Falsifier

- **`gfp5_cover_or_jv_beats_rho`**: Triggered iff (a) `>= 1 / 100` non-subfield ordinary curves `E/F_{p^5}` (`p in {7, 11, 13, 17, 19}`) has reducible `P_W(T) = T^{10} - t T^5 + p^5` over `Q`, **OR** (b) at `p = 11` on Stream A median, `ic_total_fpm / rho_fpm < 1.0`.
- **Expected outcome:** **NOT TRIGGERED** (`0 / 100` reducible non-subfield curves; `ic_total_fpm / rho_fpm > 1.0` at `p = 11`).

## Secondary Diagnostic Predictions

| ID | Metric | Predicted Band / Condition | Rationale |
|---|---|---|---|
| **P1** | Part A `P_W(T)` irreducibility (non-subfield) & reducibility (planted subfield) | `100 / 100` non-subfield irreducible; `20 / 20` planted subfield reducible | Capelli's theorem for prime degree 5: `T^{10} - t T^5 + p^5` splits iff `alpha = beta^5` in `Q(sqrt(t^2 - 4p^5))`. |
| **P2** | Part B empirical 4-sum splitting probability `p * Pr[4-split]` on `E(F_{p^5})` | `[0.5/24, 2.0/24]` (`[0.0208, 0.0833]`) for `p in {5, 7, 11}` | `|F_half| ~ p/2`, `4`-multisets `~ p^4 / 24`, group size `~ p^5` -> `Pr ~ 1/(24 p)`. |
| **P3** | Part B empirical 5-sum splitting probability `Pr[5-split]` on `E(F_{p^5})` | `[0.5/120, 2.0/120]` (`[0.0042, 0.0167]`) for `p in {5, 7}` | `5`-multisets `~ p^5 / 120`, group size `~ p^5` -> `Pr ~ 1/120`. |
| **P4** | Exact `[x]G == Q` verification | `100%` (`60 / 60` Stream A + A' solves per solver, plus `3 / 3` planted controls) | Hard correctness gate. |
| **P5** | A/A replicate stability (Stream A vs Stream A' median `rho_fpm` ratio) | `[0.5, 2.0]` for each `p in {5, 7, 11}` | Small-sample (n=5) Poisson spread in Pollard rho walk lengths. |
| **P6** | Part C JV `(n-1)` break-even `C_pdp4` threshold at `p = 2^64 - 2^32 + 1` | `2^{160} / (24 p^2) in [2^{27}, 2^{28}]` (`~2^{27.42}` ops) | Exact arithmetic: `24 * (2^64 - 2^32 + 1)^2 ≈ 2^{132.58}`. |
