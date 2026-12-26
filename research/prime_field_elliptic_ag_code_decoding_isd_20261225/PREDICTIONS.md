# Preregistered Predictions & Falsifiers (`EXP-PEAG-001`)

- **Study ID:** `EXP-PEAG-001` (`PRIME-ELLIPTIC-AG-CODE-DECODING-RADIUS-ISD-VS-SEMAEV-20261225`, Wave 81A)
- **Frozen Date:** `2026-12-25`
- **Status:** Frozen prior to implementation and measurement. All numeric predictions carry `[pcc:unverified]`.

## Predictions

1. **P1 (Panel 1 — Positive Control A: Elliptic AG Code Construction & Polynomial-Time Berlekamp–Welch Decoding):**
   - `32 / 32` (`100.0%`) explicit elliptic AG codes $C_L(B, k \cdot O)$ across `8` prime-order curves (`12..18b`) satisfy exact orthogonality `H * G^T == 0 mod p` with full rank `k` `[pcc:unverified]`.
   - `32 / 32` (`100.0%`) exhaustive small-code distance checks confirm exact near-MDS distance `d in {n - k, n - k + 1}` with exact match to zero-sum $k$-subset existence `[pcc:unverified]`.
   - Exact Berlekamp–Welch / Skorobogatov–Vlăduţ elliptic-AG error-locator decoding achieves `1,000 / 1,000` (`100.0%`) exact error recovery for random Hamming errors `1 <= t <= floor((n - k - 1)/2)` in polynomial time `O(n^3)` (empirical log-log ops exponent in `[2.3, 3.6]` across `n in {16, 24, 32, 48}`) `[pcc:unverified]`.

2. **P2 (Panel 2 — Positive Control B: Exact Abel–Jacobi Bijection for `w = 2, 3` & Dual Parity-Check Equivalence):**
   - Across `28` prime-order curves (`12..18b`), `5,600 / 5,600` (`100.0%`) `w = 2` tests and `5,600 / 5,600` (`100.0%`) `w = 3` tests confirm exact bijective equivalence between `w`-split relations `P_1 + ... + P_w == Q`, minimum-weight codewords of weight `n - w` (`n - 2` / `n - 3`) in `C_L(B \cup {-Q}, (w + 1) * O)`, and weight-`(w + 1)` zero-syndrome vectors in the dual code `C_L(B \cup {-Q}, (w + 1) * O)^perp` (`G_{w+1} e^T == 0 mod p`) `[pcc:unverified]`.

3. **P3 (Panel 3A — Decoding-Radius Wall Audit):**
   - On `252 / 252` (`100.0%`) `(curve, w, n)` instances (`28` curves, `w in {2, 3, 4}`, `n in {16, 32, 64}`), required dual codeword weight `w + 1` exceeds both unique-decoding radius `t_uniq = floor((d_perp - 1)/2)` and Johnson list-decoding radius `t_J = n_ext - sqrt(n_ext * (n_ext - d_perp))`, and punctured target weight `w` exceeds both `t_uniq^{(B)}` and `t_J^{(B)}` `[pcc:unverified]`.
   - Live Berlekamp–Welch bounded-distance decoding returns `0 / 84` nonzero codewords at `r = 0` and `0 / 84` weight-`w` relations at target `r = e_{-Q}`, contrasting with `1,000 / 1,000` (`100.0%`) recovery in `ag_bw_bounded_decoder_control` `[pcc:unverified]`.

4. **P4 (Panel 3B — Live Verified Prange/Stern ISD vs `S_3` IC vs Cold `W = 16` Pollard Rho, `28` curves `12..18b`):**
   - `140 / 140` (`100.0%`) live ECDLP solves across all `5` solver arms (`pollard_rho_neg_w16`, `pollard_rho_neg_w16_aa`, `ag_prange_isd_ic`, `ag_stern_isd_ic`, `direct_s3_m2_ic`) pass exact `[k_rec]G == Q` verification `[pcc:unverified]`.
   - `pollard_rho_neg_w16` scales at `alpha in [0.42, 0.58]` (with neutral A/A ratio in `[0.80, 1.25]`) and beats `ag_prange_isd_ic`, `ag_stern_isd_ic`, and `direct_s3_m2_ic` on `28 / 28` (`100.0%`) curves in `ops30` `[pcc:unverified]`.
   - `ag_prange_isd_ic`, `ag_stern_isd_ic`, and `direct_s3_m2_ic` all scale strictly above the `Omega(p^{2/3})` AM-GM floor with OLS `ops30` slopes `alpha >= 0.70` (specifically `~0.90..1.10` for full relation harvest + sparse Wiedemann `mod N`), losing to cold Pollard rho by `> 100x` in `ops30` by `18b` `[pcc:unverified]`.

5. **P5 (Core Lean 4 Formalization):**
   - `lean/EllipticAgCodeDecodingIsd.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 80` constructive proved theorems, `0 sorry`, zero external dependencies, and standard axioms only `[pcc:unverified]`.

## Falsifiers (Would Overturn the Obstruction Thesis)

- **F1 (Decoding-Radius Breach):** Any instance on prime-order `E(F_p)` (`w >= 2`, `n >= 5`) where a bounded-distance or Johnson list decoder centered at `r = 0` or target `r = e_{-Q}` recovers a genuine `w`-split relation without oracle knowledge of a nearby noisy codeword `[pcc:unverified]`.
- **F2 (Sub-Rho ISD Scaling):** Either `ag_prange_isd_ic` or `ag_stern_isd_ic` achieves an OLS `ops30` scaling slope `< 0.60` across `12..18b` or beats cold `W = 16` Pollard rho at `18b` `[pcc:unverified]`.

## Invalidation Criteria

- Any `H * G^T != 0` failure, near-MDS violation, or `< 100.0%` Berlekamp–Welch recovery inside `t <= floor((n - k - 1)/2)` in Panel 1.
- Any Abel–Jacobi primal or dual bijection mismatch (`< 100.0%`) in Panel 2.
- Any unverified live ECDLP recovery (`[k_rec]G != Q`) in Panel 3.
- Any `sorry` or non-standard axiom in `lean/EllipticAgCodeDecodingIsd.lean`.
