# Pre-registered Predictions: CHEON-AUXIN-FRONTIER-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 exact recovery & runtime (`660 / 660` solves):**
   - Every single Panel 1 E2E solve (`660 / 660`, `100.0%`) across all `15` verified ordinary prime-order Short Weierstrass curves (`24b, 28b, 32b, 36b, 40b`) will recover exact `x_rec == x_true` satisfying `[x_rec]P == Q` in `< 35 s` total release runtime (well below the `40 s` budget).
   - Both independent arithmetic routes for `H-AUXIN-a86953` (`EXP-AUXIN-25a29a`, 56-bit `d = 65536`) will agree identically on `stage2_steps = 512 = 2^9`, all six signed gaps, both gain fractions (`9984/4375`, `119808/4375`), and both null squares.

2. **Panel 1 Cheon `r - 1`, `r + 1`, and CRT scaling vs cold Pollard rho:**
   - On `planted_r_minus_1` (`d = 65536` at `32b..40b`), both DP-Stage-1 (`cheon_rm1_dp_d_half`) and BSGS-Stage-1 (`cheon_rm1_bsgs_d_half`) will match `c * (sqrt((r - 1)/d) + sqrt(d))` with `c in [0.9, 3.0]` (DP using substantially fewer stored entries than BSGS while paying `~1.2x–2.0x` more Stage-1 steps), achieving multi-fold EC `ops30` speedup over matched `W = 16` `cyclefree_pollard_rho` at `36b..40b` ONLY because `[x^d]P` is supplied.
   - Supplied-input CRT composition (`cheon_rm1_crt_composed`) will achieve `100%` exact recovery and track `sqrt(r/(d_1 d_2)) + sqrt(d_1) + sqrt(d_2)`, reducing Stage-2 work relative to monolithic `sqrt(d_1 d_2)` and yielding a fitted log-log scaling exponent `~0.24–0.32` across `24b..40b`.
   - On `planted_r_plus_1` (`d ≈ r^{1/3}` with `2d` auxiliary inputs `[x^i]P`), both `cheon_rp1_dp` and `cheon_rp1_bsgs` will achieve `100%` recovery and match `c * (sqrt((r + 1)/d) + d)` with fitted scaling exponent `~0.33` (vs `~0.50` for matched cold `cyclefree_pollard_rho`).
   - On `safe_prime_null` (`r = 2q + 1`), both `cheon_rm1_null_d2` and `cheon_rm1_null_d1_cold` will exhibit scaling exponent `~0.50` and degenerate to **`>= 1.0x` (in fact `> 4x`) MORE `ops30`** than `W = 16` `cyclefree_pollard_rho` because each Cheon step costs multiple EC operations while no medium divisor exists.

3. **Panel 2 deployed-curve `r ± 1` census & supply-capped frontier (`8` curves):**
   - All `16` branches (`8` curves × `{r - 1, r + 1}`) will pass exact `BigUint` product verification (`prod p_i^{e_i} * cofactor == r ± 1`) and 40-base Miller–Rabin primality/compositeness certification; both field-prime negative controls (`2^{255} - 19`, `2^{256} - 2^{32} - 977`) will be rejected prior to factoring; all planted/inert controls will pass.
   - At **`D_max = 1` (cold plain ECDLP / ECDSA / EdDSA)**, all `8 / 8` deployed curves will have **`0.0000` bits gain** (`E_bits(r, 1) == 0.5 * log2(r)`).
   - Pairing-friendly curves with deliberate power-of-two `r - 1` smoothness (`BLS12-381` with `2^{32} | r - 1`, `BN254` with `2^{28} | r - 1`) will show the sharpest supply-conditional drops (`~14` bits at `D_max = 2^{28}`, `~16` bits on `BLS12-381` at `D_max = 2^{32}`), strictly conditional on releasing degree-`d` auxiliary powers `[x^d]P`; non-pairing curves (`secp256k1`, `P-256`, `Curve25519`, `P-384`, `Ed448`, `P-521`) will show zero cold gain and only protocol-conditional drops under large hypothetical supply caps.
   - `FALSIFIER-CHEON-COLD-OR-UNCAPPED-WIN` will **NOT** trigger (`falsifier_triggered = false`).

4. **Panel 3 Lean 4 formalization (`lean/CheonAuxinFrontier.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 24` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
