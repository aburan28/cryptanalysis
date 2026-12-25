# Pre-Registered Predictions: WAGNER-KTREE-O2-VARIANCE-20261221

Frozen before any Rust or Lean 4 implementation or measurement.

1. **P1 (Meter calibration — positive control):**
   `planted_log_mod_M_control` will show `W_cond_unb` close to `M/2 - 1` (within `±0.25`)
   and `I_cond_mm` close to `log2(M) - 1` bits across all `p` and `M` on unrestricted pairs,
   and `W_nonwrap = M - 1` with `I_nonwrap = log2(M)` bits on non-wrapping pairs
   (`log_G(P) + log_G(Q) < r`).

2. **P2 (Meter calibration — negative control):**
   `uniform_random_null` will show `|W_cond_unb| < 0.03` and `I_cond_mm < 0.02` bits across
   all `(p, M)`.

3. **P3 (Public coordinate-only filters — small variance):**
   All five public coordinate-only filters (`x_mod_M`, `y_parity_x_bucket`,
   `legendre_x_chain` evaluated at `M_eff = min(M, 8)`, `slope_chord_hash`, `x_high_bits`)
   will exhibit `W_cond_unb < 0.05` and `I_cond_mm < 0.05` bits at `p = 262147`, consistent
   with Weil/equidistribution decay rather than persistent sum-compatibility.

4. **P4 (No sub-rho gain on charged 4-list join):**
   On all three benchmark primes `p in {4099, 16411, 65537}`, `wagner_x_high_bits` will NOT
   beat `cyclefree_pollard_rho` in mean total `F_p` operations, whereas
   `wagner_planted_log_mod_M_control` will show a pronounced filter reduction relative to
   `wagner_x_high_bits`.

5. **P5 (Exact Lean 4 theorems):**
   Core Lean 4 (no Mathlib) will prove:
   - Discrete Cauchy-Schwarz / variance non-negativity: `M * sum c_i^2 >= (sum c_i)^2`
     with equality iff all `c_i` are equal.
   - Homomorphism obstruction: for any prime `r` and `M` with `gcd(r, M) = 1`, every
     additive homomorphism `phi : Z/r Z -> Z/M Z` is identically zero.
