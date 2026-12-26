# Pre-Registered Predictions: PADIC-CANONICAL-CM-LIFT-20261222

Frozen prior to implementation and measurement.

1. **P1 (`p`-adic Canonical Lift Controls — `100%` Pass):**
   - Multivariate Newton iteration on `Phi_5(J_i, J_{i+1}) == 0 (mod p^3)` will converge in `2` steps (`p -> p^2 -> p^3`) on `32/32` ordinary curves across `p in {101, 257, 509, 1009}` and reproduce exact CM Hilbert `j`-invariants mod `p^3` on CM test reductions.
   - True `n`-torsion canonical eigenlifts `P_tilde^can = [((p^2)^{-1} mod n) * p^2] P_tilde` will satisfy `[n] P_tilde^can == O (mod p^3)` and `psi(P_tilde^can) == 0 (mod p^2)` (`0/0` formal-group kernel vanishing) on `100%` of trials, while planted coherent cyclic lifts `(G_star, [x] G_star)` will recover `x` on `100%` of trials, and anomalous `n = p` Smart/Satoh lifts will recover `x` on `100%` of trials.

2. **P2 (Blind Coordinate-Only Canonical Lifts — Zero Eigenlift Leakage, `|z| <= 3.0` Sigma):**
   - Because `Hom(Z / n Z, Z / p Z) = 0` for distinct primes `n != p` and `psi(Q_tilde_0 + k * T) = psi(Q_tilde_0) + k * n (mod p)` bijects the `p` lifts of `Q` uniformly onto `Z / p Z`, **all four** blind coordinate-only lift rules (`y_hensel`, `x_teichmuller`, `phi2_isogeny`, `min_padic_val`) will exhibit `psi`-ratio collision rates statistically indistinguishable from `1 / p` (`z <= 3.0` sigma across all cells and `delta_mi_bits ~ 0`).

3. **P3 (Small-`|D|` CM `Q`-Lift Curve Height vs Point Height Decoupling):**
   - Across `|D| in {7, 8, 11, 19, 43}` and `16–22` bits, the `Q`-curve coefficient bit-height `log2(max(|A_D|, |B_D|))` will remain strictly constant (`slope = 0.000` vs `log2 p`, `6–20` bits), eliminating generic LLL's `O(p^{2/3})` curve-height growth.
   - However, exact logarithmic naive height `h(x([k] P_0))` on `E_D(Q)` will grow quadratically as `k^2 * h_hat(P_0)`, so the fixed small-height `E_D(Q)` rational box `{|u| <= 64, 1 <= v <= 4}` has constant cardinality `O(1)` and its mod-`p` single-point smoothness probability will decay as `Theta(p^{-1})` (log-log slope near `-1.0` vs `log p`), forcing required `E_D(Q)` point height to scale exponentially in `log p`.

4. **P4 (Cold Blind CM `Q`-Lift DLP vs `cyclefree_pollard_rho` at `16–22` Bits):**
   - Both `cm_qlift_dlp` and `cyclefree_pollard_rho` will achieve `100%` (`320/320` each) verified `[x]G == Q` recovery `[pcc:unverified]`.
   - Because `cm_qlift_dlp` requires `m = 4` `(2, 2)` MITM relation collection + `O(M^3)` mod-`n` linear algebra (`Theta(n^{3/4})` total ops) whereas `cyclefree_pollard_rho` scales as `Theta(n^{1/2})`, `cm_qlift_dlp / cyclefree_pollard_rho` `ops30` and wall ratios will exceed `1.0` at `20–22` bits on all five discriminants `|D| in {7, 8, 11, 19, 43}`.

5. **P5 (Falsifier Outcome):**
   - Neither `F1` nor `F2` will fire (`falsifier_fired = false`, verdict `OBSTRUCTION_CONFIRMED`).
