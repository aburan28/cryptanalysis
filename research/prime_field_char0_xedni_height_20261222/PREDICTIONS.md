# Pre-Registered Predictions: CHAR0-XEDNI-HEIGHT-20261222

These predictions are frozen prior to implementing or running the experiment.

1. **P1 (Coefficient height scaling — `random_lll_lift` vs `small_coeff_q_lift`):**
   - For `random_lll_lift`, the `3D` LLL congruence lift (`A == u*a, B == u*b mod p`) will produce `max(|A|, |B|, |u|)` scaling as `Theta(p^{2/3})` (fitted log-log slope in `[0.55, 0.78]`), while the direct `2D` centered lift scales as `Theta(p)` (slope in `[0.85, 1.10]`).
   - For `small_coeff_q_lift`, coefficient height remains `O(1)` (`|A|, |B| <= 20`).

2. **P2 (Relation smoothness excess `kappa`):**
   - `random_lll_lift` will yield `kappa` near `1.0` (well below `2.0`) for both `m = 2` and `m = 3` across all `p >= 4099`, matching `generic_mod_p_null`.
   - `small_coeff_q_lift` may show modest excess `m = 3` smoothness at small `p` strictly due to *pre-existing* true `E(Q)` collinear triples reducing mod `p`, NOT from enhanced accidental mod-`p` collisions. The non-`Q`-integral (accidental mod-`p`) collision rate will match `generic_mod_p_null` (`O(p^{-1})`).

3. **P3 (Global `Q`-integral relation fraction):**
   - On `small_coeff_q_lift`, the fraction of `m = 3` mod-`p` relations that are genuinely `Q`-integral will increase toward `1.0` as `p` grows from `1009` to `65537`, because true `E(Q)` relations persist at every prime while accidental mod-`p` collisions decay as `O(p^{-1})`.

4. **P4 (Cost vs `cyclefree_pollard_rho`):**
   - Total charged `F_p` operations for blind relation search + LLL lift will exceed `cyclefree_pollard_rho` at `p >= 16411` on all strata.

5. **P5 (Controls):**
   - Planted positive control passes on `4/4` (`100%`) primes.
   - A/A replicate control yields `kappa_AA` close to `1.0` at every prime.
