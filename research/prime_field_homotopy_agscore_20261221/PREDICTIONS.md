# Pre-Registered Predictions (`HOMOTOPY-AND-AGSCORE-SEMAEV-20261221`)

Frozen before writing any Rust or Lean code on branch `research/prime-homotopy-agscore-20261221` `[pcc:unverified]`.

- **P1 (Fixed-base & formal cusp-series obstructions, `G33-004` Part A-i):**
  Across all `20` `(p, |V|)` cells (`p in {101, 151, 1009, 16411, 65537}`, `|V| in {8, 16, 24, 32}`), `0` fixed factor-base triples satisfy `S_3(x_1, x_2, x_3; t a, t b) == 0` identically in `t` (`a != 0`); `100%` of QR-admissible non-degenerate pairs lift via Newton iteration to satisfy `S_3(x_1, x_2, x_3(t); t a, t b) == 0 (mod t^K)` at `K in {8, 16, 32, 64}` (while hitting exact `t^p` zero-denominator obstruction at `K = p + 1` on `p in {101, 151}`), yet truncated evaluation `x_3(1) = sum_{k < K} c_k mod p` matches a true `E_1(F_p)` chord abscissa on `< 5%` of lifted branches for `p >= 1009` `[pcc:unverified]`.

- **P2 (Moving-coordinate cover continuation vs direct point-join, `G33-004` Part A-ii):**
  On `A2_moving_interp_homotopy`, `t = 0` additive `G_a` hits (`u_i + u_j = u_k`) do not enrich `t = 1` smooth relations above the random `O(|V| / p)` smooth rate, and every moving-cover continuation mode (`M >= 1` finite-field predictor-corrector steps or algebraic branch continuation) incurs strictly higher charged `F_p` operations per valid `E_1(F_p)` target relation (`>= 3.0x` across `p in {1009, 16411, 65537}`) than `A0_direct_join` `[pcc:unverified]`.

- **P3 (Rational `t = s^2` cusp-section positive control & subgroup confinement, `G33-004` Part A-ii):**
  On `A3_moving_rational_s2`, `100%` of planted section relations `[i] Q_0(s) + [j] Q_0(s) = [i + j] Q_0(s)` and `Q_0(s) + Q_1(s)` specialize without cancellation to valid `E_1(F_p)` relations at `s = 1` across `p in {101, 151, 1009, 16411, 65537}`, rational abscissa degree grows quadratically (`deg_s x([k] Q_0(s)) >= k^2 - 1`), and charged polynomial continuation/evaluation operations exceed `A0_direct_join` by `>= 5.0x` per branch while yielding `0` novel relations outside the known section subgroup `[pcc:unverified]`.

- **P4 (`F_{101}` AG calibration & oracle-posterior positive control, `G33-001` Part B):**
  On the `p = 101`, `r = 107` prime-order calibration curve, exactly `53` of the `100` nonzero line slopes in `L(3 O - (-R))` split into two `E(F_{101})` rational points (`47` do not split), and any interpolant vanishing on all passing line words has `>= 101` message roots (`>= p` across `p in {101, 257, 1009, 4099}`) `[pcc:unverified]`. Simultaneously, `B4_oracle_posterior` (`D_w = 11`, `l = 3`, strict score `12 > 11`) recovers `100%` (`64/64`) of planted `m = 3` relations across all `16` `(p, |V|)` cells `[pcc:unverified]`.

- **P5 (Public non-histogram AG scores vs direct point-join, `G33-001` Part B):**
  Across all held-out cells (`p in {257, 1009, 4099}`, `n = |V| in {12, 16, 24, 32}`), `B3_uniform_gs` achieves `0` strict-score `m = 3` relations (`m_{-R} + 3 m_i <= D_w`), and both `B1_quad_char_semaev` and `B2_weierstrass_proximity` incur `>= 10.0x` more total charged `F_p` operations per valid relation (interpolation + root extraction + source verification, or infinite when `0` strict relations are found) than `B0_direct_join` `[pcc:unverified]`.

- **P6 (A/A instrumentation stability & formal verification):**
  Independent A/A replicate streams (`stream 1` vs `stream 0`) for `A0_direct_join` and `B0_direct_join` agree in mean charged `F_p` operations per target within `<= 5%` (`|effect| <= 50,000 ppm`), and `lean/HomotopyAgScore.lean` builds under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only `[pcc:unverified]`.

## Pre-Registered Falsifier

The falsifier fires (reopening `G33-004` or `G33-001`) if and only if either:
1. Any precommitted moving-coordinate `t`-homotopy cover achieves valid endpoint `E_1(F_p)` target relations at `< 1.0x` charged `F_p` operations per relation relative to `A0_direct_join` across `p = 1009..65537`, OR
2. Any public non-oracle AG reliability score (`B1_quad_char_semaev`, `B2_weierstrass_proximity`, or `B3_uniform_gs`) achieves positive strict-score relation yield AND `< 1.0x` total charged `F_p` operations per valid relation relative to `B0_direct_join` on held-out primes `p >= 257` `[pcc:unverified]`.
