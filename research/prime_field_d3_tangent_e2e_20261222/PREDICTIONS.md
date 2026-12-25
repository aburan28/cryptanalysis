# PREDICTIONS: D3-TANGENT-COVER-E2E-20261222

Frozen before implementation and measurement.

## P1 — Complete Blind Recovery Correctness
- On all `18/18` blind instances (`6` primes `q in {13, 19, 31, 61, 103, 199}`, `3` instances per prime), the complete `d = 3, g = 3` tangent cover DLP solver will achieve `100%` (`18/18`) exact blind recovery `[x_hat] G == Q` `[pcc:unverified]`.
- Both `cyclefree_pollard_rho` and `best_of_2_shared_pm` (`W = 16`) will also achieve `18/18` exact blind recovery `[pcc:unverified]`.

## P2 — End-to-End FPM vs. Relation-Scan Lower Bound
- Including factor-base setup, cubic-residue / cube-root extraction, divisor pullback / line-intersection factoring, and `2`-core `col_G`-pivot linear algebra mod `r` will raise the cover solver's total `FPM` dramatically above PR `#3347`'s relation-scan lower bound (by `>= 5x` at `q >= 61`) `[pcc:unverified]`.

## P3 — Pre-registered Falsifier Outcome
- **Prediction:** The pre-registered falsifier will be **NOT TRIGGERED / REFUTED** (`0` of `3` primes `q in {61, 103, 199}` beat `cyclefree_pollard_rho` in mean total cold `F_q` `FPM`), because the `O(B)` factor-base construction + `O(q)` pullback/cube-root checks + `O(B^2..B^3)` linear algebra strictly dominate `O(sqrt(r))` Pollard rho `[pcc:unverified]`.
- Even `best_of_2_shared_pm` (`W = 16`) will strictly beat the complete `d = 3` tangent cover DLP solver across `q >= 61` `[pcc:unverified]`.

## P4 — `F_{q^3}` Base-Field Obstruction
- For `100%` of tested ordinary curves `E / F_{q^3}` with `j(E) not in F_q` (`q in {7, 13, 19}`), the tangent cover `C : z^3 = ell_tan(x, y)` has defining line coefficients `(lam, c_0)` strictly outside `F_q`, confirming it is defined over `F_{q^3}` rather than `F_q` and therefore does NOT produce a genus-3 curve over `F_q` without Weil descent `[pcc:unverified]`.

## P5 — Lean 4 Pushforward Preservation
- The norm/pushforward homomorphism `pi_* (sum [P_k]) = sum [pi(P_k)]` preserves discrete-log linear relations modulo `r` unconditionally (proven in Lean 4 with `0 sorry` and standard axioms only) `[pcc:unverified]`.
