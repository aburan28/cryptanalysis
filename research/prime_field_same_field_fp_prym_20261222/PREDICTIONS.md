# Predictions: SAME-FIELD-FP-PRYM-GLUING-20261222

Date: 2026-12-22
Status: **FROZEN** before implementation and measurement.

## P1 — Pre-registered Falsifier Verdict (Same-Field `g = 2, 3` vs `cyclefree_pollard_rho`)
- **Prediction:** Falsifier **NOT triggered** (`falsifier_triggered = false`). Neither `hlp_g2_prym` nor `ciani_g3_diem` will achieve `local_slope_17_19 < 0.50` or beat `cyclefree_pollard_rho` (`W = 16`) in pooled cold `ops30` or wall-clock `ns/solve` at `p = 524287` (`c19`).
- **Mechanism:** Over the **same prime field `F_p`** (`n = 1`, no base subfield `F_q`), `#C_2(F_p) = p + 1 + O(sqrt(p))` and `#Q_3(F_p) = p + 1 + O(sqrt(p))`. Even though `phi_{2,*}` (`g = 2`) and `pi_{X,*}` (`g = 3`) completely eliminate `E'` and `E''` unknowns (`0` auxiliary columns) and fold `4` cover points into `1` `E`-column, both residual degree-2 polynomials (`u(X)` in Cantor reduction and `q_L(X)` on Diem secant lines) split over `k = Theta(p^{1/2})` columns with probability `Theta(k^2 / p^2) = Theta(1 / p)`, forcing `Theta(p^2 / k) = Theta(p^{3/2})` trials per solve (and `>= Omega(p^{4/3})` or `Omega(p)` even at unconstrained `k = Theta(p^{2/3})` or `Theta(p)`).

## P2 — Local & OLS Scaling Exponents Across All Four Arms (`13..19` bits)
- **Prediction:** At the top prime rung (`17 -> 19` bits) and across `13..19` bits:
  - `cyclefree_pollard_rho` (`W = 16`): steady-state walk steps scale as `Theta(p^{0.50})` (cold `ops30` slope `< 0.55`, buffered below `0.50` at small `p` by fixed `32`-branch setup).
  - `ec_m5_ic` (`m = 5` `(3,2)`-MITM on `E(F_p)`): `ops30` slope `~ 0.70–0.90` (asymptotic `4/5 = 0.80`).
  - `hlp_g2_prym` and `ciani_g3_diem` (with `k = round(0.40 * sqrt(r))`): `ops30` slope **`~ 1.35–1.60`** (asymptotic `3/2 = 1.50` under `k = Theta(p^{1/2})`), strictly above `1.00` and more than `2.5x` steeper than `0.50`.

## P3 — `pi_*` Pushforward Rank Restoration & Involutive Collapse (cf. PR `#3276`)
- **Prediction:**
  - Every completely split secant line from the **involutive pencils** (`sigma_X`-invariant `y = y_0`, `sigma_Y`-invariant `x = x_0`, `sigma_Z`-invariant `y = m x`) collapses under `pi_{X,*} : Div^0(Q_3) -> E(F_p)` to trivial `0 = 0` mod `r` (`sym_surviving_rank == 0` at all four primes).
  - Breaking Klein-four symmetry with **asymmetric non-involutive secant lines** (`y = m x + c_0`, `m != 0, c_0 != 0`) completely eliminates rank collapse and achieves **full factor-base rank `asym_surviving_rank == fb_k`** (`100%` of the `k` `E(F_p)[r]` columns, with `0` `E' x E''` columns) at all four primes.

## P4 — Quadratic Smoothness Scaling (`p_smooth ~ c * k^2 / p^2`)
- **Prediction:** For both `hlp_g2_prym` and `ciani_g3_diem` with `k = round(0.40 * sqrt(r))`, empirical smoothness probability `relations / trials` drops by `~ 4x` per `+2`-bit prime step (`p -> 4 p`, `k -> 2 k`, `k^2 / p^2 -> (1/4) * k^2 / p^2`, slope vs `log p` `~ -1.0`).

## P5 — Exact Blind Recovery & Stream A / A' Consistency
- **Prediction:** `192 / 192` (`100.0%`) blind solves across all `32` `(curve, arm, stream)` cells return `x` satisfying `[x]G == Q`, and Stream `A` vs Stream `A'` mean `ops30` agree within `< 35%` relative sampling variation per cell.
