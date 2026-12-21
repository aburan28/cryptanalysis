# Pre-Registered Predictions (`ZS4-PADE-NODE-DEGREE-20261221`)

Frozen before any experiment code or measurement on branch `research/zhang-zs4-pade-nodes-20261221` `[pcc:unverified]`.

- **P1 (100% exact `t = 0` recovery parity):** Across all `42` `(p, rep, Y)` cells (`p in {1009, 4099, 16411}`, `rep in {0, 1}`, `Y in {4, 6, 8, 12, 16, 24, 32}`), direct `E_0` elliptic-net evaluation, affine Weierstrass scalar multiplication `[v]P_0`, symbolic `F_p(t)` evaluation `Num(0)/Den(0)`, shifted-jet Padé / Berlekamp–Massey reconstruction at `N = N_bm(Y)`, and multipoint Lagrange / Cauchy–Padé reconstruction on every non-exhausted `F_p` cell agree 100% (`0` mismatches) `[pcc:unverified]`.
- **P2 (Quadratic `Theta(Y^2)` single-term elliptic-net degree):** For every `(p, rep)` pair, `deg_t(bar_W_Y(t))` of a single net term `[Y]P_t` equals `floor((Y^2 - 1) / 4)` (`3, 8, 15, 35, 63, 143, 255` across `Y = 4..32`), with OLS log-log slope over `Y in {8, 12, 16, 24, 32}` inside `[1.85, 2.15]`, and single-term rational quotient `N_pade(Y)` (Arm C) also inside `[1.85, 2.15]` `[pcc:unverified]`.
- **P3 (Sphere-sum node growth — no collapse to `O(Y)`, LCM keeps `N_pade(Y)` at least `Theta(Y^2)`):**
  - **Arm A (`poly-reg-omega`, cleared-denominator regularised sum):** Both `N_poly(Y)` and optimal-split `N_pade_opt(Y)` equal `Y^2 / 2 + 1` (`9, 19, 33, 73, 129, 289, 513`), with OLS log-log slope over `Y in {8, 12, 16, 24, 32}` `>= 1.80` (inside `[1.85, 2.15]`) on every `(p, rep)` pair `[pcc:unverified]`.
  - **Arm B (`rat-net-quotient`, un-cleared rational elliptic-net sum):** Common-denominator LCM over coprime primitive division-polynomial factors prevents `O(Y)` denominator collapse and drives `N_bm(Y)` (all three primes) and multipoint `N_pade_mp(Y)` (`p = 16411` across `Y = 4..32`, and matching `N_bm(Y)` on every unexhausted cell of `p = 1009, 4099`) to grow with OLS log-log slope `>= 1.80` (specifically cubic `Theta(Y^3)`, inside `[2.70, 3.10]`), while multipoint polynomial Lagrange `N_poly_mp(Y)` fails to stabilize before exhausting the valid `F_p` node pool `[pcc:unverified]`.
- **P4 (Controls):** Synthetic `(2, 2)` rational positive control recovers `N_pade = 5` on all primes; PRNG-shuffled negative control produces `0` false stability plateaus; A/A replicate slope gap `|slope(rep=0) - slope(rep=1)| <= 0.10` on every arm and prime `[pcc:unverified]`.

## Falsifier

Either `N_pade(Y)` (`N_pade_opt`, `N_pade_bal`, `N_pade_mp`, or `N_bm`) or `N_poly(Y)` on Arm A or Arm B achieving exact `t = 0` recovery with OLS log-log slope `<= 1.25` in `Y` across `Y in {8, 12, 16, 24, 32}` on `>= 2` primes (with all controls passing) fires the falsifier and flags `linear-degree-weight` as an **OPEN SUB-EXPONENTIAL LEVER** `[pcc:unverified]`.
