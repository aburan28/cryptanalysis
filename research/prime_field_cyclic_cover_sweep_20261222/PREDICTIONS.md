# PREDICTIONS: CYCLIC-COVER-GENUS-SWEEP-20261222

Pre-registered predictions written before running any code `[pcc:unverified]`.

## P1 — Minimal Genus Floors (Exact Arithmetic)
For connected tame cyclic Galois covers `C -> E` of an elliptic curve (`g(E) = 1`, `gcd(d, p) = 1`):
- `d = 2`: minimal `r = 2`, `g_min = 2`, `E_IC = 1.0000` `[pcc:unverified]`.
- `d = 3`: minimal `r = 2` (profile `[1, 2]`), `g_min = 3`, `E_IC = 1.3333` `[pcc:unverified]`.
- `d = 4` (cyclic): minimal `r = 2` (profile `[1, 3]`), `g_min = 4`, `E_IC = 1.5000` `[pcc:unverified]`.
- `d = 5`: minimal `r = 2` (profiles `[1, 4]`, `[2, 3]`), `g_min = 5`, `E_IC = 1.6000` `[pcc:unverified]`.

## P2 — Exponent Comparison vs Generic Rho (`rho = n / 2`)
- At `n = 2` (`rho = 1.0`): NO `d in {2, 3, 4, 5}` satisfies `2 - 2/g_min < 1.0` `[pcc:unverified]`.
- At `n = 3` (`rho = 1.5`): `d = 2` (`1.0 < 1.5`) and `d = 3` (`1.3333 < 1.5`) satisfy `2 - 2/g_min < 1.5`; `d = 4` (`1.5 = 1.5`) ties and does NOT win; `d = 5` (`1.6 > 1.5`) loses `[pcc:unverified]`.
- At `n = 4` (`rho = 2.0`) and `n = 5` (`rho = 2.5`): ALL finite genera satisfy `2 - 2/g_min < n/2` asymptotically, so the density of admissible curves is governed by `d | (q^n - 1)` and `d | #E(F_{q^n})` (typically ~37%-50% when `d | (q^n - 1)`) `[pcc:unverified]`.

## P3 — Falsifier Prediction
- Branch 1 of the pre-registered falsifier (`>= 10%` of ordinary non-special curves at `n in {3, 4, 5}` satisfy `2 - 2/g < n/2` for `d in {3, 4, 5}`) is predicted to **TRIGGER** on the bare `F_{q^n}`-rationality condition (e.g., at `n = 3` for `d = 3` when `3 | (q^3 - 1)`, and at `n = 4, 5` for `d in {3, 4, 5}` whenever `d | (q^n - 1)`), even though the cover's large constant factor and `F_q`-descent obstruction prevent practical speedup `[pcc:unverified]`.
- Branch 2 of the pre-registered falsifier (cold `F_q` FPM beating `cyclefree_pollard_rho` at `q >= 13`) is predicted **NOT** to trigger: constructing and checking `d = 3` cover relations costs strictly more `F_q` multiplications than `cyclefree_pollard_rho` at `q >= 13` `[pcc:unverified]`.

## P4 — `L`-Polynomial Factorization
For every explicitly constructed `d = 3` cyclic cover `C -> E` (`g = 3` tangent cover, `g = 4` secant cover) over `F_q` (`q in {7, 13, 19}`), `P_E(T)` will divide `P_C(T)` exactly in `Z[T]` and all quotient roots will satisfy the Weil bound `[pcc:unverified]`.
