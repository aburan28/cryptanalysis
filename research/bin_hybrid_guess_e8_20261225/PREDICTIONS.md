# Predictions: `BIN-HYBRID-GUESS-E8-20261225`

Frozen prior to implementing or executing any solver code in this study. All numeric assertions carry `[pcc:unverified]`.

- **P1 (Oracle Soundness & `msolve 0.11.0` Parity — confidence 0.99):**
  - Across all matched `l in {4, 5, 6}` UNSAT and planted-SAT draws, our zero-dependency Rust degree-`4` Boolean F4 oracle agrees `100%` with live `msolve 0.11.0` (`boolean` ring, `-g 2`) on UNSAT/SAT and `d_refute <= 4`.
  - Zero planted-SAT branches holding a verified solution ever refute (`0%` false-UNSAT rate across all `l in {4, 5, 6, 7, 8}`, including frozen `E8` draw `1` with `6` verified solutions `[pcc:unverified]`).
- **P2 (`l = 4..7` Scaling & Historical `(3, 19, 7)` Reproduction — confidence 0.95):**
  - At `l = 4` (`(3, 10, 4)`), `l = 5` (`(3, 13, 5)`), and `l = 6` (`(3, 16, 6)`), unspecialised `k = 0` refutes at degree `<= 4` on `>= 90%` of UNSAT draws (`kappa(4) = kappa(5) = kappa(6) = 0` `[pcc:unverified]`).
  - At `l = 7` (`(3, 19, 7)`), `k = 0` saturates without refuting on `10/10` UNSAT draws, and `k* in {1, 2}` (`kappa(7) = 2`) under rule `R1`, reproducing the `dreg_hybrid_guess_20261024` baseline (`k* = 2` on historical `m3-19-7f` draws `0` and `1` `[pcc:unverified]`).
- **P3 (Stretch Cell `E8 = (3, 22, 8)` Decision Gate — confidence 0.96):**
  - Unspecialised `k = 0` saturates at degree `4` without refuting on `8/8` `E8` UNSAT draws.
  - On frozen `E8` draws `0, 3, 5`, `R1` at `k = 3` fails to refute at degree `4`, certifying `k* >= 4` (`k* > 3`), while frozen draw `6` refutes on all `8` branches at `k = 3` (`k* <= 3`), reproducing `dreg_closure_guess3_20261023` `100%` `[pcc:unverified]`.
  - Across all `8` `E8` UNSAT draws (4 frozen + 4 fresh), `kappa(8) >= 4 > kappa(7) = 2` (at least `5/8` draws certify `k* >= 4`), triggering the **`S_lin` decision gate** and closing `LEAD-ICE-hybrid-guess-determine-l7` permanently `[pcc:unverified]`.
- **P4 (Controls: `random_var_order` & `semi_regular_null` — confidence 0.94):**
  - `random_var_order` yields `k* >= k*(R1)` on average (never beating `R1` across `l = 7, 8`).
  - `semi_regular_null` systems of identical `(N, 2n, degree/support)` profile fail to refute at degree `4` for all `k <= 3` at `l >= 6` (analytical semi-regular `d_reg >= 7`), confirming that degree-`4` falls at `l <= 7` are specific to the `F_{2^n}` Semaev algebra and still fail to remain constant in `l`.
- **P5 (`ECC2K-130 m = 4` Cost Table & Prime-Field Non-Transfer — confidence 0.99):**
  - With `kappa(6) = 0, kappa(7) = 2, kappa(8) >= 4`, linear growth `k(l) >= 1 * (l - 6)` to `2 * (l - 6)` places the `ECC2K-130 m = 4` (`w = 1`) row at `+30.72` to `+84.82` bits over rho (`2^60.81`) vs `+10.32` at degree `5` `[pcc:unverified]`.
  - Even in the contradicted `k = 0` degree-`4` floor, `ECC2K-130 m = 4` remains `+7.62` bits above rho (`2^68.43` vs `2^60.81` `[pcc:unverified]`).
  - `transfers_to_prime_field_fp` is rigorously `false`.
