# Pre-registered Predictions: NONKUMMER-ARTIN-SCHREIER-COVERS-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — Odd-Characteristic Non-Kummer Cyclic `ell`-Covers (`60` covers, `ell in {3, 5}`, `L(2O)` & `L(3O)`):**
   - **100% Riemann-Hurwitz & `L_E(T) | L_C(T)` exactness:** All `60 / 60` covers across `F_p`, `F_{q^2}`, and `F_{q^3}` will pass integer Newton reconstruction, exact palindromic functional equation `c_{2g-j} = q^{g-j} c_j`, exact `L_E(T) | L_C(T)` divisibility, and exact direct-vs-character point-count agreement (`0` mismatches).
   - **Exact non-`x`-line `ell = 3` transition:** On every `F_p` prime `p in {7, 13, 19, 31, 37, 43}`, `L(3O)` (`y + c_1 x + c_0`) will exhibit unramified `O` (`3` points over `O`) and realize `g = 4` (generic, `R = 3`), `g = 3` (ordinary tangent, `R = 2`), and `g = 1` (`3`-torsion flex-tangent, `R = 0`, `L_C(T) = L_E(T)` unramified `3`-isogeny).
   - **Universal floor `g >= ell >= 3`:** Every non-isogeny (`R > 0`) cover across `ell in {3, 5}` will satisfy `g(C) >= ell >= 3` (`0` genus-2 covers), keeping same-field `F_p` Diem/Gaudry IC exponent `2 - 2/g >= 4/3 > 1/2`.

2. **Panel 2 — Wild Odd-Characteristic Artin-Schreier Covers & Weil-Descent Closures (`48` covers, `p in {3, 5, 7}`):**
   - **100% Hasse-Arf & Deuring-Shafarevich exactness:** All `48 / 48` wild covers will match the Hasse-Arf genus formula and Deuring-Shafarevich `p`-rank (`deg(L_C(T) mod p)`) with `0` discrepancies, including `p = 3` local Artin-Schreier reduction (`g = 4, 3, 1` and supersingular `p`-rank `0`), `p = 5` (`g = 7, 9`), and `p = 7` (`g = 10, 13`).
   - **Linear `Theta(p)` explosion & exponential Weil-descent growth:** Single Artin-Schreier `x`-line covers grow as `g = 1 + 3(p-1)/2 > p` (`4 -> 7 -> 10`), general ramified covers stay `g >= p >= 3`, and Galois-closed `(Z/pZ)^{m_AS}` Weil-descent covers grow exponentially (`g = 7, 9, 13` at `p=3, m=2`; `25, 27, 40` at `p=3, m=3`; `37` at `p=5, m=2`), strictly exceeding extension degree `n`.

3. **Panel 3 — Exact Pushforward Verification & Cold E2E Cost Frontier:**
   - **100% exact pushforward & E2E verification:** All `1,920 / 1,920` pushforward checks (`pi_* circ pi^* = [d]_E` and `pi_*(div_C(z - c)) = O`) and all `480 / 480` cold E2E solves (`288` on `F_p` `12b..18b`, `192` on `F_{3^n} / F_{5^n}`) will verify `[x]P == Q` with exact `0` rho A/A work drift.
   - **No sub-rho transfer:** `nonkummer_l3_cover_ic` will strictly lose in `ops30` to cold `W = 16` `cyclefree_pollard_rho` across `F_p` (`12b..18b`) with ratio growing with `p`, and `artin_schreier_cover_ic` will lose to cold `W = 16` rho and `s3_mitm_bsgs` on the larger `F_{3^n}` / `F_{5^n}` rungs, certifying `transfers_to_prime_field_fp: false`.

4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization (`lean/NonKummerArtinSchreierCovers.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 26` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-NONKUMMER-OR-AS-SUBRHO` will **NOT** trigger (`falsifier_triggered = false`), and total execution time will remain strictly `< 40 s`.
