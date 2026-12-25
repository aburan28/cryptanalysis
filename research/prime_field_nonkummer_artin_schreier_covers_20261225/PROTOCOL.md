# Protocol: NONKUMMER-ARTIN-SCHREIER-COVERS-20261225

Date: 2026-12-25
Branch: `research/prime-nonkummer-artin-schreier-covers-20261225`
Directory: `research/prime_field_nonkummer_artin_schreier_covers_20261225/`
Atlas Leads: `LEAD-TRF-small-genus-cover-general` (testing exact `revisit_when`: *"a non-Kummer cover family (Hess Artin-Schreier analogue, non-x-line function) is constructed in odd characteristic"*) and `LEAD-TRF-odd-prime-ghs-cover-floor`
Complements (zero duplication): PR `#3347` (`x`-line cyclic cover sweep), PR `#3349` (`d = 3` `x`-line tangent E2E), PR `#3356` (`F_{p^5}` Weil-restriction irreducibility), PR `#3423` (degree-2 gluing / Ciani-complement / Chebyshev-Kuhn)
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question

`LEAD-TRF-small-genus-cover-general` closes odd-characteristic Kummer/GHS covers of the `x`-line (`L(2O)`) outside the Joux-Vitse weak class, leaving one explicit `revisit_when` clause: whether constructing a **non-Kummer cover family in odd characteristic** — specifically (i) odd-prime cyclic `ell`-covers (`ell in {3, 5}`) using **non-`x`-line functions `f in L(3O)` (`y + c_1 x + c_0`)** where the point at infinity `O` becomes unramified at `ell = 3`, or (ii) **wild odd-characteristic Artin-Schreier covers `z^p - z = f(x, y)`** (Hess's odd-characteristic analogue) and their Weil-descent Galois closures — can lower the cover genus into a sub-rho regime (`g = 2` over `F_p`, or small genus `g <= n` over `F_{p^n}`).

This study tests that exact `revisit_when` via three empirical panels and a zero-dependency Lean 4 formalization:

1. **Panel 1 — Odd-Characteristic Non-Kummer Cyclic `ell`-Covers (`ell in {3, 5}`, `60` explicit covers across `F_p`, `F_{q^2}`, `F_{q^3}`):** Compares `x`-line (`L(2O)`) and genuine non-`x`-line (`L(3O)`, `y + c_1 x + c_0`) covers, explicitly verifying the unramified-at-`O` geometry at `ell = 3`, the exact flex-tangent `3`-torsion transition (`R = 3, g = 4 -> R = 2, g = 3 -> R = 0, g = 1` unramified `3`-isogeny), exact `L_E(T) | L_C(T)` factorization, and the universal floor `g(C) >= ell >= 3` for every non-isogeny cover (`R > 0`).
2. **Panel 2 — Wild Odd-Characteristic Artin-Schreier Covers `z^p - z = f(x, y)` & Weil-Descent Galois Closures (`p in {3, 5, 7}`, `F_{p^n}`, `n in {2, 3, 4}`, `48` explicit covers):** Verifies 100% Hasse-Arf genus and Deuring-Shafarevich `p`-rank (`deg(L_C(T) mod p)`) exactness across `L(2O)` (`m = 2 -> g = 1 + 3(p-1)/2`: `4, 7, 10`), `L(3O)` (`m = 3` at `p = 5, 7 -> g = 9, 13`; and local Artin-Schreier reduction at `p = 3` yielding the exact trichotomy `m = 2 -> g = 4`, `m = 1 -> g = 3`, `m = 0 -> g = 1` étale `3`-isogeny), plus supersingular controls (`p`-rank `0`) and Weil-descent Galois closures `C_W / F_p` (`(Z/pZ)^{m_AS}` modules, `g = 7, 9, 13, 25, 27, 37, 40`).
3. **Panel 3 — Exact Pushforward Verification (`1,920` checks) & Cold End-to-End Verification (`480` verified `[x]P == Q` solves):** Verifies `pi_* circ pi^* = [d]_E` and `pi_*(div_C(z - c)) = O` for both `ell = 3` non-`x`-line covers (`d = 3`) and `p in {3, 5}` Artin-Schreier covers (`d = p`), then runs cold end-to-end index-calculus cover solves vs `W = 16` `cyclefree_pollard_rho` (with `0`-drift A/A replay) across `F_p` (`12b..18b`, `24` curves, `96` targets) and vs `W = 16` rho + `F_{p^n}` MITM/BSGS across `F_{3^n}` (`n = 3..7`) and `F_{5^n}` (`n = 3..5`) (`16` curves, `64` targets), certifying `transfers_to_prime_field_fp: false`.
4. **Panel 4 — Core Zero-Dependency Lean 4 Formalization (`lean/NonKummerArtinSchreierCovers.lean`, `leanprover/lean4:v4.34.1`, `>= 26` theorems, `0 sorry`, standard axioms only).**

## 2. Panel 1 — Non-Kummer Cyclic `ell`-Covers (`L(2O)` vs `L(3O)`)

- **Smooth projective model:** Given an ordinary elliptic curve `E / F_q` (`gcd(q, 6) = 1` for `ell = 3`; `gcd(q, 10) = 1` for `ell = 5`) in Short Weierstrass form `y^2 = x^3 + a x + b`, construct `pi : C -> E` by `z^ell = f(x, y)`.
  - For `f(x, y) = x - x_0 in L(2O)`: `v_O(f) = -2` (`ell \nmid -2` -> `O` ramified, `1` point over `O`). Generic `x_0` (`y_0 != 0`) gives `R = 3` (`g = 4` at `ell = 3`, `g = 7` at `ell = 5`); `2`-torsion `x_0` (`y_0 = 0`) gives `R = 2` (`g = 3` at `ell = 3`, `g = 5` at `ell = 5`).
  - For `f(x, y) = y + c_1 x + c_0 in L(3O)` (genuine non-`x`-line function): `v_O(f) = -3` with leading unit `u(O) = 1` in `t = x / y`.
    - At `ell = 3`, `3 | v_O(f) = -3`, so **`O` is UNRAMIFIED** (`3` rational points over `O` when `3 | q^k - 1`, `1` when `3 \nmid q^k - 1`). Thus:
      - `3` distinct simple finite zeros -> `R = 3`, `g(C) = 4`;
      - tangent line `y - y_0 - m(x - x_0)` at non-flex `P_0 notin E[2] cup E[3]` (`div(f) = 2 P_0 + P_2 - 3 O`) -> `R = 2`, **`g(C) = 3`**;
      - **flex-tangent at `P_0 in E[3]`** (`div(f) = 3 P_0 - 3 O`, leading unit `u(P_0) = 1 / (2 y_0)`) -> `R = 0`, **`g(C) = 1`** (unramified `3`-isogeny `E' -> E` with `L_C(T) = L_E(T)`!).
    - At `ell = 5`, `5 \nmid -3` (`O` ramified): generic `L(3O)` has `R = 4, g = 9`; ordinary tangent has `R = 3, g = 7`; flex-tangent has `R = 2, g = 5`.
- **Cohort (`60` explicit covers):**
  - **1A (`F_p`, `ell = 3`, `30` covers):** `6` primes `p in {7, 13, 19, 31, 37, 43}` (`p equiv 1 mod 3`), `5` geometric configurations per prime (`L(2O)` generic `g=4`, `L(2O)` `2`-torsion `g=3`, `L(3O)` generic `g=4`, `L(3O)` tangent `g=3`, `L(3O)` flex-tangent `3`-torsion `g=1`).
  - **1B (`F_{q^2}, F_{q^3}`, `ell = 3`, `12` covers):** Non-subfield curves over `F_{5^2}`, `F_{7^2}`, `F_{5^3}` (`q^n equiv 2 mod 3`, non-Galois over `F_{q^n}`), and `F_{7^3}` (`q^n equiv 1 mod 3`), covering both `L(2O)` and `L(3O)` (`R in {2, 3}`, `g in {3, 4}`).
  - **1C (`F_p, F_{q^2}`, `ell = 5`, `18` covers):** `p in {11, 31, 41}` (`5` configurations each: `L(2O)` `R=2, g=5`, `L(2O)` `R=3, g=7`, `L(3O)` flex `R=2, g=5`, `L(3O)` tangent `R=3, g=7`, `L(3O)` generic `R=4, g=9`) plus `3` non-Galois `F_{3^2}` (`9 equiv 4 mod 5`) covers (`g = 5, 7`).
- **Exact verification:** For every cover, compute exact point counts `#C(F_{q^k})` via direct `F_{q^k}` enumeration (and exact `Z[zeta_ell]` character `L`-functions `L(E, chi^j, T)` of degree `R` cross-checked against direct `#C(F_{q^k})` counts), reconstruct `L_C(T) in Z[T]`, verify integer Newton divisibility, exact palindromic functional equation `c_{2g-j} = q^{g-j} c_j`, exact polynomial divisibility `L_E(T) | L_C(T)`, exact genus match with Riemann-Hurwitz, and `g(C) >= ell >= 3` for every cover with `R > 0`.

## 3. Panel 2 — Wild Odd-Characteristic Artin-Schreier Covers & Weil-Descent Closures

- **Elliptic curve model in all odd characteristics `p in {3, 5, 7}`:** `E: y^2 = x^3 + a_2 x^2 + a_4 x + a_6` (ordinary in char `3` via `a_2 != 0, a_4 = 0, a_6 != 0`, `j = -a_2^3 / a_6 != 0`; supersingular control via `a_2 = 0, a_4 != 0`).
- **Local Artin-Schreier reduction & Hasse-Arf genus:** For `C_{AS}: z^p - z = f(x, y)` over `E / F_{p^n}` with single pole at `O`, reducing `f` locally in `F_{p^n}((t))` (`t = x / y`) modulo `wp(F_{p^n}((t)))` gives minimal jump `m_O` (`p \nmid m_O` or `m_O = 0`) and Hasse-Arf genus `g(C_{AS}) = 1 + (p - 1)(m_O + 1) / 2` (when `m_O >= 1`, else `g = 1`).
  - For `f = c * x in L(2O)`: `p \nmid 2` for every odd `p`, so `m_O = 2` -> `g = 1 + 3(p - 1)/2` (`4` at `p = 3`, `7` at `p = 5`, `10` at `p = 7`).
  - For `f = c * y + c_1 * x in L(3O)`: at `p in {5, 7}`, `p \nmid 3`, so `m_O = 3` -> `g = 9` at `p = 5`, `g = 13` at `p = 7`. At `p = 3`, `y = t^{-3} - a_2 t^{-1} + O(t^3)`, so local reduction `w = c^{1/3} t^{-1}` gives the exact trichotomy:
    - `c_1 != 0` -> `m_O = 2, g = 4, p-rank = 3`;
    - `c_1 = 0` and `c^{1/3} != c * a_2` -> `m_O = 1, g = 3, p-rank = 3`;
    - `c_1 = 0` and `c^{1/3} = c * a_2` -> `m_O = 0, g = 1, p-rank = 1` (unramified étale `3`-isogeny!).
- **Cohort (`48` explicit wild covers):**
  - **2A (`36` single Artin-Schreier covers):**
    - `p = 3` over `F_{3^n}` (`n in {2, 3, 4}`): `2` ordinary curves per `n` × `4` types (`x`-line `g=4`, `y + x` `g=4`, `c*y` `g=3`, étale `c*y` `g=1`) = `24` covers, plus `2` supersingular controls (`a_2 = 0`, `p`-rank `0`) = `26` covers.
    - `p = 5` over `F_{5^2}, F_{5^3}`: `x`-line (`g = 7`) and `L(3O)` (`g = 9`) (`6` covers).
    - `p = 7` over `F_7, F_{7^2}`: `x`-line (`g = 10`) and `L(3O)` (`g = 13`) (`4` covers).
  - **2B (`12` Weil-descent Galois-closed Artin-Schreier covers `C_W / F_p`):**
    - Trace-norm `m_{AS} = 1` covers (`p in {3, 5}`, `n in {2, 3, 4}`) and full Galois-closed `(Z/pZ)^{m_{AS}}` covers (`p = 3, m_{AS} in {2, 3}` giving `g in {7, 9, 13, 25, 27, 40}`; `p = 5, m_{AS} = 2` giving `g = 37`), verifying exact Hasse-Arf genus, exact Deuring-Shafarevich `p`-rank `deg(L_{C_W}(T) mod p)`, and exact point counts `#C_W(F_{p^k})` (`k = 1..4`).

## 4. Panel 3 — Pushforward Verification & Cold End-to-End Cost Frontier

- **Subpanel 3A (`1,920` exact pushforward checks):**
  - On `24` prime-field `12b..18b` `ell = 3` non-`x`-line (`L(3O)`) tangent covers (`g = 3`) and `16` odd-char `p in {3, 5}` Artin-Schreier covers over `F_{3^n}` (`n = 3..7`) and `F_{5^n}` (`n = 3..5`), verify `pi_*(pi^*(P - O)) == [d]_E P` on `32` split points per curve and `pi_*(div_C(z - c)) == O` on `16` split constants `c` per curve (`48` checks/curve × `40` curves = `1,920` checks, required `100%` exact).
- **Subpanel 3B — Prime-Field `F_p` Cold E2E Solves (`12b..18b`, `4` rungs × `6` prime-order curves × `4` targets = `96` targets × `3` arms = `288` verified solves):**
  - `cyclefree_pollard_rho` (`W = 16` batched Montgomery inversion, `ops30 = fp_mul + fp_sqr + 30 * fp_inv`),
  - `cyclefree_pollard_rho_aa` (exact A/A replay verifying `0` arithmetic work drift),
  - `nonkummer_l3_cover_ic` (cold end-to-end `ell = 3` `L(3O)` cover `pi_*`-pushforward index-calculus solver: constructs `C(F_p)` factor base, collects smooth `3`-point cover relations pushed forward by `pi_*`, solves exact sparse/mod-`N` linear algebra, verifies `[x]P == Q`), alongside exact Diem/Gaudry `g = 3` (`p^{4/3}`) and `g = 4` (`p^{3/2}`) cost bounds.
- **Subpanel 3C — Extension-Field `F_{3^n}` (`n = 3..7`) & `F_{5^n}` (`n = 3..5`) Cold E2E Solves (`8` field rungs × `2` ordinary curves × `4` targets = `64` targets × `3` arms = `192` verified solves):**
  - `cyclefree_pollard_rho` (`W = 16` over `E(F_{p^n})`),
  - `s3_mitm_bsgs` (exact `F_{p^n}` MITM/BSGS baseline over `E(F_{p^n})`),
  - `artin_schreier_cover_ic` (cold end-to-end `C_{AS} : z^p - z = f(x, y)` `pi_*`-pushforward cover IC solver over `E(F_{p^n})`),
  - certifying `480 / 480` (`100%`) verified `[x]P == Q` solves and `transfers_to_prime_field_fp: false`.

## 5. Pre-registered Numeric Falsifier (`FALSIFIER-NONKUMMER-OR-AS-SUBRHO`)

The obstruction / closure conclusion for `LEAD-TRF-small-genus-cover-general`'s odd-characteristic non-Kummer `revisit_when` is **falsified** (`falsifier_triggered = true`) if **any** of the following holds:
1. **Panel 1 genus-2 witness:** Any non-isogeny (`R > 0`) odd-prime cyclic `ell`-cover (`ell in {3, 5}`, `L(2O)` or `L(3O)`) achieves `g(C) < ell` (or `g(C) = 2`), or fails `L_E(T) | L_C(T)` or Riemann-Hurwitz genus agreement.
2. **Panel 2 sub-linear wild genus witness:** Any non-unramified odd-characteristic Artin-Schreier cover `C_{AS}` achieves `g(C_{AS}) < p` (or `g < 1 + 3(p-1)/2` on the `x`-line `L(2O)`), or any Galois-closed Weil-descent cover `C_W / F_p` (`m_{AS} >= 2`) achieves `g(C_W) <= m_{AS}`, or fails Hasse-Arf / Deuring-Shafarevich exactness.
3. **Panel 3 prime-field or extension-field cover win:** On `F_p` (`12b..18b`), `nonkummer_l3_cover_ic` beats cold `W = 16` `cyclefree_pollard_rho` (`< 1.0x` `ops30` at the `18b` rung or overall), OR on `F_{3^n} / F_{5^n}`, `artin_schreier_cover_ic` beats both `cyclefree_pollard_rho` and `s3_mitm_bsgs` (`< 1.0x` `ops30` at the largest extension rungs).

## 6. Lean 4 Formalization Scope (`lean/NonKummerArtinSchreierCovers.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 26` theorems, `0 sorry`, standard axioms only) formally proving:
1. **Odd-Prime Cyclic `ell`-Cover Riemann-Hurwitz Floor:** `R != 1` from zero divisor degree, `R = 0 => g = 1` (unramified `ell`-isogeny), `R >= 2 => g >= ell >= 3` (no genus-2 odd-prime cyclic `ell`-cover), plus concrete `ell in {3, 5}` genera (`3, 4, 5, 7, 9`).
2. **Hasse-Arf Wild Artin-Schreier & Weil-Descent Genus Floors + Deuring-Shafarevich `p`-Rank:** Universal `g >= p >= 3` for every non-unramified Artin-Schreier cover (`m >= 1`), `g = 1 + 3(p-1)/2 > p` for `L(2O)` (`m = 2`, concrete `4, 7, 10`), `L(3O)` concrete `9, 13` (`p = 5, 7`) and `p = 3` local-reduction trichotomy (`1, 3, 4`), linear `Theta(p)` explosion for cryptographic primes, Galois-closed `(Z/pZ)^m` Weil-descent genus `g(C_W) > m` (`7, 9, 13, 25, 27, 37, 40`), and Deuring-Shafarevich `p`-rank.
3. **Same-Field `F_p` Diem/Gaudry IC Exponent Floor vs Pollard Rho:** For all `g >= 3`, `2 - 2/g >= 4/3 > 1/2` (strict gap `>= 5/6`), monotone worsening in `g`, asymptotic `2 - 2/g -> 2` for wild Artin-Schreier covers (`g >= p`), and pushforward degree identity `pi_* circ pi^* = [d]_E`.
