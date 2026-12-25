# Report: NONKUMMER-ARTIN-SCHREIER-COVERS-20261225

**Verdict:** `CLOSED_OBSTRUCTED` (`falsifier_triggered = false`, `transfers_to_prime_field_fp = false`) [pcc:unverified].
**Atlas Leads:** Tests and closes the odd-characteristic non-Kummer `revisit_when` of `LEAD-TRF-small-genus-cover-general` (*"a non-Kummer cover family (Hess Artin-Schreier analogue, non-x-line function) is constructed in odd characteristic"*) and extends `LEAD-TRF-odd-prime-ghs-cover-floor` [pcc:unverified].
**Complements (zero duplication):** PR `#3347` (`x`-line cyclic cover sweep), PR `#3349` (`d = 3` `x`-line tangent E2E), PR `#3356` (`F_{p^5}` Weil-restriction irreducibility), PR `#3423` (degree-2 gluing / Ciani-complement).
**Implementation Commit:** `aa0d019e66b82026303087d7a8d9349aaea7b9ed` (`#![forbid(unsafe_code)]`, zero external Rust crates, `cargo clippy --all-targets -- -D warnings` 0 warnings, `5/5` release unit tests pass) [pcc:unverified].
**Lean 4 Formalization:** `36` kernel-checked theorems (`0` sorries, standard axioms `[propext, Quot.sound]` only, `leanprover/lean4:v4.34.1`) in `lean/NonKummerArtinSchreierCovers.lean` [pcc:unverified].
**Runtime:** `21.571 s` total wall time on clean Commit 2 (`Panel 1: 9.201 s`, `Panel 2: 21.566 s`, `Panel 3: 1.389 s`, concurrent zero-dep `std::thread::scope`) [pcc:unverified].

## 1. Executive Summary

Across `108` explicitly constructed odd-characteristic non-Kummer and wild Artin-Schreier covers (`60` cyclic `ell`-covers in Panel 1 + `48` wild Artin-Schreier & Weil-descent covers in Panel 2), `1,920` exact pushforward verifications, `480` cold verified end-to-end DLP solves, and `36` Lean 4 theorems, **neither non-`x`-line `L(3O)` cyclic `ell`-covers nor odd-characteristic wild Artin-Schreier covers yield genus `2` or sub-rho transfer** [pcc:unverified]:

- **Panel 1 (`60 / 60` exact Riemann-Hurwitz & `L_E(T) | L_C(T)` match):** Using genuine non-`x`-line functions `f = y + c_1 x + c_0 in L(3O)` makes `O` **unramified** at `ell = 3` (`3 | v_O(f) = -3`, `u(O) = 1`), producing the exact algebraic transition `g = 4` (`R = 3`, generic) `-> g = 3` (`R = 2`, ordinary tangent) `-> g = 1` (`R = 0`, `3`-torsion flex-tangent unramified `3`-isogeny with `L_C(T) = L_E(T)`, verified `6 / 6` primes) [pcc:unverified]. Because `deg(div(f)) = 0` forbids `R = 1`, every non-isogeny (`R > 0`) odd-prime cyclic `ell`-cover (`54 / 54` measured across `ell in {3, 5}`) satisfies `g(C) >= ell >= 3` (`0` genus-2 covers), locking same-field `F_p` Diem/Gaudry index calculus at `O~(p^{2 - 2/g}) >= O~(p^{4/3}) >> sqrt(p)` [pcc:unverified].
- **Panel 2 (`48 / 48` exact Hasse-Arf & Deuring-Shafarevich match):** Every single wild odd-characteristic Artin-Schreier cover `z^p - z = f(x, y)` (`p in {3, 5, 7}`) matches both Hasse-Arf genus and Deuring-Shafarevich `p`-rank (`deg(L_C(T) mod p)`) with `0` discrepancies [pcc:unverified]. On `x`-line `L(2O)` (`m = 2`, `p \nmid 2`), genus grows strictly above `p` as `g = 1 + 3(p - 1)/2` (`g = 4` at `p = 3`, `g = 7` at `p = 5`, `g = 10` at `p = 7`); on non-`x`-line `L(3O)`, `p in {5, 7}` gives `g = 9, 13` (`m = 3`), while at `p = 3` local Artin-Schreier reduction `w = c^{1/3} t^{-1}` in `F_{3^n}((t))` yields the exact trichotomy `m = 2 -> g = 4`, `m = 1 -> g = 3`, and `m = 0 -> g = 1` (étale `3`-isogeny, `p`-rank `1`), with supersingular controls confirming `p`-rank `0` [pcc:unverified]. Weil-descent Galois closures `(Z/pZ)^{m_AS}` blow up exponentially (`g = 7, 9, 13` at `p = 3, m = 2`; `g = 25, 27, 40` at `p = 3, m = 3`; `g = 37` at `p = 5, m = 2`), exceeding extension degree `n` [pcc:unverified].
- **Panel 3 (`1,920 / 1,920` pushforwards + `480 / 480` exact `[x]P == Q` solves, `0` rho A/A drift):** Every split fiber verifies `pi_*(pi^*(P - O)) == [d]_E P` and every norm divisor verifies `pi_*(div_C(z - c)) == O` [pcc:unverified]. Cold `ell = 3` non-`x`-line `pi_*`-pushforward cover IC strictly loses to `W = 16` `cyclefree_pollard_rho` across every `F_p` rung (`1.41x` at `12b`, `2.55x` at `14b`, `4.47x` at `16b`, `9.28x` at `18b` in `ops30`), and cold Artin-Schreier cover IC loses at the largest extension rungs (`7.99x` vs rho and `177.98x` vs MITM/BSGS on `F_{3^7}`; `6.89x` vs rho and `133.38x` vs MITM/BSGS on `F_{5^5}`), certifying `transfers_to_prime_field_fp = false` [pcc:unverified].

## 2. Panel 1 — Odd-Characteristic Non-Kummer Cyclic `ell`-Covers (`60 / 60` Exact)

All `60` explicit covers (`30` in `F_p` at `ell = 3`, `12` in `F_{q^2}, F_{q^3}` at `ell = 3`, `15` in `F_p` at `ell = 5`, `3` non-Galois in `F_{3^2}` at `ell = 5`) passed exact integer Newton reconstruction, exact palindromic functional equation `c_{2g-j} = q^{g-j} c_j`, exact `L_E(T) | L_C(T)` divisibility in `Z[T]`, and exact direct-vs-character `#C(F_{q^k})` agreement [pcc:unverified]:

| Subpanel | Field(s) | `ell` | Function Space | Config | `N` | `O` Unram? | `R` | Measured `g` | Exact Match |
|---|---|---:|---|---|---:|---|---:|---:|---:|
| `1A_fp_ell3` | `F_p`, `p in {7,13,19,31,37,43}` | 3 | `L(2O)` | Generic `x - x_0` | 6 | No | 3 | 4 | 6/6 [pcc:unverified] |
| `1A_fp_ell3` | `F_p`, `p in {7,13,19,31,37,43}` | 3 | `L(2O)` | `2`-torsion `x - x_0` | 6 | No | 2 | 3 | 6/6 [pcc:unverified] |
| `1A_fp_ell3` | `F_p`, `p in {7,13,19,31,37,43}` | 3 | `L(3O)` | Generic `y + c_1 x + c_0` | 6 | **Yes** | 3 | 4 | 6/6 [pcc:unverified] |
| `1A_fp_ell3` | `F_p`, `p in {7,13,19,31,37,43}` | 3 | `L(3O)` | Ordinary tangent | 6 | **Yes** | 2 | 3 | 6/6 [pcc:unverified] |
| `1A_fp_ell3` | `F_p`, `p in {7,13,19,31,37,43}` | 3 | `L(3O)` | Flex `E[3]` (`3`-isogeny) | 6 | **Yes** | 0 | **1** | 6/6 [pcc:unverified] |
| `1B_ext_ell3` | `F_{25}, F_{49}, F_{125}, F_{343}` | 3 | `L(2O)` | `2`-torsion | 4 | No | 2 | 3 | 4/4 [pcc:unverified] |
| `1B_ext_ell3` | `F_{25}, F_{49}, F_{125}, F_{343}` | 3 | `L(3O)` | Ordinary tangent | 4 | **Yes** | 2 | 3 | 4/4 [pcc:unverified] |
| `1B_ext_ell3` | `F_{25}, F_{49}, F_{125}, F_{343}` | 3 | `L(3O)` | Generic `L(3O)` | 4 | **Yes** | 3 | 4 | 4/4 [pcc:unverified] |
| `1C_fp_ell5` | `F_p`, `p in {11, 31, 41}` | 5 | `L(2O)` | `2`-torsion / generic | 6 | No | 2 / 3 | 5 / 7 | 6/6 [pcc:unverified] |
| `1C_fp_ell5` | `F_p`, `p in {11, 31, 41}` | 5 | `L(3O)` | Flex / tangent / generic | 9 | No | 2 / 3 / 4 | 5 / 7 / 9 | 9/9 [pcc:unverified] |
| `1C_ext_ell5` | `F_{3^2}` (non-Galois) | 5 | `L(2O)` & `L(3O)` | `2`-tor / gen / tangent | 3 | No | 2 / 3 | 5 / 7 | 3/3 [pcc:unverified] |

**Key structural finding:** Even when `O` is unramified (`L(3O)` at `ell = 3`), the divisor-degree-zero constraint forbids `R = 1`, creating an unbridgeable gap between unramified `3`-isogenies (`R = 0, g = 1, L_C = L_E`, zero genus transfer) and ramified covers (`R >= 2, g >= ell >= 3`, `0 / 54` genus-2 covers) [pcc:unverified].

## 3. Panel 2 — Wild Artin-Schreier Covers & Weil-Descent Closures (`48 / 48` Exact)

All `48` wild covers (`36` single Artin-Schreier covers + `12` Weil-descent trace/Galois closures, with arbitrary-precision `BigInt` polynomial verification up to degree `80`, leading coefficient `27^{40} ~ 1.8e57`) matched Hasse-Arf genus, Deuring-Shafarevich `p`-rank (`deg(L_C(T) mod p)`), palindromic functional equation, `L_E(T) | L_C(T)`, and direct `#C(F_{q^k})` counts with `0` discrepancies [pcc:unverified]:

| Subpanel | Char `p` | Fields / Module | Cover Family | Jump `m` | `N` | Genus `g` | `p`-Rank `gamma` | Exact Match |
|---|---:|---|---|---:|---:|---:|---:|---:|
| `2A_single_as_p3` | 3 | `F_{3^2}, F_{3^3}, F_{3^4}` | `x`-line `L(2O)` | 2 | 6 | 4 | 3 | 6/6 [pcc:unverified] |
| `2A_single_as_p3` | 3 | `F_{3^2}, F_{3^3}, F_{3^4}` | `c*y + x in L(3O)` | 2 | 6 | 4 | 3 | 6/6 [pcc:unverified] |
| `2A_single_as_p3` | 3 | `F_{3^2}, F_{3^3}, F_{3^4}` | `c*y` (local red.) | 1 | 6 | **3** | 3 | 6/6 [pcc:unverified] |
| `2A_single_as_p3` | 3 | `F_{3^2}, F_{3^3}, F_{3^4}` | `c*y` (étale `3`-isog.) | 0 | 6 | **1** | 1 | 6/6 [pcc:unverified] |
| `2A_supersingular` | 3 | `F_{3^2}` (`a_2 = 0`) | `x`-line / `y`-red. | 2 / 1 | 2 | 4 / 3 | **0** | 2/2 [pcc:unverified] |
| `2A_single_as_p5` | 5 | `F_{5^2}, F_{5^3}` | `x`-line / `L(3O)` | 2 / 3 | 6 | **7 / 9** | 5 | 6/6 [pcc:unverified] |
| `2A_single_as_p7` | 7 | `F_7, F_{7^2}` | `x`-line / `L(3O)` | 2 / 3 | 4 | **10 / 13** | 7 | 4/4 [pcc:unverified] |
| `2B_weil_galois_as` | 3, 5 | Trace `m_AS = 1` (`F_p`) | `Tr(c*x)` | 2 | 5 | 4 / 7 | 3 / 5 | 5/5 [pcc:unverified] |
| `2B_weil_galois_as` | 3 | `(Z/3Z)^2` over `F_{3^2}` | `y` (`u=1/0`) / `x`-line | 1 / 2 | 3 | **7 / 9 / 13** | 7 / 9 / 9 | 3/3 [pcc:unverified] |
| `2B_weil_galois_as` | 3 | `(Z/3Z)^3` over `F_{3^3}` | `y` (`u=1/0`) / `x`-line | 1 / 2 | 3 | **25 / 27 / 40** | 25 / 27 / 27 | 3/3 [pcc:unverified] |
| `2B_weil_galois_as` | 5 | `(Z/5Z)^2` over `F_{5^2}` | `x`-line | 2 | 1 | **37** | 25 | 1/1 [pcc:unverified] |

**Key structural finding:** Even allowing local Artin-Schreier reduction `y -> y - (w^3 - w)` down to `m = 1` (explicitly realized at `p = 3` with `g = 3`), every ramified odd-characteristic Artin-Schreier cover obeys `g >= p >= 3` (`g = 1 + 3(p - 1)/2 > p` on `x`-line `L(2O)`), exploding linearly as `Theta(p)` for cryptographic primes `p` and exponentially (`p^{m_AS}`) under Weil-descent Galois closure [pcc:unverified].

## 4. Panel 3 — Pushforward Verification & Cold E2E Cost Frontier (`480 / 480` Exact)

**Subpanel 3A (`1,920 / 1,920` exact pushforward checks):** `1,152 / 1,152` checks (`24` prime-field `ell = 3` `L(3O)` tangent covers) and `768 / 768` checks (`16` odd-char `p in {3, 5}` Artin-Schreier covers over `F_{3^n}` / `F_{5^n}`) passed `pi_*(pi^*(P - O)) == [d]_E P` and `pi_*(div_C(z - c)) == O` with `0` errors [pcc:unverified].

**Subpanel 3B — Prime-Field `F_p` (`12b..18b`, `24` curves, `96` targets, `288 / 288` verified solves, `0` rho A/A drift) [pcc:unverified]:**

| Rung | Exact `[x]P==Q` (3 Arms) | Rho A/A Drift | Mean `W=16` Rho `ops30` | Mean `L(3O)` Cover IC `ops30` | Cover IC / Rho (`ops30`) | Mean Rho `ms` | Mean Cover IC `ms` | Diem `g=3` (`p^{4/3}`) vs `p^{1/2}` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | 72/72 | 0 | 48,137 | 67,887 | **1.41x** | 0.131 | 0.248 | 37,931 vs 52.1 [pcc:unverified] |
| `14b` | 72/72 | 0 | 58,906 | 150,138 | **2.55x** | 0.175 | 0.565 | 239,698 vs 104.1 [pcc:unverified] |
| `16b` | 72/72 | 0 | 69,663 | 311,438 | **4.47x** | 0.358 | 1.260 | 1,436,111 vs 203.7 [pcc:unverified] |
| `18b` | 72/72 | 0 | 84,888 | 787,738 | **9.28x** | 0.329 | 3.517 | 12,387,461 vs 457.0 [pcc:unverified] |

**Subpanel 3C — Extension-Field `F_{3^n}` (`n = 3..7`) & `F_{5^n}` (`n = 3..5`) (`16` curves, `64` targets, `192 / 192` verified solves) [pcc:unverified]:**

| Field | `q` | Mean `r` | Hasse-Arf `g` (`x`-line) | Exact `[x]P==Q` | Mean Rho `ops30` | Mean MITM `ops30` | Mean AS Cover IC `ops30` | AS IC / Rho | AS IC / MITM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `F_{3^3}` | 27 | 21.0 | 4 | 24/24 | 13,935 | 160 | 4,522 | 0.32x | **28.24x** [pcc:unverified] |
| `F_{3^4}` | 81 | 60.0 | 4 | 24/24 | 20,729 | 350 | 8,849 | 0.43x | **25.32x** [pcc:unverified] |
| `F_{3^5}` | 243 | 251.0 | 4 | 24/24 | 31,864 | 655 | 48,392 | **1.52x** | **73.91x** [pcc:unverified] |
| `F_{3^6}` | 729 | 156.0 | 4 | 24/24 | 28,325 | 564 | 29,286 | **1.03x** | **51.93x** [pcc:unverified] |
| `F_{3^7}` | 2,187 | 1,623.0 | 4 | 24/24 | 45,250 | 2,033 | 361,748 | **7.99x** | **177.98x** [pcc:unverified] |
| `F_{5^3}` | 125 | 31.0 | 7 | 24/24 | 17,407 | 234 | 5,673 | 0.33x | **24.20x** [pcc:unverified] |
| `F_{5^4}` | 625 | 645.0 | 7 | 24/24 | 38,739 | 1,195 | 90,137 | **2.33x** | **75.42x** [pcc:unverified] |
| `F_{5^5}` | 3,125 | 2,097.0 | 7 | 24/24 | 45,865 | 2,371 | 316,218 | **6.89x** | **133.38x** [pcc:unverified] |

*(At tiny `r <= 60`, `W = 16` rho's fixed `48`-point initialization overhead exceeds the small factor base while MITM/BSGS still dominates AS cover IC by `24.2x-28.2x`; by `n >= 5` on `F_{3^n}` and `n >= 4` on `F_{5^n}`, AS cover IC loses to BOTH rho (`1.03x-7.99x`) and MITM/BSGS (`51.9x-178.0x`) [pcc:unverified].)*

## 5. Lean 4 Formalization (`36` Theorems, `0` Sorries) & Closure Verdict

`lean/NonKummerArtinSchreierCovers.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with `36` kernel-checked theorems, zero external dependencies, `0` sorries, and standard axioms `[propext, Quot.sound]` only [pcc:unverified]:

- **Section 1 (`12` theorems):** Odd-prime cyclic `ell`-cover Riemann-Hurwitz exact formula, `R != 1` divisor-degree obstruction, `R >= 2 => g >= ell >= 3` (`g != 2`), `R = 0 => g = 1` unramified `ell`-isogeny trichotomy, concrete `ell in {3, 5}` genera (`3, 4, 5, 7, 9`), and `R`-monotonicity [pcc:unverified].
- **Section 2 (`14` theorems):** Hasse-Arf single-pole and multi-pole floors (`g >= p >= 3` even after local reduction to `m = 1`; `g = 1 + 3(p - 1)/2 > p` on `L(2O)`), concrete `p in {3, 5, 7}` genera (`1, 3, 4, 7, 9, 10, 13`), linear `Theta(p)` explosion for cryptographic `p >= 2^128`, Weil-descent `(Z/pZ)^{m_AS}` closures (`7, 9, 13, 25, 27, 37, 40`), and Deuring-Shafarevich ordinary/supersingular `p`-rank [pcc:unverified].
- **Section 3 (`10` theorems):** Exact cross-multiplied integer Diem/Gaudry IC exponent floor `2 - 2/g >= 4/3 > 1/2` (strict gap `>= 5/6` over Pollard rho for every `g >= 3`), monotone worsening in `g`, asymptotic `2 - 2/g -> 2` for wild Artin-Schreier covers, pushforward degree identity `pi_* circ pi^* = [d]_E`, and exponential Weil-descent blowup `3^m - 2 > 2m` for all `m >= 2` [pcc:unverified].

**Closure Decision:** `FALSIFIER-NONKUMMER-OR-AS-SUBRHO` is **not triggered** (`falsifier_triggered = false`). Both non-`x`-line `L(3O)` cyclic `ell`-covers and odd-characteristic wild Artin-Schreier covers (Hess analogue) are formally and empirically closed for prime-field ECDLP (`transfers_to_prime_field_fp = false`), resolving the odd-characteristic non-Kummer `revisit_when` of `LEAD-TRF-small-genus-cover-general` [pcc:unverified].
