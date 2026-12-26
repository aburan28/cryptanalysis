# Function-Field Xedni Prescribed-Fibre Lift Exponents (`XEDNI-FF-DEG2-20261220`)

## Executive summary

We tested five exact-count elliptic-surface section families over `F_p(t)` (and two-parameter `F_p(t, s)`) to evaluate the reopen condition of `LEAD-TRF-function-field-xedni-lift`: whether a degree-2, two-section, or dimension-surplus family achieves prescribed-fibre lift probability `p^-alpha` with `alpha < 1/2` `[pcc:unverified]`. Across all five families and all controls, **no family achieves `alpha < 1/2`** (falsifier did not fire; `0` identity violations; `4/4` full brute-force cross-checks exact) `[pcc:unverified]`.

- **Single-section prescribed fibre (Arms A, B, E):** Both the linear baseline (`Arm A`), the nonlinear degree-2 variety constrained to `deg(b) <= 3` (`Arm B`, total size `(2p - 1) p^6`), and the two-parameter surface (`Arm E`, size `p^9`) give exact `P = p^-3` (`alpha_hat = 3.000000`) at every prime `p in {5, 7, 11, 13}`, confirming **P1** and **P4a** `[pcc:unverified]`. `lean/SectionFibre.lean` (core Lean 4, zero dependencies, `0 sorry`, standard axioms only) proves the evaluation ring homomorphism, rational specialization away from poles, and the constant-shift bijection behind the exact `p^-3` count for arbitrary polynomial degree `d >= 1`.
- **Existential fibre surplus (Arms A, B, E):** Allowing any `t_0 in F_p` lowers `alpha_hat` to `1.9939` (`Arm A`) and `1.9862` (`Arm B`, non-degenerate `deg(b) <= 3` branch), confirming **P2** `[pcc:unverified]`. Allowing any `(t_0, s_0) in F_p^2` in the two-parameter family (`Arm E`) lowers `alpha_hat` to `0.9661`, confirming **P4b** (asymptotically `1.0`) `[pcc:unverified]`.
- **Two-section Xedni lifts of `(P_0, Q_0)` (Arms C, D):** Over all `p^3` linear surfaces lifting `(E_0, P_0)` at `t = 0`, the exact fraction also admitting a linear section `S_2(t)` through `Q_0` (`Arm C`, `p = 5..29`) has `alpha_hat = 1.1449` (`aa_gap = 0.0225`; exact `P = 1/p` for every `p = 2 mod 3` and `P ~ 4/p` for `p = 1 mod 3` from cube roots of unity), confirming the Arm C half of **P3** `[pcc:unverified]`. For a degree-2 second section (`Arm D`, `p = 5..23`), the finite-size hit-fraction slope is `0.6835` (`set0 = 0.6944`, `set1 = 0.6727`, `aa_gap = 0.0216`), missing the preregistered `[0.80, 1.25]` band of **P3** and the `0.85` floor of **P5** `[pcc:unverified]`. Inspecting the exact solution count explains the miss cleanly: `total_s2_solutions / (p (p - 1))` sits in `[2.29, 3.27]` across all fourteen cells (a degree-3 Bezout count per `(s, u_1)` pair), so `P(p) <= total_s2_solutions / p^3 <= 3.3 / p = O(p^-1)`, and the finite-size slope over `p = 5..23` is flattened by `1 - exp(-3/p)` collision saturation at `p = 5, 7, 11` (`1.17`-`1.29` solutions per hit) and the `(p - 1)/p` factor `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes the tested degree-2, two-section, and two-parameter polynomial families under `LEAD-TRF-function-field-xedni-lift`.

![Exact lift probability scaling across all five XEDNI-FF-DEG2 arms](REPORT.svg)

## Exact counts and fitted exponents

| Arm | Primes | Derived `alpha` | Measured `alpha_hat` (set 0 / set 1 / mean) | A/A gap | Verdict |
|---|---|---:|---|---:|---|
| Arm A: `linear-prescribed` (`t_0 = 0`) | 5..13 | `3.0` | `3.0000 / 3.0000 / 3.0000` | `0.0000` | P1 confirmed |
| Arm A: `linear-existential` (`exists t_0`) | 5..13 | `2.0` | `1.9939 / 1.9939 / 1.9939` | `0.0000` | P2 confirmed |
| Control: `planted y_0` | 5..13 | `1.0` | `1.0000 / 1.0000 / 1.0000` | `0.0000` | P5 control pass |
| Arm B: `deg2-bounded-b` (`t_0 = 0`) | 5..13 | `3.0` | `3.0000 / 3.0000 / 3.0000` | `0.0000` | P1 confirmed |
| Arm B: `deg2-bounded-b` (`exists t_0`, nondeg) | 5..13 | `2.0` | `1.9862 / 1.9862 / 1.9862` | `0.0000` | P2 confirmed |
| Arm C: `two-section-deg1` (`S_2` linear) | 5..29 | `1.0` | `1.1561 / 1.1336 / 1.1449` | `0.0225` | P3 (Arm C) confirmed |
| Arm D: `two-section-deg2` (`S_2` deg 2) | 5..23 | `1.0` | `0.6944 / 0.6727 / 0.6835` | `0.0216` | P3/P5 missed (saturation; `O(p^-1)` bound) |
| Arm E: `two-param-surplus` (`(0, 0)`) | 5..13 | `3.0` | `3.0000 / 3.0000 / 3.0000` | `0.0000` | P4a confirmed |
| Arm E: `two-param-surplus` (`exists (t_0, s_0)`) | 5..13 | `1.0` | `0.9661 / 0.9661 / 0.9661` | `0.0000` | P4b confirmed |

All entries are exact exhaustive counts from `results-summary.json` (total runtime `0.455 s`, `0` identity violations) `[pcc:unverified]`.

### Two-section Xedni detail (Arms C and D, target set 0)

| `p` | `p^3` surfaces | Arm C hits (`p x P`) | Arm C sols | Arm D hits (`p x P`) | Arm D sols | Arm D `sols / (p(p-1))` |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 125 | 25 (`1.000`) | 25 | 48 (`1.920`) | 56 | `2.800` |
| 7 | 343 | 181 (`3.694`) | 205 | 84 (`1.714`) | 108 | `2.571` |
| 11 | 1,331 | 121 (`1.000`) | 121 | 250 (`2.066`) | 320 | `2.909` |
| 13 | 2,197 | 697 (`4.124`) | 769 | 372 (`2.201`) | 432 | `2.769` |
| 17 | 4,913 | 289 (`1.000`) | 289 | 736 (`2.547`) | 784 | `2.882` |
| 19 | 6,859 | 1,603 (`4.440`) | 1,693 | 918 (`2.543`) | 972 | `2.842` |
| 23 | 12,167 | 529 (`1.000`) | 529 | 1,540 (`2.911`) | 1,562 | `3.087` |
| 29 | 24,389 | 841 (`1.000`) | 841 | — | — | — |

All counts are exact exhaustive measurements `[pcc:unverified]`. In Arm D, `sols / p^3` has OLS slope `0.8526` (set 0) and `1.0220` (set 1) over `p = 11..23`, confirming the asymptotic `O(p^-1)` codimension-1 law despite finite-size collision saturation in `hits / p^3` `[pcc:unverified]`.

## Lean 4 formalization (`lean/SectionFibre.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` and `lean SectionFibre.lean` exit `0`, `0 sorry`, `#print axioms` reports only `propext, Classical.choice, Quot.sound`):

- `polyEval_add`, `polyEval_sub`, `polyEval_mul`: polynomial evaluation `polyEval` is a ring homomorphism over any `Lean.Grind.CommRing R`.
- `poly_section_specializes`, `rat_section_specializes_away_from_poles`: polynomial sections and denominator-cleared rational sections specialize to points on the Weierstrass fibre `E_{t_0}` at every non-pole `t_0` (where `xd(t_0)` and `yd(t_0)` are invertible).
- `definingB_is_section`, `constShift_left_inv`, `constShift_right_inv`, `constShift_fibre_zero`: constant-term shifting on arbitrary-degree polynomial triples `(a, x, y)` is an explicit bijection preserving `b := y^2 - x^3 - a x`, proving target-symmetry and exact `p^-3` prescribed-fibre probability for every degree `d >= 1`.

## Controls and claim limits

- **Brute-force cross-checks:** `cargo test --release` runs four unit tests matching the parameterized enumerators against naive exhaustive enumeration (`5^10` for Arm B, `p = 5, 7` for Arm C, `p = 5` for Arm D, `5^9` for Arm E) with `0` mismatches; `cargo clippy --all-targets -- -D warnings` passes with `0` warnings `[pcc:unverified]`.
- **Limits:** Exact enumeration covers toy primes `p <= 29` and polynomial section families of degree `<= 2` (plus two-parameter linear surfaces). No coordinate-input ECDLP solver is constructed; no `PCC-*` claim is minted.
