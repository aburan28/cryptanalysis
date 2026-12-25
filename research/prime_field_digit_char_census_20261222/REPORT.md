# DIGIT-CHAR-CENSUS-20261222: Base-`b` Digit-Sum & Digit-Character Statistic Census

- **Experiment ID:** `DIGIT-CHAR-CENSUS-20261222`
- **Lead / Idea:** `LEAD-EXO-coordinate-statistic-leakage` / `IDEA-20260921-1ec106`
- **Directory:** `research/prime_field_digit_char_census_20261222/`
- **Verdict:** **`NULL_HELD`** — zero replicated digit-character hits clear the pre-registered falsifier (`|z| >= 4.0`, Bonferroni-adjusted `p_gauss_bonf < 0.05`, and `PGL_2(F_p)`-stability `>= 0.50` across `>= 2` primes `p >= 16411`) `[pcc:unverified]`.
- **Evidence policy:** All empirical numbers in this report carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Summary

We tested `37` base-`b` digit-character statistics (`b in {2, 3, 5, 7, 10, 16}`) across `6` transition maps (`P -> P + Q` in `x` and `y`, `P -> 2P`, and `P -> P + k Q` for `k in {2, 3, 5}`) on `4` verified prime-order elliptic curves (`p in {4099, 16411, 65537, 262147}`), yielding `888` primary cells and `888` disjoint A/A curve cells (`1776` curve cells total) `[pcc:unverified]`. Each cell was scored against a `PGL_2`-orbit-matched permutation null (`50` shuffles) and `16` random non-affine Möbius transforms `phi(x) = (alpha x + beta) / (gamma x + delta)` `[pcc:unverified]`.

- **Primary replicated hits (`p >= 16411`, `|z| >= 4.0`, `p_gauss_bonf < 0.05`, `pgl2_stability >= 0.50`):** `0` `[pcc:unverified]`
- **A/A disjoint-curve replicated hits:** `0` `[pcc:unverified]`
- **Median `|z_signed|`:** `0.7570` (primary) vs `0.7656` (A/A) `[pcc:unverified]`
- **Planted `PGL_2`-invariant control (`synthetic_eq75`):** `min_lambda = 0.7433`, `min_abs_z = 48.70`, `min_pgl2_stability = 0.9812` across all `4` primes (`16/16` Möbius transforms retaining `>= 50%` at `p = 262147`) `[pcc:unverified]`
- **Planted coordinate-fragile control (`synthetic_xor2`, `low_digit_b2`):** `min_lambda = 1.0000`, `max_pgl2_stability = 0.0195` (`0.0058` at `p = 262147`, `0/16` transforms retaining `>= 50%`) `[pcc:unverified]`
- **Runtime:** `11.44 s` end-to-end in release Rust (`#![forbid(unsafe_code)]`, zero dependencies) `[pcc:unverified]`

## 2. Per-Prime Results (Primary Curves)

| Prime `p` | Curve `(a, b)` | Order `n` | `j`-inv | Pairs `N` | Mean `lambda_0` | Max `lambda_0` | Max `|z|` | `|z| >= 4` | `p_bonf < 0.05` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `4099` | `(1, 34)` | `4049` | `4053` | `4047` | `0.018187` `[pcc:unverified]` | `0.071604` `[pcc:unverified]` | `5.4439` `[pcc:unverified]` | `2` `[pcc:unverified]` | `2` `[pcc:unverified]` |
| `16411` | `(1, 36)` | `16657` | `2917` | `16655` | `0.007756` `[pcc:unverified]` | `0.028420` `[pcc:unverified]` | `3.5546` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `65537` | `(1, 125)` | `65537` | `50496` | `16384` | `0.006384` `[pcc:unverified]` | `0.023689` `[pcc:unverified]` | `3.3916` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `262147` | `(1, 6)` | `262111` | `42982` | `16384` | `0.005974` `[pcc:unverified]` | `0.023690` `[pcc:unverified]` | `2.9827` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` |

Both `p = 4099` outliers collapse immediately under `PGL_2(F_p)` re-embedding `[pcc:unverified]`:
- `digit_sum_b5_mod5` on `step5_x`: `lambda_0 = 0.07160`, `z = +5.444`, `p_bonf = 4.64e-5`, `pgl2_mean_lambda = 0.01224`, **`pgl2_stability = 0.171`** (`0/16` transforms `>= 50%`) `[pcc:unverified]`.
- `weighted_alt_b3_mod4` on `step3_x`: `lambda_0 = 0.05790`, `z = -4.080`, `p_bonf = 4.01e-2`, `pgl2_mean_lambda = 0.02309`, **`pgl2_stability = 0.399`** (`6/16` transforms `>= 50%`) `[pcc:unverified]`.

**Note on full-group `±P` overlap:** At `p = 4099` and `p = 16411` (full-group census), `P` and `-P` share the same `x`-coordinate, which pairs `(x(P), x(P+Q))` with `(x(P), x(P-Q))` and inflates `mean_lambda * sqrt(N)` modestly above the independent-pair noise floor `sqrt(2/pi) = 0.7979` (`1.157` at `p = 4099`, `1.001` at `p = 16411`) `[pcc:unverified]`. At `p = 65537` and `p = 262147` (stride-sampled `N = 16384` walk with no `±P` overlap), `mean_lambda * sqrt(N)` matches the independent noise floor directly (`0.817` and `0.765`) `[pcc:unverified]`.

## 3. Per-Family Results (Primary Curves)

| Family | Cells | Mean `lambda_0` | Max `lambda_0` | Max `|z|` |
|---|---:|---:|---:|---:|
| `digit_sum_mod_m` | `432` | `0.009703` `[pcc:unverified]` | `0.071604` `[pcc:unverified]` | `5.4439` `[pcc:unverified]` |
| `popcount_parity` | `24` | `0.011397` `[pcc:unverified]` | `0.037280` `[pcc:unverified]` | `2.9600` `[pcc:unverified]` |
| `top_digit_char` | `144` | `0.008760` `[pcc:unverified]` | `0.060547` `[pcc:unverified]` | `3.8289` `[pcc:unverified]` |
| `low_digit_char` | `144` | `0.009563` `[pcc:unverified]` | `0.056020` `[pcc:unverified]` | `3.7641` `[pcc:unverified]` |
| `weighted_alt_sum` | `144` | `0.009716` `[pcc:unverified]` | `0.057900` `[pcc:unverified]` | `4.0796` `[pcc:unverified]` |

## 4. Planted Controls (`p = 262147`)

| Control Panel | Character | `lambda_0` | `z_signed` | `pgl2_mean_lambda` | `pgl2_stability` | Frac `>= 0.50` |
|---|---|---:|---:|---:|---:|---:|
| `planted_pgl2_inv` | `popcount_parity` | `0.75281` `[pcc:unverified]` | `+102.29` `[pcc:unverified]` | `0.74734` `[pcc:unverified]` | `0.9927` `[pcc:unverified]` | `1.00` `[pcc:unverified]` |
| `planted_pgl2_inv` | `digit_sum_b10_mod2` | `0.75423` `[pcc:unverified]` | `+100.27` `[pcc:unverified]` | `0.75073` `[pcc:unverified]` | `0.9954` `[pcc:unverified]` | `1.00` `[pcc:unverified]` |
| `planted_pgl2_inv` | `top_digit_b10` | `0.75165` `[pcc:unverified]` | `+77.29` `[pcc:unverified]` | `0.74822` `[pcc:unverified]` | `0.9954` `[pcc:unverified]` | `1.00` `[pcc:unverified]` |
| `planted_pgl2_inv` | `low_digit_b2` | `0.75391` `[pcc:unverified]` | `+93.30` `[pcc:unverified]` | `0.74795` `[pcc:unverified]` | `0.9921` `[pcc:unverified]` | `1.00` `[pcc:unverified]` |
| `planted_fragile` | `low_digit_b2` | `1.00000` `[pcc:unverified]` | `+139.14` `[pcc:unverified]` | `0.00577` `[pcc:unverified]` | `0.0058` `[pcc:unverified]` | `0.00` `[pcc:unverified]` |
| `planted_fragile` | `popcount_parity` | `1.00000` `[pcc:unverified]` | `-129.07` `[pcc:unverified]` | `0.00651` `[pcc:unverified]` | `0.0065` `[pcc:unverified]` | `0.00` `[pcc:unverified]` |

## 5. Lean 4 Formalization (`lean/DigitCharNull.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only; see `lean/axioms.txt`):
- `digitSum2_even_succ` and `parityChar_even_succ_neg`: affine unit shift `x -> x + 1` flips binary parity at every even `x`.
- `digitSum2_not_shift_invariant`, `parityChar_not_shift_invariant`, `parityChar_not_shift_covariant`: base-`2` digit sum and parity are neither invariant nor uniformly covariant under `x -> x + 1` in `PGL_2`.
- `non_invariant_under_unit_shift`: general obstruction for any character with `f(1) != f(0)`.
- `balanced_pm1_zero_sum`, `orthogonal_pm1_inner_zero`, `charInner_self_pm1`: zero-mean balance and orthogonality of `{-1, +1}` characters on finite domains.

## 6. Prediction Audit

- **P1 (Null holds on prime-order curves):** Confirmed (`0` replicated hits across `888` primary cells) `[pcc:unverified]`.
- **P2 (Planted `PGL_2`-invariant control fires strongly):** Confirmed (`min_lambda = 0.7433 >= 0.40`, `min_abs_z = 48.70 >= 20`, `min_stability = 0.9812 >= 0.80`) `[pcc:unverified]`.
- **P3 (Planted coordinate-fragile control collapses under `PGL_2`):** Confirmed (`lambda = 1.0000`, `max_stability = 0.0195 << 0.50`) `[pcc:unverified]`.
- **P4 (A/A disjoint curves match null):** Confirmed (`0` replicated hits, median `|z| = 0.7656` vs primary `0.7570`) `[pcc:unverified]`.
- **P5 (Lean 4 proof):** Confirmed (`lake build` exit `0`, `0 sorry`, standard axioms only).

## 7. Figure

![DIGIT-CHAR-CENSUS-20261222 summary](REPORT.svg)

PDF copy: `REPORT.pdf`. Full raw cell table: `data/results.json`. Summary JSON: `data/summary.json`.
