# Symmetry and Monodromy-Reduced Semaev F4 Slope Spectroscopy (`M5-MOLIEN-SLOPE-20261221`)

## Executive summary

We executed `M5-MOLIEN-SLOPE-20261221` (Mythos 5.1 Lead 5) to test whether complex-multiplication (`j = 0`, `j = 1728`) or full rational 2-torsion (`full_e2`) abscissa monodromy over prime fields `F_p` (`p = 1 mod 48`, specifically `p in {769, 12289, 40897}`) lowers the F4 solving-degree slope or Macaulay log-column growth slope of `m`-summand Semaev decomposition (`m in {2, 3}`, `|V| in {6, 12, 18, 24}`) by `> 15%` relative to `generic` curves `[pcc:unverified]`. Across `768` main `/home/adamburan/.local/bin/msolve -v 2 -t 1` (`msolve 0.11.0`) runs (`384` paired `point_level` vs `molien_sym` cells) plus `30` preregistered Otto harness runs and `32` replay cells, **the falsifier did not fire (`falsifier_fired = false`): special-`j` and `full_e2` monodromy produce an exact `0.00%` change in both the `S_m` Molien log-column growth slope and solving-degree growth slope** `[pcc:unverified]`.

- **P1 (`100%` three-way SAT/UNSAT bijection — confirmed):** Unquotiented `point_level`, `S_m`-symmetric `molien_sym`, and the independent exhaustive `binom(|V|, m)` Semaev + EC-group addition oracle agree on `384/384` cells (`0` disagreements) `[pcc:unverified]`.
- **P2 (`S_m` Molien intercept drop without special-stratum slope drop — confirmed):** Passing from `point_level` to `molien_sym` cuts first-Gröbner-basis maximum columns by a geometric-mean factor of **`2.2274x`** at `m = 2`, **`7.3758x`** at `m = 3` (cutting `|V| = 24` msolve time from `~2.7 s` to `~0.12 s`), and **`4.0532x`** overall (inside the preregistered `[2.0, 8.0]` band) `[pcc:unverified]`. Across `generic`, `j0`, `j1728`, and `full_e2`, the `molien_sym` first-GB column counts collapse identically to `[21, 78, 171, 300] = [binom(|V| + 1, 2)]` at `m = 2` (`beta_col = 0.146046`, `R^2 = 0.9635`) and `[95, 377, 969, 2300]` at `m = 3` (`beta_col = 0.175073`, `R^2 = 0.9871`, saturating `binom(|V| + 1, 3)` for `|V| >= 18`), giving **`0.0000%` slope difference** across all four strata and all three primes `[pcc:unverified]`.
- **P3 (solving-degree parity, controls, Otto audit, and Lean 4 formalization — confirmed):** Under `molien_sym`, every stratum and prime gives `D = |V| + 1` (`[7, 13, 19, 25]`, exact `beta_deg = 1.000000`, `0.0000%` difference) `[pcc:unverified]`. All `96/96` `Gamma`-orbit invariance checks and `48/48` `f_V` sparsity checks pass (`0` violations), max A/A replicate gap is `9.8412%` (`0.0000%` on `molien_sym`), the `j0_shuffled` broken-invariance negative control matches `generic` to `0.0000%`, and deterministic replay matches `32/32` cells `[pcc:unverified]`. In `otto_lab`, `otto judge` marks the `>= 15%` weak-class slope-drop hypothesis **`refuted`** (`30/30` runs replayed with `0` mismatches, `otto audit --reverify` intact) `[pcc:unverified]`. `lean/MolienInvariance.lean` compiles under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. Because `X^|V| mod C_e(X)` already populates the full Macaulay monomial basis of `F_p[e_1, ..., e_m]`, coefficient sparsity of `f_V(X)` (`g(X^3)` on `j = 0`, `h(X^2)` on `j = 1728`, Mobius self-reciprocity on `full_e2`) is erased inside `F_p[e_1, ..., e_m]`, closing this special-`j` / `E[2]` dense-quotient slope route `[pcc:unverified]`.

![First-GB F4 column scaling and Molien log-column growth slopes across curve strata](REPORT.svg)

## Measured F4 spectroscopy across curve strata

### `S_m` Molien quotient (`molien_sym`) vs unquotiented (`point_level`) summary (`p in {769, 12289, 40897}`)

| Stratum | `|Gamma|` | `m` | `point_level` `cols` (`|V|=6..24`, `p=12289`) | `molien_sym` `cols` (`|V|=6..24`, all `p`) | `molien_sym` `D` (`|V|=6..24`) | `molien_sym` `beta_col` | `Delta beta_col` vs `generic` |
|---|---:|---:|---|---|---|---:|---:|
| `generic` | `1` | `2` | `58, 169, 361, 625` | `21, 78, 171, 300` | `7, 13, 19, 25` | `0.146046` | baseline |
| `j0` | `3` | `2` | `57, 165, 345, 597` | `21, 78, 171, 300` | `7, 13, 19, 25` | `0.146046` | `0.0000%` |
| `j1728` | `2` | `2` | `57, 165, 345, 597` | `21, 78, 171, 300` | `7, 13, 19, 25` | `0.146046` | `0.0000%` |
| `full_e2` | `4` | `2` | `58, 169, 361, 625` | `21, 78, 171, 300` | `7, 13, 19, 25` | `0.146046` | `0.0000%` |
| `generic` | `1` | `3` | `823, 2327, 7147, 19515` | `95, 377, 969, 2300` | `7, 13, 19, 25` | `0.175073` | baseline |
| `j0` | `3` | `3` | `695, 2304, 6484, 19239` | `95, 377, 969, 2300` | `7, 13, 19, 25` | `0.175073` | `0.0000%` |
| `j1728` | `2` | `3` | `1043, 2292, 6058, 13947` | `95, 377, 969, 2300` | `7, 13, 19, 25` | `0.175073` | `0.0000%` |
| `full_e2` | `4` | `3` | `823, 2544, 7698, 18301` | `95, 377, 969, 2300` | `7, 13, 19, 25` | `0.175073` | `0.0000%` |

All rows come directly from `results-summary.json` (`326.85 s` total wall time, `0` oracle mismatches) `[pcc:unverified]`. Even on unquotiented `point_level`, no special stratum drops `beta_col` or `beta_deg` by `> 15%` at both `m = 2` and `m = 3` across two primes (`point_level` `Delta beta_col` sits in `[-1.46%, 0.00%]` at `m = 2` across all strata and primes; at `m = 3`, `j0` is `+3.55%..+12.46%`, `full_e2` is `-1.95%..+6.32%`, and `j1728` is `-6.97%` at `p = 769`, `-17.59%` at `p = 12289`, `-7.35%` at `p = 40897` while `8.2x-11.5x` wider in absolute columns than `molien_sym`) `[pcc:unverified]`.

### Predictions, controls, and Otto ledger standing

| Check / Prediction | Preregistered criterion | Measured outcome | Status |
|---|---|---|---|
| **P1** 3-way SAT/UNSAT bijection | `384/384` exact (`0` disagreements) | `384/384` (`0` disagreements; `12` twist-UNSAT cells at saturated `p=769, m=3`) | Confirmed `[pcc:unverified]` |
| **P2a** `point_level / molien_sym` ratio | Geomean in `[2.0x, 8.0x]` | `2.2274x` (`m=2`), `7.3758x` (`m=3`), `4.0532x` overall | Confirmed `[pcc:unverified]` |
| **P2b** `molien_sym` `Delta beta_col` | Within `+-15%` of `generic` | `0.0000%` across `j0`, `j1728`, `full_e2` at all `p, m` | Confirmed `[pcc:unverified]` |
| **P3** `Delta beta_deg` & controls | `<= 15%`, `0` orbit bugs, A/A `<= 10%`, replay `32/32` | `Delta beta_deg = 0.0000%`, `96/96` orbit checks, A/A `9.84%` (`0.00%` Molien), `32/32` replay | Confirmed `[pcc:unverified]` |
| **Falsifier** (`> 15%` slope drop) | `> 15%` lower slope at `m=2` and `m=3` across `>= 2` primes | `0` strata satisfy (`falsifier_fired = false`) | Did not fire `[pcc:unverified]` |
| **Otto lab** (`otto_lab`) | `otto run`, `otto judge`, `otto replay`, `otto audit` | Hypothesis `cd02be603826` **`refuted`**, `30/30` replay `0` mismatches, `39`-entry chain intact | Passed `[pcc:unverified]` |

## Algebraic mechanism and Lean 4 formalization (`lean/MolienInvariance.lean`)

Why does `Gamma`-invariance leave the `molien_sym` Macaulay growth slope strictly unchanged?
1. **Diagonal vs independent `Gamma` action on `S_{m+1}`:** As proved in `lean/MolienInvariance.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, axioms `propext, Classical.choice, Quot.sound` only):
   - `semaevS3_eq_molien`: `S_3(x_1, x_2, x_R) = (s_1^2 - 4 s_2) x_R^2 - 2(s_1(s_2 + A) + 2 B) x_R + (s_2 - A)^2 - 4 B s_1` for `s_1 = x_1 + x_2`, `s_2 = x_1 x_2`.
   - `j0_cm_scale_semaevS3`, `j0_cm_scale_molien`, `j0_cm_scale_zero_iff`: on `j = 0` (`A = 0`), scaling `(x_1, x_2, x_R) -> (beta x_1, beta x_2, beta x_R)` with `beta^3 = 1` multiplies `S_3` by `beta^4 = beta` and preserves `S_3 == 0`, acting **diagonally** on `(x_1, ..., x_m, x_R)` rather than as `Gamma^m` on fixed `x_R`.
   - `j1728_cm_neg_semaevS3`, `j1728_cm_neg_molien`: on `j = 1728` (`B = 0`), negating `(x_1, x_2, x_R) -> (-x_1, -x_2, -x_R)` leaves `S_3` strictly invariant.
   - `molien_quotient_roots_vanish`: divisibility of `f_V(X)` by `C_e(X) = X^2 - s_1 X + s_2` forces `f_V(x_1) = f_V(x_2) = 0`.
2. **Macaulay saturation modulo `C_e(X)`:** Even when `f_V(X)` lies in `F_p[X^3]` (`j = 0`) or `F_p[X^2]` (`j = 1728`), reducing the single leading term `X^|V|` modulo `C_e(X) = X^m - e_1 X^(m-1) + ... + (-1)^m e_m` already generates dense polynomial support across all total degrees up to `|V| - m + 1` in `(e_1, ..., e_m)`, filling the full `binom(|V| + 1, m)` Macaulay basis in F4 `[pcc:unverified]`.

## Claim limits

Measurements cover toy prime fields `p in {769, 12289, 40897}`, arities `m in {2, 3}`, and dense/Molien polynomial presentations of `Gamma`-invariant bases `|V| in {6, 12, 18, 24}` in `msolve 0.11.0` `[pcc:unverified]`. Diagonal orbit quotienting still gives at most an `O(|Gamma|)` constant-factor target-class batching gain (`|Gamma| <= 6`), not an F4 growth-slope drop or sub-rho exponent change `[pcc:unverified]`.
