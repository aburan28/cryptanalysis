# Report: L13 Powered ML Null on Prime-Field Curve Coordinates (`L13-ML-NULL-20261220`)

- **Study ID:** `L13-ML-NULL-20261220`
- **Branch:** `research/prime-l13-powered-ml-null-20261220`
- **Bench Record:** `benchmarks/records/20261221T0549Z-prime-l13-ml-null.json`
- **Otto Lab:** `research/prime_field_l13_powered_ml_null_20261220/otto_lab` (`otto audit` PASS, 23 entries, outcome `refuted` `[pcc:unverified]`)
- **Standing:** Public synthetic toy curves only (`p in {100003, 131071, 199999}`). Every empirical measurement carries `[pcc:unverified]`. Zero `PCC-*` identifiers minted.

## 1. Executive Summary

We tested with high statistical power (`431,458` total exactly labelled affine points across three ordinary prime-order elliptic curves, `>= 100,518` points per curve) whether any of six affine-coordinate feature sets (`norm_xy`, `bits`, `grid4x4`, `mod_357`, `legendre`, `combined`) predicts arity-3 factor-base decomposability `1_{S_3}(P)` using zero-dependency Rust L2-regularized logistic regression (`logreg`) and 50-round histogram gradient-boosted decision stumps (`gbdt`) `[pcc:unverified]`.

- **Verdict — Powered Null Confirmed (Falsifier Did NOT Fire) `[pcc:unverified]`:** Across all **72 real `1_{S_3}` cells** (6 feature sets x 2 models x 3 within-curve 80/20 splits + 3 leave-one-curve-out grouped-CV folds), **72/72** achieved held-out ROC-AUC `<= 0.52`, with range **`[0.4936, 0.5089]`** `[pcc:unverified]`. Zero cells triggered the falsifier (`AUC >= 0.60`, 95% CI lower bound `> 0.55`).
- **Pipeline Power Verified `[pcc:unverified]`:** All **48/48** planted positive control cells (`1_{x mod 2 == 0}` and `1_{chi_p(x + 1) == 1}`, within-curve and grouped CV, both models) achieved held-out ROC-AUC **`>= 0.999980`** (46/48 exact `1.000000`) `[pcc:unverified]`.
- **Negative Control Calibration `[pcc:unverified]`:** Across **12** shuffled-label negative control cells, max AUC was **`0.5082`** with **11/12** 95% bootstrap CIs containing `0.50` `[pcc:unverified]`.
- **Otto Harness Decision `[pcc:unverified]`:** The preregistered Otto hypothesis ("coordinate features predict `1_{S_3}` above shuffled null") was judged **`refuted`** (`real_combined` median `auc_ppm = 506,005` vs `shuffled_null` `504,234`, relative lift `+3,512 ppm` < kill line `40,000 ppm`; both `aa_null` negative control and `planted_positive` positive control passed; `otto audit` verified all 23 ledger entries intact) `[pcc:unverified]`.

![L13 Powered ML Null Forest Plot](REPORT.svg)

## 2. Curves and Exact MITM `S_3` Ground Truth

Curves `E_p: y^2 = x^3 + 3x + b` over `F_p` were selected deterministically per `PROTOCOL.md` and `SEEDS.json`. Exact MITM enumeration of `S_3 = F_B + F_B + F_B \ {O}` (`F_B = {P in E_p(F_p)\{O} : x < X_B}`, `|F_B| ~ (6 ln 2)^{1/3} r^{1/3}`) produced balanced binary labels near 50% positive rate on all three curves `[pcc:unverified]`:

| Prime `p` | `b` | Order `r` (prime) | Affine `N` | Trace `t` | `j`-inv | `|F_B|` | `X_B` | `|S_3|` | Positive Rate |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `100003` | `13` | `100519` | `100,518` | `-515` | `56111` | `76` | `75` | `52,270` | `0.5200` |
| `131071` | `2` | `131321` | `131,320` | `-249` | `864` | `82` | `95` | `66,962` | `0.5099` |
| `199999` | `11` | `199621` | `199,620` | `+379` | `59255` | `94` | `98` | `98,650` | `0.4942` |

All three curves are ordinary (`t != 0`), have `j not in {0, 1728}`, and satisfy exact negation symmetry `1_{S_3}(x, y) == 1_{S_3}(x, p - y)` across all `431,458` affine points `[pcc:unverified]`.

## 3. Statistical Power (P4)

Every split met or exceeded the preregistered P4 power bounds (Hanley-McNeil SE under `H_0: AUC = 0.50`, two-sided `alpha = 0.05`, 95% power minimum detectable AUC `MDA_95`) `[pcc:unverified]`:

| Split | `N_test` | `SE_null` | `MDA_95` | P4 Bound |
|---|---:|---:|---:|---|
| Within-curve `p=100003` | `20,104` | `0.004075` | `0.5147` | `SE <= 0.005` PASS |
| Within-curve `p=131071` | `26,264` | `0.003563` | `0.5128` | `SE <= 0.005` PASS |
| Within-curve `p=199999` | `39,924` | `0.002890` | `0.5104` | `SE <= 0.005` PASS |
| Grouped CV `holdout_p=100003` | `100,518` | `0.001823` | `0.5066` | `SE <= 0.0025` PASS |
| Grouped CV `holdout_p=131071` | `131,320` | `0.001594` | `0.5057` | `SE <= 0.0025` PASS |
| Grouped CV `holdout_p=199999` | `199,620` | `0.001292` | `0.5047` | `SE <= 0.0025` PASS |

## 4. Main Results: Within-Curve and Grouped-CV ROC-AUC

Summary across all 6 feature sets and both models on real `1_{S_3}` labels (200-draw nonparametric bootstrap 95% CIs) `[pcc:unverified]`:

| Feature Set (`D`) | Within-Curve `logreg` (min..max) | Within-Curve `gbdt` (min..max) | Grouped CV `logreg` (min..max) | Grouped CV `gbdt` (min..max) | Max AUC |
|---|---:|---:|---:|---:|---:|
| `norm_xy` (2) | `0.4936..0.5047` | `0.4974..0.5015` | `0.4977..0.5014` | `0.4981..0.4994` | `0.5047` |
| `bits` (36) | `0.4974..0.5089` | `0.4974..0.5089` | `0.5004..0.5019` | `0.5007..0.5038` | `0.5089` |
| `grid4x4` (16) | `0.4956..0.5017` | `0.4974..0.5005` | `0.4949..0.4953` | `0.4965..0.4972` | `0.5017` |
| `mod_357` (30) | `0.5000..0.5016` | `0.5002..0.5018` | `0.5006..0.5012` | `0.4997..0.5009` | `0.5018` |
| `legendre` (8) | `0.4995..0.5068` | `0.4996..0.5075` | `0.4993..0.5037` | `0.4992..0.5036` | `0.5075` |
| `combined` (92) | `0.5025..0.5033` | `0.4943..0.5025` | `0.4969..0.5023` | `0.4996..0.5028` | `0.5033` |

### Transparent Accounting of Unadjusted 95% CIs

- Across the 72 real `1_{S_3}` cells, **59/72** unadjusted 95% bootstrap CIs contained `0.50`, while **13/72** did not `[pcc:unverified]`.
- Of those 13 unadjusted exclusions, **6 were strictly below `0.50`** (anti-predictive curve-specific noise, e.g., `grid4x4` grouped CV `0.4949..0.4968`), and **7 were marginally above `0.50`** (`0.5036..0.5089`, maximum `z`-score `2.30` vs `SE_null`) `[pcc:unverified]`.
- None of the 7 marginal positive fluctuations replicated across curves (e.g., `bits` within-curve was `0.5089` on `p=100003` but `0.4974` on `p=131071`; `legendre` grouped CV was `0.5037` on `holdout_p=131071` but `0.4992` on `holdout_p=100003` and `0.4997` on `holdout_p=199999`), and **0/72** cells survived Bonferroni correction (`alpha / 72 = 0.000694`, `|z| >= 3.39`) `[pcc:unverified]`.
- Consistent with multiple-testing calibration, the 12 shuffled-label negative control cells also produced 1/12 unadjusted CI exclusion (`p=131071` `gbdt` AUC `0.5082`, `z = 2.29`) `[pcc:unverified]`.

## 5. Controls and Predictions Assessment

| Prediction | Criterion | Observed Result | Verdict |
|---|---|---|---|
| **P1** | All 72 real cells `<= 0.52`, CI contains `0.50` | `72/72 <= 0.52` (max `0.5089`); `59/72` unadjusted CI contain `0.50`, `0/72` Bonferroni-significant | **Null confirmed** (with multiple-testing note) `[pcc:unverified]` |
| **P2** | Planted positive controls `>= 0.95` | `48/48 >= 0.999980` (`46/48` exact `1.000000`) | **PASS** `[pcc:unverified]` |
| **P3** | Shuffled negative control `<= 0.52` | `12/12 <= 0.5082`, `11/12` CIs contain `0.50` | **PASS** `[pcc:unverified]` |
| **P4** | `SE <= 0.005` (WC), `SE <= 0.0025` (CV) | `SE = 0.00289..0.00408` (WC), `0.00129..0.00182` (CV) | **PASS** `[pcc:unverified]` |
| **Falsifier** | Any real cell `>= 0.60`, `CI_low > 0.55` | `0/72` fired (max `0.5089`) | **Did NOT fire** `[pcc:unverified]` |

## 6. Limits and Scope

This experiment establishes a powered null **only** for the six tested affine coordinate feature representations (`norm_xy`, `bits`, `grid4x4`, `mod_357`, `legendre`, `combined`) and two classifier families (`logreg`, 50-round depth-1 `gbdt`) on three toy prime-order curves (`p <= 199999`) for arity-3 factor-base decomposability `1_{S_3}(P)` `[pcc:unverified]`. It makes no claim about algebraic index-calculus, deep nonlinear architectures, or cryptographic-size curves.
