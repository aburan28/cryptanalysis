# Protocol: Powered ML Null on Curve Coordinates (`L13-ML-NULL-20261220`)

- **Study ID:** `L13-ML-NULL-20261220`
- **Branch:** `research/prime-l13-powered-ml-null-20261220`
- **Directory:** `research/prime_field_l13_powered_ml_null_20261220/`
- **Standing:** Public synthetic toy prime-order curves only (`p in {100003, 131071, 199999}`). Every empirical number and statistical claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

With high statistical power (`>= 100,000` exactly labelled affine points per curve across 3 ordinary prime-order elliptic curves `E_p: y^2 = x^3 + 3x + b` over `F_p` for `p in {100003, 131071, 199999}`), does ANY coordinate feature set predict arity-3 factor-base decomposability `1_{S_3}(P)` via L2-regularized logistic regression or a 50-round gradient-boosted decision-stump ensemble (GBDT), evaluated under both within-curve held-out splits and cross-curve leave-one-curve-out grouped cross-validation?

## 2. Curves, factor base, and exact ground-truth labels

1. **Curves (`p in {100003, 131071, 199999}`):**
   - Curve family: short Weierstrass `E_p: y^2 = x^3 + 3x + b` over `F_p`.
   - Deterministic selection rule (frozen in `SEEDS.json`): scan `b = 1, 2, 3, ...` in ascending order and pick the first `b` such that:
     - `4 * 3^3 + 27 * b^2 != 0 (mod p)` (nonsingular),
     - `r = #E_p(F_p)` is prime and `r >= 100001` (so the number of affine points `N = r - 1 >= 100,000`),
     - trace `t = p + 1 - r != 0` (ordinary, not supersingular) and `j(E_p) not in {0, 1728}`.
2. **Factor base `F_B` (`B ~ r^{1/3}`):**
   - Define `F_B = { P = (x, y) in E_p(F_p) \ {O} : 0 <= x < X_B }`, where `X_B` is the smallest positive integer such that `|F_B| >= round((6 ln 2)^{1/3} * r^{1/3})`.
   - The constant `(6 ln 2)^{1/3} ≈ 1.608` is chosen a priori from the Poisson coverage model `1 - exp(-B^3 / (6 r)) = 0.50` so that the binary label `1_{S_3}(P)` has near-50% class balance, maximizing ROC-AUC statistical power.
   - Because `F_B` is defined by `x < X_B`, it is closed under point negation (`(x, -y) in F_B` iff `(x, y) in F_B`), and `S_3` is likewise negation-invariant.
3. **Exact MITM enumeration of `S_3`:**
   - `S_3 = { P_1 + P_2 + P_3 : P_1, P_2, P_3 in F_B } \ {O}` (allowing repeated summands, i.e., multisets of size 3 from `F_B`).
   - Computed by exact meet-in-the-middle (precomputing `S_2 = { P_i + P_j : 0 <= i <= j < |F_B| }` and adding `P_k` for `k >= j`) over all `r - 1` affine points of `E_p(F_p)`. Every affine point receives an exact binary label `y_label(P) = 1_{S_3}(P) in {0, 1}`.

## 3. Coordinate feature sets

Six feature sets extracted purely from affine coordinates `(x, y) in F_p^2`:
1. **`norm_xy` (2 features):** `(x / p, y / p)`.
2. **`bits` (36 features):** binary bits `b_0..b_17(x)` and `b_0..b_17(y)` in `{0, 1}` (all 18 bits needed for `p <= 199999 < 2^18`).
3. **`grid4x4` (16 features):** one-hot indicator for the `4 x 4` cell `(floor(4x/p), floor(4y/p))`.
4. **`mod_357` (30 features):** one-hot indicators for `x mod 3`, `x mod 5`, `x mod 7`, `y mod 3`, `y mod 5`, `y mod 7`.
5. **`legendre` (8 features):** Legendre symbols `chi_p(x + c) in {-1, 0, +1}` for `c in {0, 1, 2, 3, 4, 5, 6, 7}`.
6. **`combined` (92 features):** concatenation of all five feature sets above.

## 4. Models, splits, and uncertainty quantification

1. **Models (standalone zero-dependency Rust, `#![forbid(unsafe_code)]`):**
   - **Logistic Regression (`logreg`):** L2-regularized binary cross-entropy (`lambda = 1e-3`), standardized features (mean/std computed strictly on training fold), trained by batch gradient descent with Nesterov/momentum acceleration (120 epochs).
   - **Gradient-Boosted Decision Stumps (`gbdt`):** 50 boosting rounds of depth-1 decision stumps on logistic loss (`learning_rate = 0.1`, L2 leaf regularization `lambda = 1.0`), using 32 uniform histogram bins per feature (exact for all binary/discrete/Legendre features, 3.125% resolution for continuous `x/p, y/p`).
2. **Evaluation splits:**
   - **Within-curve held-out split:** deterministic seeded 80% train / 20% test split per curve (`N_test >= 20,000` per curve).
   - **Cross-curve grouped CV (leave-one-curve-out, 3 folds):** train on 2 curves (`N_train >= 230,000`), test on the 3rd held-out curve (`N_test >= 100,000`).
3. **Metrics and confidence intervals:**
   - Exact ROC-AUC via midrank Mann-Whitney U statistic on held-out test scores.
   - 200-draw nonparametric bootstrap 95% confidence interval (`[q_0.025, q_0.975]`) using deterministic seeded Multinomial resampling weights on the sorted held-out test set.
   - Analytical Hanley-McNeil standard error and minimum detectable AUC at 95% power (`alpha = 0.05`, two-sided) reported for every split.

## 5. Controls

1. **Shuffled-label negative control (`shuffled`):** permute `1_{S_3}` labels on the combined feature set using a disjoint deterministic seed; both models must yield held-out AUC near `0.50` with 95% CI containing `0.50`.
2. **Planted positive control A (`planted_x_parity`):** replace labels with `1_{x mod 2 == 0}`, evaluated on `bits` and `combined`; both models must reach held-out AUC `>= 0.95`.
3. **Planted positive control B (`planted_chi_x1`):** replace labels with `1_{chi_p(x + 1) == 1}`, evaluated on `legendre` and `combined`; both models must reach held-out AUC `>= 0.95`.
4. **Otto harness control:** record the question, preregistered hypothesis (arms: `real_combined`, `shuffled_null`, `planted_positive`), execute `otto run`, judge via `otto judge`, and verify `otto audit` passes.

## 6. Decision rule

- **Null confirmed (for tested coordinate features and models) `[pcc:unverified]`:** every real `1_{S_3}` cell (all 6 feature sets x 2 models x 3 within-curve splits + 3 grouped-CV folds = 72 cells) achieves held-out AUC `<= 0.52` with 95% bootstrap CI containing `0.50` (allowing minor Bonferroni/multiple-testing fluctuations documented transparently if any single CI barely misses `0.50` while remaining `<= 0.52`), both planted positive controls achieve AUC `>= 0.95`, and the shuffled negative control contains `0.50`.
- **Falsifier fired (OPEN BREAKTHROUGH LEAD):** any real `1_{S_3}` feature set and model achieves held-out AUC `>= 0.60` with 95% bootstrap CI strictly excluding `0.55` (lower bound `> 0.55`) while all controls pass. If this fires, halt any null claim and report the exact feature set, curve, model, and feature importances as an **OPEN BREAKTHROUGH LEAD**.
