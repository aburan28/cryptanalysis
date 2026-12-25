# Pre-Registered Predictions (`L13-ML-NULL-20261220`)

Frozen before any code or measurement on branch `research/prime-l13-powered-ml-null-20261220` `[pcc:unverified]`.

- **P1 (Powered null across all coordinate feature sets and models):** On all 3 ordinary prime-order curves `y^2 = x^3 + 3x + b` over `F_p` (`p in {100003, 131071, 199999}`, `>= 100,000` affine points each), across all 6 feature sets (`norm_xy`, `bits`, `grid4x4`, `mod_357`, `legendre`, `combined`), both models (`logreg`, `gbdt`), and both evaluation regimes (within-curve 80/20 held-out split and 3-fold leave-one-curve-out grouped CV), every real `1_{S_3}(P)` held-out ROC-AUC is `<= 0.52` with its 200-draw 95% bootstrap CI containing `0.50` `[pcc:unverified]`.
- **P2 (Planted positive controls prove pipeline power):** On both planted positive controls (`planted_x_parity: 1_{x mod 2 == 0}` on `bits`/`combined`, and `planted_chi_x1: 1_{chi_p(x + 1) == 1}` on `legendre`/`combined`), both `logreg` and `gbdt` achieve held-out ROC-AUC `>= 0.95` on every within-curve split and every grouped-CV fold `[pcc:unverified]`.
- **P3 (Shuffled negative control calibration):** On the shuffled-label negative control (`combined` features), both `logreg` and `gbdt` achieve held-out ROC-AUC `<= 0.52` with 95% bootstrap CI containing `0.50` `[pcc:unverified]`.
- **P4 (Statistical power):** Every within-curve test split (`N_test >= 20,000`) has Hanley-McNeil `SE(AUC = 0.50) <= 0.005` (minimum detectable AUC `<= 0.518` at 95% power, `alpha = 0.05`), and every grouped-CV fold (`N_test >= 100,000`) has `SE(AUC = 0.50) <= 0.0025` `[pcc:unverified]`.

## Falsifier

If ANY real `1_{S_3}(P)` feature set and model (within-curve or grouped CV) achieves held-out ROC-AUC `>= 0.60` with 95% bootstrap CI lower bound `> 0.55` while all controls pass, the null is falsified and the finding is flagged immediately as an **OPEN BREAKTHROUGH LEAD** `[pcc:unverified]`.
