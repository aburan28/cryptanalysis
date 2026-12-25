# Predictions: `RHO-NEG-ESCAPE-ABLATION-20261222`

Frozen prior to Commit 2 implementation and Commit 3 measurement. All outcomes will carry `[pcc:unverified]`.

- **P1 (Negation-map step reduction vs `rho_plain_no_neg`):** All three negation-map variants (`rho_neg_doubling_escape`, `rho_neg_tag_perturb`, `rho_neg_r32_doubling`) will achieve pooled `steps / rho_plain_no_neg` strictly below `0.78x` at `22–24` bits (theoretically approaching `1/sqrt(2) ≈ 0.707x` plus small fruitless-cycle overhead `[pcc:unverified]`).
- **P2 (Correctness and zero hangs):** All 4 arms across all 3 bit sizes (`20, 22, 24`) and both independent streams (`Stream A`, `Stream A'`) will achieve `100%` `[x]G == Q` verification with `0` hangs (`[pcc:unverified]`).
- **P3 (Alternative escape wall-clock vs `rho_neg_doubling_escape`):** Neither `rho_neg_tag_perturb` nor `rho_neg_r32_doubling` is expected to clear `< 0.96x` pooled wall-clock `ns/solve` (upper 95% CI `< 0.99`) against `rho_neg_doubling_escape` at `22–24` bits: `rho_neg_tag_perturb` pays extra `mix64` hash work per step, and `rho_neg_r32_doubling` may trim residual fruitless cycles slightly with larger `r = 32` table `[pcc:unverified]`.
- **P4 (Larger `r = 32` restart reduction):** `rho_neg_r32_doubling` will reduce mean fruitless-cycle `restarts` compared to `rho_neg_doubling_escape` (`r = 16`), though total step savings will be modest (`[pcc:unverified]`).
- **P5 (Stream A vs Stream A' consistency):** Pooled `steps/sqrt(n)` across independent `Stream A` and `Stream A'` will agree within `10%` for every `(bits, arm)` cell `[pcc:unverified]`.
