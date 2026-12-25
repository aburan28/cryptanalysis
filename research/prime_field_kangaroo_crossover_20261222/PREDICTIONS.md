# Pre-Registered Predictions (`KANGAROO-INTERVAL-CROSSOVER-20261222`)

Frozen in Commit 1 before any implementation or measurement on branch `research/prime-kangaroo-crossover-20261222` `[pcc:unverified]`.

- **P1 (full-interval baseline ordering, `alpha = 1.00`):** At `alpha = 1.00` (`W_int = n - 1`), `cyclefree_pollard_rho` strictly beats `kangaroo_tw` in pooled `22–24` bit `steps/sqrt(n)`, `ops30`, and wall-clock `ns/solve` (ratio `kangaroo / rho > 1.25x`) `[pcc:unverified]`.
- **P2 (narrow-interval advantage, `alpha = 0.50` and `alpha = 0.70`):** At `alpha = 0.50` and `alpha = 0.70`, `kangaroo_tw` strictly beats `cyclefree_pollard_rho` in pooled `22–24` bit `steps/sqrt(n)`, `ops30`, and wall-clock `ns/solve` (ratio `kangaroo / rho < 0.50x` at `alpha = 0.70`, `< 0.15x` at `alpha = 0.50`) `[pcc:unverified]`.
- **P3 (empirical crossover band):** The empirical crossover `alpha*` between `kangaroo_tw` and `cyclefree_pollard_rho` at `22–24` bits lies strictly between `0.70` and `1.00`, near the theoretical bound `1 - log_n(8/pi) ≈ 0.939–0.944` (with DP/setup overhead shifting the empirical `alpha*` slightly downward into `[0.75, 0.95]`) `[pcc:unverified]`.
- **P4 (correctness & liveness):** `100%` of blind solves across Stream A and independent Stream A' (`2 streams x 3 bit sizes x 5 alphas x 200 solves = 6,000` kangaroo solves + `2 x 3 x 200 = 1,200` full-group rho solves = `7,200` total solves) satisfy `[x_hat]G == Q` with `0` failures and `0` hangs `[pcc:unverified]`.
- **P5 (Stream A vs A' replication):** Pooled `22–24` bit `kangaroo / rho` ratios agree in sign at every `alpha` and within `±20%` relative across Stream A and Stream A' `[pcc:unverified]`.

## Frozen Falsifier

`kangaroo` beats `cyclefree_pollard_rho` at full interval `alpha = 1.00` **OR** fails to beat `cyclefree_pollard_rho` at `alpha = 0.70` in pooled `ops30` and wall-clock `ns/solve` at `22–24` bits with `100%` `[x]G == Q` `[pcc:unverified]`.
