# Pre-Registered Predictions: RHO-TAGTRACE-VS-BATCHED-20261222

Frozen prior to running any benchmark. Every quantitative statement carries
`[pcc:unverified]`.

- **P1 (Exact blind recovery):** All three walks achieve `100%` exact blind
  recovery ($\hat{k}G = Q$) across all 54 cells (`10,800` solves)
  `[pcc:unverified]`.
- **P2 (Unbatched regime $W = 1$, high `inv_w = 30`):** Avoiding per-step
  inversion gives `tag_trace_r_adding` a clear charged-op advantage over
  unbatched `plain_dp_rho` at $W = 1$ with `inv_w = 30`, because $8M + 3S$ plus
  lookup/recovery is smaller than $30 + 2M + 1S$ `[pcc:unverified]`.
- **P3 (Batched regime $W \ge 16$, falsifier prediction):** At $W \ge 16$,
  Montgomery batch inversion amortizes $c_{\text{inv}} / W$ below $2M$ (for
  `inv_w = 30`) and below $0.7M$ (for `inv_w = 10`). Therefore,
  `tag_trace_r_adding` is predicted **NOT** to achieve `< 0.90x` total charged
  $\mathbb{F}_p$ ops or `< 0.90x` wall `ns/solve` vs `plain_dp_rho` on $\ge 2/3$
  primes at $W \ge 16$ `[pcc:unverified]`.
- **P4 (`best_of_2_shared_pm` constant-factor behavior):** Because
  `best_of_2_shared_pm` shares a single inversion for `(P + R, P - R)` while
  avoiding 2-step backtracking and preferring DPs when available, it achieves
  fewer steps to collision or competitive `ns/solve` in the small-to-medium
  batch regime $W \in \{1, 8, 16\}$ `[pcc:unverified]`.
- **P5 (Scaling exponent):** Expected steps to collision for all three walks
  scale as $\Theta(\sqrt{n})$ (empirical slope near `0.50` in $\log_2$ steps vs
  $\log_2 n$) `[pcc:unverified]`.
- **P6 (A/A control):** Replicate `plain_dp_rho` runs match within `<= 5%`
  wall-clock ratio and identically in exact operation counts `[pcc:unverified]`.
