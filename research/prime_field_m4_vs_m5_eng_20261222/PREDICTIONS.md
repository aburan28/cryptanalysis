# Predictions: M4-VS-M5-ENGINEERED-20261222

All predictions are frozen prior to implementing or executing any timed run.

- **P1 (Falsifier outcome — negative expected):** No pure engineered `m in {4, 5, 6}` arm (zero miss-collision cache) will beat `cyclefree_pollard_rho` in both cold `total_ns` and `total_ops30` at `p = 24` or `p = 26` bits with local top-interval slope `< 0.50`.
- **P2 (Asymptotic exponent hierarchy):** In `total_ops30` and `total_ns`, all three pure `m`-FB arms scale super-rho (top-interval local slope `> 0.50`):
  - `m4_fused_oa_batch` (`|B| ~ p^{1/4}`, `(2,2)`): table `~ p^{1/2}`, search `~ p^{3/4}` (`0.750` asymptotic).
  - `m5_fused_oa_batch` (`|B| ~ p^{1/5}`, `(3,2)`): table `~ p^{3/5}`, search `~ p^{3/5}` (`0.600` asymptotic).
  - `m6_fused_oa_batch` (`|B| ~ p^{1/6}`, `(3,3)`): table `~ p^{1/2}`, search `~ p^{2/3}` (`0.667` asymptotic).
- **P3 (Crossover away from `p = 18`):** Even if `m4_fused_oa_batch` or `m6_fused_oa_batch` is competitive with `cyclefree_pollard_rho` at `p = 18` bits (mirroring PR `#3377`), `cyclefree_pollard_rho` pulls strictly ahead by `p = 24–26` bits in both `total_ops30` and `total_ns`.
- **P4 (Memory ladder):** `m6_fused_oa_batch` and `m4_fused_oa_batch` exhibit lower `table_bytes_est` growth (`~ p^{1/2}`) than `m5_fused_oa_batch` (`~ p^{3/5}`), while all three remain vastly larger than `cyclefree_pollard_rho` (`O(sqrt(p) / 2^{dp_bits})`).
- **P5 (Verification):** `100%` of solves across Stream A and Stream A' verify `[x]G == Q`.
