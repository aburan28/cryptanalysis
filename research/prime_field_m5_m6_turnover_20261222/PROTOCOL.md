# Protocol: M5-M6-EXPONENT-TURNOVER-20261222

- **Experiment ID:** `M5-M6-EXPONENT-TURNOVER-20261222`
- **Follow-up to:** PR `#3357` (`FULL-WIDTH-ARITY-GRID-20261222`)
- **Lead:** `LEAD-ICP-m5-m6-turnover`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

## 1. Scientific Question

PR `#3357` measured `m in {2, 3, 4, 5}` across `p = 12..20` bits and observed an empirical OLS `total_ops30` slope below `0.50` for `m = 5` wide (`ic_plain_mitm`: `0.438`, `ic_2core_lp1`: `0.453`), with optimal `m*(p) = 5` wide at `p = 1048583` (`25.7x` `ops30` / `5.8x` wall behind `cyclefree_pollard_rho`) `[pcc:unverified]`.

That `< 0.50` slope could be either:
- **(a) Finite-size amortization:** for `m = 5` wide (`|B| = round(p^{1/5})`), the `3`-sum left table grows as `O(|B|^3) = O(p^{3/5})` (exponent `0.60 > 0.50`), so once `|B|` is no longer tiny, the local slope turns back up above `0.50`.
- **(b) Genuine sub-rho crossover:** `m = 5` or `m = 6` wide maintains a local slope below `0.48` on the top bit-length interval and overtakes `cyclefree_pollard_rho`.

This experiment pushes `m in {4, 5, 6}` **wide** (`|B| = max(4, round(p^{1/m}))`) with both `ic_plain_mitm` and `ic_2core_lp1` against low-variance `cyclefree_pollard_rho` (`W = 16`) across `p in {16, 18, 20, 22, 24}` bits (5 ordinary prime-order curves).

We explicitly separate and record:
- **Table-build cost:** `tb_ops10`, `tb_ops30`, `tb_wall_ns`,
- **Relation-search cost:** `sr_ops10`, `sr_ops30`, `sr_wall_ns`,
- **Linear-algebra cost:** `la_ops10`, `la_ops30`, `la_wall_ns`,
- **Memory footprint:** `table_left_entries`, `table_right_entries`, `lp_table_entries`, `table_bytes_est`, and process `peak_rss_kb`.

We compute exact **local (consecutive-pair) log-log slopes** between `(16,18)`, `(18,20)`, `(20,22)`, and `(22,24)` bits (against `log_2(r)`) to detect whether `slope(m=5)` and `slope(m=6)` turn up above `0.50` or stay below `0.48`.

## 2. Frozen Ordinary Prime-Order Curves

All curves are short-Weierstrass `E/F_p : y^2 = x^3 + A x + B` with prime `p`, prime group order `r = #E(F_p)`, `r != p` (non-anomalous), `4 A^3 + 27 B^2 != 0 (mod p)`, `j != 0, 1728` (ordinary), and `r G = O`:

| Curve ID | `p` | `bits(r)` | `A` | `B` | `r` | `G = (x, y)` | `dp_bits` |
|---|---:|---:|---:|---:|---:|---|---:|
| `p65537` | `65537` | `17` | `2` | `25` | `65371` | `(2, 13243)` | `4` |
| `p262147` | `262147` | `18` | `1` | `6` | `262111` | `(2, 4)` | `5` |
| `p1048583` | `1048583` | `21` | `1` | `104` | `1048601` | `(4, 49280)` | `6` |
| `p4194319` | `4194319` | `23` | `1` | `57` | `4194389` | `(2, 1628463)` | `7` |
| `p16777259` | `16777259` | `25` | `1` | `17` | `16781879` | `(1, 7999105)` | `8` |

## 3. Streams & Blindness

- **Stream A (primary blind sweep):** `8` blind scalars `x_secret in [2, r - 2]` per curve, shared across `ic_plain_mitm`, `ic_2core_lp1` (`m in {4, 5, 6}`, wide), and `cyclefree_pollard_rho` (`W = 16`).
- **Stream A' (independent blind replication):** `4` fresh blind scalars per curve from a disjoint seed domain, evaluated across the same `m in {4, 5, 6}` wide cells and `cyclefree_pollard_rho`.
- Every solver receives only `(E, G, Q)` where `Q = [x_secret]G`, never `x_secret`. Every returned `x_cand` must verify `[x_cand]G == Q`.

## 4. Charged Cost Model (`F_p + F_r`)

For each solve:
- `tb_ops_w = tb_fp_mul + tb_fp_sqr + w * tb_fp_inv + tb_fr_mul + w * tb_fr_inv + tb_table_ops`
- `sr_ops_w = sr_fp_mul + sr_fp_sqr + w * sr_fp_inv + sr_fr_mul + w * sr_fr_inv + sr_table_ops`
- `la_ops_w = la_fp_mul + la_fp_sqr + w * la_fp_inv + la_fr_mul + w * la_fr_inv + la_table_ops`
- `total_ops_w = tb_ops_w + sr_ops_w + la_ops_w` for `w in {10, 30}`
- `total_wall_ns = tb_wall_ns + sr_wall_ns + la_wall_ns` (wall-clock around full cold solve)
- `verified = 1` iff `[x_cand]G == Q`.

Total benchmark wall-clock budget: `< 90 s` single-thread `--release`.

## 5. Pre-registered Falsifier

The null hypothesis (no sub-rho turnover at `m in {5, 6}` wide) is falsified if and only if **both** hold simultaneously:
1. **`m = 5` or `m = 6` wide achieves local slope `< 0.48` on the top bit-length interval** (`(22, 24)` bits, or the largest completed consecutive pair if `24` bits exceeds budget) in `total_ops30/solve`, **AND**
2. **That same configuration beats `cyclefree_pollard_rho` in cold `total_ops30/solve` OR `total_wall_ns/solve` at the largest tested `p >= 22` bits with `100%` `[x_cand]G == Q` verification** across Stream A and Stream A'.

## 6. Evidence & Tagging Policy

- Every empirical count, ratio, exponent, or finding in `.md` files and the PR body carries `[pcc:unverified]`.
- Zero `PCC-*` IDs are minted in this PR.
- Zero external crates in Rust (`#![forbid(unsafe_code)]`) and zero external dependencies in Lean 4 (`leanprover/lean4:v4.34.1`).
