# Protocol: SEMAEV-CACHE-ENG-20261222

- **Experiment ID:** `SEMAEV-CACHE-ENG-20261222`
- **Follow-up to:** PR `#3360` (`M5-M6-EXPONENT-TURNOVER-20261222`)
- **Lead:** `LEAD-ICP-semaev-cache-eng`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

## 1. Scientific & Engineering Question

PR `#3360` showed that `m = 5` wide (`ic_plain_mitm`, `|B| = max(4, round(p^{1/5}))`) is the fastest tested pure prime-field IC arm at `p = 16777259` (`24` bits), sitting at `22.9x` `ops30` and **`17.9x` wall-clock** behind `cyclefree_pollard_rho` (with `2.38 MB` `std::collections::HashMap` table, `tb = 36.1%`, exact `tb` local slope `3/5 = 0.600`) `[pcc:unverified]`.

How much of that `17.9x` wall-clock gap at `24` bits is **implementation and memory-layout overhead** (binary search vs open-addressed power-of-2 flat hash table vs 2-pass radix-partitioned L1/L2-friendly lookup table + Montgomery-batched `x`-addition in the table build)?

## 2. Arms Compared

All three `m = 5` wide arms use the exact same factor base `|B| = max(4, round(p^{1/5}))`, the same `(3, 2)` MITM split, the same blind target streams, and the same sparse echelon linear algebra (`SparseEchelon`):

1. **`m5_sorted_vec`** — Baseline sorted `Vec<(u64, u32)>` (key `x`, index into compact `SumEntry` array) with binary-search lookup and unbatched table build (`curve.add_counted`).
2. **`m5_flat_oa_hash`** — Power-of-2 flat open-addressed linear-probing hash table (`Vec<u64>` keys / packed `(u64, u32)` slots, Fibonacci hash mix, zero-alloc during search) with unbatched table build.
3. **`m5_radix_two_pass`** — 2-pass radix-partitioned L1/L2-friendly lookup table (256 buckets indexed by top byte of mixed key, contiguous bucket slices with bounded linear/binary scan) **plus Montgomery-batched `x`-addition** during the `3`-sum table build (chunked `batch_inv_fp` amortizing `F_p` inversions).
4. **`cyclefree_pollard_rho`** — Cold blind cycle-free Montgomery-batched distinguished-point Pollard rho (`W = 16`, `r_steps = 32`, non-backtracking via `prev_x`).

## 3. Frozen Ordinary Prime-Order Curves

All curves are short-Weierstrass `E/F_p : y^2 = x^3 + A x + B` with prime `p`, prime group order `r = #E(F_p)`, `r != p` (non-anomalous), `4 A^3 + 27 B^2 != 0 (mod p)`, `j != 0, 1728` (ordinary), and `r G = O`:

| Curve ID | `p` | `bits(r)` | `A` | `B` | `r` | `G = (x, y)` | `dp_bits` |
|---|---:|---:|---:|---:|---:|---|---:|
| `p262147` | `262147` | `18` | `1` | `6` | `262111` | `(2, 4)` | `5` |
| `p1048583` | `1048583` | `21` | `1` | `104` | `1048601` | `(4, 49280)` | `6` |
| `p4194319` | `4194319` | `23` | `1` | `57` | `4194389` | `(2, 1628463)` | `7` |
| `p16777259` | `16777259` | `25` | `1` | `17` | `16781879` | `(1, 7999105)` | `8` |

## 4. Streams, Metrics & Cost Model

- **Stream A (primary blind sweep):** `8` blind scalars `x_secret in [2, r - 2]` per curve, shared across all 4 arms.
- **Stream A' (independent blind replication):** `4` fresh blind scalars per curve from a disjoint seed domain, evaluated across all 4 arms.
- Total solves: `4 * 4 * (8 + 4) = 192`. Every returned `x_cand` must verify `[x_cand]G == Q`.
- Exact per-solve timing and cost tracking:
  - `tb_ns` (table build wall time), `search_ns` (relation search wall time), `la_ns` (linear algebra wall time), `total_ns = tb_ns + search_ns + la_ns`,
  - `tb_ops30`, `search_ops30`, `la_ops30`, `total_ops30 = tb_ops30 + search_ops30 + la_ops30` (where `ops30 = fp_mul + fp_sqr + 30*fp_inv + fr_mul + 30*fr_inv + table_ops`),
  - `table_bytes_est` and process `peak_rss_kb`.
- Wall-clock budget: `< 90 s` single-thread `--release`.

## 5. Pre-registered Falsifier

The engineering null hypothesis (memory layout + Montgomery-batched table build yields `< 2.0x` cold wall-clock speedup and does not beat Pollard rho) is **triggered (falsified)** if and only if at `p = 16777259` (`24` bits) on Stream A with **`100%` `[x_cand]G == Q`** verification across Stream A and Stream A':
- **`m5_flat_oa_hash` or `m5_radix_two_pass` cuts cold `total_ns/solve` by `>= 2.0x` vs `m5_sorted_vec`**, **OR**
- **`m5_flat_oa_hash` or `m5_radix_two_pass` beats `cyclefree_pollard_rho` in wall-clock `total_ns/solve` at `p = 16777259` (`24` bits).**

## 6. Evidence & Tagging Policy

- Every empirical count, ratio, exponent, or finding in `.md` files and the PR body carries `[pcc:unverified]`.
- Zero `PCC-*` IDs are minted in this PR.
- Zero external crates in Rust (`#![forbid(unsafe_code)]`) and zero external dependencies in Lean 4 (`leanprover/lean4:v4.34.1`).
