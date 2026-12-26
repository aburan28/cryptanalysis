# Protocol: SEMAEV-SEARCH-OPT-20261222

- **Experiment ID:** `SEMAEV-SEARCH-OPT-20261222`
- **Follow-up to:** PR `#3369` (`SEMAEV-CACHE-ENG-20261222`)
- **Lead:** `LEAD-ICP-semaev-search-opt`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

## 1. Scientific & Engineering Question

PR `#3369` cut `m = 5` wide table-build time at `p = 16777259` (`24` bits) by `3.31x–3.77x` (`1635.2 us -> 493.5 us`, Stream A) and `tb_ops30` by `4.70x` using `m5_radix_two_pass` + Montgomery-batched build, shrinking table memory ~`4.1x` (`2.38 MB -> 574 KB`) and narrowing the cold wall-clock gap vs `cyclefree_pollard_rho` from `17.9x` to `11.46x` `[pcc:unverified]`.

After that build-side win, **`search_ns` accounts for `91.3%` of total cold time** (`5373.3 us / 5884.8 us` at `24` bits) `[pcc:unverified]`. How much further can we cut `search_ns` and total cold wall-clock time across `p in {20, 22, 24, 26}` bits by fusing:
1. Montgomery-batched radix/table build (`#3369` best build),
2. **Packed single-array power-of-2 flat open-addressed hash lookup** (`u64` slot packing key and index, replacing radix bucket linear scan),
3. **Larger Montgomery-batched query-side EC addition** (`chunk_size = 256` amortizing `F_p` inversions on the search side) + **in-chunk multi-hit / cheap target stepping** (avoiding repeated full double-scalar multiplications after each hit) + **early stopping** as soon as the sparse echelon system extracts a valid scalar, and
4. **Optional streaming `1`-large-prime / `2`-core collision tracking** on missing `dx` coordinates.

## 2. Arms Compared

All three `m = 5` wide arms use the exact same factor base `|B| = max(4, round(p^{1/5}))`, the same `(3, 2)` MITM split, the same blind target streams, the same clean trial-granularity timers (no per-element `Instant::now()` inside inner loops), and the same sparse echelon linear algebra (`SparseEchelon`):

1. **`m5_baseline_radix`** — PR `#3369` best arm (`m5_radix_two_pass`): Montgomery-batched `3`-sum/`2`-sum table build, 256-bucket 2-pass radix lookup with bucket-local linear scan, query chunk size `64`, break-on-first-hit target regeneration (`aG + bQ`), and `rank >= fb_b` stopping guard.
2. **`m5_fused_oa_batch`** — Montgomery-batched `3`-sum/`2`-sum table build + **packed single-array power-of-2 flat open-addressed linear-probing hash table** (`(key_x << 32) | entry_idx`, `EMPTY = u64::MAX`, Fibonacci mix, zero-alloc during search) + **Montgomery-batched query-side EC addition (`chunk_size = 256`)** + **full-chunk multi-hit scanning** + **early stopping** when `SparseEchelon::insert` yields `Some(x)`.
3. **`m5_fused_oa_batch_2core`** — Same as `m5_fused_oa_batch`, plus a bounded streaming `1`-large-prime / `2`-core miss-collision table on missing `dx = (R - u)_x` coordinates (yielding direct `4`-FB relations `R_1 - u_1 = ±(R_2 - u_2)` whenever two distinct trials share a missing `dx`, testing whether `1LP`/`2`-core helps or hurts `search_ns` and memory at `m = 5`).
4. **`cyclefree_pollard_rho`** — Cold blind cycle-free Montgomery-batched distinguished-point Pollard rho (`W = 16`, `r_steps = 32`, non-backtracking via `prev_x`).

## 3. Frozen Ordinary Prime-Order Curves

All curves are short-Weierstrass `E/F_p : y^2 = x^3 + A x + B` with prime `p`, prime group order `r = #E(F_p)`, `r != p` (non-anomalous), `4 A^3 + 27 B^2 != 0 (mod p)`, `j != 0, 1728` (ordinary), and `r G = O`:

| Curve ID | `p` | `bits(r)` | `A` | `B` | `r` | `G = (x, y)` | `dp_bits` |
|---|---:|---:|---:|---:|---:|---|---:|
| `p1048583` | `1048583` | `21` | `1` | `104` | `1048601` | `(4, 49280)` | `6` |
| `p4194319` | `4194319` | `23` | `1` | `57` | `4194389` | `(2, 1628463)` | `7` |
| `p16777259` | `16777259` | `25` | `1` | `17` | `16781879` | `(1, 7999105)` | `8` |
| `p67108879` | `67108879` | `26` | `1` | `70` | `67103587` | `(1, 2026705)` | `9` |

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

The engineering null hypothesis (`m5_fused_oa_batch` / `m5_fused_oa_batch_2core` fails to halve `search_ns` and remains `>= 5.0x` slower than Pollard rho) is **triggered (falsified)** if and only if at `p = 16777259` (`24` bits) on Stream A with **`100%` `[x_cand]G == Q`** verification across Stream A and Stream A':
- **`m5_fused_oa_batch` or `m5_fused_oa_batch_2core` cuts `search_ns` by `>= 2.0x` vs `m5_baseline_radix`**, **OR**
- **`m5_fused_oa_batch` or `m5_fused_oa_batch_2core` breaks `< 5.0x` cold wall-clock `total_ns/solve` vs `cyclefree_pollard_rho` at `p = 16777259` (`24` bits).**

## 6. Evidence & Tagging Policy

- Every empirical count, ratio, exponent, or finding in `.md` files and the PR body carries `[pcc:unverified]`.
- Zero `PCC-*` IDs are minted in this PR.
- Zero external crates in Rust (`#![forbid(unsafe_code)]`) and zero external dependencies in Lean 4 (`leanprover/lean4:v4.34.1`).
