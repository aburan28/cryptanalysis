# Protocol: M5-MISS-COLLISION-AUDIT-20261222

- **Experiment ID:** `M5-MISS-COLLISION-AUDIT-20261222`
- **Follow-up to:** PR `#3371` (`SEMAEV-SEARCH-OPT-20261222`)
- **Lead:** `LEAD-ICP-m5-miss-collision-audit`
- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

## 1. Scientific Question

In PR `#3371` (`SEMAEV-SEARCH-OPT-20261222`), `m5_fused_oa_batch_2core` dropped pure prime-field IC cold wall-clock time vs `cyclefree_pollard_rho` from `17.9x` (`#3360`) -> `11.46x` (`#3369`) -> `3.85x` (`24` bits) / `5.43x` (`26` bits) `[pcc:unverified]`. The decisive mechanism was a bounded `16,384`-slot streaming `1LP`/`2`-core miss-collision cache harvesting direct `4`-FB relations `R_1 - u_1 = ±(R_2 - u_2)` on missing `dx` coordinates, cutting search trials `2.2x–3.3x` (`192.1 -> 66.2` at `26` bits) `[pcc:unverified]`.

This audit isolates that mechanism across **`p in {20, 22, 24, 26, 28}` bits**:
1. **What exact fraction of solved relations come from `4`-FB miss-collisions (`miss_hits / total_rels`) vs `5`-FB table hits (`table_hits / total_rels`)?**
2. **Does scaling the miss-collision cache (`16,384` vs `65,536` vs `262,144` slots) push `m5_fused_oa_batch_2core` below `< 2.0x` vs `cyclefree_pollard_rho` at `24–28` bits — OR is the miss-collision harvest literally a disguised birthday collision with exact exponent `1/2` and memory `O(sqrt(p))`?**
3. **How do the `2core` arms compare honestly on both wall time and memory against `bsgs` (`O(sqrt(r))` time, `O(sqrt(r))` memory) and `cyclefree_pollard_rho` (`O(sqrt(r))` time, `O(1)` memory)?**

## 2. Arms Compared

All `m = 5` wide arms use the exact same factor base `|B| = max(4, round(p^{1/5}))`, the same `(3, 2)` MITM split, packed single-array power-of-2 flat OA hash lookup, Montgomery-batched query addition (`chunk_size = 256`), full-chunk multi-hit scanning, early stopping on `SparseEchelon::insert` returning `Some(x)`, and identical blind target streams:

1. **`m5_fused_oa_batch`** — No miss-collision cache (`0` LP slots). Pure `5`-FB table-hit baseline (`#3371` control).
2. **`m5_fused_oa_batch_2core_16k`** — Direct-mapped `LpCache` with `16,384` slots (`524,288` bytes).
3. **`m5_fused_oa_batch_2core_64k`** — Direct-mapped `LpCache` with `65,536` slots (`2,097,152` bytes).
4. **`m5_fused_oa_batch_2core_256k`** — Direct-mapped `LpCache` with `262,144` slots (`8,388,608` bytes).
5. **`bsgs`** — Textbook Baby-Step Giant-Step using a packed flat open-addressed hash table (`m = ceil(sqrt(r))`, `O(sqrt(r))` time and `O(sqrt(r))` memory), giving an honest birthday-collision reference point with explicit memory charging.
6. **`cyclefree_pollard_rho`** — Cold blind cycle-free Montgomery-batched distinguished-point Pollard rho (`W = 16`, `r_steps = 32`, non-backtracking via `prev_x`, `O(1)` memory).

## 3. Frozen Ordinary Prime-Order Curves

All curves are short-Weierstrass `E/F_p : y^2 = x^3 + A x + B` with prime `p`, prime group order `r = #E(F_p)`, `r != p` (non-anomalous), `4 A^3 + 27 B^2 != 0 (mod p)`, `j != 0, 1728` (ordinary), and `r G = O`:

| Curve ID | `p` | `bits(r)` | `A` | `B` | `r` | `G = (x, y)` | `dp_bits` |
|---|---:|---:|---:|---:|---:|---|---:|
| `p1048583` | `1048583` | `21` | `1` | `104` | `1048601` | `(4, 49280)` | `6` |
| `p4194319` | `4194319` | `23` | `1` | `57` | `4194389` | `(2, 1628463)` | `7` |
| `p16777259` | `16777259` | `25` | `1` | `17` | `16781879` | `(1, 7999105)` | `8` |
| `p67108879` | `67108879` | `26` | `1` | `70` | `67103587` | `(1, 2026705)` | `9` |
| `p268435459` | `268435459` | `29` | `1` | `19` | `268450381` | `(2, 75957244)` | `10` |

## 4. Streams, Metrics & Cost Model

- **Stream A (primary blind sweep):** `8` blind scalars `x_secret in [2, r - 2]` per curve, shared across all `6` arms.
- **Stream A' (independent blind replication):** `4` fresh blind scalars per curve from a disjoint seed domain, evaluated across all `6` arms.
- Total solves: `5 * 6 * (8 + 4) = 360`. Every returned `x_cand` must verify `[x_cand]G == Q`.
- Exact per-solve metrics:
  - `miss_hits` (`4`-FB relations from `LpCache` miss-collisions), `table_hits` (`5`-FB / `dens == 0` relations from the left table), `total_rels = miss_hits + table_hits`, and exact fractions `miss_hits / total_rels` and `table_hits / total_rels`,
  - `memory_bytes` (`table_bytes_est`, broken out into `lp_cache_bytes` and base table bytes, plus process `peak_rss_kb`),
  - `tb_ns`, `search_ns`, `la_ns`, `total_ns = tb_ns + search_ns + la_ns`,
  - `tb_ops30`, `search_ops30`, `la_ops30`, `total_ops30 = tb_ops30 + search_ops30 + la_ops30` (where `ops30 = fp_mul + fp_sqr + 30*fp_inv + fr_mul + 30*fr_inv + table_ops`),
  - consecutive-pair local log-log slopes `d(log total_ns)/d(log p)` and `d(log total_ops30)/d(log p)` across `20->22->24->26->28` bits.
- Wall-clock budget: `< 90 s` single-thread `--release`.

## 5. Pre-registered Falsifier

The null hypothesis (that `m5_fused_oa_batch_2core`'s speedup from the miss-collision cache is a disguised birthday collision that cannot break `< 2.0x` vs `cyclefree_pollard_rho` with sub-`0.50` scaling) is **triggered (falsified)** if and only if with **`100%` `[x_cand]G == Q`** verification across Stream A and Stream A' and memory explicitly charged:
- **`m5_fused_oa_batch_2core` (with any cache size in `{16K, 64K, 256K}`) achieves `< 2.0x` cold wall-clock `total_ns/solve` vs `cyclefree_pollard_rho`** AND **consecutive-pair local slope `< 0.50` across `(24->26->28)` bits** (both `24->26` and `26->28` strictly `< 0.50`).

## 6. Evidence & Tagging Policy

- Every empirical count, ratio, exponent, or finding in `.md` files and the PR body carries `[pcc:unverified]`.
- Zero `PCC-*` IDs are minted in this PR.
- Zero external crates in Rust (`#![forbid(unsafe_code)]`) and zero external dependencies in Lean 4 (`leanprover/lean4:v4.34.1`).
