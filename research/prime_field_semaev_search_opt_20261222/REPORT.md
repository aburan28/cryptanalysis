# SEMAEV-SEARCH-OPT-20261222: Search-Side Optimization for `m = 5` Wide Semaev MITM

- **Follow-up to:** PR `#3369` (`SEMAEV-CACHE-ENG-20261222`)
- **Lead:** `LEAD-ICP-semaev-search-opt`
- **Solves:** `192/192` (`100%`) verified `[x_cand]G == Q` across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in `0.587 s` (`--release`, peak RSS `4920 KiB`) `[pcc:unverified]`
- **Falsifier verdict:** **TRIGGERED (FALSIFIED) on both criteria** — at `p = 16777259` (`24` bits, Stream A), `m5_fused_oa_batch_2core` cuts `search_ns` by **`3.78x`** (`4751.2 us -> 1256.7 us`, clearing `>= 2.0x`) AND breaks **`< 5.0x`** cold wall-clock vs `cyclefree_pollard_rho` at **`3.85x`** (`1895.4 us / 492.0 us`), replicated on Stream A' (`3.62x` `search_ns`, `3.91x` vs `rho`) `[pcc:unverified]`
- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.

## 1. Stream A Cold Breakdown Across `p = 20..26` Bits (`8` targets/curve)

| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | `sr` vs base | vs `rho` | `tb_o30` | `tot_o30` | Trials | LP | Table Bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyclefree_pollard_rho` | `20` | `0.0` | `268.6` | `0.0` | `268.6` | `3.27x` | `1.00x` | `0` | `12395` | `1600.4` | `0.0` | `0` |
| `m5_baseline_radix` | `20` | `81.3` | `877.6` | `8.4` | `967.3` | `1.00x` | `3.60x` | `23822` | `268322` | `74.2` | `0.0` | `110984` |
| `m5_fused_oa_batch` | `20` | `89.7` | `760.6` | `17.7` | `868.1` | `1.15x` | `3.23x` | `23822` | `277650` | `72.9` | `0.0` | `152576` |
| `m5_fused_oa_batch_2core` | `20` | `112.2` | `249.5` | `12.4` | `374.1` | `3.52x` | `1.39x` | `23822` | `113027` | `22.0` | `23.2` | `676864` |
| `cyclefree_pollard_rho` | `22` | `0.0` | `360.4` | `0.0` | `360.4` | `6.96x` | `1.00x` | `0` | `32104` | `4165.2` | `0.0` | `0` |
| `m5_baseline_radix` | `22` | `205.4` | `2510.3` | `12.4` | `2728.1` | `1.00x` | `7.57x` | `51274` | `643908` | `127.5` | `0.0` | `236724` |
| `m5_fused_oa_batch` | `22` | `220.9` | `1573.7` | `30.3` | `1824.9` | `1.60x` | `5.06x` | `51274` | `527482` | `98.1` | `0.0` | `316292` |
| `m5_fused_oa_batch_2core` | `22` | `232.0` | `549.6` | `16.2` | `797.7` | `4.57x` | `2.21x` | `51274` | `233441` | `31.8` | `28.8` | `840580` |
| `cyclefree_pollard_rho` | `24` | `0.0` | `492.0` | `0.0` | `492.0` | `9.66x` | `1.00x` | `0` | `62588` | `8129.2` | `0.0` | `0` |
| `m5_baseline_radix` | `24` | `515.3` | `4751.2` | `20.1` | `5286.5` | `1.00x` | `10.74x` | `116967` | `992455` | `130.2` | `0.0` | `573928` |
| `m5_fused_oa_batch` | `24` | `557.2` | `3108.5` | `53.9` | `3719.6` | `1.53x` | `7.56x` | `116967` | `932400` | `112.8` | `0.0` | `716864` |
| `m5_fused_oa_batch_2core` | `24` | `612.4` | `1256.7` | `26.3` | `1895.4` | `3.78x` | `3.85x` | `116967` | `486251` | `42.4` | `37.0` | `1241152` |
| `cyclefree_pollard_rho` | `26` | `0.0` | `765.3` | `0.0` | `765.3` | `20.59x` | `1.00x` | `0` | `136214` | `17705.5` | `0.0` | `0` |
| `m5_baseline_radix` | `26` | `1204.1` | `15754.0` | `45.5` | `17003.5` | `1.00x` | `22.22x` | `262731` | `2230014` | `192.1` | `0.0` | `1285348` |
| `m5_fused_oa_batch` | `26` | `1299.3` | `5367.6` | `99.8` | `6766.8` | `2.94x` | `8.84x` | `262731` | `1870833` | `145.5` | `0.0` | `2061636` |
| `m5_fused_oa_batch_2core` | `26` | `1394.0` | `2716.3` | `48.7` | `4159.1` | `5.80x` | `5.43x` | `262731` | `1170843` | `66.2` | `32.8` | `2585924` |

## 2. Independent Stream A' Replication at `p = 24` and `26` Bits (`4` targets/curve)

| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | `sr` vs base | vs `rho` | `tb_o30` | `tot_o30` | Trials | LP | Table Bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyclefree_pollard_rho` | `24` | `0.0` | `490.4` | `0.0` | `490.4` | `9.78x` | `1.00x` | `0` | `62124` | `8069.8` | `0.0` | `0` |
| `m5_baseline_radix` | `24` | `495.6` | `4797.3` | `19.4` | `5312.3` | `1.00x` | `10.83x` | `116967` | `1001691` | `131.5` | `0.0` | `573928` |
| `m5_fused_oa_batch` | `24` | `532.3` | `3209.9` | `69.3` | `3811.5` | `1.49x` | `7.77x` | `116967` | `972550` | `117.8` | `0.0` | `716864` |
| `m5_fused_oa_batch_2core` | `24` | `564.5` | `1324.2` | `27.9` | `1916.7` | `3.62x` | `3.91x` | `116967` | `509934` | `45.0` | `27.8` | `1241152` |
| `cyclefree_pollard_rho` | `26` | `0.0` | `729.6` | `0.0` | `729.6` | `22.70x` | `1.00x` | `0` | `127804` | `16611.2` | `0.0` | `0` |
| `m5_baseline_radix` | `26` | `1345.7` | `16559.7` | `56.0` | `17961.3` | `1.00x` | `24.62x` | `262731` | `2412360` | `211.0` | `0.0` | `1285348` |
| `m5_fused_oa_batch` | `26` | `1321.0` | `4950.4` | `84.0` | `6355.4` | `3.35x` | `8.71x` | `262731` | `1815334` | `140.8` | `0.0` | `2061636` |
| `m5_fused_oa_batch_2core` | `26` | `1374.2` | `2748.8` | `48.3` | `4171.3` | `6.02x` | `5.72x` | `262731` | `1194750` | `68.0` | `39.5` | `2585924` |

## 3. Key Findings (`[pcc:unverified]`)

- **Packed OA hash + `chunk=256` Montgomery batch + multi-hit/early-stop (`m5_fused_oa_batch`) wins decisively at `26` bits:** `search_ns` drops `2.94x` at `26` bits (`15754.0 -> 5367.6 us`, Stream A; `3.35x`, Stream A') and `1.53x` at `24` bits (`1.49x`, Stream A') as the radix bucket linear scan grows with `p` `[pcc:unverified]`.
- **Streaming `1LP`/`2`-core miss-collision cache (`m5_fused_oa_batch_2core`) is a massive unexpected win (refuting P3):** harvesting direct `4`-FB relations `R_1 - u_1 = ±(R_2 - u_2)` cuts trials from `112.8 -> 42.4` at `24` bits (`37.0` LP collisions) and `145.5 -> 66.2` at `26` bits, driving `search_ns` speedup to **`3.78x`** at `24` bits and **`5.80x`** at `26` bits (Stream A'; **`3.62x`** and **`6.02x`**) `[pcc:unverified]`.
- **Cold wall-clock gap vs `cyclefree_pollard_rho` collapses from `17.9x` (`#3360`) -> `11.46x` (`#3369`) -> `3.85x` at `24` bits:** and sits at **`5.43x`** (Stream A) / **`5.72x`** (Stream A') at `26` bits (down from `22.22x` / `24.62x` for `m5_baseline_radix`) `[pcc:unverified]`.
- **Asymptotic scaling (P2 holds):** `m5_fused_oa_batch_2core` vs `rho` still widens monotonically across `p`: `1.39x` (`20b`) -> `2.21x` (`22b`) -> `3.85x` (`24b`) -> `5.43x` (`26b`), matching the `3/5` vs `1/2` table exponent gap `[pcc:unverified]`.
- **Lean 4 proof:** `lean/SemaevSearchOpt.lean` (`leanprover/lean4:v4.34.1`, `7` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) proves `batched_query_strictly_cheaper`, `larger_chunk_lower_amortized`, `chunk256_beats_four_chunk64`, `chunk256_vs_unbatched_saving`, `packed_oa_beats_radix_scan`, `early_stop_monotone`, and `m5_search_opt_preserves_exponent_gap` `[pcc:unverified]`.
