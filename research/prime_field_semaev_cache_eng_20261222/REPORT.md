# SEMAEV-CACHE-ENG-20261222: Cache & Hash-Table Engineering for `m = 5` Wide Semaev MITM

- **Follow-up to:** PR `#3360` (`M5-M6-EXPONENT-TURNOVER-20261222`)
- **Lead:** `LEAD-ICP-semaev-cache-eng`
- **Solves:** `192/192` (`100%`) verified `[x_cand]G == Q` across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in `0.595 s` (`--release`, peak RSS `3952 KiB`) `[pcc:unverified]`
- **Falsifier verdict:** **NOT triggered** — at `p = 16777259` (`24` bits, Stream A), `m5_flat_oa_hash` achieves `1.25x` cold speedup vs `m5_sorted_vec` and `m5_radix_two_pass` achieves `1.39x` (below the frozen `2.0x` threshold), and both remain behind `cyclefree_pollard_rho` (`12.67x` and `11.46x` wall time, respectively) `[pcc:unverified]`
- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.

## 1. Stream A Cold Breakdown Across `p = 18..24` Bits (`8` targets/curve)

| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | vs `sv` | vs `rho` | `tb_o30` | `tot_o30` | `o30` vs `rho` | Table Bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyclefree_pollard_rho` | `18` | `0.0` | `211.9` | `0.0` | `211.9` | `4.13x` | `1.00x` | `0` | `7572` | `1.00x` | `0` |
| `m5_sorted_vec` | `18` | `111.7` | `758.0` | `5.1` | `874.9` | `1.00x` | `4.13x` | `48832` | `227092` | `29.99x` | `62336` |
| `m5_flat_oa_hash` | `18` | `100.9` | `575.3` | `4.7` | `680.9` | `1.28x` | `3.21x` | `48832` | `215327` | `28.44x` | `92992` |
| `m5_radix_two_pass` | `18` | `39.1` | `614.7` | `4.1` | `657.8` | `1.33x` | `3.10x` | `10870` | `177181` | `23.40x` | `48744` |
| `cyclefree_pollard_rho` | `20` | `0.0` | `286.9` | `0.0` | `286.9` | `5.37x` | `1.00x` | `0` | `17386` | `1.00x` | `0` |
| `m5_sorted_vec` | `20` | `297.3` | `1234.1` | `8.0` | `1539.4` | `1.00x` | `5.37x` | `109952` | `346808` | `19.95x` | `130816` |
| `m5_flat_oa_hash` | `20` | `291.3` | `1022.2` | `7.3` | `1320.9` | `1.17x` | `4.60x` | `109952` | `359100` | `20.65x` | `185344` |
| `m5_radix_two_pass` | `20` | `101.8` | `987.4` | `7.4` | `1096.5` | `1.40x` | `3.82x` | `23822` | `249276` | `14.34x` | `110984` |
| `cyclefree_pollard_rho` | `22` | `0.0` | `359.7` | `0.0` | `359.7` | `9.23x` | `1.00x` | `0` | `30513` | `1.00x` | `0` |
| `m5_sorted_vec` | `22` | `677.7` | `2630.5` | `11.1` | `3319.3` | `1.00x` | `9.23x` | `239302` | `667227` | `21.87x` | `271556` |
| `m5_flat_oa_hash` | `22` | `713.4` | `2325.3` | `10.7` | `3049.4` | `1.09x` | `8.48x` | `239302` | `743628` | `24.37x` | `369268` |
| `m5_radix_two_pass` | `22` | `222.7` | `2542.2` | `12.8` | `2777.7` | `1.19x` | `7.72x` | `51274` | `551852` | `18.09x` | `236724` |
| `cyclefree_pollard_rho` | `24` | `0.0` | `513.3` | `0.0` | `513.3` | `15.89x` | `1.00x` | `0` | `69751` | `1.00x` | `0` |
| `m5_sorted_vec` | `24` | `1635.2` | `6504.4` | `18.8` | `8158.4` | `1.00x` | `15.89x` | `549696` | `1418290` | `20.33x` | `577664` |
| `m5_flat_oa_hash` | `24` | `1529.1` | `4953.9` | `23.0` | `6506.1` | `1.25x` | `12.67x` | `549696` | `1505591` | `21.59x` | `736576` |
| `m5_radix_two_pass` | `24` | `493.5` | `5373.3` | `18.0` | `5884.8` | `1.39x` | `11.46x` | `116967` | `953281` | `13.67x` | `573928` |

## 2. Independent Stream A' Replication at `p = 16777259` (`24` bits, `4` targets/curve)

| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | vs `sv` | vs `rho` | `tb_o30` | `tot_o30` | `o30` vs `rho` | Table Bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cyclefree_pollard_rho` | `24` | `0.0` | `593.3` | `0.0` | `593.3` | `16.36x` | `1.00x` | `0` | `57639` | `1.00x` | `0` |
| `m5_sorted_vec` | `24` | `1964.0` | `7721.5` | `22.6` | `9708.0` | `1.00x` | `16.36x` | `549696` | `1498118` | `25.99x` | `577664` |
| `m5_flat_oa_hash` | `24` | `1740.6` | `5411.5` | `23.6` | `7175.8` | `1.35x` | `12.09x` | `549696` | `1509448` | `26.19x` | `736576` |
| `m5_radix_two_pass` | `24` | `520.8` | `7051.0` | `27.0` | `7598.9` | `1.28x` | `12.81x` | `116967` | `1046547` | `18.16x` | `573928` |

## 3. Key Findings (`[pcc:unverified]`)

- **Montgomery-batched table build cuts `tb` decisively:** at `24` bits (Stream A), `m5_radix_two_pass` cuts `tb_ns` by **`3.31x`** (`1635.2 us -> 493.5 us`) and `tb_ops30` by **`4.70x`** (`549696 -> 116967`), replicated on Stream A' (`3.77x` wall, `1964.0 us -> 520.8 us`) `[pcc:unverified]`.
- **Compact flat/radix tables shrink memory ~`4.1x` vs `std::collections::HashMap`:** table memory drops from `2378880` bytes (PR `#3360`) to `573928` bytes (`m5_radix_two_pass`) and `577664` bytes (`m5_sorted_vec`), with process peak RSS `3952 KiB` `[pcc:unverified]`.
- **Flat open-addressed hashing cuts `search_ns` modestly:** at `24` bits, `m5_flat_oa_hash` cuts `search_ns` by `1.31x` (`6504.4 us -> 4953.9 us`, Stream A; `1.43x`, Stream A') `[pcc:unverified]`.
- **Search-phase `F_p` arithmetic dominates the remaining gap:** once table build is Montgomery-batched, `search_ns` accounts for `91.3%` of `m5_radix_two_pass` cold runtime at `24` bits (`5373.3 / 5884.8 us`), keeping it **`11.46x`** behind `cyclefree_pollard_rho` (improved from `17.9x` in PR `#3360`) `[pcc:unverified]`.
- **Lean 4 proof:** `lean/SemaevCacheEng.lean` (`leanprover/lean4:v4.34.1`, `7` theorems, `0 sorry`, standard axioms only) proves `montgomery_batch_strictly_cheaper` (`w >= 7, n >= 2`), `montgomery_batch_w30_n128_saving`, `oa_radix_beats_bsearch`, `m5_wide_table_exp_gt_rho_exp`, and `constant_speedup_preserves_exponent_gap` `[pcc:unverified]`.
