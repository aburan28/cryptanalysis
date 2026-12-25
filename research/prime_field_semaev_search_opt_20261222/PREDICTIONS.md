# Predictions: SEMAEV-SEARCH-OPT-20261222

- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

1. **P1 (Packed OA hash eliminates radix linear-scan bottleneck):** Replacing the 256-bucket linear scan in `m5_baseline_radix` with the packed single-array `u64` flat OA hash table plus `chunk_size = 256` Montgomery-batched query addition and multi-hit / early-stop search will cut `search_ns` at `p = 16777259` (`24` bits) by **`>= 2.0x`** (likely `3x–10x` once the ~100-entry bucket scan is replaced by `O(1)` probing and per-hit `aG + bQ` regeneration is amortized) `[pcc:unverified]`.
2. **P2 (26-bit scaling gap widens against rho):** Because the `m = 5` wide `3`-sum table size grows as `p^{3/5}` (`0.60 > 0.50`), the cold `total_ns` ratio of `m5_fused_oa_batch` vs `cyclefree_pollard_rho` will be **larger at `26` bits than at `24` bits**, even if `24`-bit breaks `< 5.0x` `[pcc:unverified]`.
3. **P3 (1LP / 2-core overhead at `m = 5`):** `m5_fused_oa_batch_2core` will incur extra hash insert/lookup overhead on missing `dx` coordinates relative to `m5_fused_oa_batch`, so at small `p` (`20..26` bits) it will likely be slower or higher-memory unless birthday collisions significantly cut the number of trials required `[pcc:unverified]`.
4. **P4 (Exact verification):** Every single solve (`192/192` across Stream A and Stream A') will satisfy `[x_cand]G == Q` (`100%`) `[pcc:unverified]`.
5. **P5 (Table build parity):** `tb_ns` and `tb_ops30` of `m5_fused_oa_batch` and `m5_fused_oa_batch_2core` will stay close to `m5_baseline_radix` (within `~1.5x` wall time, same Montgomery-batched `3`-sum/`2`-sum build) `[pcc:unverified]`.
