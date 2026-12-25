# Predictions: M5-MISS-COLLISION-AUDIT-20261222

- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).
- **Do not edit after Commit 1.**

1. **P1 (Miss-collisions dominate solved relations in `2core` arms):** In `m5_fused_oa_batch_2core_{16k,64k,256k}`, `miss_hits / total_rels` will exceed `0.50` at `p = 24, 26, 28` bits (likely `0.70–0.98` as cache size grows to `256K`), showing that the cache is doing the majority of the relation-finding work rather than the `3`-sum left table `[pcc:unverified]`.
2. **P2 (Disguised birthday collision, local slope `>= 0.50`):** Across `24->26->28` bits, the `m5_fused_oa_batch_2core` arms will exhibit consecutive-pair local slopes `>= 0.50` (driven by both the `p^{3/5}` table build and the `O(sqrt(p))` birthday-collision cost), failing the falsifier criterion `[pcc:unverified]`.
3. **P3 (Bigger cache helps time only at `O(sqrt(p))` memory cost, still loses to `bsgs` and `rho`):** Increasing `LpCache` from `16K -> 64K -> 256K` slots (`0.5 MiB -> 2 MiB -> 8 MiB`) will reduce `search_ns` and trials at `26–28` bits, but the cold `total_ns` ratio vs `cyclefree_pollard_rho` will remain `>= 2.0x` at `26–28` bits and will be strictly dominated in memory-efficiency by `bsgs` (`O(sqrt(r))` memory) and `cyclefree_pollard_rho` (`O(1)` memory) `[pcc:unverified]`.
4. **P4 (Exact verification):** Every single solve (`360/360` across Stream A and Stream A') will satisfy `[x_cand]G == Q` (`100%`) `[pcc:unverified]`.
5. **P5 (`tb_ns` and `tb_ops30` parity across `m = 5` arms):** Table-build `ops30` will be identical across all four `m = 5` arms at each curve, while `tb_ns` grows slightly with `LpCache` zero-initialization (`16K -> 64K -> 256K`) `[pcc:unverified]`.
