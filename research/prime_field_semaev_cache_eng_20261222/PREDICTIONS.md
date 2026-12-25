# Predictions: SEMAEV-CACHE-ENG-20261222

- **Status:** **FROZEN** prior to implementation and measurement (Commit 1).

1. **P1 (Table-build Montgomery batching dominance):** Replacing unbatched `curve.add_counted` in the `3`-sum left-table build with chunked Montgomery batch inversion (`batch_inv_fp`) will reduce `tb_ns` and `tb_ops30` by `>= 2.5x` at `p = 16777259` (`24` bits) because each point addition trades `1` `F_p` inversion (weighted `30`) for `~3` `F_p` multiplications `[pcc:unverified]`.
2. **P2 (Lookup layout vs binary search):** At `p = 16777259` (`24` bits), `m5_flat_oa_hash` will cut `search_ns` relative to `m5_sorted_vec` by reducing `O(log |L|)` dependent binary-search branches to `O(1)` expected linear-probing slot reads `[pcc:unverified]`.
3. **P3 (Combined `>= 2.0x` cold speedup vs `m5_sorted_vec`):** `m5_radix_two_pass` (combining L1/L2-friendly radix buckets with Montgomery-batched `3`-sum table build) will cut cold `total_ns` by `>= 2.0x` vs `m5_sorted_vec` at `p = 16777259` (`24` bits), triggering the first disjunct of the falsifier `[pcc:unverified]`.
4. **P4 (Still behind `cyclefree_pollard_rho`):** Even after cache-friendly layout and Montgomery-batched table build, `m5_radix_two_pass` will remain slower than `cyclefree_pollard_rho` in wall-clock `total_ns/solve` at `p = 16777259` (`24` bits) because `|L| ~ p^{3/5}` and search `F_p` arithmetic dominate `[pcc:unverified]`.
5. **P5 (Exactness):** `192/192` (`100%`) blind solves across Stream A and Stream A' will verify `[x_cand]G == Q` `[pcc:unverified]`.
