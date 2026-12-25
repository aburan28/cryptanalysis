# PREDICTIONS: `MULTI-TARGET-BATCH-IC-20261222`

Frozen prior to implementation and measurement. No `PCC-*` IDs minted.

- **P1 (Per-target amortized scaling of `m5_pure_batch_ic`):** Because the factor-base table build and FB-solve are paid **once** per curve (`t_setup`) and each extra blind target `Q_j` requires only `O(1)` trials of `|R|` batched additions (`t_q = O(p^{2/5})`), the amortized cost per target `(t_setup + K * t_q) / K` will drop monotonically across `K = 1 -> 4 -> 16 -> 64 -> 256` at all three bit sizes `20, 22, 24`.

- **P2 (Crossover vs `rho_independent_k`):** Because `m5_pure_batch_ic` scales linearly with slope `t_q` (`O(K * p^{2/5})`) while `rho_independent_k` scales as `O(K * p^{1/2})`, pure `m = 5` IC will cross over and **beat `rho_independent_k`** in both `total_ns` and `total_ops30` for sufficiently large `K` (expected `K* <= 64` at `p = 20, 22, 24` bits).

- **P3 (Comparison vs true multi-target `rho_multitarget_shared` — Falsifier):** `rho_multitarget_shared` scales as `O(sqrt(K * n))` (sublinear in `K`), whereas `m5_pure_batch_ic` scales as `t_setup + K * t_q` (linear in `K` with `t_q = O(p^{2/5})`). For fixed `p = 24`, at sufficiently small `K` `t_setup` dominates, while at large `K` `K * t_q` grows linearly against `sqrt(K * n)`. We predict **it is possible** that at an intermediate `K` (e.g. `K = 16, 64, 256`), `t_q < sqrt(n / K)` — or that the falsifier is triggered if the `p^{2/5}` query constant beats the `rho_multitarget_shared` constant at `p = 24` bits. This is tested directly by the frozen falsifier.

- **P4 (100% Verification):** Every single target across all `(arm, curve, stream, K)` cells achieves `[x_j]G == Q_j`.
