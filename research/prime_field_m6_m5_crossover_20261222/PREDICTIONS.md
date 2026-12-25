# Predictions: M6-4-2-VS-M5-3-2-CROSSOVER-20261222

All predictions are frozen prior to implementing or executing any timed run.

- **P1 (Crossover at `p = 28` bits — falsifier part 1):** Because the left-table exponents obey `(k - 2) / k` monotonicity `3/5 (0.600) < 2/3 (0.667) < 5/7 (0.714)`, `m5_asym_3_2` will overtake `m6_asym_4_2` and `m7_asym_5_2` in cold `total_ns` AND `total_ops30` at `p = 28` bits (so the falsifier is predicted **not** to trigger).
- **P2 (No sub-rho crossover — falsifier part 2):** None of the three IC arms will beat `cyclefree_pollard_rho` in cold `total_ns` AND `total_ops30` at `p = 28` bits, because every `(k - 2, 2)` split has left-table exponent `(k - 2)/k > 1/2` for `k >= 5` and per-query work does not overcome the table-build exponent gap against `p^{1/2}` Pollard rho.
- **P3 (Table-build vs search tradeoff):** Higher `k` shrinks the right `2`-sum query list (`|B|^2` with `|B| ≈ p^{1/k}`), reducing `search_ns` per trial, while growing the left `(k-2)`-sum table as `p^{(k-2)/k}` and increasing `tb_ns` and `table_bytes_est` at `p = 28` bits.
- **P4 (Local slope ordering):** Across `[26→28]` bits, the local log-log slope of `tb_ns` and `table_left_entries` will rank `m5_asym_3_2 < m6_asym_4_2 < m7_asym_5_2`, tracking `0.600 < 0.667 < 0.714`.
- **P5 (Verification):** `100%` of solves across Stream A and Stream A' verify `[x]G == Q`.
