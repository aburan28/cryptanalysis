# Predictions: M7-ASYMMETRIC-SPLIT-20261222

All predictions are frozen prior to implementing or executing any timed run.

- **P1 (Falsifier — `m7_asym_4_3` vs `m5_asym_3_2`):** `m7_asym_4_3` (`(4,3)` split, table and search exponent `4/7 ≈ 0.5714`) is asymptotically tighter than `m5_asym_3_2` (`3/5 = 0.6000`) and may beat `m5_asym_3_2` by `>= 1.25x` at `p = 26` bits in cold `total_ns` and/or `total_ops30`, though smaller factor base `|B| ≈ p^{1/7}` increases relation-search overhead via higher `k`-sum collision degeneracy at small `p`.
- **P2 (No sub-rho crossover):** Neither `m6_asym_4_2` nor `m7_asym_4_3` will beat `cyclefree_pollard_rho` in cold `total_ns` AND `total_ops30` at `p = 26` bits, because every `(a, b)` split satisfies `max(a, b) / (a + b) >= 1/2` (strictly `> 1/2` whenever `a != b`), and search work `(1 + b) / (a + b) >= 1/2`.
- **P3 (Asymmetric `m = 6 (4+2)` vs balanced `m = 6 (3+3)`):** Pushing `m = 6` from `(3, 3)` to `(4, 2)` shrinks the per-trial query list from `~ p^{1/2}` to `~ p^{1/3}` while growing the one-time left table from `~ p^{1/2}` to `~ p^{2/3}`; at `p = 26` bits, `m6_asym_4_2` will show much lower `search_ns` than the balanced `m6` from PR `#3380` but much higher `table_bytes_est` and `tb_ns`.
- **P4 (Memory ladder):** At `p = 26` bits, `m7_asym_4_3` (`~ p^{4/7}`) will use fewer `table_bytes_est` than `m6_asym_4_2` (`~ p^{2/3}`), while all three IC arms remain orders of magnitude larger than `cyclefree_pollard_rho`.
- **P5 (Verification):** `100%` of solves across Stream A and Stream A' verify `[x]G == Q`.
