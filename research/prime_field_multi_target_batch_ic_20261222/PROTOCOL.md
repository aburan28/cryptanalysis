# PROTOCOL: `MULTI-TARGET-BATCH-IC-20261222`

## 1. Objective

Measure the exact multi-target crossover `K*(p)` for **pure `m = 5` wide Semaev MITM index calculus** (`m5_pure_batch_ic`, **zero** miss-collision / `1LP` / `2`-core cache — exact `5`-FB and `dens == 0` table hits only) against both:

1. **`rho_independent_k`**: `K` independent cold blind `cyclefree_pollard_rho` runs (`O(K * sqrt(n))`), and
2. **`rho_multitarget_shared`**: true shared-DP multi-target Pollard rho (Kuhn–Struik two-phase: `G`-walk shared DP table of `T = ceil(sqrt(K * r))` steps followed by `K` per-target walks from `Q_j`, `O(sqrt(K * n))`).

We evaluate `K in {1, 4, 16, 64, 256}` independent blind targets on the **same** ordinary prime-order short-Weierstrass curve (`j != 0, 1728`, non-anomalous) at `p in {20, 22, 24}` bits across Stream A and independent Stream A'.

## 2. Explicit Numeric Falsifier (Frozen)

> **`m5_pure_batch_ic` beats true multi-target `rho_multitarget_shared` in total wall-clock `ns` AND `ops30` at `p = 24` bits for any `K in {1, 4, 16, 64, 256}` with `100%` `[x_j]G == Q_j`.**

- If triggered at any `K in {1, 4, 16, 64, 256}` at `p = 24` bits (both `total_ns(ic) < total_ns(rho_mt)` and `total_ops30(ic) < total_ops30(rho_mt)` with `100%` verified `[x_j]G == Q_j`), the falsifier is **TRIGGERED**.
- Otherwise it is **NOT TRIGGERED (NULL CONFIRMED)**.
- Secondary question (reported alongside, does not alter the falsifier): whether `m5_pure_batch_ic` beats `rho_independent_k` and at what crossover `K*(p)`.

## 3. Experimental Design & Arms

### 3.1 Curves (frozen in `SEEDS.json`)

- `p = 20`: `p1048583` (`p = 1048583`, `A = 1`, `B = 104`, `r = 1048601`, `G = (4, 49280)`)
- `p = 22`: `p4194319` (`p = 4194319`, `A = 1`, `B = 57`, `r = 4194389`, `G = (2, 1628463)`)
- `p = 24`: `p16777259` (`p = 16777259`, `A = 1`, `B = 17`, `r = 16781879`, `G = (1, 7999105)`)

All curves are ordinary (`j != 0, 1728`), prime order (`r` prime), non-anomalous (`p != r`), and validated at startup.

### 3.2 Arms

1. **`m5_pure_batch_ic`** (no miss-collision cache):
   - Factor base `FB`: first `B = max(4, round(p^{1/5}))` canonical points `(x, min(y, p - y))`.
   - One-time table build (`tb`): Montgomery-batched `3`-sum (`left_raw`) and `2`-sum (`right_list`) lists (`BUILD_BATCH = 128`), packed single-array `u64` flat open-addressed hash table `LeftLookup`.
   - One-time FB-solve (`fb_solve`): pure `G`-only blind trials `a*G` (`b = 0`) collecting exact `5`-FB / `dens == 0` table hits into `SparseEchelon` until rank `== B`, then exact back-substitution recovering `dlog_fb[0..B-1]`.
   - Online target queries (`K` targets): for each blind target `Q_j`, random `a*G + b*Q_j` trials with Montgomery-batched additions against `right_list` (`FUSED_CHUNK = 256`) and exact `LeftLookup` probes; the first table hit immediately solves `x_j = -(a + fb_sum) * b^{-1} mod r`.
   - Total cost: `tb + fb_solve + sum_{j=0}^{K-1} query_j`.
   - **Zero** miss-collision cache.

2. **`rho_independent_k`**:
   - For each target `Q_j` (`j = 0..K-1`), run an independent cold blind `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`, `prev_x` non-backtracking, doubling escape on `dx == 0`, `dp_bits = curve.dp_bits`).
   - Total cost: `sum_{j=0}^{K-1} rho_j`.

3. **`rho_multitarget_shared`** (true Kuhn–Struik shared-DP multi-target Pollard rho):
   - Shared pure-`G` step table (`R_STEPS = 32`, `S_i = u_i * G`).
   - Phase 1 (shared `G`-walk DP table): run `W = 16` Montgomery-batched `G`-walkers until `T = ceil(sqrt(K * r))` total steps are completed, inserting distinguished points `(x -> (y, a))` into a shared `HashMap`.
   - Phase 2 (per-target online walks): for each blind target `Q_j` (`j = 0..K-1`), launch `W = 16` Montgomery-batched walkers starting from `Q_j + c_w * G` (keeping `b = 1` on `Q_j`) until **any** walker hits a distinguished point in the shared `G`-table, recovering `x_j = (±a_g - a_q) mod r`.
   - DP rate: `dp_bits_mt = min(curve.dp_bits, max(2, floor(log2(sqrt(r / K))) - 2))` so trail-length overhead remains small relative to `sqrt(r / K)`.
   - Total cost: `phase1_g_walk + sum_{j=0}^{K-1} phase2_target_j`.

### 3.3 Cost Model & Verification

- **Exact field-op cost:** `ops30 = fp_mul + fp_sqr + 30 * fp_inv + fr_mul + 30 * fr_inv + table_ops`.
- **Wall-clock time:** `std::time::Instant` in nanoseconds per phase (`setup_ns`, `query_ns`, `total_ns`).
- **Verification:** every single recovered scalar `x_j` across every `(arm, curve, stream, K)` cell MUST satisfy `[x_j]G == Q_j`.
- **Blindness:** target scalars `x_j` are generated deterministically from domain-separated seeds in `SEEDS.json` and are never passed to any solver.
- **Streams:** Stream A and independent Stream A' use disjoint target and solver seeds.
- **Compute budget:** `< 90 s` total wall time in `--release`.
- **No `PCC-*` IDs minted;** all empirical counts, ratios, and exponents in markdown reports carry `[pcc:unverified]`.

## 4. Formal Verification (Lean 4)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) in `lean/MultiTargetBatchIC.lean` proving exact multi-target amortized crossover inequalities (`K * t_q + t_setup` vs `K * s` and vs `sqrt(K * n)` / `K * t_q + t_setup` vs `c * sqrt(K * n)`), monotonicity in `K`, and dominance conditions (`0 sorry`, standard axioms only).
