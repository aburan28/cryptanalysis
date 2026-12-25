# Protocol: M6-4-2-VS-M5-3-2-CROSSOVER-20261222

## Objective
Direct follow-up to PR `#3381` (`M7-ASYMMETRIC-SPLIT-20261222`), which benchmarked asymmetric splits `m6_asym_4_2` (`4+2`) and `m7_asym_4_3` (`4+3`) against `m5_asym_3_2` (`3+2`) and cold blind `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) on the clean engineered prime-field ECDLP index-calculus stack (**Montgomery-batched `k`-sum build + packed flat open-addressed linear-probing hash table + Montgomery-batched query EC addition, with ZERO miss-collision / 1LP / 2-core birthday cache**). PR `#3381` observed `m6_asym_4_2` beating `m5_asym_3_2` at `22`b (`1.55 vs 1.96 ms` `[pcc:unverified]`) and `24`b (`3.02 vs 3.64 ms` `[pcc:unverified]`), and tying it at `26`b (`6.24 vs 6.21 ms`, `1.77M vs 1.89M ops30` `[pcc:unverified]`).

This study pushes one rung higher to `p = 28` bits and adds the extreme asymmetric split **`m7_asym_5_2` (`5+2`, table exponent `5/7 ≈ 0.714`)** to measure:
1. Where `m5_asym_3_2` (table exponent `3/5 = 0.600`) permanently overtakes `m6_asym_4_2` (table exponent `2/3 ≈ 0.667`).
2. How `m7_asym_5_2` (table exponent `5/7 ≈ 0.714`, tiny `2`-sum right list) behaves in `tb_ns`, `search_ns`, `la_ns`, `total_ns`, `ops30`, and `table_bytes_est`.
3. How all three IC arms compare against cold blind `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) across `p in {22, 24, 26, 28}` bits.

## Arms
1. `m5_asym_3_2`: `|B| = max(4, round(p^{1/5}))`, `(3, 2)` MITM split, **zero miss-collision cache**.
2. `m6_asym_4_2`: `|B| = max(4, round(p^{1/6}))`, `(4, 2)` asymmetric MITM split, **zero miss-collision cache**.
3. `m7_asym_5_2`: `|B| = max(4, round(p^{1/7}))`, `(5, 2)` asymmetric MITM split, **zero miss-collision cache**.
4. `cyclefree_pollard_rho`: cold blind cycle-free Montgomery-batched DP Pollard rho (`W = 16`, `r_steps = 32`, non-backtracking via `prev_x`, doubling escape on `dx == 0`).

All three IC arms use `BUILD_BATCH = 128`, `FUSED_CHUNK = 256`, packed `u64` flat OA hash table, full-chunk multi-hit scanning, early stopping on `SparseEchelon::insert -> Some(x)`, `MAX_K = 5` in `SumEntry`/`PendingAdd` (uniform layout across all three IC arms), and **zero miss-collision cache**.

## Curves
Ordinary prime-order short-Weierstrass curves `E(F_p) : y^2 = x^3 + a*x + b` (`a != 0`, `b != 0`, `r` prime, `r != p`):
- `p4194319` (`22` bits): `p = 4194319`, `a = 1`, `b = 57`, `r = 4194389`, `G = (2, 1628463)`, `dp_bits = 7`
- `p16777259` (`24` bits): `p = 16777259`, `a = 1`, `b = 17`, `r = 16781879`, `G = (1, 7999105)`, `dp_bits = 8`
- `p67108879` (`26` bits): `p = 67108879`, `a = 1`, `b = 70`, `r = 67103587`, `G = (1, 2026705)`, `dp_bits = 9`
- `p268435459` (`28` bits): `p = 268435459`, `a = 1`, `b = 19`, `r = 268450381`, `G = (2, 75957244)`, `dp_bits = 10`

## Blind Streams & Budget
- Stream A: `8` blind targets per curve (`DOM_STREAM_A_TARGETS = 0x1212343456567878`).
- Independent Stream A': `4` blind targets per curve (`DOM_STREAM_A_PRIME_TARGETS = 0x9A9ABCBCDEF01234`).
- Total runtime target: `< 90 s` single-threaded release binary (`cargo run --release`).
- Correctness gate: `100%` of solves must verify `[x]G == Q` over the exact group.

## Metrics
For every solve, record:
- `tb_ns`, `search_ns`, `la_ns`, `total_ns`
- `tb_ops30`, `search_ops30`, `la_ops30`, `total_ops30` (where `inv_w = 30`)
- `table_left_entries`, `table_right_entries`, `table_bytes_est`, `peak_rss_kb`
- `trials_or_steps`, `full_relations`, `verified`
- Consecutive-pair local log-log slopes across `[22→24, 24→26, 26→28]` bits.

## Frozen Falsifier
**`m6_asym_4_2` or `m7_asym_5_2` beats `m5_asym_3_2` in cold `total_ns` AND `ops30` at `p = 28` bits OR any IC arm beats `cyclefree_pollard_rho` at `p = 28` bits with `100%` `[x]G == Q`.**

## Freeze Discipline
This file, `PREDICTIONS.md`, `SEEDS.json`, and the top `docs/ACTIVE.md` bullet are committed in Commit 1 and never edited thereafter.
