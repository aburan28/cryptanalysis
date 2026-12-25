# Protocol: M7-ASYMMETRIC-SPLIT-20261222

## Objective
Direct follow-up to PR `#3380` (`M4-VS-M5-ENGINEERED-20261222`), which benchmarked balanced splits `m = 4 (2+2)`, `m = 5 (3+2)`, and `m = 6 (3+3)` using the clean engineered prime-field ECDLP index-calculus stack (**Montgomery-batched `k`-sum build + packed flat open-addressed linear-probing hash table + Montgomery-batched query EC addition, with ZERO miss-collision / 1LP / 2-core birthday cache**) and found that odd `m = 5 (3+2)` dominated both even `m = 4` and `m = 6` across `18–26` bits (`26b`: `m5 = 5.79 ms` vs `m4 = 23.55 ms` vs `m6 = 34.90 ms`, vs `rho = 0.79 ms` `[pcc:unverified]`).

This study tests **asymmetric splitting** (`m = 6` as `(4, 2)` and odd `m = 7` as `(4, 3)` with `|B| ≈ p^{1/7}`) against `m = 5 (3+2)` and cold blind `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) at `p in {20, 22, 24, 26}` bits on the exact same clean engineered stack (**zero miss-collision cache**).

## Arms
1. `m5_asym_3_2`: `|B| = max(4, round(p^{1/5}))`, `(3, 2)` MITM split (reference from PR `#3380`), **no miss-collision cache**.
2. `m6_asym_4_2`: `|B| = max(4, round(p^{1/6}))`, `(4, 2)` asymmetric MITM split, **no miss-collision cache**.
3. `m7_asym_4_3`: `|B| = max(4, round(p^{1/7}))`, `(4, 3)` asymmetric MITM split, **no miss-collision cache**.
4. `cyclefree_pollard_rho`: cold blind cycle-free Montgomery-batched DP Pollard rho (`W = 16`, `r_steps = 32`, non-backtracking via `prev_x`, doubling escape on `dx == 0`).

All three IC arms use `BUILD_BATCH = 128`, `FUSED_CHUNK = 256`, packed `u64` flat OA hash table, full-chunk multi-hit scanning, early stopping on `SparseEchelon::insert -> Some(x)`, and **zero miss-collision cache**.

## Curves
Ordinary prime-order short-Weierstrass curves `E(F_p) : y^2 = x^3 + a*x + b` (`a != 0`, `b != 0`, `r` prime, `r != p`) from PR `#3380`:
- `p1048583` (`20` bits): `p = 1048583`, `a = 1`, `b = 104`, `r = 1048601`, `G = (4, 49280)`, `dp_bits = 6`
- `p4194319` (`22` bits): `p = 4194319`, `a = 1`, `b = 57`, `r = 4194389`, `G = (2, 1628463)`, `dp_bits = 7`
- `p16777259` (`24` bits): `p = 16777259`, `a = 1`, `b = 17`, `r = 16781879`, `G = (1, 7999105)`, `dp_bits = 8`
- `p67108879` (`26` bits): `p = 67108879`, `a = 1`, `b = 70`, `r = 67103587`, `G = (1, 2026705)`, `dp_bits = 9`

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
- Consecutive-pair local log-log slopes across `[20→22, 22→24, 24→26]` bits.

## Frozen Falsifier
**`m6_asym_4_2` or `m7_asym_4_3` beats `m5_asym_3_2` by `>= 1.25x` OR beats `cyclefree_pollard_rho` in cold `total_ns` AND `ops30` at `p = 26` bits with `100%` `[x]G == Q`.**

## Freeze Discipline
This file, `PREDICTIONS.md`, `SEEDS.json`, and the top `docs/ACTIVE.md` bullet are committed in Commit 1 and never edited thereafter.
