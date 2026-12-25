# Protocol: M4-VS-M5-ENGINEERED-20261222

## Objective
Benchmark the exact same clean engineered prime-field ECDLP index-calculus stack from PRs `#3369` and `#3371` — **Montgomery-batched radix/k-sum table build + packed flat open-addressed linear-probing hash table + Montgomery-batched query EC addition, with ZERO miss-collision / 1LP / 2-core birthday cache** — uniformly across `m = 4` (`(2,2)` split), `m = 5` (`(3,2)` split), and `m = 6` (`(3,3)` split) against cold blind cycle-free Montgomery-batched distinguished-point Pollard rho (`W = 16`, `r_steps = 32`).

## Arms
1. `m4_fused_oa_batch`: `|B| = max(4, round(p^{1/4}))`, `(2, 2)` MITM split, Montgomery-batched `2`-sum build (`BUILD_BATCH = 128`), packed `u64` flat OA hash table, Montgomery-batched query EC add (`FUSED_CHUNK = 256`), full-chunk multi-hit scanning, early stopping on `SparseEchelon::insert -> Some(x)`, **no miss-collision cache**.
2. `m5_fused_oa_batch`: `|B| = max(4, round(p^{1/5}))`, `(3, 2)` MITM split, exact same engineered stack, **no miss-collision cache**.
3. `m6_fused_oa_batch`: `|B| = max(4, round(p^{1/6}))`, `(3, 3)` MITM split, exact same engineered stack, **no miss-collision cache**.
4. `cyclefree_pollard_rho`: cold blind cycle-free Montgomery-batched DP Pollard rho (`W = 16`, `r_steps = 32`, non-backtracking via `prev_x`, doubling escape on `dx == 0`).

## Curves
Ordinary prime-order short-Weierstrass curves `E(F_p) : y^2 = x^3 + a*x + b` (`a != 0`, `b != 0`, `r` prime, `r != p`):
- `p262147` (`18` bits): `p = 262147`, `a = 1`, `b = 6`, `r = 262111`, `G = (2, 4)`, `dp_bits = 5`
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
- Consecutive-pair local log-log slopes across `[18→20, 20→22, 22→24, 24→26]` bits.

## Frozen Falsifier
**Any pure engineered `m in {4, 5, 6}` arm (no miss-collision cache) beats `cyclefree_pollard_rho` in cold `total_ns` AND `total_ops30` at `p = 24` or `p = 26` bits with local top-interval slope `< 0.50` and `100%` `[x]G == Q`.**

## Freeze Discipline
This file, `PREDICTIONS.md`, `SEEDS.json`, and the top `docs/ACTIVE.md` bullet are committed in Commit 1 and never edited thereafter.
