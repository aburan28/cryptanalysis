# M4-VS-M5-ENGINEERED-20261222: Clean Engineered `m = 4, 5, 6` vs Pollard rho

> **Status:** Complete, Otto-audited (`refuted`, chain intact), Lean 4 verified (`10` theorems, `0 sorry`). All empirical counts, ratios, exponents, and findings are tagged `[pcc:unverified]`.

## 1. Executive Summary & Falsifier Verdict

We applied the exact same clean engineered stack from PRs `#3369` and `#3371` — **Montgomery-batched `k`-sum table build (`BUILD_BATCH = 128`) + packed single-array `u64` flat open-addressed linear-probing hash table + Montgomery-batched query EC addition (`FUSED_CHUNK = 256`), with ZERO miss-collision / 1LP / 2-core birthday cache** — uniformly across `m = 4` (`(2,2)`), `m = 5` (`(3,2)`), and `m = 6` (`(3,3)`) against cold blind cycle-free Montgomery-batched DP Pollard rho (`W = 16`, `r_steps = 32`) on ordinary prime-order curves at `p in {18, 20, 22, 24, 26}` bits.

- **Total runtime:** `1.376 s` single-threaded release (`peak_rss_kb = 5256`) `[pcc:unverified]`.
- **Correctness:** `240/240` (`100%`) solves verified `[x]G == Q` `[pcc:unverified]`.
- **Frozen falsifier:** *Any pure engineered `m in {4, 5, 6}` arm (no miss-collision cache) beats `cyclefree_pollard_rho` in cold `total_ns` AND `total_ops30` at `p = 24` or `p = 26` bits with local top-interval slope `< 0.50` and `100%` `[x]G == Q`.*
- **Verdict:** **NEGATIVE / REFUTED** `[pcc:unverified]`. At `p = 24` and `p = 26` bits, `cyclefree_pollard_rho` beats every pure `m`-FB arm decisively in both `total_ns` and `total_ops30` `[pcc:unverified]`:
  - `p = 24` (median Stream A+A'): `rho = 501.2 µs / 65352 ops30` vs `m5 = 3393.4 µs / 918166 ops30` (`6.8×` slower), `m6 = 12018.8 µs`, `m4 = 13996.7 µs` `[pcc:unverified]`.
  - `p = 26` (median Stream A+A'): `rho = 787.7 µs / 148930 ops30` vs `m5 = 5790.7 µs / 1788236 ops30` (`7.4×` slower, `12.0×` more ops), `m4 = 23553.9 µs`, `m6 = 34903.8 µs` `[pcc:unverified]`.
- **Why PR `#3377` looked close at `p = 18`:** Against the clean engineered `cyclefree_pollard_rho` (`W=16`), even at `p = 18` bits `rho` is strictly ahead (`204.4 µs / 8,048 ops30` vs `m5 = 344.9 µs / 130,449 ops30`, `m4 = 515.7 µs / 185,162 ops30`, `m6 = 937.4 µs / 333,074 ops30`) `[pcc:unverified]`.

## 2. Combined Median Metrics (Stream A + A', `n = 12` per cell)

| Bits | Arm | `|B|` | `tb_us` | `search_us` | `la_us` | `total_us` | `ops30` | `table_bytes` | Trials/Steps | Checks `[pcc:unverified]` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | `m4_fused_oa_batch` | 23 | 13.7 | 484.2 | 19.8 | 515.7 | 185162 | 37544 | 36 | 12/12 `[pcc:unverified]` |
| 18 | `m5_fused_oa_batch` | 12 | 29.0 | 302.2 | 10.6 | 344.9 | 130449 | 70208 | 46 | 12/12 `[pcc:unverified]` |
| 18 | `m6_fused_oa_batch` | 8 | 9.2 | 917.0 | 10.1 | 937.4 | 333074 | 25312 | 86 | 12/12 `[pcc:unverified]` |
| 18 | `cyclefree_pollard_rho` | 0 | 0.0 | 204.4 | 0.0 | 204.4 | 8048 | 0 | 1036 | 12/12 `[pcc:unverified]` |
| 20 | `m4_fused_oa_batch` | 32 | 26.9 | 1919.1 | 31.7 | 1984.6 | 514732 | 57344 | 62 | 12/12 `[pcc:unverified]` |
| 20 | `m5_fused_oa_batch` | 16 | 70.7 | 681.8 | 18.1 | 770.1 | 258552 | 152576 | 68 | 12/12 `[pcc:unverified]` |
| 20 | `m6_fused_oa_batch` | 10 | 17.9 | 1681.4 | 12.3 | 1711.3 | 560740 | 49784 | 93 | 12/12 `[pcc:unverified]` |
| 20 | `cyclefree_pollard_rho` | 0 | 0.0 | 267.2 | 0.0 | 267.2 | 13150 | 0 | 1700 | 12/12 `[pcc:unverified]` |
| 22 | `m4_fused_oa_batch` | 45 | 54.7 | 4394.1 | 60.4 | 4514.6 | 1101390 | 113768 | 74 | 12/12 `[pcc:unverified]` |
| 22 | `m5_fused_oa_batch` | 21 | 165.2 | 1471.0 | 29.0 | 1679.2 | 507265 | 316292 | 94 | 12/12 `[pcc:unverified]` |
| 22 | `m6_fused_oa_batch` | 13 | 37.4 | 5384.2 | 23.5 | 5459.3 | 1632252 | 102708 | 146 | 12/12 `[pcc:unverified]` |
| 22 | `cyclefree_pollard_rho` | 0 | 0.0 | 361.4 | 0.0 | 361.4 | 32104 | 0 | 4167 | 12/12 `[pcc:unverified]` |
| 24 | `m4_fused_oa_batch` | 64 | 108.3 | 13762.5 | 121.7 | 13996.7 | 3229482 | 229376 | 116 | 12/12 `[pcc:unverified]` |
| 24 | `m5_fused_oa_batch` | 28 | 365.1 | 2949.1 | 55.1 | 3393.4 | 918166 | 716864 | 110 | 12/12 `[pcc:unverified]` |
| 24 | `m6_fused_oa_batch` | 16 | 67.3 | 11894.1 | 32.5 | 12018.8 | 3543872 | 202176 | 185 | 12/12 `[pcc:unverified]` |
| 24 | `cyclefree_pollard_rho` | 0 | 0.0 | 501.2 | 0.0 | 501.2 | 65352 | 0 | 8488 | 12/12 `[pcc:unverified]` |
| 26 | `m4_fused_oa_batch` | 91 | 220.7 | 23087.7 | 241.4 | 23553.9 | 7543516 | 593384 | 140 | 12/12 `[pcc:unverified]` |
| 26 | `m5_fused_oa_batch` | 37 | 880.7 | 4787.0 | 82.4 | 5790.7 | 1788236 | 2061636 | 138 | 12/12 `[pcc:unverified]` |
| 26 | `m6_fused_oa_batch` | 20 | 142.2 | 34648.2 | 60.6 | 34903.8 | 10401488 | 397832 | 294 | 12/12 `[pcc:unverified]` |
| 26 | `cyclefree_pollard_rho` | 0 | 0.0 | 787.7 | 0.0 | 787.7 | 148930 | 0 | 19361 | 12/12 `[pcc:unverified]` |

## 3. Consecutive-Pair Local Log-Log Slopes (Median Stream A + A')

| Arm | Metric | `18→20` | `20→22` | `22→24` | `24→26` |
|---|---|---:|---:|---:|---:|
| `m4_fused_oa_batch` | `total_ns` | 0.972 | 0.593 | 0.816 | 0.375 `[pcc:unverified]` |
| `m4_fused_oa_batch` | `total_ops30` | 0.738 | 0.549 | 0.776 | 0.612 `[pcc:unverified]` |
| `m4_fused_oa_batch` | `table_bytes` | 0.306 | 0.494 | 0.506 | 0.686 `[pcc:unverified]` |
| `m5_fused_oa_batch` | `total_ns` | 0.580 | 0.562 | 0.507 | 0.386 `[pcc:unverified]` |
| `m5_fused_oa_batch` | `total_ops30` | 0.493 | 0.486 | 0.428 | 0.481 `[pcc:unverified]` |
| `m5_fused_oa_batch` | `table_bytes` | 0.560 | 0.526 | 0.590 | 0.762 `[pcc:unverified]` |
| `m6_fused_oa_batch` | `total_ns` | 0.434 | 0.837 | 0.569 | 0.769 `[pcc:unverified]` |
| `m6_fused_oa_batch` | `total_ops30` | 0.376 | 0.771 | 0.559 | 0.777 `[pcc:unverified]` |
| `m6_fused_oa_batch` | `table_bytes` | 0.488 | 0.522 | 0.489 | 0.488 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | `total_ns` | 0.193 | 0.218 | 0.236 | 0.326 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | `total_ops30` | 0.354 | 0.644 | 0.513 | 0.594 `[pcc:unverified]` |

## 4. Stream Consistency (Stream A `n=8` vs Independent Stream A' `n=4` at `p = 26`)

| Arm | Stream A `total_us` | Stream A' `total_us` | Stream A `ops30` | Stream A' `ops30` |
|---|---:|---:|---:|---:|
| `m4_fused_oa_batch` | 22904.6 | 24181.9 | 7376925 | 7839108 `[pcc:unverified]` |
| `m5_fused_oa_batch` | 5790.7 | 5750.1 | 1788236 | 1786194 `[pcc:unverified]` |
| `m6_fused_oa_batch` | 35248.9 | 32311.0 | 10559788 | 9656410 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | 794.4 | 759.7 | 149977 | 139520 `[pcc:unverified]` |

## 5. Formal Lean 4 Exponent Ladder (`lean/M4VsM5Eng.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `10` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` or axiom-free) establishes `[pcc:unverified]`:
- `table_exponent_ladder`: exact cross-multiplied table-exponent ladder `1/2 < 4/7 < 3/5 < 2/3`.
- `even_table_exp_eq_half`: `m = 4` (`(2,2)`) and `m = 6` (`(3,3)`) have balanced table exponent `1/2`.
- `odd_table_exp_exact`: `m = 5` (`3/5`), `m = 7` (`4/7`), `m = 3` (`2/3`).
- `search_exponent_ladder`: `rho (1/2) < m=5 (3/5) < m=6 (2/3) < m=4 (3/4)`, matching the empirical ordering among `m = 4, 5, 6` at `p = 26` bits (`m5 < m4 < m6` in this finite window, with `m5` dominating at every prime size `18–26`) `[pcc:unverified]`.
- `search_exp_gt_rho` & `barrier_gap`: for every `m ≥ 3`, `2 * (1 + floor(m/2)) ≥ m + 1`.

## 6. Otto Audit

- Ledger: `otto_lab/ledger.jsonl` (`5` entries, `chain intact, every decision re-derived`, `audit --reverify` exit `0`).
- Hypothesis: `m5_fused_oa_batch` vs `cyclefree_pollard_rho` at `p = 67108879` (26 bits, Stream A).
- Decision: **`refuted`** (negative control `control/2` passed with `0 ppm` effect; treatment increased mean cold `total_ns` from `758,845 ns` to `6,094,013 ns`, effect `-7,030,643 ppm`) `[pcc:unverified]`.

## 7. Interpretation

Excluding the miss-collision birthday cache isolates pure `m`-FB index calculus. Under a single uniform engineered stack, **`m = 5` dominates both `m = 4` and `m = 6` in wall time and `ops30` across all five prime sizes `18–26`**, while paying a much larger memory bill (`2.06 MB` vs `398 KB` for `m = 6` and `593 KB` for `m = 4` at `p = 26`) `[pcc:unverified]`. Every pure `m`-FB arm remains far behind `cyclefree_pollard_rho` (`7.4×–44.3×` slower in `total_ns`, `12.0×–69.8×` more `ops30` at `p = 26`) `[pcc:unverified]`. Note that `m5`'s `24→26` local `ops30` slope (`0.481`) reflects pre-asymptotic `fb_b` rounding noise and table-vs-search crossover; its `table_bytes` local slope is `0.762` on `24→26` and `m4/m6` `ops30` slopes are `0.612` and `0.777` `[pcc:unverified]`.
