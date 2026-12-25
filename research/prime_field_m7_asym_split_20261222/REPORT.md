# M7-ASYMMETRIC-SPLIT-20261222: Asymmetric `m = 6 (4+2)` and `m = 7 (4+3)` vs `m = 5 (3+2)` and Pollard rho

> **Status:** Complete, Otto-audited (`refuted`, chain intact), Lean 4 verified (`10` theorems, `0 sorry`, standard axioms only). All empirical counts, ratios, exponents, and findings are tagged `[pcc:unverified]`.

## 1. Executive Summary & Falsifier Verdict

Direct follow-up to PR `#3380` (`M4-VS-M5-ENGINEERED-20261222`), testing **asymmetric splitting** (`m6_asym_4_2` with `(4,2)` and `m7_asym_4_3` with `(4,3)`, `|B| ≈ p^{1/7}`) against `m5_asym_3_2` (`(3,2)`) and cold blind `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) on the exact same clean engineered stack (**Montgomery-batched `k`-sum build `BUILD_BATCH = 128` + packed flat OA hash + Montgomery-batched query EC add `FUSED_CHUNK = 256`, ZERO miss-collision cache**) at `p in {20, 22, 24, 26}` bits.

- **Total runtime:** `0.732 s` single-threaded release (`peak_rss_kb = 6636`) `[pcc:unverified]`.
- **Correctness:** `192/192` (`100%`) solves verified `[x]G == Q` `[pcc:unverified]`.
- **Frozen falsifier:** *`m6_asym_4_2` or `m7_asym_4_3` beats `m5_asym_3_2` by `>= 1.25x` OR beats `cyclefree_pollard_rho` in cold `total_ns` AND `ops30` at `p = 26` bits with `100%` `[x]G == Q`.*
- **Verdict:** **NEGATIVE / NOT TRIGGERED** `[pcc:unverified]`. At `p = 26` bits (mean Stream A+A'):
  - `m6_asym_4_2`: `6.243 ms` / `1768392 ops30` (`0.994×` vs `m5_asym_3_2` in `total_ns`, `1.068×` in `ops30`; `0.118×` vs `rho`) `[pcc:unverified]`.
  - `m7_asym_4_3`: `18.533 ms` / `5686836 ops30` (`0.335×` vs `m5_asym_3_2` in `total_ns`, `0.332×` in `ops30`; `0.040×` vs `rho`) `[pcc:unverified]`.
  - `m5_asym_3_2`: `6.207 ms` / `1889191 ops30` (`8.4×` slower than `rho` in `total_ns`) `[pcc:unverified]`.
  - `cyclefree_pollard_rho`: `0.736 ms` / `133410 ops30` `[pcc:unverified]`.
- **Notable finding (`m6` asymmetric vs balanced):** Relative to PR `#3380`'s balanced `m6 (3+3)` (`34.90 ms` at `26b`), asymmetric `m6_asym_4_2` (`6.243 ms`) is roughly **`5.6×` faster** `[pcc:unverified]`, matching `m5_asym_3_2` at `26b` and beating it at `22b` and `24b` at the cost of a larger one-time table (`3.62 MB` vs `2.26 MB` at `26b`) `[pcc:unverified]`.

## 2. Combined Metrics (Stream A + A', `n = 12` per cell)

| Bits | Arm | `|B|` | `tb_ms` | `sr_ms` | `la_ms` | `mean_ms` | `mean_ops30` | `table_bytes` | Trials/Steps | Checks `[pcc:unverified]` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | `m5_asym_3_2` | 16 | 0.078 | 0.671 | 0.019 | 0.768 | 250010 | 169984 | 64.6 | 12/12 `[pcc:unverified]` |
| 20 | `m6_asym_4_2` | 10 | 0.098 | 1.029 | 0.012 | 1.139 | 382419 | 228736 | 140.6 | 12/12 `[pcc:unverified]` |
| 20 | `m7_asym_4_3` | 7 | 0.032 | 2.943 | 0.014 | 2.990 | 949008 | 47968 | 286.5 | 12/12 `[pcc:unverified]` |
| 20 | `cyclefree_pollard_rho` | 0 | 0.000 | 0.270 | 0.000 | 0.270 | 13153 | 0 | 1698.2 | 12/12 `[pcc:unverified]` |
| 22 | `m5_asym_3_2` | 21 | 0.164 | 1.760 | 0.033 | 1.957 | 580248 | 353336 | 109.2 | 12/12 `[pcc:unverified]` |
| 22 | `m6_asym_4_2` | 13 | 0.260 | 1.267 | 0.022 | 1.549 | 509338 | 689272 | 136.0 | 12/12 `[pcc:unverified]` |
| 22 | `m7_asym_4_3` | 9 | 0.075 | 3.997 | 0.022 | 4.095 | 1341359 | 174976 | 260.1 | 12/12 `[pcc:unverified]` |
| 22 | `cyclefree_pollard_rho` | 0 | 0.000 | 0.367 | 0.000 | 0.367 | 33547 | 0 | 4353.0 | 12/12 `[pcc:unverified]` |
| 24 | `m5_asym_3_2` | 28 | 0.389 | 3.191 | 0.055 | 3.636 | 968760 | 807808 | 118.0 | 12/12 `[pcc:unverified]` |
| 24 | `m6_asym_4_2` | 16 | 0.584 | 2.400 | 0.034 | 3.017 | 928510 | 1581056 | 192.9 | 12/12 `[pcc:unverified]` |
| 24 | `m7_asym_4_3` | 11 | 0.153 | 8.489 | 0.027 | 8.669 | 2695343 | 373952 | 342.2 | 12/12 `[pcc:unverified]` |
| 24 | `cyclefree_pollard_rho` | 0 | 0.000 | 0.485 | 0.000 | 0.485 | 62433 | 0 | 8109.4 | 12/12 `[pcc:unverified]` |
| 26 | `m5_asym_3_2` | 37 | 0.873 | 5.238 | 0.095 | 6.207 | 1889191 | 2264248 | 147.1 | 12/12 `[pcc:unverified]` |
| 26 | `m6_asym_4_2` | 20 | 1.461 | 4.733 | 0.049 | 6.243 | 1768392 | 3620416 | 269.8 | 12/12 `[pcc:unverified]` |
| 26 | `m7_asym_4_3` | 13 | 0.283 | 18.203 | 0.047 | 18.533 | 5686836 | 733888 | 488.3 | 12/12 `[pcc:unverified]` |
| 26 | `cyclefree_pollard_rho` | 0 | 0.000 | 0.736 | 0.000 | 0.736 | 133410 | 0 | 17340.8 | 12/12 `[pcc:unverified]` |

## 3. Consecutive-Pair Local Log-Log Slopes (Mean Stream A + A')

| Arm | Metric | `20→22` | `22→24` | `24→26` |
|---|---|---:|---:|---:|
| `m5_asym_3_2` | `total_ns` | 0.674 | 0.447 | 0.386 `[pcc:unverified]` |
| `m5_asym_3_2` | `total_ops30` | 0.607 | 0.370 | 0.482 `[pcc:unverified]` |
| `m5_asym_3_2` | `table_bytes` | 0.528 | 0.596 | 0.743 `[pcc:unverified]` |
| `m6_asym_4_2` | `total_ns` | 0.222 | 0.481 | 0.525 `[pcc:unverified]` |
| `m6_asym_4_2` | `total_ops30` | 0.207 | 0.433 | 0.465 `[pcc:unverified]` |
| `m6_asym_4_2` | `table_bytes` | 0.796 | 0.599 | 0.598 `[pcc:unverified]` |
| `m7_asym_4_3` | `total_ns` | 0.227 | 0.541 | 0.548 `[pcc:unverified]` |
| `m7_asym_4_3` | `total_ops30` | 0.250 | 0.503 | 0.539 `[pcc:unverified]` |
| `m7_asym_4_3` | `table_bytes` | 0.934 | 0.548 | 0.486 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | `total_ns` | 0.223 | 0.201 | 0.300 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | `total_ops30` | 0.675 | 0.448 | 0.548 `[pcc:unverified]` |

## 4. Stream Consistency (Stream A `n=8` vs Independent Stream A' `n=4` at `p = 26`)

| Arm | Stream A `mean_ms` | Stream A' `mean_ms` | Stream A `ops30` | Stream A' `ops30` |
|---|---:|---:|---:|---:|
| `m5_asym_3_2` | 6.060 | 6.500 | 1857590 | 1952393 `[pcc:unverified]` |
| `m6_asym_4_2` | 6.485 | 5.758 | 1814212 | 1676750 `[pcc:unverified]` |
| `m7_asym_4_3` | 18.854 | 17.890 | 5677291 | 5705926 `[pcc:unverified]` |
| `cyclefree_pollard_rho` | 0.753 | 0.702 | 136214 | 127804 `[pcc:unverified]` |

## 5. Formal Lean 4 Asymmetric-Split Bounds (`lean/M7AsymSplit.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `10` theorems, `0 sorry`, standard axioms only: `[propext, Quot.sound, Classical.choice]` or axiom-free) proves `[pcc:unverified]`:
- `max_split_ge_half`: for every split `(a, b)`, `max(a, b) / (a + b) >= 1/2`.
- `asym_split_gt_half`: whenever `a != b`, `max(a, b) / (a + b) > 1/2` strictly.
- `max_split_eq_half_iff`: equality holds iff `a = b`.
- `combined_split_ge_half` / `combined_split_gt_half`: `max(max(a, b), 1 + b) / (a + b) >= 1/2` (strictly `> 1/2` when `a != b` or `b >= 1`).
- `asym_exponent_ladder`: `rho (1/2) < m7_asym_4_3 (4/7) < m5_asym_3_2 (3/5) < m6_asym_4_2 (2/3)`.
- `tradeoff_identities`: `m7_asym_4_3` strictly improves combined exponent over `m5_asym_3_2`, while `m6_asym_4_2` matches `m6_bal_3_3`'s combined `2/3` by trading search (`2/3 -> 1/2`) for table (`1/2 -> 2/3`) `[pcc:unverified]`.

## 6. Otto Audit

- Ledger: `otto_lab/ledger.jsonl` (`10` entries, `chain intact, every decision re-derived`, `audit --reverify` exit `0`).
- Hypothesis 1: `m6_asym_4_2` vs `m5_asym_3_2` at `p = 67108879` (`26b`, Stream A) — **`refuted`** (effect `-7.01%` decrease, A/A control `0.00%`) `[pcc:unverified]`.
- Hypothesis 2: `m7_asym_4_3` vs `m5_asym_3_2` at `p = 67108879` (`26b`, Stream A) — **`refuted`** (effect `-211.12%` decrease, A/A control `0.00%`) `[pcc:unverified]`.

## 7. Interpretation

Asymmetric splitting dramatically rescues `m = 6` relative to balanced `(3,3)` (`34.90 ms` -> `6.243 ms` at `26b`) by shrinking the per-trial query list from `~p^{1/2}` to `~p^{1/3}` `[pcc:unverified]`. However, `m6_asym_4_2` merely ties `m5_asym_3_2` at `26b` (`0.994×` wall time, `1.068×` `ops30`) while consuming `1.6×` more table memory (`3.62 MB` vs `2.26 MB`) `[pcc:unverified]`. Meanwhile, `m7_asym_4_3` achieves the smallest table (`733,888` bytes at `26b`, `3.1×` smaller than `m5_asym_3_2`) and fastest build (`0.283 ms`), yet suffers `488.3` trials per solve at `|B| = 13` (`3.0×` slower overall than `m5_asym_3_2`, `25.2×` slower than `cyclefree_pollard_rho`) `[pcc:unverified]`.
