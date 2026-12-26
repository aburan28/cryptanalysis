# Report: M6-4-2-VS-M5-3-2-CROSSOVER-20261222

## Executive Summary & Falsifier Verdict

Direct follow-up to PR `#3381` (`M7-ASYMMETRIC-SPLIT-20261222`). All `192` solves across `p in {22, 24, 26, 28}` bits on blind Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) completed in `0.895 s` with `192/192` (`100%`) `[x]G == Q` verification `[pcc:unverified]`. Peak RSS was `12312` KiB `[pcc:unverified]`.

**Frozen falsifier:** *`m6_asym_4_2` or `m7_asym_5_2` beats `m5_asym_3_2` in cold `total_ns` AND `ops30` at `p = 28` bits OR any IC arm beats `cyclefree_pollard_rho` at `p = 28` bits with `100%` `[x]G == Q`.*

- **Verdict: TRIGGERED (part 1 only; no sub-rho crossover).** At `p = 28` bits (`p268435459`), `m6_asym_4_2` still beat `m5_asym_3_2` in **both** median cold `total_ns` (`12.183 ms` vs `12.891 ms`, `1.058x` faster `[pcc:unverified]`) **and** median `total_ops30` (`3,201,635` vs `3,872,176`, `1.209x` fewer ops `[pcc:unverified]`). `m7_asym_5_2` edged `m5_asym_3_2` in median wall time (`12.225 ms` vs `12.891 ms` `[pcc:unverified]`) but required slightly more `ops30` (`3,905,720` vs `3,872,176` `[pcc:unverified]`).
- **No sub-rho crossover:** At `p = 28` bits, `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) ran in `1.188 ms` and `291,002` `ops30` `[pcc:unverified]`, so the fastest IC arm (`m6_asym_4_2`) remained `10.26x` slower in wall time and `11.00x` higher in `ops30` `[pcc:unverified]`.
- **Why `m5` has not overtaken `m6` yet:** At `28` bits, `search_ns` still dominates `tb_ns` (`8.834 ms` vs `3.308 ms` for `m6`, `10.875 ms` vs `1.794 ms` for `m5` `[pcc:unverified]`). `m6_asym_4_2`'s smaller `2`-sum right list (`625` vs `2401` entries, `3.84x` smaller `[pcc:unverified]`) saves `2.041 ms` in `search_ns` while paying `1.514 ms` extra in `tb_ns` `[pcc:unverified]`. Because `tb_ns` scales at the Lean-proved `(k-2)/k` exponents, the `tb_ns` penalty is catching up rapidly.

## Combined Stream A + Stream A' Results (Medians, `n = 12` per cell)

| Bits | Arm | `|B|` | Left `L` | Right `R` | `table_bytes` | `tb_ms` | `search_ms` | `la_ms` | `total_ms` | `ops30` | Trials/Steps | Rels | `[x]G==Q` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 22 | `m5_asym_3_2` | 21 | 6167 | 441 | 353336 | 0.155 | 1.686 | 0.030 | 1.926 | 583,766 | 109.0 | 100.5 | 12/12 `[pcc:unverified]` |
| 22 | `m6_asym_4_2` | 13 | 9548 | 169 | 689272 | 0.254 | 1.139 | 0.021 | 1.414 | 482,002 | 127.0 | 109.5 | 12/12 `[pcc:unverified]` |
| 22 | `m7_asym_5_2` | 9 | 8361 | 81 | 479224 | 0.260 | 1.929 | 0.013 | 2.186 | 762,254 | 265.0 | 72.5 | 12/12 `[pcc:unverified]` |
| 22 | `cyclefree_pollard_rho` | 0 | 0 | 0 | 0 | 0.000 | 0.352 | 0.000 | 0.352 | 32,104 | 4167.0 | 0.0 | 12/12 `[pcc:unverified]` |
| 24 | `m5_asym_3_2` | 28 | 14644 | 784 | 807808 | 0.366 | 3.060 | 0.052 | 3.527 | 983,563 | 120.5 | 139.5 | 12/12 `[pcc:unverified]` |
| 24 | `m6_asym_4_2` | 16 | 22016 | 256 | 1581056 | 0.545 | 2.187 | 0.029 | 2.845 | 897,496 | 184.0 | 113.5 | 12/12 `[pcc:unverified]` |
| 24 | `m7_asym_5_2` | 11 | 22363 | 121 | 1122512 | 0.574 | 2.598 | 0.018 | 3.249 | 1,084,635 | 291.5 | 95.5 | 12/12 `[pcc:unverified]` |
| 24 | `cyclefree_pollard_rho` | 0 | 0 | 0 | 0 | 0.000 | 0.476 | 0.000 | 0.476 | 65,352 | 8488.0 | 0.0 | 12/12 `[pcc:unverified]` |
| 26 | `m5_asym_3_2` | 37 | 33552 | 1369 | 2264248 | 0.758 | 4.870 | 0.091 | 5.742 | 1,876,134 | 145.5 | 184.0 | 12/12 `[pcc:unverified]` |
| 26 | `m6_asym_4_2` | 20 | 51303 | 400 | 3620416 | 1.302 | 4.075 | 0.043 | 5.418 | 1,654,887 | 246.0 | 143.0 | 12/12 `[pcc:unverified]` |
| 26 | `m7_asym_5_2` | 13 | 50973 | 169 | 2439784 | 1.258 | 5.369 | 0.027 | 6.669 | 2,104,466 | 473.5 | 118.0 | 12/12 `[pcc:unverified]` |
| 26 | `cyclefree_pollard_rho` | 0 | 0 | 0 | 0 | 0.000 | 0.741 | 0.000 | 0.741 | 148,930 | 19361.0 | 0.0 | 12/12 `[pcc:unverified]` |
| 28 | `m5_asym_3_2` | 49 | 78439 | 2401 | 4920728 | 1.794 | 10.875 | 0.163 | 12.891 | 3,872,176 | 183.5 | 242.5 | 12/12 `[pcc:unverified]` |
| 28 | `m6_asym_4_2` | 25 | 130575 | 625 | 8116952 | 3.308 | 8.834 | 0.071 | 12.183 | 3,201,635 | 334.0 | 165.0 | 12/12 `[pcc:unverified]` |
| 28 | `m7_asym_5_2` | 16 | 142503 | 256 | 8427520 | 3.410 | 8.792 | 0.040 | 12.225 | 3,905,720 | 640.5 | 138.0 | 12/12 `[pcc:unverified]` |
| 28 | `cyclefree_pollard_rho` | 0 | 0 | 0 | 0 | 0.000 | 1.188 | 0.000 | 1.188 | 291,002 | 37840.5 | 0.0 | 12/12 `[pcc:unverified]` |

## Stream A vs Independent Stream A' at `p = 28` Bits (Medians)

| Arm | Stream A `total_ms` (`n=8`) | Stream A `ops30` | Stream A' `total_ms` (`n=4`) | Stream A' `ops30` |
|---|---:|---:|---:|---:|
| `m5_asym_3_2` | 13.105 `[pcc:unverified]` | 3,927,222 | 12.775 `[pcc:unverified]` | 3,808,057 |
| `m6_asym_4_2` | 12.183 `[pcc:unverified]` | 3,201,635 | 12.580 `[pcc:unverified]` | 3,276,294 |
| `m7_asym_5_2` | 12.544 `[pcc:unverified]` | 3,921,644 | 11.903 `[pcc:unverified]` | 3,778,383 |
| `cyclefree_pollard_rho` | 1.188 `[pcc:unverified]` | 291,002 | 0.992 `[pcc:unverified]` | 218,610 |

## Local Log-Log Slopes (`log2(v2/v1) / (b2 - b1)`)

| Metric | Arm | Theory | `22->24` | `24->26` | `26->28` |
|---|---|---:|---:|---:|---:|
| `tot_ms` | `m5_asym_3_2` | - | 0.437 | 0.351 | 0.583 `[pcc:unverified]` |
| `tot_ms` | `m6_asym_4_2` | - | 0.504 | 0.465 | 0.585 `[pcc:unverified]` |
| `tot_ms` | `m7_asym_5_2` | - | 0.286 | 0.519 | 0.437 `[pcc:unverified]` |
| `tot_ms` | `cyclefree_pollard_rho` | - | 0.216 | 0.320 | 0.341 `[pcc:unverified]` |
| `tb_ms` | `m5_asym_3_2` | 0.600 | 0.618 | 0.525 | 0.621 `[pcc:unverified]` |
| `tb_ms` | `m6_asym_4_2` | 0.667 | 0.552 | 0.628 | 0.673 `[pcc:unverified]` |
| `tb_ms` | `m7_asym_5_2` | 0.714 | 0.572 | 0.566 | 0.719 `[pcc:unverified]` |
| `ops30` | `m5_asym_3_2` | - | 0.376 | 0.466 | 0.523 `[pcc:unverified]` |
| `ops30` | `m6_asym_4_2` | - | 0.448 | 0.441 | 0.476 `[pcc:unverified]` |
| `ops30` | `m7_asym_5_2` | - | 0.254 | 0.478 | 0.446 `[pcc:unverified]` |
| `ops30` | `cyclefree_pollard_rho` | - | 0.513 | 0.594 | 0.483 `[pcc:unverified]` |
| `L` | `m5_asym_3_2` | 0.600 | 0.624 | 0.598 | 0.613 `[pcc:unverified]` |
| `L` | `m6_asym_4_2` | 0.667 | 0.603 | 0.610 | 0.674 `[pcc:unverified]` |
| `L` | `m7_asym_5_2` | 0.714 | 0.710 | 0.594 | 0.742 `[pcc:unverified]` |

## Formal Verification (Lean 4) & Otto Audit

- **Lean 4 (`leanprover/lean4:v4.34.1`, zero external deps):** `lean/M6M5Crossover.lean` proves `14` theorems with `0 sorry` and standard axioms only (`[]` for concrete `decide` theorems; `[propext, Quot.sound]` for universal theorems), establishing `(k-2)/k` strict monotonicity (`3/5 < 2/3 < 5/7 < 1`), the Pollard rho barrier `(k-2)/k > 1/2` for all `k >= 5`, decreasing right-list exponent `2/k`, and exact rational gaps (`1/15`, `1/21`, `4/35`) `[pcc:unverified]`.
- **Otto audit (`/home/adamburan/work/otto/bin/otto`):** `otto_lab/ledger.jsonl` records `10` entries (chain intact, `audit --reverify` exit `0`). At `p = 268435459` (`28`b, Stream A), `m6_asym_4_2` achieved a `2.97%` decrease in `mean_total_ns` vs `m5_asym_3_2` (A/A control `0.00%`, `supported` `[pcc:unverified]`), and `m7_asym_5_2` achieved a `4.44%` decrease in `mean_total_ns` vs `m5_asym_3_2` (A/A control `0.00%`, `supported` `[pcc:unverified]`).
- **Claim hygiene:** All empirical numbers in this report are tagged `[pcc:unverified]`; zero `PCC-*` IDs were minted.

## Note on `m6` vs `m5` Crossover

The `[26->28]` `tb_ms` slopes match the Lean-proved table exponents closely (`0.621` vs `0.600`, `0.673` vs `0.667`, `0.719` vs `0.714` `[pcc:unverified]`). A follow-up experiment at `p in {28, 30, 32}` bits can pinpoint the exact curve size where `m5_asym_3_2`'s smaller `tb_ns` and `table_bytes_est` permanently overtake `m6_asym_4_2`.

![Scaling Chart](REPORT.svg)
