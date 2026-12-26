# CIANI-1LP-2LP-SCALE-20261222

**Lead closed:** `docs/ACTIVE.md:208` / `LEAD-TRF-ciani-plane-quartic-cubic-descent` (`EXP-PEXT-c1a403`)
**Prior reference:** PR `#3270` (`FQ2-FQ3-DESCENT-VS-RHO-20261222`)
**Frozen falsifier verdict:** **`FALSIFIED`** `[pcc:unverified]`

## Executive Summary

We extended PR `#3270`'s fast `O(log q)` 2-division Vélu-routed `F_{q^3}` Ciani `(2,2,2)` descent with **1-LP partial-relation collision elimination** and **2-LP signed gain-graph cycle closing** (plus streaming `2`-core leaf pruning) under strict **100% Pure IC** (`|B U L| < 0.45 * sqrt(r)`). We benchmarked all 5 methods cold across strictly ordinary (`t_E mod q != 0`), `j != 0, 1728` curves over `F_{q^3}` on blind Stream A and independent Stream A' through `q = 83` (`r = 142,799`, `17.12` bits `[pcc:unverified]`; `q = 103, 127` exceeded the `90 s` total compute budget due to the `O(|B|^2)` `native_s3` baseline scan).

Key empirical findings (all tagged `[pcc:unverified]`):
- **1-LP and 2-LP vs `ciani_full_only`:** `1`-LP collisions reduced mean cold `FPM` at `q = 31` (`0.9792x`, `1,005,312` vs `1,026,714` `[pcc:unverified]`), `q = 47` (`0.8379x`, `2,644,441` vs `3,155,956` `[pcc:unverified]`), and `q = 83` (`0.9105x`, `4,669,730` vs `5,129,014` `[pcc:unverified]`), with `2, 4, 3, 7` `1`-LP collisions recorded across `q = 31..83` `[pcc:unverified]`.
- **2-LP signed gain-graph saturation:** The `2`-LP gain graph accumulated `21, 91, 79, 236` signed edges (`427` total `[pcc:unverified]`), but `0` balanced cycles closed before the `0`-LP + `1`-LP solver finished `[pcc:unverified]` because the strict `|B U L| < 0.45 * sqrt(r)` Pure IC cap limits `|L| <= 121` at `q = 83` `[pcc:unverified]`.
- **Fast Ciani vs `native_s3`:** All three fast-routed Ciani arms beat `native_s3` across all `4` primes, reaching **`11.29x`** lower mean `FPM` at `q = 83` (`4,669,730` vs `52,736,844` `[pcc:unverified]`).
- **Crossover vs `cyclefree_pollard_rho` (`FALSIFIED`):** At `q = 83`, `ciani_1lp_2core` and `ciani_2lp_gain_2core` still required **`41.970x`** more mean `FPM` (`4,669,730` vs `111,263` `[pcc:unverified]`) and **`47.34x`** more mean wall-clock time (`10,247,122` vs `216,447` ns `[pcc:unverified]`) than `cyclefree_pollard_rho`.
- **Controls & Pure IC:** `100%` exact blind recovery (`40/40` method invocations `[pcc:unverified]`), `max |B U L| / sqrt(r) = 0.4181 < 0.45` `[pcc:unverified]`, planted positive control (`x_secret = 7`) and A/A determinism controls (`q = 47`) all passed `[pcc:unverified]`.

## Mean Results (Stream A + Stream A')

| `q` | `r` (`bits`) | `|B|` | `|L|` | `|B U L|/sqrt(r)` | `ciani_full_only` `FPM` | `ciani_1lp_2core` `FPM` | `ciani_2lp_gain_2core` `FPM` | `native_s3` `FPM` | `cyclefree_pollard_rho` `FPM` | `2lp / rho` | `2lp / full` | `s3 / 2lp` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `31` | `3,733` (`11.87`) `[pcc:unverified]` | `15` `[pcc:unverified]` | `14` `[pcc:unverified]` | `0.4092` `[pcc:unverified]` | `1,026,714` `[pcc:unverified]` | `1,005,312` `[pcc:unverified]` | `1,005,312` `[pcc:unverified]` | `4,046,087` `[pcc:unverified]` | `60,252` `[pcc:unverified]` | `16.685x` `[pcc:unverified]` | `0.9792x` `[pcc:unverified]` | `4.02x` `[pcc:unverified]` |
| `47` | `25,819` (`14.66`) `[pcc:unverified]` | `19` `[pcc:unverified]` | `48` `[pcc:unverified]` | `0.4170` `[pcc:unverified]` | `3,155,956` `[pcc:unverified]` | `2,644,441` `[pcc:unverified]` | `2,644,441` `[pcc:unverified]` | `8,284,253` `[pcc:unverified]` | `94,137` `[pcc:unverified]` | `28.091x` `[pcc:unverified]` | `0.8379x` `[pcc:unverified]` | `3.13x` `[pcc:unverified]` |
| `67` | `30,047` (`14.87`) `[pcc:unverified]` | `31` `[pcc:unverified]` | `41` `[pcc:unverified]` | `0.4154` `[pcc:unverified]` | `4,074,792` `[pcc:unverified]` | `4,074,792` `[pcc:unverified]` | `4,074,792` `[pcc:unverified]` | `32,623,370` `[pcc:unverified]` | `591,951` `[pcc:unverified]` | `6.884x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `8.01x` `[pcc:unverified]` |
| `83` | `142,799` (`17.12`) `[pcc:unverified]` | `37` `[pcc:unverified]` | `121` `[pcc:unverified]` | `0.4181` `[pcc:unverified]` | `5,129,014` `[pcc:unverified]` | `4,669,730` `[pcc:unverified]` | `4,669,730` `[pcc:unverified]` | `52,736,844` `[pcc:unverified]` | `111,263` `[pcc:unverified]` | `41.970x` `[pcc:unverified]` | `0.9105x` `[pcc:unverified]` | `11.29x` `[pcc:unverified]` |

## Wall-Clock Mean Latency (`ns/solve`)

| `q` | `ciani_full_only` | `ciani_1lp_2core` | `ciani_2lp_gain_2core` | `native_s3` | `cyclefree_pollard_rho` |
|---:|---:|---:|---:|---:|---:|
| `31` | `2,133,032` `[pcc:unverified]` | `2,181,892` `[pcc:unverified]` | `2,150,724` `[pcc:unverified]` | `7,320,054` `[pcc:unverified]` | `118,334` `[pcc:unverified]` |
| `47` | `6,691,616` `[pcc:unverified]` | `6,178,610` `[pcc:unverified]` | `6,994,403` `[pcc:unverified]` | `18,113,297` `[pcc:unverified]` | `213,713` `[pcc:unverified]` |
| `67` | `8,719,064` `[pcc:unverified]` | `9,239,039` `[pcc:unverified]` | `8,881,900` `[pcc:unverified]` | `60,451,520` `[pcc:unverified]` | `1,193,108` `[pcc:unverified]` |
| `83` | `10,770,654` `[pcc:unverified]` | `10,323,892` `[pcc:unverified]` | `10,247,122` `[pcc:unverified]` | `94,714,923` `[pcc:unverified]` | `216,447` `[pcc:unverified]` |

## Empirical OLS Scaling (`log2(mean total FPM)` vs `log2(r)`)

| Method | Slope | 95% CI | `R^2` |
|---|---:|---:|---:|
| `ciani_full_only` | `0.4537` `[pcc:unverified]` | `[-0.0004, 0.9079]` `[pcc:unverified]` | `0.9024` `[pcc:unverified]` |
| `ciani_1lp_2core` | `0.4351` `[pcc:unverified]` | `[-0.0639, 0.9340]` `[pcc:unverified]` | `0.8756` `[pcc:unverified]` |
| `ciani_2lp_gain_2core` | `0.4351` `[pcc:unverified]` | `[-0.0639, 0.9340]` `[pcc:unverified]` | `0.8756` `[pcc:unverified]` |
| `native_s3` | `0.7185` `[pcc:unverified]` | `[-0.3323, 1.7693]` `[pcc:unverified]` | `0.8123` `[pcc:unverified]` |
| `cyclefree_pollard_rho` | `0.2177` `[pcc:unverified]` | `[-1.7096, 2.1449]` `[pcc:unverified]` | `0.1056` `[pcc:unverified]` |

![CIANI-1LP-2LP-SCALE-20261222 Scaling Chart](REPORT.svg)

## Formal Verification & Audit

- **Lean 4 (`lean/CianiGainGraph.lean`, `leanprover/lean4:v4.34.1`):** Zero-dependency core Lean 4 (`lake build` exit `0`, `0 sorry`, no Mathlib). `11` theorems proved `[pcc:unverified]` covering sign group algebra, balanced cycle large-prime cancellation, path-compression potential composition, `2`-core leaf pruning invariants, and Ciani `V_4` involution quotient order (`|V_4| = 4`). Only `[propext]` used on integer-cancellation theorems; all others depend on zero axioms.
- **Rust (`native/`):** Zero-dependency standalone crate (`#![forbid(unsafe_code)]`), `cargo clippy --all-targets -- -D warnings` clean (`0` warnings), `4/4` release unit tests pass (`1.49 s` `[pcc:unverified]`).
- **Otto audit:** Verified `[pcc:unverified]` in `otto_lab/` with `check_experiment.py` (`accept`, `otto audit --reverify` exit `0`).
