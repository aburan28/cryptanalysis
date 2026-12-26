# CIANI-2LP-Q251-SCALE-20261222

**Follow-up to:** PR `#3355` (`CIANI-1LP-2LP-SCALE-20261222`)
**Primary falsifier verdict (cold vs `rho20` at `q = 251`):** **`FALSIFIED`** `[pcc:unverified]`
**Secondary falsifier verdict (`2-LP <= 0.90 * 1-LP` at `q = 251`):** **`FALSIFIED`** `[pcc:unverified]`

## Executive Summary

Dropping `native_s3` and fixing a sign bug in the Hasse-BSGS curve-selection helper (`ec.rs`) cut total compute time dramatically, allowing us to benchmark **all `7` primes** `q in {67, 83, 103, 127, 151, 199, 251}` (`r = 37,691` to `1,977,187`, `15.20` to `20.91` bits `[pcc:unverified]`) in **`3.154 s` total** `[pcc:unverified]` under strict **Pure IC** (`|B U L| / sqrt(r) < 0.45`, max observed `0.4196` `[pcc:unverified]`). Every prime ran blind Stream A + independent Stream A' for `ciani_full_only`, `ciani_1lp_2core`, and `ciani_2lp_gain_2core`, **`n = 20` independent blind targets** for `cyclefree_pollard_rho` (`140` rho solves total `[pcc:unverified]`), and **amortized multi-target (`K = 1, 10, 50`)** evaluation with `10` independent online targets per prime per mode (`210` online solves `[pcc:unverified]`).

Key empirical findings (all tagged `[pcc:unverified]`):
- **Primary falsifier (`FALSIFIED`):** At `q = 251` (`r = 1,977,187`), `ciani_1lp_2core` and `ciani_2lp_gain_2core` required **`156.370x`** more cold mean `FPM` (`43,187,626` vs `276,188` `[pcc:unverified]`) and **`172.71x`** more wall-clock time (`91,235,452` vs `528,264` ns `[pcc:unverified]`) than `cyclefree_pollard_rho` (`n = 20` mean).
- **Secondary falsifier (`FALSIFIED`):** Across all `7` primes, the `2-LP` signed gain graph logged **`2,690` signed edges** (`94, 141, 140, 288, 626, 479, 922` `[pcc:unverified]`), yet **`0` balanced cycles closed** before the `0-LP + 1-LP` solver finished `[pcc:unverified]`, so `ciani_2lp_gain_2core` matched `ciani_1lp_2core` identically at every prime (`1.0000x` `[pcc:unverified]`). Meanwhile `1-LP` collisions (`44` total `[pcc:unverified]`) reduced cold `FPM` vs `ciani_full_only` by `3.90%`–`29.42%` `[pcc:unverified]` at `6/7` primes (`6.01%` reduction at `q = 251` `[pcc:unverified]`).
- **Corrected scaling slope (revising PR `#3355`):** Over the wider `q = 67..251` span (`15.20..20.91` bits), Ciani's empirical cold `log2(FPM)` vs `log2(r)` slope is **`0.6620`** (`ciani_full_only`, 95% CI `[0.5013, 0.8227]`, `R^2 = 0.9573` `[pcc:unverified]`) and **`0.7114`** (`ciani_1lp_2core` and `ciani_2lp_gain_2core`, 95% CI `[0.5464, 0.8765]`, `R^2 = 0.9609` `[pcc:unverified]`), substantially steeper than PR `#3355`'s 4-point `0.4351` estimate.
- **Amortized multi-target (`K = 1, 10, 50`):** Reusing precomputed factor-base discrete logs (`{log_G(P_i)}`) + resolved `1-LP` logs drops per-target cost sharply: at `q = 83`, `K = 50` reaches **`1.045x`** `rho20` mean `FPM` (`190,535` vs `182,404` `[pcc:unverified]`), and online-only query cost beats `rho20` median at `q = 67, 83, 127` (`83,904` vs `88,095`, `79,558` vs `103,368`, `116,498` vs `131,713` `[pcc:unverified]`). However, amortized `K = 50` still scales with slope **`0.6183`** `[pcc:unverified]` (`11.378x` `rho20` mean at `q = 251` `[pcc:unverified]`), so even online descent does not stay below `O(sqrt(r))` under strict Pure IC.
- **Controls:** `100%` exact recovery `[x]G == Q` across all cold, `rho20`, and amortized online invocations; planted positive control (`q = 67, x = 7`), A/A determinism control (`q = 83`), and strict Pure IC (`max |B U L| / sqrt(r) = 0.4196 < 0.45` `[pcc:unverified]`) all passed.

## Cold Single-Target Mean Results (Stream A + A') vs `rho20`

| `q` | `r` (`bits`) | `|B|` | `|L|` | `IC` | `full` `FPM` | `1lp` `FPM` | `2lp` `FPM` | `rho20` mean (`med`) | `2lp/full` | `2lp/rho` | `1LP` coll | `2LP` edges (`cyc`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `67` | `37,691` (`15.20`) `[pcc:unverified]` | `32` `[pcc:unverified]` | `49` `[pcc:unverified]` | `0.4172` `[pcc:unverified]` | `3,253,734` `[pcc:unverified]` | `2,296,548` `[pcc:unverified]` | `2,296,548` `[pcc:unverified]` | `89,719` (`88,095`) `[pcc:unverified]` | `0.7058x` `[pcc:unverified]` | `25.597x` `[pcc:unverified]` | `2` `[pcc:unverified]` | `94` (`0`) `[pcc:unverified]` |
| `83` | `71,359` (`16.12`) `[pcc:unverified]` | `42` `[pcc:unverified]` | `73` `[pcc:unverified]` | `0.4193` `[pcc:unverified]` | `4,790,757` `[pcc:unverified]` | `4,107,366` `[pcc:unverified]` | `4,107,366` `[pcc:unverified]` | `182,404` (`103,368`) `[pcc:unverified]` | `0.8574x` `[pcc:unverified]` | `22.518x` `[pcc:unverified]` | `6` `[pcc:unverified]` | `141` (`0`) `[pcc:unverified]` |
| `103` | `91,079` (`16.47`) `[pcc:unverified]` | `52` `[pcc:unverified]` | `71` `[pcc:unverified]` | `0.4175` `[pcc:unverified]` | `4,983,136` `[pcc:unverified]` | `4,983,136` `[pcc:unverified]` | `4,983,136` `[pcc:unverified]` | `291,828` (`115,400`) `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` | `17.076x` `[pcc:unverified]` | `0` `[pcc:unverified]` | `140` (`0`) `[pcc:unverified]` |
| `127` | `256,133` (`17.97`) `[pcc:unverified]` | `63` `[pcc:unverified]` | `147` `[pcc:unverified]` | `0.4189` `[pcc:unverified]` | `11,567,098` `[pcc:unverified]` | `10,881,716` `[pcc:unverified]` | `10,881,716` `[pcc:unverified]` | `142,919` (`131,713`) `[pcc:unverified]` | `0.9407x` `[pcc:unverified]` | `76.139x` `[pcc:unverified]` | `5` `[pcc:unverified]` | `288` (`0`) `[pcc:unverified]` |
| `151` | `861,121` (`19.72`) `[pcc:unverified]` | `72` `[pcc:unverified]` | `317` `[pcc:unverified]` | `0.4192` `[pcc:unverified]` | `17,030,466` `[pcc:unverified]` | `16,215,913` `[pcc:unverified]` | `16,215,913` `[pcc:unverified]` | `465,626` (`193,767`) `[pcc:unverified]` | `0.9522x` `[pcc:unverified]` | `34.826x` `[pcc:unverified]` | `11` `[pcc:unverified]` | `626` (`0`) `[pcc:unverified]` |
| `199` | `656,737` (`19.32`) `[pcc:unverified]` | `96` `[pcc:unverified]` | `242` `[pcc:unverified]` | `0.4195` `[pcc:unverified]` | `27,961,700` `[pcc:unverified]` | `26,870,518` `[pcc:unverified]` | `26,870,518` `[pcc:unverified]` | `187,552` (`183,446`) `[pcc:unverified]` | `0.9610x` `[pcc:unverified]` | `143.270x` `[pcc:unverified]` | `5` `[pcc:unverified]` | `479` (`0`) `[pcc:unverified]` |
| `251` | `1,977,187` (`20.91`) `[pcc:unverified]` | `129` `[pcc:unverified]` | `466` `[pcc:unverified]` | `0.4196` `[pcc:unverified]` | `45,947,668` `[pcc:unverified]` | `43,187,626` `[pcc:unverified]` | `43,187,626` `[pcc:unverified]` | `276,188` (`247,568`) `[pcc:unverified]` | `0.9399x` `[pcc:unverified]` | `156.370x` `[pcc:unverified]` | `15` `[pcc:unverified]` | `922` (`0`) `[pcc:unverified]` |

## Amortized Multi-Target Results (`ciani_2lp_gain_2core`, `K = 1, 10, 50`)

| `q` | `precomp` `FPM` (`ms`) | `online` `FPM` (`ms`) | `K=1` `FPM` | `K=10` `FPM` | `K=50` `FPM` | `K50 / rho20` `FPM` | `K50 / rho20` `ns` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `67` | `4,271,486` (`9.8`) `[pcc:unverified]` | `83,904` (`0.18`) `[pcc:unverified]` | `4,355,390` `[pcc:unverified]` | `511,053` `[pcc:unverified]` | `169,334` `[pcc:unverified]` | `1.887x` `[pcc:unverified]` | `2.278x` `[pcc:unverified]` |
| `83` | `5,548,830` (`11.9`) `[pcc:unverified]` | `79,558` (`0.17`) `[pcc:unverified]` | `5,628,388` `[pcc:unverified]` | `634,441` `[pcc:unverified]` | `190,535` `[pcc:unverified]` | `1.045x` `[pcc:unverified]` | `1.204x` `[pcc:unverified]` |
| `103` | `15,811,265` (`33.8`) `[pcc:unverified]` | `153,986` (`0.33`) `[pcc:unverified]` | `15,965,251` `[pcc:unverified]` | `1,735,112` `[pcc:unverified]` | `470,211` `[pcc:unverified]` | `1.611x` `[pcc:unverified]` | `1.847x` `[pcc:unverified]` |
| `127` | `24,721,182` (`51.5`) `[pcc:unverified]` | `116,498` (`0.24`) `[pcc:unverified]` | `24,837,680` `[pcc:unverified]` | `2,588,616` `[pcc:unverified]` | `610,921` `[pcc:unverified]` | `4.275x` `[pcc:unverified]` | `4.833x` `[pcc:unverified]` |
| `151` | `21,211,939` (`45.2`) `[pcc:unverified]` | `199,172` (`0.42`) `[pcc:unverified]` | `21,411,111` `[pcc:unverified]` | `2,320,366` `[pcc:unverified]` | `623,411` `[pcc:unverified]` | `1.339x` `[pcc:unverified]` | `1.506x` `[pcc:unverified]` |
| `199` | `31,834,110` (`68.5`) `[pcc:unverified]` | `291,729` (`0.63`) `[pcc:unverified]` | `32,125,839` `[pcc:unverified]` | `3,475,140` `[pcc:unverified]` | `928,412` `[pcc:unverified]` | `4.950x` `[pcc:unverified]` | `5.620x` `[pcc:unverified]` |
| `251` | `122,216,355` (`259.0`) `[pcc:unverified]` | `698,050` (`1.48`) `[pcc:unverified]` | `122,914,405` `[pcc:unverified]` | `12,919,686` `[pcc:unverified]` | `3,142,377` `[pcc:unverified]` | `11.378x` `[pcc:unverified]` | `12.612x` `[pcc:unverified]` |

## Empirical OLS Scaling (`log2(FPM)` vs `log2(r)`)

| Method | Slope | 95% CI | `R^2` |
|---|---:|---:|---:|
| `ciani_full_only` (cold) | `0.6620` `[pcc:unverified]` | `[0.5013, 0.8227]` `[pcc:unverified]` | `0.9573` `[pcc:unverified]` |
| `ciani_1lp_2core` (cold) | `0.7114` `[pcc:unverified]` | `[0.5464, 0.8765]` `[pcc:unverified]` | `0.9609` `[pcc:unverified]` |
| `ciani_2lp_gain_2core` (cold) | `0.7114` `[pcc:unverified]` | `[0.5464, 0.8765]` `[pcc:unverified]` | `0.9609` `[pcc:unverified]` |
| `ciani_2lp_amort_k50` | `0.6183` `[pcc:unverified]` | `[0.3084, 0.9282]` `[pcc:unverified]` | `0.8403` `[pcc:unverified]` |
| `cyclefree_pollard_rho` (`n=20` mean) | `0.2237` `[pcc:unverified]` | `[-0.1079, 0.5554]` `[pcc:unverified]` | `0.3756` `[pcc:unverified]` |

![CIANI-2LP-Q251-SCALE-20261222 Scaling Chart](REPORT.svg)

## Formal Verification & Audit

- **Lean 4 (`lean/CianiAmortized.lean`, `leanprover/lean4:v4.34.1`):** Zero-dependency core Lean 4 (`lake build` exit `0`, `0 sorry`, no Mathlib). `12` theorems proved (`10` checked via `#print axioms`: `4` zero-axiom, `6` `[propext]` only) covering amortized multi-target crossover sufficiency/necessity, monotonicity in batch size `K`, `2-LP` signed gain-graph balance/potential composition, and Pure IC strict budget (`42% < 45%`) `[pcc:unverified]`.
- **Rust (`native/`):** Zero-dependency standalone crate (`#![forbid(unsafe_code)]`), `cargo clippy --all-targets -- -D warnings` clean (`0` warnings), `4/4` release unit tests pass (`0.04 s` `[pcc:unverified]`).
- **Otto audit:** Verified `[pcc:unverified]` in `otto_lab/` via `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`, `accept`).
