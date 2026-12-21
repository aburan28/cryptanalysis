# REPORT — Experiment S4: CDCL on Bit-Blasted Tower/QRS Decomposition Systems

**Study ID:** `PRIME-S4-CDCL-TOWER-20261220` | **Status:** Measured (`benchmarks/records/20261220T2358Z-prime-s4-cdcl-tower-r1.json`)
**Related:** SAT twin of PR `#2827` (`research/prime_field_qrs_tower_split_20261213`), addressing draft `#2991`.

**Decision: P1 and P2 confirmed, falsifier did not fire; P3 measured a 42.3%–45.1% Kummer conflict advantage on UNSAT at `|V| >= 8` (CaDiCaL) and 100% vs 50% completion at `|V| = 16`, but `msolve` 0.11.0 dominates CDCL by 11x–437x on all QRS arms at `|V| = 16` `[pcc:unverified]`.** Toy prime fields (`p <= 769`), `m = 2` single relation query only; no ECDLP or sub-rho claim. Every empirical count, ratio, and timing below is tagged `[pcc:unverified]`. No `PCC-*` identifier is minted.

![CDCL wall time and UNSAT conflicts vs factor-base size](REPORT.svg)

## 1. Research Question

When the `m = 2` Semaev summation polynomial `S_3(x_1, x_2, x_R) = 0` combined with `#2827`'s factor-base membership systems (`kummer-qrs` squaring chain `x^(2^t) = 1`, `random-qrs` general squaring chain, `flat-qrs` Horner chain, and `kummer-direct` one-hot table) are bit-blasted into DIMACS CNF at matched factor-base sizes `|V| in {4, 8, 16}` over prime fields `p in {257, 641, 769}` (`16 | (p - 1)`), do CDCL conflicts grow rapidly with `|V|`, does `msolve` 0.11.0 dominate CDCL at `|V| = 16`, and does `#2827`'s Kummer-versus-random advantage (12–34% fewer F4 columns) appear in CDCL conflicts?

## 2. Experimental Setup and Controls

- **Frozen protocol:** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (`root_seed = 2026122004`), and Otto lab (`otto_lab/ledger.jsonl`, 2 records, chain intact) committed prior to implementation (`3ac4f49c7d`).
- **Instances:** `3` primes (`p = 257`: `y^2 = x^3 + 70x + 137`; `p = 641`: `y^2 = x^3 + 84x + 67`; `p = 769`: `y^2 = x^3 + 108x + 733`), `3` sizes `|V| in {4, 8, 16}`, `4` arms, `4` targets (`2` SAT + `2` UNSAT) per cell = `144` instances (`432` solver calls total) `[pcc:unverified]`.
- **Solvers:** `/usr/bin/cadical`, `/usr/bin/kissat` (`4.0.3-2`), and `/home/adamburan/.local/bin/msolve` (`0.11.0`, `-g 2 -t 1`), hard `30 s` timeout per call, single-threaded (`RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1`).
- **Bit-blaster (`native/`, pure `std`, `#![forbid(unsafe_code)]`):** Functional array multiplication with restoring mod-`p` reduction, direct 2-variable Tseitin full adders, zero-auxiliary-variable `< p` range clauses. `3/3` release unit tests pass (`add/sub/mul/sq`, `S_3`, and 4-arm bijection on `p = 257`), `cargo clippy --all-targets -- -D warnings` clean.

## 3. Results Against Preregistered Predictions

### P1 — Exact SAT/UNSAT Bijection and Witness Soundness (CONFIRMED)
- **Oracle parity:** `370/370` non-timeout solver checks (`121/121` CaDiCaL, `105/105` Kissat, `144/144` `msolve` 0.11.0) agree `100%` with the exact `O(|V|^2)` exhaustive ground-truth oracle (`oracle_mismatches = 0`) `[pcc:unverified]`.
- **Witness & control parity:** `0` SAT witness failures (`witness_failures = 0`), `0` cross-arm semantic parity mismatches (`kummer-qrs` vs `kummer-direct`, `random-qrs` vs `flat-qrs`), and `0` A/A determinism drift on `p = 257, |V| = 4` (`aa_determinism_drift = 0`) `[pcc:unverified]`.
- **Timeouts:** `msolve` 0.11.0 finished `144/144` (`0` timeouts) in `34–111 ms` median per cell; CaDiCaL timed out on `23/144` and Kissat on `39/144` `[pcc:unverified]`. Crucially, **100% of CDCL timeouts (`23/23` CaDiCaL, `39/39` Kissat) occurred on SAT targets**, whereas **100% of UNSAT targets (`72/72` on CaDiCaL, `72/72` on Kissat) completed within the `30 s` cap** `[pcc:unverified]`.

### P2 — CDCL Scaling vs `msolve` Dominance at `|V| = 16` (CONFIRMED; Falsifier Did Not Fire)
Pooled across all `3` primes (`12` instances per arm and `|V|`) `[pcc:unverified]`:

| Arm | `|V|` | CNF Vars (p=769) | CaDiCaL Done | CaDiCaL Med (ms) | Kissat Done | Kissat Med (ms) | `msolve` Med (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `kummer-qrs` | 4 | 6,152 | 12/12 | 199.7 | 12/12 | 422.1 | 45.5 |
| `kummer-qrs` | 8 | 7,273 | 12/12 | 246.7 | 10/12 | 752.5 | 41.5 |
| `kummer-qrs` | 16 | 8,432 | 12/12 | 770.5 | 8/12 | 2,192.4 | 37.2 |
| `random-qrs` | 4 | 10,504 | 11/12 | 544.4 | 7/12 | 1,659.5 | 41.3 |
| `random-qrs` | 8 | 17,124 | 6/12 | 19,742.2 | 6/12 | 26,506.5 | 47.6 |
| `random-qrs` | 16 | 34,013 | 6/12 | 19,572.1 | 6/12 | 25,467.9 | 62.9 |
| `flat-qrs` | 4 | 7,982 | 12/12 | 364.4 | 8/12 | 1,077.0 | 41.4 |
| `flat-qrs` | 8 | 12,878 | 8/12 | 2,623.1 | 6/12 | 18,370.0 | 56.0 |
| `flat-qrs` | 16 | 22,879 | 6/12 | 17,606.0 | 6/12 | 21,296.5 | 54.8 |
| `kummer-direct` | 4 | 3,880 | 12/12 | 22.9 | 12/12 | 75.3 | 41.5 |
| `kummer-direct` | 8 | 3,869 | 12/12 | 44.0 | 12/12 | 112.6 | 64.0 |
| `kummer-direct` | 16 | 3,904 | 12/12 | 75.9 | 12/12 | 184.4 | 45.5 |

At `|V| = 16`, `msolve` 0.11.0 dominates both CaDiCaL and Kissat on **every prime and every arm** (`0/3` primes falsified) `[pcc:unverified]`:
- `kummer-qrs`: CaDiCaL is `11.3x` (`p=257`), `20.6x` (`p=641`), `38.7x` (`p=769`) slower than `msolve` (`36.3–38.4 ms`); Kissat is `20.5x`, `434.3x`, `418.1x` slower `[pcc:unverified]`.
- `random-qrs`: CaDiCaL is `284.7x`, `287.2x`, `300.6x` slower than `msolve` (`57.7–66.1 ms`); Kissat is `320.5x`, `385.2x`, `372.9x` slower `[pcc:unverified]`.
- `flat-qrs`: CaDiCaL is `216.3x`, `316.8x`, `387.2x` slower than `msolve` (`45.5–74.5 ms`); Kissat is `232.6x`, `388.5x`, `437.3x` slower `[pcc:unverified]`.
- Even `kummer-direct` (explicit one-hot table, bypassing polynomial arithmetic for membership) is `1.4x–2.1x` slower than `msolve` on CaDiCaL and `3.3x–5.4x` slower on Kissat at `|V| = 16` `[pcc:unverified]`.

### P3 — Kummer-vs-Random CDCL Conflict Ratio (MEASURED)
Because all `72/72` UNSAT targets finished without timeout across all four arms, the UNSAT subset provides an uncensored, exact conflict comparison (`6` instances per arm and `|V|`, pooled across `p in {257, 641, 769}`) `[pcc:unverified]`:

| `|V|` | `kummer-qrs` UNSAT Med Conflicts (CaD / Kis) | `random-qrs` UNSAT Med Conflicts (CaD / Kis) | `flat-qrs` UNSAT Med Conflicts (CaD / Kis) | `kummer-direct` UNSAT Med Conflicts (CaD / Kis) | Ratio `kummer/random` (CaD / Kis) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 6,632.0 / 5,714.5 | 2,848.5 / 6,108.5 | 3,020.5 / 5,307.5 | 735.5 / 833.0 | 2.33x / 0.94x |
| 8 | 6,614.0 / 6,628.0 | 11,463.0 / 9,583.5 | 7,339.5 / 8,521.5 | 1,077.5 / 871.5 | **0.58x / 0.69x** |
| 16 | 9,367.5 / 14,461.0 | 17,072.5 / 15,023.5 | 13,756.5 / 15,125.0 | 1,390.5 / 1,883.5 | **0.55x / 0.96x** |

- At `|V| >= 8`, `#2827`'s Kummer-vs-random gap **does** appear in CDCL — and is **amplified** in completion rate and wall time `[pcc:unverified]`. On CaDiCaL UNSAT instances, `kummer-qrs` requires `42.3%` fewer conflicts than `random-qrs` at `|V| = 8` (`0.58x`) and `45.1%` fewer at `|V| = 16` (`0.55x`), while on SAT instances `kummer-qrs` completes `6/6` (`4,535` median conflicts at `|V| = 16`) vs `0/6` (`100%` timeout at `30 s`) for `random-qrs` and `flat-qrs` `[pcc:unverified]`.
- **Mechanism:** Unlike F4 (which exploits algebraic sparsity and degree drop), CDCL's Kummer advantage is primarily circuit-size driven: `kummer-qrs` uses `4.0x–4.2x` fewer CNF variables (`6,705–8,432` vs `25,792–34,369`) than `random-qrs` at `|V| = 16`, and its independent squaring chain `y_{t-1}^2 = 1` propagates backwards without coupling all `2^t` monomials in a single modular sum. Even so, bit-blasting destroys finite-field cancellation so severely that `msolve` 0.11.0 outperforms bit-blasted CDCL by `11x–437x` at `|V| = 16` `[pcc:unverified]`.

## 4. Claim Limits and Artifacts

- **Scope:** Toy primes `p <= 769`, `m = 2`, single decomposition query only. Wall-clock timings are single-threaded on a shared host; structural conflict and decision counts are deterministic (`0` A/A drift).
- **Artifacts:** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `results-summary.json`, `REPORT.md`, `REPORT.svg`, `REPORT.pdf`, `render_report.py`, `otto_lab/ledger.jsonl`, `native/` (Rust crate), and `benchmarks/records/20261220T2358Z-prime-s4-cdcl-tower-r1.json`.
