# Experiment THREEWAY: Head-to-Head Charged Comparison of Prime-Field Relation-Solving Families (`THREEWAY-20261220`)

## Executive summary

We executed a head-to-head, fully charged comparison of three prime-field relation-solving families on 10 frozen ordinary prime-order elliptic curves (`p in {100003, 131071, 262147}`, `y^2 = x^3 + 3x + b`, `j != 0, 1728`, `n != p`, `10` seeded targets per curve, `100` targets total) inside one standalone zero-dependency Rust binary (`#![forbid(unsafe_code)]`, unified counted `FieldCtx`) `[pcc:unverified]`. All four preregistered predictions **P1–P4** are confirmed and the falsifier did **not** fire `[pcc:unverified]`.

- **P1 confirmed (Generic non-IC k-SUM vs structural algebraic):** At matched split-graph factor base size `B = 2d = 12` and arity `m = 4`, Family 3 (generic non-IC k-SUM / MITM pair table) is cheaper per exact decomposition than Family 1 (structural algebraic pair-shift `qq-horner-pseudogcd`) on **10/10** curves by **`319.21x`** mean unweighted `cold_ops_per_target` (`34,952.99` vs `11,157,174.74` field ops; range `311.93x`–`321.49x`) and by **`172.0x`–`177.4x`** under inversion-weighted `muls + adds + 10 invs` (`10/10` curves) `[pcc:unverified]`. Generic k-SUM/MITM is a generic non-IC reference and is **not** ranked as an algebraic index-calculus speedup.
- **P2 confirmed (Descent / cover / weak-class applicability):** Family 2 (exact programmatic screen for anomalous `n = p`, CM `j in {0, 1728}`, rational 2-torsion `2 | n` for `(2,2)`-gluing, small embedding degree `r | p^k - 1` for `k <= 6`, supersingular `t = 0`, trace-2 `t = 2`, and subfield Weil descent) fires on **0/10** ordinary prime-order curves while catching `100%` of planted weak-class controls in unit tests `[pcc:unverified]`.
- **P3 confirmed (End-to-end matched plain Pollard rho):** Matched plain Teske-Brent Pollard rho (`solve_rho_plain_brent`, 20-partition additive walk, no negation map) solves the full ECDLP `[k]G = Q` in **`19,489.85`** mean field ops (`755.9` mean group steps; `100/100` exact scalar recoveries), beating the end-to-end IC lower bound (excluding linear algebra) of both Family 3 (`23.27x` higher, `10/10` curves) and Family 1 (`7,433.46x` higher, `10/10` curves; even a single Family 1 relation is `572.46x` more expensive than a full Pollard rho solve) `[pcc:unverified]`.
- **P4 confirmed (Controls, A/A parity, and Otto audit):** `0` witness failures across `300/300` decompositions, `100/100` exact Pollard rho recoveries, `0` algebraic-vs-table bijection mismatches on exhaustive `d = 3, 4` tests, exact `1.000000` A/A parity (`10/10` curves) between Family 3 and Family 3 A/A, and an intact Otto harness audit (`84` ledger entries, hypothesis `18c770a2eb2d` judged `supported`, chain intact) `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. No `PCC-*` identifier is minted and no asymptotic exponent claim is made.

![Charged field-operation comparison across all 10 frozen ordinary curves](REPORT.svg)

## Per-curve charged comparison (`B = 2d = 12`, `m = 4`, `10` targets/curve)

| Curve | `p` | Prime order `n` | Trace `t` | Family 1 cold/t (ops) | Family 3 non-IC cold/t (ops) | F1 / F3 (unw / inv10) | Family 2 elig | Rho full DLP/t (ops, steps) | F3 E2E / Rho |
|---|---:|---:|---:|---:|---:|---:|:---:|---:|---:|
| `C01-p100003-b13` | 100,003 | 100,519 | -515 | 3,691,090.8 | 11,833.0 | `311.9x / 172.0x` | No | 17,598.2 (`607.2`) | `8.69x` |
| `C02-p100003-b17` | 100,003 | 99,907 | 97 | 7,857,722.0 | 24,824.5 | `316.5x / 174.5x` | No | 16,399.4 (`494.4`) | `19.62x` |
| `C03-p100003-b20` | 100,003 | 100,493 | -489 | 7,712,558.8 | 24,000.1 | `321.4x / 177.4x` | No | 18,025.1 (`637.3`) | `17.26x` |
| `C04-p100003-b22` | 100,003 | 99,961 | 43 | 8,567,604.8 | 26,827.9 | `319.4x / 176.2x` | No | 18,354.3 (`686.5`) | `18.95x` |
| `C05-p131071-b2` | 131,071 | 131,321 | -249 | 12,160,283.3 | 38,094.1 | `319.2x / 176.0x` | No | 19,163.1 (`729.7`) | `25.79x` |
| `C06-p131071-b23` | 131,071 | 131,731 | -659 | 7,821,901.4 | 24,492.4 | `319.4x / 176.2x` | No | 19,073.1 (`731.1`) | `16.64x` |
| `C07-p131071-b53` | 131,071 | 131,489 | -417 | 9,562,605.3 | 29,745.0 | `321.5x / 177.4x` | No | 17,608.1 (`576.4`) | `21.91x` |
| `C08-p262147-b16` | 262,147 | 262,027 | 121 | 20,493,500.5 | 64,097.9 | `319.7x / 176.3x` | No | 22,497.6 (`996.5`) | `37.00x` |
| `C09-p262147-b143` | 262,147 | 262,649 | -501 | 21,919,674.3 | 68,549.5 | `319.8x / 176.3x` | No | 23,718.0 (`1,115.7`) | `37.53x` |
| `C10-p262147-b183` | 262,147 | 262,567 | -419 | 11,784,806.2 | 37,065.5 | `318.0x / 175.3x` | No | 22,461.6 (`984.7`) | `21.41x` |
| **Mean (10 curves)** | — | — | — | **11,157,174.7** | **34,953.0** | **`319.2x / 175.9x`** | **0/10** | **19,489.9 (`755.9`)** | **`23.27x`** |

All entries are exact charged field-operation counts from `results-summary.json` (total runtime `1.493 s`, single-threaded) `[pcc:unverified]`.

## Mechanism & setup breakdown

- **Why Family 3 (generic non-IC k-SUM) beats Family 1 (structural algebraic) by `~319x`:** On a degree-6 split-graph factor base (`B = 12`, `288` nonzero unordered pair-shifts), each pair-shift trial `R' = R_t - U` in Family 1 runs one quadratic-quotient Horner reduction (`deg_m <= 10`) plus five inversion-free univariate pseudo-GCDs in `F_p[m]` (costing `~2,800`–`3,100` field ops per shift), whereas Family 3 performs a single affine elliptic-curve subtraction (`9` unweighted field ops, `18` weighted with `inv = 10`) and an `O(1)` hash-table lookup on `x(R')` `[pcc:unverified]`. Setup cost also favors Family 3 (`3,108` ops for the `288`-entry pair table vs `46,292`–`1,323,488` ops for `14`–`397` random degree-6 split-graph Lagrange interpolation attempts in Family 1) `[pcc:unverified]`.
- **Why plain Pollard rho beats every decomposition arm end-to-end:** Even at `B = 12`, collecting `B + 1 = 13` relations with the cheapest non-IC pair table costs `152.9k`–`890.2k` field ops (before linear algebra), whereas plain Teske-Brent Pollard rho solves the entire DLP in `16.4k`–`23.7k` field ops (`O(sqrt(n))` scaling, `8.69x`–`37.53x` cheaper than Family 3 E2E and `2,725x`–`12,010x` cheaper than Family 1 E2E) `[pcc:unverified]`.

## Controls, Otto harness audit, and claim limits

- **Unit tests & static checks:** `cargo test --release` passes `5/5` tests (`test_frozen_curves_prime_order_ordinary`, exhaustive `test_qq_horner_exact_bijection_small_d` on `p = 131, d = 3` and `p = 157, d = 4`, `test_weak_class_positive_controls`, `test_rho_plain_brent_recovery`, `test_m4_witness_verification_and_aa_parity`) in `0.03 s`; `cargo clippy --all-targets -- -D warnings` passes with `0` warnings `[pcc:unverified]`.
- **Otto harness (`otto_lab/`):** Question `5fd3267e0585` and preregistered hypothesis `18c770a2eb2d` (40/40 completed runs across 4 arms x 10 curves) judged `supported` (`family3_ksum` vs `family1_structural`: `996,867 ppm` reduction; `rho_reference` vs `family1_structural`: `998,253 ppm` reduction; A/A negative control: `0 ppm` drift); `otto audit` confirms all `84` entries and chain integrity (`head sha256:6cdb8ba6e6c5...`) `[pcc:unverified]`.
- **Claim limits:** Toy prime fields `p <= 262,147` and fixed `B = 2d = 12, m = 4`. No asymptotic exponent is fitted, no `PCC-*` claim is minted, and generic k-SUM/MITM is strictly a non-IC reference.
