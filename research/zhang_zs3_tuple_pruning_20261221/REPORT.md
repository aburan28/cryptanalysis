# Multi-Level Damped-Congruence Frequency-Tuple Concentration in Zhang's Sphere-Sum Schedule (`ZS3-TUPLE-PRUNING`)

## Executive summary

We executed experiment **ZS3-TUPLE-PRUNING** (`research/zhang_zs3_tuple_pruning_20261221/`) to test the `tuple-pruning` lever (`Y^4 -> Y^2` or `Y`) in K. Zhang's `L_q[1/2, sqrt(12)]` sphere-sum ECDLP schedule (`T <= D* (Y^10 + Y^6 n^{d/2})`), following PR #2969 (`ZS-1a`), PR #2970 (`constant-map`), and PR #2973 (`ZS-2`) `[pcc:unverified]`. Across all `8` exact `(B, g)` cells (`A in {2, 3, 4, 5}`, `B = A^2 + 1 in {5, 10, 17, 26}`, `g in {1, 2}`, `2g in {2, 4}` levels, `N_f = P_0(B)^{2g}` spanning `73,984` to `2,711,353,216,270,336` frequency tuples) and both seeded replicates, **`H0` is confirmed and `H1` is refuted** (**`gamma <= 2.2` falsifier did NOT fire**) `[pcc:unverified]`.

- **Primary `H0` verdict (`P2` confirmed):** At relative `l_1` error `eps = 2^-20`, Zhang's exact Section 8.2 damped-congruence periodic window (`Arm A`, `P_f = 24`) requires `K_eps ~ Y^gamma` with **`gamma_1 = 3.9769`, `gamma_2 = 3.9769`, and fixed-effect joint `gamma_fe = 3.9769`** (`A/A` replicate gap `0.000000`; period-normalized `gamma_nf = 4.0000`; Parseval `l_2` `gamma_fe_l2 = 3.9769`), keeping **`99.9979%` to `100.0000%`** of all `N_f` tuples in every cell `[pcc:unverified]`. Removing the exponential damping (`Arm A0`, `P_f = 0`) or applying an integer-resolving periodized Gaussian kernel (`Arm B`, `sigma = 0.5`, Lemma 6.1 residue error `6.98e-6`) yields **`gamma_fe = 3.9760`** (`A/A` gap `0.000008`; `99.57%` to `99.99%` of `N_f` retained) `[pcc:unverified]`.
- **Calibration and Fourier uncertainty mechanism (`P1` and `Arm C` confirmed):** The equal-mass flat-spectrum positive control reads `K_eps = ceil((1 - eps) N_f)` in `8/8` cells at every `eps in {2^-10, 2^-20, 2^-30}` (`gamma_fe = 3.9769`, `gamma_nf = 4.0000`), the single-spike delta control reads `K_eps = 1` (`gamma = 0.0000`), full `2g`-dimensional inverse Fourier reconstruction matches exact multi-level indicator values to `<= 2.82e-13 < 1e-12`, and `4`-D meet-in-the-middle counting matches naive `65,536`-tuple enumeration with `0` mismatches `[pcc:unverified]`. Conversely, coarse mesoscopic Gaussian smoothing (`Arm C`, `sigma = B`) shrinks per-level bandwidth to `O(B)` and achieves `gamma_fe = 1.8837` (`0.0051%` kept at `A = 5, g = 2`), **only by blurring `O(B)` adjacent integer norms together and breaking Lemma 6.1's simultaneous residue identity (`max_z |sum_j w_j a_j(z) - 1| = 0.8442 >> 0.1`)** `[pcc:unverified]`.
- **Consequence in PR #2970's 72-cell constant map:** Substituting `gamma_fe = 3.9769` into the three-axis `c = 2.1213` candidate (`fast-series(Y^4) + linear-degree-weight + tuple-pruning`) raises `e_node = 1 + gamma` from `2.0` to `4.9769`, moving `c` from `2.1213` (`131`-bit asymptotic crossover) back to **`c = 3.1550`** (`339`-bit asymptotic, `340`-bit searched, `371`-bit rule-(4.1) crossover at `D* = 1`) `[pcc:unverified]`. With `short-weight-tables` (`ZS-1a`), `smooth-cutoffs` (`ZS-2`), and `tuple-pruning` (`ZS-3`) all closed, even the best remaining four-axis combination (`ram-or-multitape + fast-series(Y^4) + linear-degree-weight + fewer-levels`) lands on `c = sqrt(6) = 2.4495` (`185` bits asymptotic, `188` bits searched): **zero surviving cells in PR #2970's 72-cell lattice reach strictly below `sqrt(6)`** `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. No elliptic curve or ECDLP solve is run, and zero `PCC-*` claims are minted.

![ZS3-TUPLE-PRUNING multi-level Fourier tuple scaling and PR #2970 constant read-back](REPORT.svg)

## Fitted scaling exponents (`K_eps ~ Y^gamma`, `eps in {2^-10, 2^-20, 2^-30}`)

| Arm | `gamma_1` (`2^-20`) | `gamma_2` (`2^-20`) | `gamma_fe` (`2^-10 / 2^-20 / 2^-30`) | `gamma_nf` (`2^-20`) | `l_2` `gamma_fe` (`2^-20`) | Lemma 6.1 err | Verdict |
|---|---:|---:|---|---:|---:|---:|---|
| `damped-congruence` (`P_f = 24`) | `3.9769` | `3.9769` | `3.9774 / 3.9769 / 3.9769` | `4.0000` | `3.9769` | `0.000000` | **P2 H0 holds** `[pcc:unverified]` |
| `undamped-congruence` (`P_f = 0`) | `3.9764` | `3.9759` | `3.9580 / 3.9760 / 3.9769` | `3.9995` | `3.9768` | `0.000000` | **P2 H0 holds** `[pcc:unverified]` |
| `gaussian-unit-sigma` (`sigma = 0.5`) | `3.9764` | `3.9759` | `3.9580 / 3.9760 / 3.9769` | `3.9995` | `3.9768` | `0.000007` | **P2 H0 holds** `[pcc:unverified]` |
| `gaussian-mesoscopic` (`sigma = B`) | `1.9160` | `1.8756` | `1.7903 / 1.8837 / 1.9136` | `2.7586` | `1.7220` | **`0.844242`** | Violates Lemma 6.1 `[pcc:unverified]` |
| `flat-spectrum` (Control Pos) | `3.9769` | `3.9769` | `3.9769 / 3.9769 / 3.9769` | `4.0000` | `3.9769` | `0.000000` | **P1 calibrated** `[pcc:unverified]` |
| `single-spike` (Control Neg) | `0.0000` | `0.0000` | `0.0000 / 0.0000 / 0.0000` | `0.0000` | `0.0000` | `0.000000` | **P1 calibrated** `[pcc:unverified]` |

Values report the two-replicate mean from `results-summary.json` (`A/A` gap `<= 0.00016` on every exponent; total single-threaded runtime `228.41 s`) `[pcc:unverified]`.

### Exact tuple counts `K_eps` at `eps = 2^-20` (Replicate 0)

| `A` | `B` | `g` | `Y = B^g` | `P_0(B)` | `N_f = P_0^{2g}` | Arm A `damped` (`kept`) | Arm B `sigma=0.5` (`kept`) | Arm C `sigma=B` (`kept`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5 | 1 | 5 | 272 | `73,984` | `73,984` (`100.00%`) | `73,980` (`99.99%`) | `22,961` (`31.04%`) |
| 3 | 10 | 1 | 10 | 1,072 | `1,149,184` | `1,149,179` (`100.00%`) | `1,149,042` (`99.99%`) | `84,441` (`7.35%`) |
| 4 | 17 | 1 | 17 | 3,088 | `9,535,744` | `9,535,735` (`100.00%`) | `9,522,166` (`99.86%`) | `235,833` (`2.47%`) |
| 5 | 26 | 1 | 26 | 7,216 | `52,070,656` | `52,070,600` (`100.00%`) | `52,029,610` (`99.92%`) | `540,561` (`1.04%`) |
| 2 | 5 | 2 | 25 | 272 | `5,473,632,256` | `5,473,627,036` (`100.00%`) | `5,472,331,600` (`99.98%`) | `285,181,969` (`5.21%`) |
| 3 | 10 | 2 | 100 | 1,072 | `1,320,623,865,856` | `1,320,596,210,683` (`100.00%`) | `1,319,864,012,383` (`99.94%`) | `3,641,795,449` (`0.28%`) |
| 4 | 17 | 2 | 289 | 3,088 | `90,930,413,633,536` | `90,930,315,628,046` (`100.00%`) | `90,543,322,801,828` (`99.57%`) | `27,215,516,297` (`0.030%`) |
| 5 | 26 | 2 | 676 | 7,216 | `2,711,353,216,270,336` | `2,711,349,847,013,936` (`100.00%`) | `2,704,685,638,606,993` (`99.75%`) | `138,380,207,577` (`0.0051%`) |

All counts are exact deterministic integers over all `P_0(B)^{2g}` frequency tuples `[pcc:unverified]`.

### PR #2970 cost-map read-back (`D* = 1` lower-bound crossovers vs matched Pollard rho)

| Schedule | `e_out` | `e_node` | `nu` | `L_q[1/2, c]` | Crossover (asym / rule 4.1 / tuned) | Status |
|---|---:|---:|---:|---:|---|---|
| Preprint baseline (`Y^4` tuples) | `10.0` | `6.0000` | `2.0` | `3.4641` | `423 / 488 / 427` bits | Baseline `[pcc:unverified]` |
| Preprint + `ZS-3` measured `gamma` | `10.0` | `5.9769` | `2.0` | `3.4574` | `422 / 487 / 424` bits | No exponent gain `[pcc:unverified]` |
| 3-axis `c = 2.121` hypothesis (`Y^1` tuples) | `6.0` | `2.0000` | `2.0` | `2.1213` | `131 / 193 / 142` bits | **Refuted by `ZS-3`** `[pcc:unverified]` |
| 3-axis + `ZS-3` measured `gamma` | `6.0` | `4.9769` | `2.0` | `3.1550` | `339 / 371 / 340` bits | Above `sqrt(6)` `[pcc:unverified]` |
| Best remaining 4-axis (`fewer-levels`, `Y^2`) | `4.0` | `3.0000` | `2.0` | `2.4495` | `185 / 334 / 188` bits | Lands on `sqrt(6)`, not below `[pcc:unverified]` |

## Core Lean 4 (`lean/TuplePruning.lean`) and Otto harness (`otto_lab/`)

- **Core Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`):** `tail_truncation_natAbs_bound`, `tail_truncation_intAbs_bound`, and `complex_fixed_point_tail_bound` establish `|sum_{i in All} a_i - sum_{i in Kept} a_i| <= sum_{i in Dropped} |a_i|` over `Int` (axioms `[propext, Quot.sound]`); `separable_product_factorization`, `multiLevel_tensor_factorization`, and `meet_in_the_middle_tensor_sum` establish exact `2g`-dimensional separable sum factorization and the `2g = g + g` meet-in-the-middle split over any `Lean.Grind.CommRing R` (axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.
- **Otto lab (`otto_lab/`):** Preregistered `24`-run `6`-arm experiment (`flat_control` baseline `3,977` milli-gamma; `flat_aa` negative control `0 ppm`; `single_spike` `+1,000,000 ppm` and `mesoscopic_sigma_b` `+526,276 ppm` positive controls all passed; candidates `damped_congruence` `0 ppm` and `gaussian_unit_sigma` `+251 ppm` killed below `200,000 ppm`, judged **`refuted`**; `otto audit` passed with `27` entries and chain intact) `[pcc:unverified]`.
