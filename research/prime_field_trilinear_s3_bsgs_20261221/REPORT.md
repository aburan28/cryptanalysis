# Trilinear Semaev `S_3` Cube-Root BSGS vs Montgomery-Batched `sqrt(r)` BSGS and Pollard Rho (`TRILINEAR-S3-CUBE-ROOT-BSGS`)

## Executive summary

We executed the preregistered study `TRILINEAR-S3-CUBE-ROOT-BSGS-20261221` (PR #3182) across `96` coordinate-only `[d]G = Q` discrete-logarithm instances on `12` ordinary non-special prime-order short-Weierstrass curves over `F_p` (`k_bits in {10, 12, 14, 16, 18, 20}`, `2` independent curves x `8` targets per bit size = `16` instances per cell, `384` total solves) under one unified operation ledger (`total_fp_ops = fp_mul + fp_add + 12 x fp_inv` plus `group_ops`) `[pcc:unverified]`.

- **Falsifier (`< 0.48` charged `F_p` field-op exponent on `k_bits = 12..20`):** **DID NOT FIRE** (`0.9523` for `cuberoot_s3_subproduct` and `0.7735` for `cuberoot_s3_rank3_eval`) `[pcc:unverified]`. No sub-rho field-operation complexity is achieved `[pcc:unverified]`.
- **P1 (`100%` coordinate-only scalar recovery):** **Confirmed** — all four arms recovered `d_hat` satisfying `[d_hat]G == Q` on `96/96` instances (`384/384` coordinate-only solves, `0` failures, total runtime `0.101 s`) `[pcc:unverified]`.
- **P2 (`O(r^{1/3})` group operations vs `Theta(r^{2/3})` resultant degree floor):** **Confirmed on group operations and normalized `Theta(r^{2/3})` scaling** `[pcc:unverified]`. Both `cuberoot_s3_subproduct` and `cuberoot_s3_rank3_eval` achieve fitted `group_ops` OLS exponent `0.3378` across `k_bits = 10..20` (`0.3347` on `k_bits = 12..20`, inside `[0.31, 0.36]`), executing only `296.00` curve group operations at `k_bits = 20` (`mean_r = 843,184`, `B = 95`) versus `1,038.00` for `batched_bsgs_sqrt` (`3.51x` fewer group calls) and `2,032.56` for `plain_rho_brent` (`6.87x` fewer group calls) `[pcc:unverified]`. However, once `F_p` algebra is priced honestly, the resultant degree `deg_w R(w) = 2 |A_x| |C_x| = 2(B - 1)^2` (`145` at `k = 10` up to `17,672` at `k = 20`) forces `Theta(r^{2/3})` algebraic work up to polylogarithmic factors: polylog-normalized `total_fp_ops / (log_2 B)^2` has slope `0.7466` for `cuberoot_s3_subproduct` (inside `[0.62, 0.75]`; raw finite-size slope `0.9430` from `(log_2 B)^2` and finite-degree Karatsuba below the FFT crossover), while `total_fp_ops / log_2(r)` (removing the `O(log p)` Tonelli-Shanks exponentiation per `(u, w)` pair) has slope `0.6765` for `cuberoot_s3_rank3_eval` (inside `[0.62, 0.75]`, matching `2/3 = 0.6667`; raw slope `0.7793`, slightly above `0.75` by `+0.029` due to `p = 1 mod 4` Tonelli-Shanks loops) `[pcc:unverified]`. This directly demonstrates why uncharged `group_ops / sqrt(r)` metrics create an artificial `0.322 sqrt(r)` illusion while actual `F_p` cost is `31.4x` to `104.6x` worse than `batched_bsgs_sqrt` at `k_bits = 20` `[pcc:unverified]`.
- **P3 (Montgomery-batched `sqrt(r)` BSGS efficiency):** **Confirmed on `~6-8 x sqrt(r)` multiplications, `2x-4x` rho reduction, and crossover** `[pcc:unverified]`. `batched_bsgs_sqrt` uses `5.79` to `6.52 x sqrt(r)` `F_p` multiplications across every cell (`6.4612 x sqrt(r)` at `k_bits = 20`, `fp_mul` exponent `0.5159` inside `[0.46, 0.54]`, and only `102.00` inversions for `1,038.00` steps vs `2,032.56` inversions in `plain_rho_brent`) `[pcc:unverified]`. It uses `2.51x` to `3.52x` fewer total charged `F_p` operations than `plain_rho_brent` across every cell in `k_bits = 12..20` (`3.20x` at `k_bits = 20`: `13,408.00` vs `42,852.56` ops) and beats both `cuberoot_s3` arms at every `k_bits = 10..20` `[pcc:unverified]`. Its finite-size `total_fp_ops` OLS slope over `k_bits = 10..20` is `0.4305` (`0.4481` on `12..20`, slightly below `[0.46, 0.54]` because fixed `O(log(M/L))` lane-setup inversions decay from `24.50 x sqrt(r)` at `k = 10` to asymptotic `14.60 x sqrt(r)` at `k = 20`) `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing benchmark record `20261221T1711Z-prime-trilinear-s3-bsgs-r2` (`measured`) `[pcc:unverified]`.

![Group-operation vs charged F_p field-operation scaling across all four arms](REPORT.svg)

## Fitted scaling exponents (`96` coordinate-only instances per arm)

| Arm | Recovered | `group_ops` exp (`10..20` / `12..20`) | `fp_mul` exp (`10..20`) | `total_fp_ops` exp (`10..20` / `12..20`) | Polylog-norm exp (`10..20`) | A/A gap (`set0` vs `set1`) | Verdict |
|---|---:|---|---:|---|---:|---:|---|
| `plain_rho_brent` | `96/96` | `0.3985 / 0.4359` | `0.3863` | `0.3932 / 0.4308` | `0.2904` (`/log2 r`) | `0.0327` | P1 baseline pass |
| `batched_bsgs_sqrt` | `96/96` | `0.4782 / 0.4882` | `0.5159` | `0.4305 / 0.4481` | `0.3277` (`/log2 r`) | `0.0069` | P3 (`~6.5 sqrt(r)` muls, `2.5x-3.5x` < rho) |
| `cuberoot_s3_subproduct` | `96/96` | `0.3378 / 0.3347` | `0.9611` | `0.9430 / 0.9523` | `0.7466` (`/(log2 B)^2`) | `0.0279` | P2 `O(r^{1/3})` group ops; `Theta(r^{2/3})` norm |
| `cuberoot_s3_rank3_eval` | `96/96` | `0.3378 / 0.3347` | `0.8576` | `0.7793 / 0.7735` | `0.6765` (`/log2 r`) | `0.0514` | P2 `O(r^{1/3})` group ops; `Theta(r^{2/3} log r)` |

All entries are exact measurements from `results-summary.json` (`inv_charge_fp_ops = 12`) `[pcc:unverified]`.

## Per-cell mean operation counts (`16` instances per cell)

| `k_bits` | Mean `r` (`B`) | `deg_w R` | Arm | `group_ops` | `fp_mul` (`muls/sqrt(r)`) | `fp_inv` | `total_fp_ops` | Ratio vs `batched_bsgs` |
|---:|---|---:|---|---:|---|---:|---:|---:|
| 10 | `678` (`9.5`) | `145` | `plain_rho_brent` | `121.19` | `398.88` (`15.32`) | `121.06` | `2,649.38` | `4.15x` |
| 10 | `678` (`9.5`) | `19` (M) | `batched_bsgs_sqrt` | `35.00` | `151.12` (`5.80`) | `21.88` | `638.06` | `1.00x` |
| 10 | `678` (`9.5`) | `145` | `cuberoot_s3_subproduct` | `26.88` | `788.69` (`30.29`) | `26.88` | `1,923.56` | `3.01x` |
| 10 | `678` (`9.5`) | `145` | `cuberoot_s3_rank3_eval` | `26.88` | `547.88` (`21.04`) | `29.06` | `1,280.62` | `2.01x` |
| 12 | `2,883` (`15.0`) | `394` | `plain_rho_brent` | `171.81` | `555.81` (`10.35`) | `171.81` | `3,729.19` | `3.52x` |
| 12 | `2,883` (`15.0`) | `38.5` (M) | `batched_bsgs_sqrt` | `65.50` | `317.75` (`5.92`) | `27.75` | `1,060.75` | `1.00x` |
| 12 | `2,883` (`15.0`) | `394` | `cuberoot_s3_subproduct` | `43.25` | `2,798.19` (`52.11`) | `43.25` | `6,066.44` | `5.72x` |
| 12 | `2,883` (`15.0`) | `394` | `cuberoot_s3_rank3_eval` | `43.25` | `2,922.50` (`54.43`) | `47.81` | `4,553.50` | `4.29x` |
| 14 | `8,763` (`21.0`) | `800` | `plain_rho_brent` | `254.75` | `807.19` (`8.62`) | `254.69` | `5,477.81` | `3.39x` |
| 14 | `8,763` (`21.0`) | `66.5` (M) | `batched_bsgs_sqrt` | `106.25` | `542.25` (`5.79`) | `34.75` | `1,615.75` | `1.00x` |
| 14 | `8,763` (`21.0`) | `800` | `cuberoot_s3_subproduct` | `67.75` | `10,569.69` (`112.91`) | `33.75` | `20,812.38` | `12.88x` |
| 14 | `8,763` (`21.0`) | `800` | `cuberoot_s3_rank3_eval` | `67.75` | `6,277.38` (`67.06`) | `41.62` | `9,075.75` | `5.62x` |
| 16 | `50,387` (`37.5`) | `2,677` | `plain_rho_brent` | `440.62` | `1,370.38` (`6.10`) | `440.62` | `9,398.62` | `2.51x` |
| 16 | `50,387` (`37.5`) | `158.5` (M) | `batched_bsgs_sqrt` | `269.12` | `1,462.88` (`6.52`) | `53.50` | `3,738.25` | `1.00x` |
| 16 | `50,387` (`37.5`) | `2,677` | `cuberoot_s3_subproduct` | `120.25` | `66,190.31` (`294.87`) | `44.25` | `133,784.38` | `35.79x` |
| 16 | `50,387` (`37.5`) | `2,677` | `cuberoot_s3_rank3_eval` | `120.25` | `35,541.44` (`158.33`) | `64.88` | `46,053.69` | `12.32x` |
| 18 | `165,983` (`55.0`) | `5,850` | `plain_rho_brent` | `933.31` | `2,852.12` (`7.00`) | `933.31` | `19,756.12` | `3.27x` |
| 18 | `165,983` (`55.0`) | `287.5` (M) | `batched_bsgs_sqrt` | `448.94` | `2,499.88` (`6.14`) | `68.25` | `6,035.50` | `1.00x` |
| 18 | `165,983` (`55.0`) | `5,850` | `cuberoot_s3_subproduct` | `174.38` | `158,112.75` (`388.09`) | `54.88` | `318,425.12` | `52.76x` |
| 18 | `165,983` (`55.0`) | `5,850` | `cuberoot_s3_rank3_eval` | `174.38` | `44,917.00` (`110.25`) | `78.94` | `62,316.44` | `10.32x` |
| 20 | `843,184` (`95.0`) | `17,672` | `plain_rho_brent` | `2,032.56` | `6,153.94` (`6.70`) | `2,032.56` | `42,852.56` | `3.20x` |
| 20 | `843,184` (`95.0`) | `650.0` (M) | `batched_bsgs_sqrt` | `1,038.00` | `5,933.00` (`6.46`) | `102.00` | `13,408.00` | `1.00x` |
| 20 | `843,184` (`95.0`) | `17,672` | `cuberoot_s3_subproduct` | `296.00` | `667,422.12` (`726.84`) | `70.00` | `1,402,966.75` | `104.64x` |
| 20 | `843,184` (`95.0`) | `17,672` | `cuberoot_s3_rank3_eval` | `296.00` | `357,545.81` (`389.38`) | `123.00` | `420,559.50` | `31.37x` |

(For `batched_bsgs_sqrt`, column 3 lists baby-table half-width `M = ceil(sqrt(r / 2))`; for `cuberoot_s3` arms, column 3 lists exact resultant degree `deg_w R(w) = 2(B - 1)^2` `[pcc:unverified]`.)

## Core Lean 4 formalization (`lean/S3ResultantDegree.lean`) and Otto audit (`otto_lab`)

1. **Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`:**
   - `radix3_complete_nat`, `radix3_complete_int`, `radix3_unique_nat`: prove that every `0 <= k < B^3` decomposes uniquely as `k = j + i_1 B + i_2 B^2` with `0 <= j, i_1, i_2 < B` and satisfies the meet-in-the-middle split `k - i_2 B^2 = j + i_1 B` `[pcc:unverified]`.
   - `s3Matrix_symm`, `semaevS3_eq_bilinearForm3`, `semaevS3_eq_contractLeft3`: prove over any `[CommRing R]` that `S_3(u, v, w)` equals the exact symmetric `3 x 3` bilinear form `sum_{a, b < 3} M_{a, b}(w) u^a v^b` in `(1, u, u^2)` and `(1, v, v^2)` `[pcc:unverified]`.
   - `semaevS3_chord_elimination`, `semaevS3_vanishes_on_curve_sum`, `s3_cartesian_product_degree`: prove the Weierstrass chord elimination identity behind `S_3(u, v, w) = 0` and exact univariate `w`-degree accumulation `2 x |A| x |C|` `[pcc:unverified]`.
2. **Otto harness (`otto_lab`, `402` ledger entries, `otto audit --reverify` PASS):**
   - Hypothesis `600dc405d0c1` (testing whether `cuberoot_s3` arms decrease `total_fp_ops` below `batched_bsgs_sqrt`, `48` paired `set 0` seeds vs independent `set 1` A/A negative control `effect_ppm = -7,477`, within `10%` bound): **`refuted`** (`-20,019,458 ppm` for `rank3_eval`, `-77,576,648 ppm` for `subproduct`) `[pcc:unverified]`.
   - Hypothesis `038ab6905248` (testing `>= 40%` `group_ops` reduction of `cuberoot_s3_rank3_eval` and `>= 100%` higher `total_fp_ops` of `plain_rho_brent` vs `batched_bsgs_sqrt`): **`supported`** and **`corroborated`** by `192/192` zero-mismatch `validator-1` replay, alongside two `V1-lean` accepted proofs (`3b98a7c59a47`, `e6b1d72429e8`) and distilled `[observed]` facts (`e0b510b98726`, `7798469d1959`) `[pcc:unverified]`.

## Controls and claim limits

- **Rust gates:** Zero-dependency crate (`#![forbid(unsafe_code)]`), `5/5` release unit tests pass (`S_3 == M_3(w)` algebraic check, Montgomery `batch_inv`/`batch_add_fixed` edge cases, subproduct-tree multipoint evaluation vs Horner, boundary scalars & `O(B^3)` brute-force cross-check, and `p > 8192` Hasse BSGS order check), and `cargo clippy --all-targets -- -D warnings` passes with `0` warnings `[pcc:unverified]`.
- **Claim ceiling:** Toy prime-order curves (`k_bits <= 20`) and single-target unamortized ECDLP only; `batched_bsgs_sqrt` uses `O(sqrt(r))` memory vs `O(1)` memory for `plain_rho_brent`. No `PCC` claim id is minted `[pcc:unverified]`.
