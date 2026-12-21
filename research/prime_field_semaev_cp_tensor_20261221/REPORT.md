# Prime-Field Semaev `S_3 / S_4` Canonical-Polyadic Tensor Rank and Subproduct-Tree Multipoint Scaling (`SEMAEV-CP-TENSOR-20261221`)

## Executive summary

We executed **`SEMAEV-CP-TENSOR-RANK`** (`SEMAEV-CP-TENSOR-20261221`, benchmark record `20261221T0708Z-prime-semaev-cp-tensor-r2`) to test whether canonical-polyadic (CP) / symmetric tensor structure of the prime-field Semaev summation polynomials `S_3, S_4` or subproduct-tree multipoint evaluation breaks the flat per-tuple enumeration floor of `problems/prime-field-split-graph-ic-cost-per-relation-linear-in-order.md` (`ic:prime-split-graph-secant-lane1`) `[pcc:unverified]`. Across `p in {1009, 4099, 16381}` and factor-base sizes `B = 2d in {8, 12, 16, 24, 32, 48}` (`36` cells, `288` target instances, `0` F4 matrices), **no falsifier fired (`falsifier_fired = false`): generic targets never drop below full matrix/flattening rank, and no algebraic `m = 3` or `m = 4` decoder reaches the `-1.5` per-tuple slope unblock criterion or beats the non-IC generic pair-table MITM reference** `[pcc:unverified]`.

- **Part A — Exact matrix and tensor flattening rank (**P1 confirmed**):** Across all six ordinary non-special prime-order curves (`21,449` rational curve abscissae and `21,529` twist abscissae = `42,978` elements of `F_p`), the `3 x 3` bilinear coefficient matrix `M_3(x_R)` of `S_3(x_1, x_2, x_R)` has **full `F_p` rank `3` on `100%` (`21,449 / 21,449`) of rational curve targets** (and `100%` of twist abscissae on these curves, with `0` determinant mismatches against the primitive 4-division polynomial `psi_4_prim(x_R)`) `[pcc:unverified]`. For `S_4(x_1, x_2, x_3, x_R) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_R, z))`, the `5 x 5 x 5` symmetric 3-tensor `T_4(x_R)` has **full `5 x 25` mode-1 flattening rank `5` on `100%` (`384 / 384`) of seeded rational targets and `100%` (`1,009 / 1,009`) of an exhaustive `F_1009` sweep**, nonzero support `33..35 / 35` in `{e_1^a e_2^b e_3^c : a + b + c <= 4}`, essential-variable apolarity rank `4 / 4` on `100%` (`384 / 384`) of targets, and cross-target pencil span rank `5 / 35` `[pcc:unverified]`. Rank-1 or rank-2 multiplicative CP separation is therefore algebraically ruled out `[pcc:unverified]`.
- **Part B — Four-decoder scaling vs `B in {8..48}` (**P2 refuted; enumeration obstruction stands**):** Even with zero-inversion Bostan-Lecerf-Schost transposed middle-product + Karatsuba subproduct trees, `subproduct_semaev` stays in the pre-crossover quadratic regime on `B <= 48` (`m = 2` total-ops slope `2.0028` vs `2.0628` for `direct_semaev`, costing `33,268` vs `21,542` ops at `p = 16381, B = 48`; `m = 3` per-tuple slope `-0.0196`; `m = 4` per-tuple slope `-0.0393`), refuting **P2** (and independently judged **`refuted`** by the Otto lab on `fd63efd21add`, `40 / 40` runs replayed with `0` mismatches) `[pcc:unverified]`. Meanwhile `esym_quotient_horner` exhibits finite-size per-tuple slope `-0.8164` (`m = 3`) and `-0.8575` (`m = 4`) as its `~450`-op per-pair `(e_1, e_2, e_3)` specialization + GCD overhead amortizes over `B - 1 - j` toward its `>= 1` op/tuple Horner floor, remaining `2.67x` (`m = 3`) and `3.57x` (`m = 4`) costlier than hoisted Bezout `direct_semaev` at `B = 48` (`1.54`–`1.85` ops/signed-4-tuple, per-tuple slope `-0.2280`) and **`87.2x` (`direct_semaev`) to `460.0x` (`subproduct_semaev`) above the non-IC `pair_table_mitm` reference** at `m = 4, p = 16381, B = 48` (`55,070` online / `55,893` amortized ops, per-tuple slope `-2.2172`) `[pcc:unverified]`.
- **Controls & formalization (**P3 confirmed**):** `S_4 == 0` held on `6,000 / 6,000` planted curve triples `P_1 + P_2 + P_3 = R`; Bezout vs `24`-permutation Leibniz `4 x 4` Sylvester determinants agreed on `6 / 6` curves; all four decoders matched exhaustive signed-tuple ground truth across all `36` cells (`0` mismatches, `0` F4 matrices, max A/A slope gap `0.0235 <= 0.15`) `[pcc:unverified]`. `lean/SemaevSymmetry.lean` (core Lean 4 `v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only) formally proves full `S_3` permutation symmetry, elementary-symmetric expansion, identical vanishing on collinear triples (Vieta, distinct secant, and tangent doubling), `M_3(x_R)` bilinear equivalence, `det M_3(x_R) = psi_4_prim(x_R)`, and the `2 x 2` minor syzygy `4 (4 A^3 + 27 B_E^2) = 0` ruling out `rank(M_3) <= 1` `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing `20261221T0708Z-prime-semaev-cp-tensor-r2` (`20261221T0705Z-prime-semaev-cp-tensor-r1` was closed `invalid` prior to measurement after fixing the `m = 4` `R = +-P_l` `Point::Infinity` shift branch across all four decoders) `[pcc:unverified]`.

![Exact S_3/S_4 flattening ranks and per-tuple field-op scaling vs B](REPORT.svg)

## Part A: Exact `M_3(x_R)` and `T_4(x_R)` rank census

| `p` | Set | Curve `(A, B_E)` | Prime order `r` | `M_3` rank `3` (rational / twist) | `T_4` `5x25` flat rank `5` | `Esym` support (`/35`) | `Esym` apolarity rank `4` | Cross-`x_R` span | Planted `S_4=0` |
|---:|---:|---|---:|---|---|---|---|---:|---|
| `1009` | `0` | `(91, 544)` | `1,031` | `515/515`, `494/494` | `64/64` (`1009/1009` all `F_p`) | `33..35` | `64/64` | `5/35` | `1000/1000` |
| `1009` | `1` | `(871, 44)` | `1,063` | `531/531`, `478/478` | `64/64` | `34..35` | `64/64` | `5/35` | `1000/1000` |
| `4099` | `0` | `(1855, 884)` | `4,153` | `2076/2076`, `2023/2023` | `64/64` | `35..35` | `64/64` | `5/35` | `1000/1000` |
| `4099` | `1` | `(1408, 3865)` | `4,021` | `2010/2010`, `2089/2089` | `64/64` | `35..35` | `64/64` | `5/35` | `1000/1000` |
| `16381` | `0` | `(4757, 15429)` | `16,273` | `8136/8136`, `8245/8245` | `64/64` | `34..35` | `64/64` | `5/35` | `1000/1000` |
| `16381` | `1` | `(4394, 9996)` | `16,363` | `8181/8181`, `8200/8200` | `64/64` | `35..35` | `64/64` | `5/35` | `1000/1000` |

Every entry is an exact `F_p` RREF measurement from `results-summary.json` (`0` symmetry failures, `0` `psi_4_prim` determinant mismatches) `[pcc:unverified]`.

## Part B: Fitted log-log slopes in `B` (`B in {8, 12, 16, 24, 32, 48}`)

| Arity & Decoder | Total ops slope (set 0 / set 1) | Per-signed-tuple slope (set 0 / set 1) | A/A gap | Ops/target at `p=16381, B=48` | Ops/tuple at `B=48` | Verdict |
|---|---|---|---:|---:|---:|---|
| `m=2` `direct_semaev` | `2.0628 / 2.0620` | `+0.0018 / +0.0010` | `0.0008` | `21,542` | `4.774` | `O(B^2)` baseline |
| `m=2` `subproduct_semaev` | `2.0028 / 2.0025` | `-0.0582 / -0.0585` | `0.0003` | `33,268` | `7.373` | P2 refuted (`B<=48` pre-crossover) |
| `m=3` `direct_semaev` | `2.9748 / 2.9983` | `-0.2185 / -0.1950` | `0.0235` | `228,024` | `1.648` | Flat per-tuple floor |
| `m=3` `subproduct_semaev` | `3.1737 / 3.1725` | `-0.0196 / -0.0208` | `0.0011` | `1,097,366` | `7.931` | P2 refuted (`4.81x` direct) |
| `m=3` `esym_quotient_horner` | `2.3769 / 2.3738` | `-0.8164 / -0.8194` | `0.0030` | `609,953` | `4.408` | Pair-setup amortization (`2.67x` direct) |
| `m=3` `pair_table_mitm` (non-IC) | `1.0854 / 1.0854` | `-2.1079 / -2.1079` | `0.0000` | `1,174` (`1,997` amort.) | `0.0085` | Non-IC generic reference |
| `m=4` `direct_semaev` | `4.1825 / 4.1888` | `-0.2280 / -0.2217` | `0.0063` | `4,800,309` | `1.542` | Matches PR `#2900` (`-0.21`) |
| `m=4` `subproduct_semaev` | `4.3712 / 4.3698` | `-0.0393 / -0.0407` | `0.0014` | `25,333,908` | `8.137` | P2 refuted (`5.28x` direct) |
| `m=4` `esym_quotient_horner` | `3.5530 / 3.5505` | `-0.8575 / -0.8600` | `0.0025` | `17,136,618` | `5.504` | Above `-1.5` gate (`3.57x` direct) |
| `m=4` `pair_table_mitm` (non-IC) | `2.1933 / 2.1947` | `-2.2172 / -2.2158` | `0.0014` | `55,070` (`55,893` amort.) | `0.0177` | Non-IC generic reference (`87.2x` below direct) |

Signed tuple counts `8 C(B, 3)` and `16 C(B, 4)` themselves have finite-size OLS slopes `3.1933` and `4.4105` over `B = 8..48` `[pcc:unverified]`.

### Detailed `p = 16381` (`curve_set = 0`) scaling ladder (`m = 3` and `m = 4` online charged ops/target)

| `B` | `m=3` tuples | `m=3` direct | `m=3` subprod | `m=3` esym Horner | `m=3` MITM (online / amort.) | `m=4` tuples | `m=4` direct | `m=4` subprod | `m=4` esym Horner | `m=4` MITM (online / amort.) |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| `8` | `448` | `1,132` | `3,809` | `8,969` | `174 / 300` | `1,120` | `2,809` | `10,699` | `29,725` | `1,139 / 1,265` |
| `12` | `1,760` | `3,670` | `14,788` | `24,485` | `274 / 469` | `7,920` | `14,743` | `67,167` | `142,906` | `2,931 / 3,126` |
| `16` | `4,480` | `8,834` | `38,042` | `48,846` | `374 / 638` | `29,120` | `49,382` | `246,649` | `405,858` | `5,523 / 5,787` |
| `24` | `16,192` | `28,687` | `138,586` | `124,296` | `574 / 978` | `170,016` | `271,746` | `1,445,906` | `1,665,690` | `13,107 / 13,511` |
| `32` | `39,680` | `67,933` | `326,491` | `240,476` | `774 / 1,317` | `575,360` | `900,522` | `4,861,979` | `4,412,834` | `23,890 / 24,434` |
| `48` | `138,368` | `228,024` | `1,097,366` | `609,953` | `1,174 / 1,997` | `3,113,280` | `4,800,309` | `25,333,908` | `17,136,618` | `55,070 / 55,893` |

All means are over `8` seeded targets per cell (`0` bijection mismatches, total runtime `6.746 s`) `[pcc:unverified]`.

## Core Lean 4 formalization & Otto lab verification

- **Core Lean 4 (`lean/SemaevSymmetry.lean`):** Compiled under `leanprover/lean4:v4.34.1` (`lake build` and `lean SemaevSymmetry.lean` exit `0`, `0 sorry`, axioms `[propext, Classical.choice, Quot.sound]`). Proves `S3_symm_12`, `S3_symm_23`, `S3_symm_13`, `S3_eq_elem_symm`, `S3_zero_of_collinear_vieta`, `S3_mul_sq_sub_zero_of_collinear`, `S3_zero_of_collinear_distinct`, `S3_zero_of_tangent_collinear`, `S3_eq_bilinear_M3`, `detM3_eq_primitive_psi4`, and `M3_no_rank_one_of_minors_zero` (`4 (4 A^3 + 27 B^2) = 0` whenever two `2 x 2` minors of `M_3(x_R)` vanish) `[pcc:unverified]`.
- **Otto lab (`otto_lab/`):** Question `aa37eb876922`, hypothesis `fd63efd21add` (`40 / 40` runs at `p = 16381, B = 48`), A/A negative control passed (`3,116 ppm <= 50,000 ppm`), judged `refuted` on the `m = 2` subproduct crossover prediction while confirming `+167.0%` excess ops for `esym_quotient_horner` and `-99.13%` amortized ops for non-IC `pair_table_mitm`, distilled as `dead_end` fact `1407c159657b`, replayed `40 / 40` with `0` mismatches (`audit 277372554372`), and verified by `otto audit` (`46` entries, chain intact, every decision re-derived) `[pcc:unverified]`.

## Claim limits

All measurements are restricted to public synthetic prime-order curves at `p in {1009, 4099, 16381}` and factor-base sizes `B <= 48`. While subproduct-tree multipoint evaluation crosses direct univariate Horner at larger degrees (`B >> 48`), at most one variable's factor of `B / log^2 B` can be saved without low-rank CP separation of `M_3` or `T_4`, leaving `m = 4` algebraic decomposition at `Omega(B^3 log^2 B)` versus `O(B^2)` for the non-IC generic pair table. No coordinate-input ECDLP solver is claimed and no `PCC-*` claim is minted `[pcc:unverified]`.
