# Paley Difference-Set Expander vs AP, Random, and Hybrid Strides for the `m = 3` IC Relation Matrix (`L3-STRIDE-CALCULUS-20261221`)

## Executive summary

We executed the preregistered cross-math study `L3-STRIDE-CALCULUS-20261221` across six `(p, B)` cells on ordinary non-special prime-order elliptic curves over `F_p` at `p in {16411, 65537, 131071}` with factor-base sizes `B_1 = round(r^{1/3})` and `B_2 = 2 * round(r^{1/3})` (`10` paired target seeds per cell, `60` instances per arm, `360` full-rank solves including controls) `[pcc:unverified]`. We tested whether stepping `m = 3` index-calculus queries `R_j = [a_j] G + [b_j] Q` via `(A)` arithmetic-progression (AP) strides, `(B)` Paley `(q, (q - 1)/2, (q - 3)/4)` quadratic-residue difference-set expander strides, or `(D)` a `50/50` AP + Paley hybrid lowers queries-to-full-rank, cyclic displacement rank `rank_{F_r}(Z M - M Z)`, or combined `collection_ops + wiedemann_la_ops` relative to `(C)` IID random strides `[pcc:unverified]`.

**All three frozen predictions (`P1`, `P2`, `P3`) hold on the untouched run, and the `>= 2.0x` falsifier did not fire** `[pcc:unverified]`:

- **P1 (`100%` exact DLP recovery across both sparse Wiedemann and Markowitz Gaussian elimination — confirmed):** `240 / 240` curve matrices across `ap`, `paley`, `random`, and `hybrid`, `60 / 60` disjoint-seed `random_aa` A/A matrices, and `60 / 60` `planted_circulant` control matrices (`360 / 360` total) recovered the exact discrete logarithm `k` verified by `[k] G == Q` via both scalar sparse Wiedemann (`2 B` Krylov matvecs + Berlekamp-Massey over `F_r`) and Markowitz sparse Gaussian elimination, with `0` disagreements `[pcc:unverified]`.
- **P2 (planted cyclic-circulant displacement-rank instrument calibration — confirmed):** Every planted full-rank weight-3 cyclic-circulant `B x B` matrix `(E)` across all `60 / 60` control instances measured exact cyclic displacement rank `rank_{F_r}(Z C - C Z) = 0 <= 2` (and banded non-cyclic Toeplitz matrices measured `<= 2` in unit tests) `[pcc:unverified]`.
- **P3 (scrambling invariance within `+-15%` across stride arms — confirmed; falsifier did not fire):** Pooled across all `60` runs per arm, ratios relative to `random` sit inside the preregistered `[0.85, 1.15]x` band on every metric `[pcc:unverified]`:
  - **Queries to full rank:** `paley = 0.9682x` (`16,880` vs `17,434`, indistinguishable from `random_aa = 0.9699x`), `hybrid = 1.0186x` (`17,759`), `ap = 1.0494x` (`18,296`) `[pcc:unverified]`.
  - **Cyclic displacement rank `rank_{F_r}(Z M - M Z)`:** Because every unsigned `m = 3` row sums to `3`, `(Z M - M Z) 1 = 0` bounds displacement rank by `B - 1` (`3,450` summed across `60` runs); measured totals are `ap = 3,447` (`1.0006x`), `paley = 3,443` (`0.9994x`), `random = 3,445` (`1.0000x`), and `hybrid = 3,448` (`1.0009x`) — above `99.8%` of the `B - 1` ceiling `[pcc:unverified]`.
  - **Sparse Wiedemann LA & combined E2E ops:** `wiedemann_la_ops` sits within `+-0.35%` across all four arms (`0.9965x` to `1.0026x`), and combined `collection_ops + wiedemann_la_ops` measures `paley = 0.8521x`, `ap = 0.8612x`, and `hybrid = 0.8661x` vs `random` (`random_aa = 0.9857x`), driven solely by stride-table setup amortization (`random` initializes `L` 4-bit-window jump points, whereas `ap` initializes `2` and `paley` initializes `3` plus `< q` gap additions) `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record (`20261221T1723Z-prime-l3-stride-calculus-r1`). Both preregistered Otto hypotheses (`949f1270e0fd`, `a4f97ba09eb4`) were judged `refuted`, replayed (`100 / 100` runs, `0` mismatches), distilled as an observed `dead_end` fact (`82c8da491499`), and verified with `otto audit` (`108` entries, chain intact) `[pcc:unverified]`.

![Empirical comparison of combined ops, displacement rank, and rank-saturation tails across stride arms](REPORT.svg)

## Pooled ratios vs `random` (`60` paired instances per arm)

| Arm | Verified (`Wied == Gauss`) | Total queries (vs `random`) | Total `rank(ZM - MZ)` (vs `random`) | Collection `F_p` muls (vs `random`) | Wiedemann `F_r` muls (vs `random`) | Combined E2E ops (vs `random`) | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| `(A)` `ap` | `60 / 60` | `18,296` (`1.0494x`) | `3,447` (`1.0006x`) | `10,270,920` (`0.8309x`) | `2,721,542` (`0.9986x`) | `12,992,462` (`0.8612x`) | Inside P3 `[0.85, 1.15]` `[pcc:unverified]` |
| `(B)` `paley` | `60 / 60` | `16,880` (`0.9682x`) | `3,443` (`0.9994x`) | `10,123,881` (`0.8190x`) | `2,732,354` (`1.0026x`) | `12,856,235` (`0.8521x`) | Inside P3 `[0.85, 1.15]` `[pcc:unverified]` |
| `(C)` `random` | `60 / 60` | `17,434` (`1.0000x`) | `3,445` (`1.0000x`) | `12,361,901` (`1.0000x`) | `2,725,312` (`1.0000x`) | `15,087,213` (`1.0000x`) | Baseline `[pcc:unverified]` |
| `(D)` `hybrid` | `60 / 60` | `17,759` (`1.0186x`) | `3,448` (`1.0009x`) | `10,351,238` (`0.8374x`) | `2,715,664` (`0.9965x`) | `13,066,902` (`0.8661x`) | Inside P3 `[0.85, 1.15]` `[pcc:unverified]` |
| `random_aa` | `60 / 60` | `16,909` (`0.9699x`) | `3,447` (`1.0006x`) | `12,144,052` (`0.9824x`) | `2,728,156` (`1.0010x`) | `14,872,208` (`0.9857x`) | A/A control pass `[pcc:unverified]` |
| `(E)` `planted_circulant` | `60 / 60` | `351` (`B` exact) | `0` (`0.0000x`) | `0` (planted) | `2,608,340` (`0.9571x`) | `2,608,340` (LA only) | P2 pass (`max = 0 <= 2`) `[pcc:unverified]` |

All figures are exact counted modular multiplications (including `powmod` inversions) from `results-summary.json` (`0.363 s` single-thread runtime) `[pcc:unverified]`.

## Per-cell measurements and distance to matched Pollard rho

| `p` (`r`) | `B` (`q`) | Arm | Mean queries (`Q / B`) | Last-10% rank share | Mean `disp_rank` | Minpoly deg | Collection ops | Wiedemann LA ops | Markowitz LA ops | Combined Wiedemann | Matched rho ops | Gap vs rho |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16411` (`16603`) | `26` (`59`) | `ap` | `211.9` (`8.15`) | `23.3%` | `25.00` | `25.60` | `43,673.5` | `7,654.3` | `670.1` | `51,327.8` | `15,118.6` | `3.40x` |
| `16411` (`16603`) | `26` (`59`) | `paley` | `193.2` (`7.43`) | `25.5%` | `24.90` | `25.70` | `42,117.9` | `7,734.6` | `644.0` | `49,852.5` | `15,118.6` | `3.30x` |
| `16411` (`16603`) | `26` (`59`) | `random` | `172.1` (`6.62`) | `22.6%` | `25.00` | `25.80` | `48,030.4` | `7,788.2` | `652.0` | `55,818.6` | `15,118.6` | `3.69x` |
| `16411` (`16603`) | `26` (`59`) | `hybrid` | `210.6` (`8.10`) | `32.0%` | `25.00` | `25.70` | `45,748.6` | `7,716.3` | `635.9` | `53,464.9` | `15,118.6` | `3.54x` |
| `16411` (`16603`) | `52` (`107`) | `ap` | `156.8` (`3.02`) | `57.0%` | `51.00` | `51.20` | `73,601.5` | `29,790.7` | `1,330.2` | `103,392.2` | `15,289.5` | `6.76x` |
| `16411` (`16603`) | `52` (`107`) | `paley` | `127.1` (`2.44`) | `49.4%` | `50.70` | `51.60` | `67,935.5` | `30,197.9` | `1,352.7` | `98,133.4` | `15,289.5` | `6.42x` |
| `16411` (`16603`) | `52` (`107`) | `random` | `135.0` (`2.60`) | `51.6%` | `50.80` | `51.00` | `87,823.5` | `29,712.5` | `1,281.1` | `117,536.0` | `15,289.5` | `7.69x` |
| `16411` (`16603`) | `52` (`107`) | `hybrid` | `103.8` (`2.00`) | `35.1%` | `50.90` | `51.20` | `62,278.6` | `29,893.4` | `1,290.4` | `92,172.0` | `15,289.5` | `6.03x` |
| `65537` (`65983`) | `40` (`83`) | `ap` | `379.0` (`9.47`) | `29.6%` | `39.00` | `40.00` | `128,689.4` | `18,512.9` | `1,222.8` | `147,202.3` | `30,724.6` | `4.79x` |
| `65537` (`65983`) | `40` (`83`) | `paley` | `396.5` (`9.91`) | `47.7%` | `39.00` | `39.50` | `136,472.0` | `18,222.6` | `1,199.4` | `154,694.6` | `30,724.6` | `5.03x` |
| `65537` (`65983`) | `40` (`83`) | `random` | `411.0` (`10.28`) | `44.3%` | `39.00` | `39.90` | `162,589.7` | `18,531.5` | `1,173.7` | `181,121.2` | `30,724.6` | `5.89x` |
| `65537` (`65983`) | `40` (`83`) | `hybrid` | `422.7` (`10.57`) | `48.3%` | `39.00` | `40.00` | `144,526.5` | `18,531.0` | `1,185.1` | `163,057.5` | `30,724.6` | `5.31x` |
| `65537` (`65983`) | `80` (`163`) | `ap` | `215.8` (`2.70`) | `52.6%` | `79.00` | `78.80` | `205,474.8` | `70,353.5` | `2,443.7` | `275,828.3` | `30,369.6` | `9.08x` |
| `65537` (`65983`) | `80` (`163`) | `paley` | `215.5` (`2.69`) | `53.5%` | `79.00` | `79.80` | `211,255.1` | `71,351.6` | `2,379.5` | `282,606.7` | `30,369.6` | `9.31x` |
| `65537` (`65983`) | `80` (`163`) | `random` | `250.4` (`3.13`) | `59.0%` | `78.90` | `79.30` | `271,469.5` | `70,862.9` | `2,352.3` | `342,332.4` | `30,369.6` | `11.27x` |
| `65537` (`65983`) | `80` (`163`) | `hybrid` | `208.4` (`2.60`) | `53.1%` | `79.00` | `79.10` | `209,357.5` | `70,590.5` | `2,356.4` | `279,948.0` | `30,369.6` | `9.22x` |
| `131071` (`131321`) | `51` (`103`) | `ap` | `556.2` (`10.91`) | `39.6%` | `50.00` | `51.00` | `224,629.6` | `29,819.6` | `1,640.0` | `254,449.2` | `39,317.1` | `6.47x` |
| `131071` (`131321`) | `51` (`103`) | `paley` | `438.1` (`8.59`) | `30.6%` | `49.90` | `51.00` | `191,556.0` | `29,877.7` | `1,584.9` | `221,433.7` | `39,317.1` | `5.63x` |
| `131071` (`131321`) | `51` (`103`) | `random` | `484.6` (`9.50`) | `44.5%` | `50.00` | `51.00` | `242,006.1` | `29,820.7` | `1,516.2` | `271,826.8` | `39,317.1` | `6.91x` |
| `131071` (`131321`) | `51` (`103`) | `hybrid` | `551.9` (`10.82`) | `45.8%` | `50.00` | `50.70` | `229,146.9` | `29,685.7` | `1,564.4` | `258,832.6` | `39,317.1` | `6.58x` |
| `131071` (`131321`) | `102` (`211`) | `ap` | `309.9` (`3.04`) | `58.7%` | `100.70` | `101.90` | `351,023.2` | `116,023.2` | `3,342.8` | `467,046.4` | `37,701.8` | `12.39x` |
| `131071` (`131321`) | `102` (`211`) | `paley` | `317.6` (`3.11`) | `61.2%` | `100.80` | `101.60` | `363,051.6` | `115,851.0` | `3,300.0` | `478,902.6` | `37,701.8` | `12.70x` |
| `131071` (`131321`) | `102` (`211`) | `random` | `290.3` (`2.85`) | `56.8%` | `100.80` | `101.60` | `424,270.9` | `115,815.4` | `3,167.8` | `540,086.3` | `37,701.8` | `14.33x` |
| `131071` (`131321`) | `102` (`211`) | `hybrid` | `278.5` (`2.73`) | `54.8%` | `100.90` | `101.20` | `344,065.7` | `115,149.5` | `3,182.7` | `459,215.2` | `37,701.8` | `12.18x` |

Each cell row averages `10` paired target seeds `[pcc:unverified]`. Distance to matched negation-map Pollard rho (`combined_wiedemann_ops / matched_rho_ops`) grows from `3.30x` at `(16411, B=26)` to `12.18x-14.33x` at `(131071, B=102)`, reported strictly as the distance remaining `[pcc:unverified]`.

## Mechanism diagnosis: why Paley difference-set structure vanishes in `M`

1. **Discrete-log index scrambling kills cyclic displacement:** Cyclic translates of a `(q, (q - 1)/2, (q - 3)/4)` Paley quadratic-residue difference set generate circulant incidence operators with zero cyclic displacement (`Z C - C Z = 0`) in additive index coordinates. However, an `m = 3` relation `R_j = P_{i_1} + P_{i_2} + P_{i_3}` selects factor-base columns `(i_1, i_2, i_3)` satisfying `log_G(P_{i_1}) + log_G(P_{i_2}) + log_G(P_{i_3}) = a_j + b_j k (mod r)`. Because the factor base is ordered by affine `x`-coordinate rather than the unknown discrete logarithms `log_G(P_i)`, the map `i -> log_G(P_i)` acts as a pseudorandom permutation on `{0, ..., B - 1}` that destroys shift equivariance, driving `rank_{F_r}(Z M - M Z)` to `B - 1` (`>= 99.8%` of ceiling) and Berlekamp-Massey minimal-polynomial degree to `~B` across all four stride arms `[pcc:unverified]`.
2. **Coupon-collector stuck tail persists across stride schedules:** At `B = round(r^{1/3})` (`~1/6` smooth density), collecting the final `10%` of matrix rank requires `22.6%-48.3%` of total queries across all arms; at `B = 2 * round(r^{1/3})` (`~73%` smooth density), `35.1%-61.2%` of total queries are spent rejecting `28-136` dependent smooth relations while waiting for the last uncovered columns `[pcc:unverified]`.

## Core Lean 4 formalization (`lean/PaleyStride.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` and `lean PaleyStride.lean` exit `0` with `0` warnings, `0 sorry`, no `native_decide`, `#print axioms` reporting only `propext, Classical.choice, Quot.sound`):

- `commuting_has_zero_ringDisplacement` & `mat_commuting_has_zero_displacement`: any ring element or `n x n` matrix `C` commuting with `Z` (`Z * C = C * Z`) has identically zero cyclic displacement `Z * C - C * Z = 0`.
- `circulant_commutes_with_cyclicShift` & `circulant_zero_displacement`: for every dimension `m + 1 >= 1` and commutative ring `R`, every cyclic circulant matrix `C_{i, j} = c_{(j - i) mod (m + 1)}` commutes with the cyclic shift matrix `Z` and has zero cyclic displacement matrix.
- `paley7_is_7_3_1_difference_set` & `paley7Incidence_zero_displacement`: the `(7, 3, 1)` Paley quadratic-residue difference set `{1, 2, 4} mod 7` covers every nonzero difference `d in {1, 2, 3, 4, 5, 6}` with exact multiplicity `1`, and its `7 x 7` cyclic incidence matrix has zero cyclic displacement.

## Controls, reproducibility, and limits

- **Unit tests & clippy:** `cargo test --release` passes `5 / 5` unit tests (Paley difference-set multiplicity across `q in {7..211}`, Paley walk telescoping identity, exhaustive `m = 3` MITM completeness on `300` curve points, circulant/Toeplitz displacement rank `<= 2`, and end-to-end Wiedemann vs Markowitz agreement); `cargo clippy --all-targets -- -D warnings` passes with `0` warnings `[pcc:unverified]`.
- **Limits:** Measurements cover public synthetic prime-order curves at `p <= 131071` (`B <= 102`) using an exact batch-affine MITM `m = 3` oracle; no sub-rho or cryptographic-scale claim is made, and no `PCC-*` claim is minted `[pcc:unverified]`.
