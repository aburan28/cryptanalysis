# Wave 82C Report: Bilinear Tensor Rank, Strassen/Karatsuba/Chudnovsky–Chudnovsky Compression, and Semaev `S_3` Multiplicative Complexity vs Prime-Field `E(F_p)` ECDLP (`PRIME-ELLIPTIC-BILINEAR-TENSOR-STRASSEN-RANK-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-BILINEAR-TENSOR-STRASSEN-RANK-20261225` (`EXP-PBTN-001`)
- **Branch:** `research/prime-bilinear-tensor-strassen-rank-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0922Z-prime-bilinear-tensor-strassen-rank.json` (`commit_dirty: false`, `wall_s: 1.445 s`, raw `benchmarks/20261225-prime-bilinear-tensor-strassen-rank/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{field,curve,panels,lib,main}.rs`, `4/4` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/BilinearTensorStrassenRank.lean`, `leanprover/lean4:v4.34.1`, `166` theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `4.136 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 82C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on cold prime-order `E(F_p)` ECDLP with both algebraic compression (Panel 1) and bilinear-structure DLP collapse (Panel 2) positive controls live-verified `[pcc:unverified]`.**

1. **Positive Control A (Exact Bilinear Tensor Rank Compression):** Explicit CP decompositions verify `100%` exact tensor reconstruction and `100%` contraction parity across `5` primes (`12b..20b`): Strassen `2x2` achieves rank `7 < 8` (`320/320` tensor entries, `1,200/1,200` random pairs) and recursive Strassen `N x N` (`N in {16, 32, 64, 128}`) cuts `fmul` down to `0.3927x` at `N = 128` (`823,543` vs `2,097,152`, `< N^{2.8074}`); Karatsuba `F_{p^2}` achieves rank `3 < 4` (`1,200/1,200`); Toom-3 `F_{p^3}` achieves rank `5 < 9` (`1,200/1,200`); and Chudnovsky–Chudnovsky evaluation at `2d - 1` rational points on `E(F_p)` achieves rank `2d - 1 in {3, 5, 7} < d^2` (`75/75` curve points, `495/495` tensor entries, `3,600/3,600` pairs) `[pcc:unverified]`.
2. **Positive Control B (Bilinear-Structure DLP Collapse, `12b..22b`):** Across `12` matched `p == 3 mod 4` instances, `F_p^+` solves `12/12` in `0` search multiplications (`O(1)`); `F_p^*` rational-reconstruction smooth index calculus solves `12/12` at OLS `fmul_eq` slope **`0.3351 [0.266, 0.397]`** ($R^2 = 0.9236$); and `k = 2` supersingular `y^2 = x^3 + x` Tate pairing verifies **`1,200/1,200`** exact bilinearity `e_N([a]P, [b]P) == e_N(P, P)^{ab}` and solves `12/12` live via $\mathbb{Z}[i]$ index calculus at OLS `fmul_eq` slope **`0.3750 [0.300, 0.437]`** ($R^2 = 0.9286$), separating cleanly below matched `W = 16` `<-1>`-rho (**`0.5453 [0.484, 0.619]`**, `48/48` verified) `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` Tensor & Complexity Audit (`28` Curves, `12b..18b`):** Affine Weierstrass, Jacobian projective, and Brier–Joye Montgomery `x`-only ladder agree **`560/560`** (`100%`) with constant-factor scalar-mul gains (`2.78x` Jacobian, `2.26x` Montgomery-`x`) and `>= 1` nonlinear `fmul` per independent group step. The exact `3 x 3 x 3` Semaev `S_3` tensor verifies `28/28` `6`-permutation symmetry, `2,800/2,800` contraction and rank-`6` symmetric CP parity, **`28/28` full multilinear flattening rank `(3, 3, 3)`**, **`28/28` slice ranks `(3, 3, 3)` and slice span rank `3`** (certifying `5 <= R(T_{S_3}) <= 6`), and **`28/28` bit-exact Strassen-tiled vs direct scalar batch parity**. Across `112` `|B|` sweep cells, relation density matches `O(1/p)` and total work obeys `min (B^2 + p/B)^3 / (27 p^2 / 4) = 1.000007 >= 1.0`, scaling at **`0.6484 [0.603, 0.691]`** even at idealized `omega = 2.0` (`0.8850 [0.812, 0.947]` at `omega = 2.8074`) `[pcc:unverified]`.
4. **End-to-End Live ECDLP Benchmarks (`308/308` Verified `[k_rec]G == Q`, `54,594` Verified `S_3 = 0` CZ Roots):** `montgomery_jacobian_rho_w16` (OLS `fmul_eq` **`0.5411 [0.483, 0.598]`**) beats `affine_rho_w16` (**`0.5323 [0.485, 0.588]`**) on `28/28` curves by a constant `3.41x` at `18b` (`4,627` vs `15,780` `fmul_eq`) with identical `~0.50` exponent. All three `S_3` IC arms lose to `montgomery_jacobian_rho_w16` on **`28/28` (`100%`)** curves: `strassen_s3_tensor_ic` (**`0.7203 [0.704, 0.736]`**, `291.4x` worse at `18b`), `direct_s3_ic` (**`0.7247 [0.706, 0.741]`**, `282.9x`), and even `idealized_rank1_oracle_s3_ic` (**`0.5808 [0.542, 0.619]`**, `3.93x` worse at `18b`) `[pcc:unverified]`.
5. **Core Lean 4 Formalization:** `lean/BilinearTensorStrassenRank.lean` proves **`166` unique public theorems** (`0 sorry`, standard axioms only, `4.136 s` build under `v4.34.1`) certifying Strassen `7`-mul, Karatsuba `3`-mul, Toom-3 `5`-mul, Chudnovsky–Chudnovsky `2d - 1 < d^2`, exact `3 x 3 x 3` `S_3` contraction & `6`-permutation symmetry, full `(3, 3, 3)` mode-flattening rank, and both the `Omega(p^{2/3})` `m = 2` harvest floor and `Omega(sqrt(p))` `a`-table MITM floor `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact Bilinear Tensor Compression

Across `5` primes (`2179, 12269, 44587, 201403, 819029`, `12b..20b`), every CP tensor decomposition matched `100%` of exact tensor entries and `100%` of random bilinear products `[pcc:unverified]`.

| Bilinear Map | Rank `R` | Schoolbook | Ratio `R/SB` `[pcc:unverified]` | Tensor Entries | Random Pairs | Exact Parity |
|---|---:|---:|---:|---:|---:|---|
| Strassen `2x2` Matrix Mul (`4x4x4`) | `7` | `8` | `0.8750x` | `320/320` | `1,200/1,200` | `100%` |
| Karatsuba `F_{p^2}` (`2x2x2`) | `3` | `4` | `0.7500x` | `40/40` | `1,200/1,200` | `100%` |
| Toom-3 `F_{p^3}` (`3x3x3`) | `5` | `9` | `0.5556x` | `135/135` | `1,200/1,200` | `100%` |
| Chudnovsky–Chudnovsky `d = 2` (`E(F_p)`) | `3` | `4` | `0.7500x` | `40/40` (`15` pts) | `1,200/1,200` | `100%` |
| Chudnovsky–Chudnovsky `d = 3` (`E(F_p)`) | `5` | `9` | `0.5556x` | `135/135` (`25` pts) | `1,200/1,200` | `100%` |
| Chudnovsky–Chudnovsky `d = 4` (`E(F_p)`) | `7` | `16` | `0.4375x` | `320/320` (`35` pts) | `1,200/1,200` | `100%` |

Recursive Strassen `N x N` over `p = 819029` (`N_0 = 1`) achieved `100%` entrywise equality on all four sizes with exact `7^{log2 N}` multiplications: `N = 16` (`2,401` vs `4,096`, `0.5862x`), `N = 32` (`16,807` vs `32,768`, `0.5129x`), `N = 64` (`117,649` vs `262,144`, `0.4488x`), and `N = 128` (`823,543` vs `2,097,152`, `0.3927x`, strictly `< 128^{2.8074} = 823,723.1`) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Bilinear-Structure DLP Collapse (`12b..22b`)

Across `12` distinct `p == 3 mod 4` primes (`2` per bit-length `12, 14, 16, 18, 20, 22`) with `p + 1 = 4 N_{ss}` and `p - 1 = 2 c_1 N_{mul}` (`c_1 in {1, 3, 5}`), explicit bilinear/ring structure collapses DLP strictly below the `0.50` rho exponent `[pcc:unverified]`:

| Group & Structure | Verified Solves | Extra Verification | OLS `fmul_eq` Slope `[95% Boot CI]` | $R^2$ | `22b` Mean `fmul_eq` `[pcc:unverified]` |
|---|---:|---|---:|---:|---:|
| **`F_p^+`** (rank-`0` linear) | `12/12` | `0` search `fmul` (`O(1)`) | `0.0000` (exact `1` inv) | — | `0` search muls |
| **`F_p^*`** (rank-`1` bilinear IC) | `12/12` | Cofactor-randomized `L[1/2]` | **`0.3351`** `[0.266, 0.397]` | `0.9236` | `5,589` |
| **`k = 2` Supersingular Tate + `Z[i]` IC** | `12/12` | `1,200/1,200` exact bilinearity | **`0.3750`** `[0.300, 0.437]` | `0.9286` | `41,317` |
| **Matched `W = 16` `<-1>`-rho** (`E[N_{ss}]`) | `48/48` | Identical `(E, P, Q)` targets | **`0.5453`** `[0.484, 0.619]` | `0.9604` | `6,506` |

Both `F_p^*` IC (`0.3351`) and `k = 2` Tate + $\mathbb{Z}[i]$ IC (`0.3750`) have entire bootstrap `95%` CIs below the matched `W = 16` rho CI `[0.484, 0.619]`, confirming live sub-rho collapse whenever the group admits a bilinear pairing or ring-multiplication homomorphism `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold `E(F_p)` Tensor & Multiplicative-Complexity Audit (`28` Curves, `12b..18b`)

- **3A. Coordinate Complexity (`560/560` Exact Parity):** Across `28` ordinary prime-order curves (`4` per bit-length `12..18`, `20` random scalars/curve), Affine Weierstrass, Jacobian projective, and Brier–Joye Montgomery `x`-only ladder agree `100%`. Single-step `fmul_eq` (`1I = 30M`) drops from `33` (Affine `2M+1S+1I`) to `11` (Jacobian mixed `8M+3S`) and `10` (Brier–Joye `xADD` `8M+2S`), yielding mean scalar-mul costs `635.81` (Affine), `229.01` (Jacobian, `2.78x` saving), and `281.27` (Montgomery `x`, `2.26x` saving). Every representation requires `>= 1` nonlinear field multiplication per independent group step, confining coordinate improvements strictly to constant factors `[pcc:unverified]`.
- **3B. Exact `3 x 3 x 3` Semaev `S_3` Tensor Decomposition:** On `28/28` curves, $T_{S_3}$ satisfies exact `6`-permutation symmetry (`S_3`), matches `eval_s3_direct` on `2,800/2,800` random triples, and matches our exact `rank-6` symmetric CP decomposition on `2,800/2,800` triples. All three `3 x 9` mode flattenings have exact $\mathbb{F}_p$-rank **`(3, 3, 3)` on `28/28` curves**, all three `3 x 3` slices have exact rank **`(3, 3, 3)` on `28/28` curves** with exact determinants `det(M_2) = 2`, `det(M_1) = 16b`, `det(M_0) = -2(a^3 + 8b^2)` (`28/28` each), and the `3 x 9` slice-span matrix has exact rank **`3` on `28/28` curves**—certifying the Brockett–Dobkin lower bound `R(T_{S_3}) >= 3 + 3 - 1 = 5` (hence `5 <= R(T_{S_3}) <= 6`). Strassen-tiled `(|B| x 4) * (4 x |B|)` batch evaluation matches direct scalar `S_3` with **`100%` bit-exact parity (`28/28`)**, while incurring more `fmul` (`48,594..59,892` vs `23,805..30,420` at `18b`) because the inner dimension is only `3` (`O(1)`), preventing asymptotic fast-MM savings on `(|B| x 3) * (3 x |B|)` `[pcc:unverified]`.
- **3C. Fast-MM (`omega = 2.807` & Idealized `omega = 2.0`) Relation-Harvest Sweep:** Across `112` `(curve, |B|)` sweep cells (`|B| = mult * p^{1/3}`, `mult in {0.75, 1.0, 1.25, 1.5}`), observed `S_3` pair hits track the `4|B|/p` (`O(1/p)`) null expectation (`0.38x..2.12x` across small-count Poisson strata, mean `~1.0x`), every single cell satisfies `(B^2 + p/B)^3 / (27 p^2 / 4) >= 1.000007`, and `mult = 1.0` total work scales at **`0.6484 [0.603, 0.691]`** ($R^2 = 0.9951$) even at idealized `omega = 2.0` (`0.8850 [0.812, 0.947]` at `omega = 2.8074`) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Cold Prime-Order Curves, `12b..18b`)

All **`308/308`** solves verified `[k_rec]G == Q` and **`54,594`** Cantor–Zassenhaus quadratic roots verified `S_3(x_i, x_j, r) == 0` `[pcc:unverified]`:

| Solver | Verified | OLS `fmul_eq` Slope `[95% Boot CI]` | $R^2$ | `18b` Mean `fmul_eq` | `18b` Ratio vs Mont-Rho | `18b` Wall (`ms`) | Wins vs Mont-Rho `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`montgomery_jacobian_rho_w16`** | `112/112` | **`0.5411`** `[0.483, 0.598]` | `0.9083` | **`4,627`** | `1.00x` | `0.172` | baseline |
| **`affine_rho_w16`** | `112/112` | **`0.5323`** `[0.485, 0.588]` | `0.9292` | `15,780` | `3.41x` | `0.152` | `0/28` (`fmul_eq`) |
| **`idealized_rank1_oracle_s3_ic`** | `28/28` | **`0.5808`** `[0.542, 0.619]` | `0.9624` | `18,205` | **`3.93x`** | `0.169` | **`0/28`** |
| **`direct_s3_ic`** | `28/28` | **`0.7247`** `[0.706, 0.741]` | `0.9962` | `1,308,853` | **`282.9x`** | `7.840` | **`0/28`** |
| **`strassen_s3_tensor_ic`** | `28/28` | **`0.7203`** `[0.704, 0.736]` | `0.9966` | `1,348,402` | **`291.4x`** | `7.862` | **`0/28`** |

**Key structural takeaway:** Replacing single-step affine inversions with `8`-lane Montgomery simultaneous inversion cuts `fmul_eq` cleanly by **`3.41x`** on `28/28` curves while leaving the scaling exponent invariant (`0.5411` vs `0.5323`, both overlapping `0.50` inside their `95%` CIs). Meanwhile, Strassen-batched `S_3` IC (`0.7203`), direct `S_3` IC (`0.7247`), and even an idealized oracle costing each `S_3` slice at `1` `fmul` with `0` CZ root cost (`0.5808`, `3.93x` worse at `18b`) ALL lose to `montgomery_jacobian_rho_w16` on **`28/28` (`100%`)** curves because the `1/p` relation density forces `|B|^2 + p/|B| = Omega(p^{2/3})` regardless of tensor rank `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`166` Theorems, `0 sorry`)

File: `lean/BilinearTensorStrassenRank.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`166` unique public theorems**, `0 sorry`, `0` warnings, `4.136 s` cold build, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

- **Bilinear Compression Identities:** `strassen_int_exact`, `strassen_tensor_rank_7_exact`, `strassen_cring_c01/c10`, `strassen_pow_lt_schoolbook_pow` (`7^k < 8^k`), `karatsuba_poly_c1`, `karatsuba_cring_c1`, `toom3_2c2_exact`, `toom3_6c3_exact`, `toom3_6c1_exact`, `toom3_cubic_ext_6r0/6r1_exact`, and `chudnovsky_rank_lt_square` (`2d - 1 < d^2` for all `d >= 2`) `[pcc:unverified]`.
- **Semaev `S_3` `3 x 3 x 3` Tensor Structure:** `contractS3_eq_semaevS3`, full `6`-permutation symmetry (`semaevS3_swap12/23/13/cycle123/cycle132` and `tensorS3_*`), exact slice determinants (`det3_sliceM2_eq_two`, `det3_sliceM1_eq_16b`, `det3_sliceM0_eq_neg2_a3_8b2`), full multilinear rank (`mode1_flattening_full_rank`, `mode2_flattening_full_rank`, `mode3_flattening_full_rank`), `slices_M0_M1_M2_lin_indep`, and exact rank-`6` symmetric CP identities (`s3_rank6_cp_c2/c1/c0_exact`) `[pcc:unverified]`.
- **Universal Invariance & Pairing Transfer Theorems:** `cubic_am_gm_identity_int`, `semaev_m2_harvest_floor_nat` (`27 p^2 <= 4 (B^2 + H)^3`), `semaev_m2_idealized_omega_ge_2_floor` (even for idealized `omega = 2`), `semaev_m2_const_factor_invariance`, `mitm_a_table_floor_strict_gt_p` (`(B^a + T)^2 > p`), `const_factor_preserves_mitm_sqrt`, `coord_speedup_leaves_exponent_half`, `bilinear_pairing_dlp_transfer`, and `rank0_additive_one_step_dlp` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` tensor/pair parity for Strassen `2x2` (`7<8`), `N x N` (`0.3927x` at `128`), `F_{p^2}` (`3<4`), `F_{p^3}` (`5<9`), Chudnovsky (`2d-1<d^2`) | `100%` exact parity across all tensor entries & `7,200` random pairs; `N = 128` ratio `0.3927x` (`823,543 < 823,723.1`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `F_p^+` `0` search muls (`12/12`); `F_p^*` IC & `k=2` Tate+`Z[i]` IC (`1,200/1,200` bilin) slopes `< 0.40 << 0.50` vs rho `[0.44, 0.56]` | `12/12` each; `F_p^*` `0.3351 [0.266, 0.397]`, Tate+`Z[i]` `0.3750 [0.300, 0.437]` (`1,200/1,200` bilin) vs rho `0.5453 [0.484, 0.619]` | **Confirmed** `[pcc:unverified]` |
| **P3** | `560/560` coord parity; `28/28` `S_3` `(3,3,3)` mode rank & Strassen parity; sweep obeys `(B^2 + p/B)^3 >= 27 p^2 / 4` | `560/560` coord parity; `28/28` mode `(3,3,3)`, slices `(3,3,3)`, span `3`, Strassen parity; `min_floor_ratio = 1.000007` | **Confirmed** `[pcc:unverified]` |
| **P4** | `308/308` verified; rho arms `[0.44, 0.56]` with `~3..4x` gap; all 3 `S_3` IC arms `>= 0.58` & lose on `>= 24/28` (`100%` at `16..18b`) | `308/308` verified; rho `0.5411` & `0.5323` (`3.41x` at `18b`); `S_3` IC `0.7203`, `0.7247`, `0.5808` — `mont_rho` wins **`28/28`** (`12/12` at `16..18b`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` | `166` public theorems, `0 sorry`, `4.136 s`, standard axioms only | **Confirmed** `[pcc:unverified]` |
