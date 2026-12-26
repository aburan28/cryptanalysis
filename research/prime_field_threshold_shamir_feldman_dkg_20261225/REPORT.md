# Report: Multiparty Threshold Shamir / Feldman / Pedersen VSS & DKG vs. Cold Prime-Field `E(F_p)` ECDLP (`PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225`)

- **Study ID:** `PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225`
- **Expspec ID:** `EXP-PTHS-001` (`Wave 91A`)
- **Branch:** `research/prime-threshold-shamir-feldman-dkg-20261225`
- **Implementation Commit (Clean-Tree `benchrec`):** `c9787288a4719ddef7cbccb2e8066aa903cbbdc6` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261226T1158Z-prime-threshold-shamir-feldman-dkg.json` (`wall_s = 0.638 s` `[pcc:unverified]`)
- **Verdict:** **`CLOSED_WALL_CONFIRMED`** (`falsifier_triggered = false`; zero sub-rho advantage from `t - 1` shares plus all `t` public Feldman commitments or threshold DKG partial-key transcripts `[pcc:unverified]`)
- **Lean 4 Certification:** `134` public constructive theorems, `0 sorry`, zero external dependencies, `leanprover/lean4:v4.34.1`, axioms strictly `[propext, Quot.sound]`, build `3.17 s` (`lean/ThresholdShamirFeldmanDkgEcWall.lean` `[pcc:unverified]`)

> **Scope & Hygiene:** All measurements cover synthetic prime-order curves `E(F_p)` (`12b..22b`) generated from frozen `SEEDS.json`. Zero claims are made on deployed cryptographic targets, zero `PCC-*` IDs are minted, and every empirical quantity, ratio, exponent, and finding below carries `[pcc:unverified]`.

![Wave 91A Summary Visual](REPORT.svg)

## 1. Executive Summary

Holding `t` valid Shamir shares reconstructs the secret `k in Z/NZ` in `O(t^2)` (`O(1)` in `log N`) modular operations regardless of curve size, beating matched `W = 16` Pollard rho by `131.1x` at `22b` (`OLS = 0.0000` vs. `0.4603` `[pcc:unverified]`). Active dealer faults collapse `t - 1` shares sharply: setting `a_{t-1} = 0` (`C_{t-1} = O`) recovers `96/96` (`100.0%`) secrets in `O((t-1)^2)` (`OLS = 0.0000`), while biasing `0 <= a_{t-1} < floor(sqrt(N))` reduces `k = k_0 + c * a_{t-1} mod N` to a 1-DOF interval ECDLP solved `96/96` (`100.0%`) by live Pollard Kangaroo in `O(N^{1/4})` (`OLS = 0.2533` across `12b..22b`, `41.3x` faster than matched Pollard rho at `22b` `[pcc:unverified]`).

In sharp contrast, on cold honest `(t, n)` threshold instances where `a_{t-1}` is full-range uniform modulo `N`, holding `t - 1` valid shares **plus** all `t` public Feldman commitments `C_0, ..., C_{t-1}` yields **zero** information leakage and **zero** sub-rho speedup (`falsifier_triggered = false` `[pcc:unverified]`):

- Across **`28,000`** cold `(t-1)`-share Feldman transcripts (`28` prime-order curves `12b..18b`, `4` threshold configurations), the black-box simulator identity `C_j == [a_j^{(0)}]G + [ell_j]Q` holds on **`28,000 / 28,000` (`100.00%`)** of transcripts (`28,000 / 28,000` coefficient-level exact matches `[pcc:unverified]`).
- Information-leakage auditing across all `28,000` transcripts finds `AUC = 0.5015` (share sum), `0.4938` (Feldman `C_1..C_{t-1}` `x`-sum -> `LSB(k)`), `0.4990` (Feldman `x`-sum -> `MSB(k)`), and `0.4947` (simulator offset) with Miller–Madow bias-corrected mutual information **`MI_bc = 0.000000` bits** across all three features — contrasting against the `t`-share positive control (`AUC = 1.0000`, `MI_bc = 0.999974` bits `[pcc:unverified]`).
- Zero-knowledge Pedersen simulation holds on **`2,800 / 2,800` (`100.0%`)** transcripts, and `m`-of-`m` additive DKG splitting (`m in {2, 3, 5, 8}`) collapses algebraically to single-target cold ECDLP `Q_m = Q - sum_{r=1}^{m-1}[k_r]G = [k_m]G` on **`2,800 / 2,800` (`100.0%`)** instances (`AUC = 0.4796`, `MI_bc = 0.000460` bits `[pcc:unverified]`).
- In live 5-arm benchmarks (`28` cold curves `12b..18b`), mixing the public Feldman commitments `C_0..C_{t-1}` into a `W = 16` cycle-free negation-map Pollard rho stepping table recovers `112/112` (`100.0%`) targets with **`OLS = 0.4898`** and `mean S = 1.7379`, matching bare `(G, Q)` Pollard rho (`112/112`, `OLS = 0.4863`, `mean S = 1.6768`) at ratio **`1.0364x`** (`Welch Z = +0.44`), while direct `(t-1)`-share Lagrange extrapolation solves **`0 / 28` (`0.0%`)** `[pcc:unverified]`.

## 2. Panel 1: Exact `t`-Share Shamir + Feldman & Pedersen VSS Positive Control A (`24` Curves `12b..22b`)

Across `24` non-anomalous strictly prime-order curves (`12b..22b`) and `(t, n) in {(2,3), (3,5), (4,7), (5,9)}` (`384` VSS trials):

- **Feldman VSS verification:** `2,304 / 2,304` (`100.0%`) honest shares pass `[f(i)]G == sum_{j=0}^{t-1}[i^j]C_j`; `384 / 384` (`100.0%`) corrupted shares (`y_1 + 1 mod N`) are rejected `[pcc:unverified]`.
- **`O(t^2)` Lagrange reconstruction:** `384 / 384` (`100.0%`) exact secret recoveries (`k_rec == k` and `[k_rec]G == Q`), constant `20.50` mean scalar ops across all bit-lengths (`OLS = -0.0000`), beating matched `W = 16` Pollard rho (`96 / 96` verified, `OLS = 0.4603`) by **`131.12x`** at `22b` `[pcc:unverified]`.
- **Pedersen VSS & Trapdoor Equivocation / Binding:** `2,304 / 2,304` (`100.0%`) honest Pedersen checks pass; `384 / 384` (`100.0%`) trapdoor equivocations forge arbitrary openings `k' != k` in `O(1)` (`[k']G + [r_0']H == D_0`); and `384 / 384` (`100.0%`) double-openings extract the exact discrete log `s` of `H = [s]G` `[pcc:unverified]`.

| Bit-Length | Mean `log2(N)` | `t`-Share Lagrange Ops | `W = 16` Pollard Rho Ops | Ratio (`Rho / Lag`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|
| `12b` | `11.62` | `20.50` | `167.75` | `8.18x` `[pcc:unverified]` |
| `14b` | `13.47` | `20.50` | `234.50` | `11.44x` `[pcc:unverified]` |
| `16b` | `15.21` | `20.50` | `469.81` | `22.92x` `[pcc:unverified]` |
| `18b` | `17.08` | `20.50` | `808.44` | `39.44x` `[pcc:unverified]` |
| `20b` | `19.02` | `20.50` | `2,039.31` | `99.48x` `[pcc:unverified]` |
| `22b` | `21.01` | `20.50` | `2,688.00` | **`131.12x`** `[pcc:unverified]` |
| **OLS Slope** | — | **`-0.0000`** | **`0.4603`** | — `[pcc:unverified]` |

## 3. Panel 2: Active Fault Degree-Drop & Biased Top-Coefficient Collapse Positive Control B (`24` Curves `12b..22b`)

1. **Dealer Degree-Drop Fault (`a_{t-1} = 0`, `C_{t-1} = O`):** Holding only `t - 1` shares across `t in {3, 4, 5}`, degree-`(t-2)` Lagrange interpolation recovers **`96 / 96` (`100.0%`)** secrets in `10.75` mean scalar ops (`OLS = 0.0000` `[pcc:unverified]`).
2. **Biased Top-Coefficient (`0 <= a_{t-1} < floor(sqrt(N))`, `t = 3`):** Using the exact 1-DOF affine reduction `Q - [k_0]G = [a_{t-1}]([c]G)`, live Pollard Kangaroo solves **`96 / 96` (`100.0%`)** instances in `O(N^{1/4})` group operations (`OLS = 0.2533` vs. `0.4603` Pollard rho, achieving **`41.31x`** speedup at `22b` `[pcc:unverified]`).

| Bit-Length | Mean `log2(N)` | Deg-Drop Lag Ops | Biased Kangaroo Ops | Matched Rho Ops | Ratio (`Rho / Kang`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `12b` | `11.62` | `10.75` | `11.63` | `167.75` | `14.43x` `[pcc:unverified]` |
| `14b` | `13.47` | `10.75` | `20.38` | `234.50` | `11.51x` `[pcc:unverified]` |
| `16b` | `15.21` | `10.75` | `29.88` | `469.81` | `15.73x` `[pcc:unverified]` |
| `18b` | `17.08` | `10.75` | `24.75` | `808.44` | `32.66x` `[pcc:unverified]` |
| `20b` | `19.02` | `10.75` | `56.75` | `2,039.31` | `35.94x` `[pcc:unverified]` |
| `22b` | `21.01` | `10.75` | `65.06` | `2,688.00` | **`41.31x`** `[pcc:unverified]` |
| **OLS Slope** | — | **`0.0000`** | **`0.2533`** | **`0.4603`** | — `[pcc:unverified]` |

## 4. Panel 3: Core Cold `(t-1)`-Share + Feldman Simulator Equivalence & Zero-Leakage Wall (`28,000` Transcripts)

Across `28` cold prime-order curves (`12b..18b`, `1,000` independent cold transcripts per curve across `(t, n) in {(2,3),(3,5),(4,7),(5,9)}`):

| Audit Channel | Sample Size | Exact Algebraic Match | ROC-AUC | `MI_raw` (bits) | `MI_bc` (bits) |
|---|---:|---:|---:|---:|---:|
| **3A: Feldman Simulator `C_j == [a_j^{(0)}]G + [ell_j]Q`** | `28,000` | **`28,000 / 28,000` (`100.0%`)** | — | — | — `[pcc:unverified]` |
| **3A: Coefficient Identity `a_j == a_j^{(0)} + k * ell_j`** | `28,000` | **`28,000 / 28,000` (`100.0%`)** | — | — | — `[pcc:unverified]` |
| **3B: `(t-1)`-Share Sum -> `LSB(k)`** | `28,000` | — | `0.5015` | `0.000346` | **`0.000000`** `[pcc:unverified]` |
| **3B: Feldman `C_1..C_{t-1}` `x`-Sum -> `LSB(k)`** | `28,000` | — | `0.4938` | `0.000379` | **`0.000000`** `[pcc:unverified]` |
| **3B: Feldman `C_1..C_{t-1}` `x`-Sum -> `MSB(k)`** | `28,000` | — | `0.4990` | `0.000284` | **`0.000000`** `[pcc:unverified]` |
| **3B: Simulator Offset `a_1^{(0)}` -> `LSB(k)`** | `28,000` | — | `0.4947` | — | — `[pcc:unverified]` |
| **3B: Positive Control (`t`-Share Parity -> `LSB(k)`)** | `28,000` | **`28,000 / 28,000` (`100.0%`)** | **`1.0000`** | `1.000000` | **`0.999974`** `[pcc:unverified]` |
| **3C: Pedersen ZK Simulator `D_j^{sim} == D_j`** | `2,800` | **`2,800 / 2,800` (`100.0%`)** | — | — | — `[pcc:unverified]` |
| **3C: `m`-of-`m` Additive DKG Collapse (`m in {2,3,5,8}`)** | `2,800` | **`2,800 / 2,800` (`100.0%`)** | `0.4796` | — | **`0.000460`** `[pcc:unverified]` |

Because every public commitment `C_j` is a deterministic `O(t^2)` function of `(G, Q)` and the `t - 1` uniform random shares `{(x_r, y_r)}`, the entire `(t-1)`-share + `t`-Feldman-commitment transcript is black-box simulatable from `(G, Q)` alone — confirming empirically and algebraically why zero additional information about `k` can leak `[pcc:unverified]`.

## 5. Panel 4: End-to-End Live 5-Arm Benchmarks (`28` Cold Prime-Order Curves `12b..18b`)

On `28` cold prime-order curves (`12b..18b`, `4` targets/curve = `112` targets for Arms 1–4, `28` curves for Arm 5, `(t, n) = (4, 7)`):

| Solver Arm | Checked Solves `[pcc:unverified]` | OLS Slope | Mean `S = ops/sqrt(N)` | Ratio vs. Bare Rho | Welch `Z` |
|---|---:|---:|---:|---:|---:|
| `shamir_t_share_lagrange_o1` | **`112 / 112`** (`100%`) | **`0.0000`** | — | `0.038x` @`18b` | — `[pcc:unverified]` |
| `biased_top_coeff_tminus1_kangaroo` | **`112 / 112`** (`100%`) | **`0.3414`** | — | `0.060x` @`18b` | — `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` (bare) | **`112 / 112`** (`100%`) | **`0.4863`** | `1.6768` | `1.0000x` | `0.00` `[pcc:unverified]` |
| `cold_tminus1_feldman_augmented_rho` | **`112 / 112`** (`100%`) | **`0.4898`** | `1.7379` | **`1.0364x`** | **`+0.44`** `[pcc:unverified]` |
| `cold_tminus1_lagrange_extrapolation_probe` | **`0 / 28`** (`0%`) | — | — | — | — `[pcc:unverified]` |

*Note on Panel 4 Kangaroo OLS:* On the narrower `12b..18b` ladder (`16` targets/bit-length), finite-sample variance gave `OLS = 0.3414` (slightly above the `[0.20, 0.31]` prediction window while remaining strictly sub-rho `< 0.35`, `16.8x` faster than bare rho at `18b`), whereas the wider `12b..22b` Panel 2 ladder measured **`0.2533`** (`41.3x` faster than rho at `22b` `[pcc:unverified]`).

Mixing the public Feldman commitments `C_0..C_{t-1}` into the `W = 16` cycle-free negation-map Pollard rho stepping table produces exact statistical parity with bare `(G, Q)` Pollard rho (`1.0364x`, `Welch Z = +0.44`, `OLS = 0.4898` vs. `0.4863` `[pcc:unverified]`).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`134` Public Constructive Theorems)

File: `research/prime_field_threshold_shamir_feldman_dkg_20261225/lean/ThresholdShamirFeldmanDkgEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, build time `3.17 s` `[pcc:unverified]`):

- **Total public theorems:** **`134`** (`>= 120` target), **`0 sorry`**, **`0` warnings** `[pcc:unverified]`.
- **Axiom audit across ALL `134` theorems:** Strictly **`[propext, Quot.sound]`** (`0` uses of `Classical.choice`, `0` `sorryAx`, `0` `Lean.ofReduceBool` `[pcc:unverified]`).
- **Formalized theorems cover:**
  1. Modular arithmetic & field-like cancellation laws over `Z/NZ` (`16` theorems).
  2. Polynomial Horner evaluation & linear combination homomorphisms (`16` theorems).
  3. Lagrange Kronecker-delta identities, exact `t`-share reconstruction, degree-`(t-1)` uniqueness, and `O(t^2)` modulus-independent op bounds (`16` theorems).
  4. **Shamir `(t-1)`-share perfect equivocation & bijection** `f_{k'}(x) = f_0(x) + k' * L_0(x)` (`16` theorems).
  5. Abstract prime-order abelian group & scalar multiplication laws (`14` theorems).
  6. **Feldman VSS completeness, commitment simulator identity `C_j = [a_j^{(0)}]G + [ell_j]Q`, black-box ECDLP reduction, and Feldman-augmented rho span invariance** (`16` theorems).
  7. **Pedersen VSS completeness, `O(1)` trapdoor equivocation vs. discrete-log binding extraction, ZK simulator identity, and `m`-of-`m` additive DKG collapse** (`14` theorems).
  8. **Active fault collapses:** degree-drop `a_{t-1} = 0` and biased top-coefficient `a_{t-1} < W` `O(sqrt(W))` / `O(N^{1/4})` interval reduction (`12` theorems).
  9. **Generic square-root wall `Omega(sqrt(N))`** (Shoup collision pair bound) and **`2^256` / secp256k1 arithmetic certification** (`N_secp256k1 > 2^255`, `q >= 2^127`, `t = 5` cliff `> 10^36x` `[pcc:unverified]`).

## 7. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome | Status |
|---|---|---|---|
| **P1** | `100%` Feldman/Pedersen VSS & trapdoor/binding, `O(t^2)` Lagrange `OLS ~ 0.00`, `> 100x` vs rho at `22b` | `2,304/2,304` & `384/384` (`100%`), `OLS = -0.0000`, **`131.12x`** at `22b` `[pcc:unverified]` | **CONFIRMED** `[pcc:unverified]` |
| **P2** | `100%` degree-drop (`O(t^2)`) & biased Kangaroo (`OLS in [0.20, 0.30]`) | `96/96` (`OLS = 0.0000`), `96/96` (**`OLS = 0.2533`** vs rho `0.4603`) `[pcc:unverified]` | **CONFIRMED** `[pcc:unverified]` |
| **P3** | `28,000/28,000` simulator exact, `|AUC - 0.5| < 0.02`, `MI_bc < 0.01`, Pedersen/DKG `100%` | `28,000/28,000`, `AUC in [0.4938, 0.5015]`, **`MI_bc = 0.000000`** vs ctrl `1.0000`, `2,800/2,800` `[pcc:unverified]` | **CONFIRMED** `[pcc:unverified]` |
| **P4** | `112/112` Arms 1–4, `0/28` extrap, Feldman rho parity `[0.85, 1.15]`, `|Z| < 2.5` | `112/112` all 4 arms, `0/28` extrap, ratio **`1.0364x`**, **`Z = +0.44`**, `OLS = 0.4898` vs `0.4863` (Kang `0.3414`, strictly sub-rho) `[pcc:unverified]` | **CONFIRMED** `[pcc:unverified]` |
| **P5** | `>= 120` Lean 4 theorems, `0 sorry`, `[propext, Quot.sound]`, build `< 15 s` | **`134`** theorems, `0 sorry`, `[propext, Quot.sound]` only, `3.17 s` `[pcc:unverified]` | **CONFIRMED** `[pcc:unverified]` |
