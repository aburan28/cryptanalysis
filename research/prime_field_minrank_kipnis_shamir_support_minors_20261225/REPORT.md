# Wave 92C Report: Prime-Field `E(F_p)` Multivariate MinRank, Kipnis–Shamir Kernel Linearization & Support-Minors Obstruction (`PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225`)

- **Study ID:** `PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225` (`EXP-PMQR-001`)
- **Branch:** `research/prime-minrank-kipnis-shamir-support-minors-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1224Z-prime-minrank-kipnis-shamir-support-minors.json` (`commit_dirty: false`, `wall_s: 0.107 s`, raw `benchmarks/20261225-prime-minrank-kipnis-shamir-support-minors/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/MinRankKipnisShamirSupportMinorsEcWall.lean`, `leanprover/lean4:v4.34.1`, `175` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build` in `3.64 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 92C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed full-rank MinRank obstruction on cold prime-order `E(F_p)` ECDLP alongside `96/96` (`100.0%`) live `O(1)` Support-Minors and Kipnis–Shamir positive controls `[pcc:unverified]`.**

1. **Positive Control A — Live Support-Minors `r = 1, 2` & Kipnis–Shamir (`24` Primes `12b..20b`):** Our zero-dependency exact Support-Minors (`SM`) engine recovers **`24/24`** (`100.0%`) planted rank-`1` secrets (`n = 5, K = 4`, `50 x 25` SM system -> unique `1D` kernel) with OLS `ops30` slope **`0.000246 [0.000045, 0.000448]`** (`mean 11,230.38 ops30`, `0.0262 ms`) and **`24/24`** (`100.0%`) planted rank-`2` secrets (`n = 6, K = 4`, `120 x 75` SM system -> unique `1D` kernel) with OLS `ops30` slope **`0.000121 [0.000055, 0.000188]`** (`mean 235,906.42 ops30`, `0.4640 ms`), with **`48/48`** (`100.0%`) exact Kipnis–Shamir kernel verification ($M(x^*) v = 0, v \ne 0$) `[pcc:unverified]`.
2. **Positive Control B — $\mathbb{F}_p^+$ Additive-DLP Rank-`1` & HFE Symmetric Rank-`2` (`24` Primes `12b..20b`):** The $\mathbb{F}_p^+$ additive-DLP pencil satisfies `det [[G, Q], [1, k]] = 0` on **`24/24`** primes and recovers `k` via public-only `3 x 3` Support-Minors (`9 x 6`) on **`24/24`** (`100.0%`) primes in exact $O(1)$ (`289.00 ops30`, OLS slope **`0.000000`**, `0.0018 ms`). HFE-style symmetric rank-`2` quadratic-form pencils (`n = 6, K = 4`, `24/24` verified symmetric) recover exact $x^*$ on **`24/24`** (`100.0%`) primes with **`24/24`** KS kernel verification and OLS `ops30` slope **`0.000215 [0.000084, 0.000347]`** (`232,980.75 ops30`, `0.4616 ms`) `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` Full-Rank Wall (`28` Curves `12b..18b`):**
   - **Semaev `S_3` Symmetric `4 x 4` Pencil (`28,000` Cold Targets):** **`28,000/28,000`** (`100.0%`) verify exact quadratic-form parity $v^T M_{S_3}(x_Q) v = S_3(x_1, x_2, x_Q)$ and **`28,000/28,000`** (`100.0%`) satisfy exact $k \mapsto N - k$ negation invariance. All **`28,000/28,000`** targets attain full rank `4` (`0` secret-$k$-specific rank drops, `0` zero determinants), with null discrimination **`AUC(lsb) = 0.501074`**, **`AUC(half) = 0.502057`**, and Miller–Madow bias-corrected mutual information **`MI_bc = 0.000000` bits** (`MI_raw = 0.005529` bits) `[pcc:unverified]`.
   - **Coordinate Hankel & Target-Coupled Pencils:** **`84/84`** (`100.0%`) coordinate Hankel pencils $H_m(k)$ ($m \in \{6, 8, 12\}$ across `28` cold curves) preserve exact full rank `rank == m` (**`0`** MinRank defects, **`0`** non-trivial Kipnis–Shamir kernels). On target-coupled `6 x 6` shifted EC pencils (`K = 4`), **`0/28`** curves admit any non-trivial Support-Minors kernel at `r = 1` (`90 x 30`, rank `30/30`) or `r = 2` (`120 x 75`, rank `75/75`) `[pcc:unverified]`.
   - **Support-Minors Combinatorial Blowup:** Across $n \in \{6, 8, 10, 12, 16, 20\}$ ($K = n$), $\text{cols}(n, n/2, n) = (n+1)\binom{n}{n/2}$ explodes from `140` ($n=6$) to **`3,879,876`** ($n=20$) with OLS slope **`1.053025 [1.041613, 1.064437]`** bits per dimension ($R^2 = 0.999939$, $> 2^n$), while near-full-rank `r = n - 2` is strictly underdetermined (`rows < cols`) on **`6/6`** dimensions `[pcc:unverified]`.
4. **End-to-End Live Benchmarks & Machine-Checked Lean 4 Wall:** Matched $W = 16$ negated Pollard $\rho$ verifies **`112/112`** (`100.0%`) cold solves (`28` curves $\times$ `4` targets) with OLS `ops30` slope **`0.550417 [0.459386, 0.641448]`** (`0.50` inside 95% CI) and constant **`608 B`** (`O(1)`) RAM, whereas both cold EC MinRank probes solve **`0/28`**. `lean/MinRankKipnisShamirSupportMinorsEcWall.lean` proves **`175`** constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) certifying `2x2`/`3x3` multilinear determinants, rank-`1` vanishing, `3x3` Laplace/Support-Minors syzygy, Kipnis–Shamir singularity vs full-rank non-singularity wall, $\mathbb{F}_p^+$ collapse, constructive $4^m \le (2m+1)\binom{2m}{m}$, $\Omega(\sqrt{N})$ wall, and `secp256k1` $\binom{256}{128} > 2^{128} \cdot 2^{119}$ `[pcc:unverified]`.

---

## 2. Panels 1 & 2 — Live Support-Minors, Kipnis–Shamir, $\mathbb{F}_p^+$ Additive-DLP & HFE Controls (`24` Primes `12b..20b`)

Across all `24` distinct primes spanning `12b..20b`, every genuine low-rank matrix pencil collapses cleanly under exact degree-1 Support-Minors linearization with constant $O(1)$ field-op cost independent of $\log_2(p)$ `[pcc:unverified]`.

| Control Family | Pencil Dims | SM Matrix | Exact Recovery | KS Kernel Verified | Mean `ops30` | Mean Wall (`ms`) | `ops30` OLS Slope `[95% CI]` `[pcc:unverified]` |
|---|---|---|---:|---:|---:|---:|---:|
| **Panel 1: SM `r = 1`** | `5 x 5`, `K = 4` | `50 x 25` | **`24/24`** (`100%`) | **`24/24`** | `11,230.38` | `0.0262` | **`+0.000246`** `[+0.000045, +0.000448]` |
| **Panel 1: SM `r = 2`** | `6 x 6`, `K = 4` | `120 x 75` | **`24/24`** (`100%`) | **`24/24`** | `235,906.42` | `0.4640` | **`+0.000121`** `[+0.000055, +0.000188]` |
| **Panel 2: $\mathbb{F}_p^+$ Add-DLP** | `3 x 3`, `K = 1` (`r=1`) | `9 x 6` | **`24/24`** (`100%`) | **`24/24`** | `289.00` | `0.0018` | **`0.000000`** `[0.000000, 0.000000]` |
| **Panel 2: HFE Sym `r = 2`** | `Sym_6`, `K = 4` | `120 x 75` | **`24/24`** (`100%`) | **`24/24`** | `232,980.75` | `0.4616` | **`+0.000215`** `[+0.000084, +0.000347]` |

- **Why $\mathbb{F}_p^+$ collapses while `E(F_p)` resists:** Because $(\mathbb{F}_p, +)$ embeds inside the ring $(\mathbb{F}_p, +, \cdot)$, public $(G, Q = k G)$ linearly constructs $M(x) = (G \cdot u v^T - Q \cdot M_1) + x (G \cdot M_1)$, which collapses to rank `1` at $x = k$ (and $\det \begin{pmatrix} G & Q \\ 1 & k \end{pmatrix} = 0$ on `24/24` primes). On prime-order $E(\mathbb{F}_p)$, scalar multiplication $k \mapsto x([k]G)$ is nonlinear of degree $\Theta(k^2)$ with no ambient ring bilinear pairing onto $k$ `[pcc:unverified]`.

---

## 3. Panel 3 — Cold Prime-Order `E(F_p)` Full-Rank Wall (`28` Curves `12b..18b`)

### 3.1 Sub-Panel 3A: Semaev `S_3` Symmetric `4 x 4` Quadratic-Form Audit (`28,000` Targets)
- **Exact Algebraic Parity:** `28,000/28,000` (`100.0%`) targets verify $v^T M_{S_3}(x_Q) v \equiv S_3(x_1, x_2, x_Q)$ in basis $[1, x_1, x_2, x_1 x_2]$, and `28,000/28,000` (`100.0%`) verify identical $M_{S_3}$ under $k \mapsto N - k$ `[pcc:unverified]`.
- **Zero MinRank Defects & Null Mutual Information:** `28,000/28,000` (`100.0%`) matrices have full rank `4` (`0` secret-$k$-specific rank drops), global `AUC(det -> lsb(k)) = 0.501074`, global `AUC(det -> k < N/2) = 0.502057`, and Miller–Madow bias-corrected `MI_bc = 0.000000` bits (`MI_raw = 0.005529` bits over `24 x 16` bins) `[pcc:unverified]`.

### 3.2 Sub-Panel 3B: Coordinate Hankel `H_m(k)` & Target-Coupled EC Pencils
- **Additive vs Cold EC Hankel Contrast:** Unit tests confirm that additive progressions $H_m(k)_{i,j} = (k + i + j)G$ collapse to exact **rank `2`** for all $m \in \{6, 8, 12\}$ (and Lean 4 proves explicit Kipnis–Shamir kernel $(1, -2, 1)$). On cold prime-order $E(\mathbb{F}_p)$, **`84/84`** (`100.0%`) Hankel pencils $H_m(k)_{i,j} = x([k + i + j]G)$ ($m \in \{6, 8, 12\}$ across `28` cold curves) attain **exact full rank `rank == m`** (`0` MinRank defects, `0` non-trivial Kipnis–Shamir kernels) `[pcc:unverified]`.
- **Target-Coupled `6 x 6` EC Pencils (`K = 4`):** Across all `28` cold curves, degree-1 Support-Minors finds **`0/28`** non-trivial kernels at `r = 1` (`sm_rank = 30/30` on all `28` curves) and **`0/28`** non-trivial kernels at `r = 2` (`sm_rank = 75/75` on all `28` curves) `[pcc:unverified]`.

### 3.3 Sub-Panel 3C: Exact Support-Minors Combinatorial Blowup (`K = n`)

| Dim `n` | `r = n/2` | `cols = (n+1)C(n, n/2)` | `rows = n C(n, n/2+1)` | `log2(cols)` | `r = n - 2` | `cols(n, n-2)` | `rows(n, n-2)` | Degree-1 Underdetermined? `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `6` | `3` | `140` | `90` | `7.129` | `4` | `105` | `36` | **Yes (`36 < 105`)** |
| `8` | `4` | `630` | `448` | `9.299` | `6` | `252` | `64` | **Yes (`64 < 252`)** |
| `10` | `5` | `2,772` | `2,100` | `11.437` | `8` | `495` | `100` | **Yes (`100 < 495`)** |
| `12` | `6` | `12,012` | `9,504` | `13.552` | `10` | `858` | `144` | **Yes (`144 < 858`)** |
| `16` | `8` | `218,790` | `183,040` | `17.739` | `14` | `2,040` | `256` | **Yes (`256 < 2,040`)** |
| `20` | `10` | `3,879,876` | `3,359,200` | `21.888` | `18` | `3,990` | `400` | **Yes (`400 < 3,990`)** |

OLS fit of $\log_2(\text{cols}(n, n/2, n))$ against $n$ yields slope **`1.053025 [1.041613, 1.064437]`** ($R^2 = 0.999939$), confirming strict $> 2^n$ exponential blowup when rank fails to collapse, while near-full-rank `r = n - 2` fails degree-1 overdetermination on **`6/6`** dimensions `[pcc:unverified]`.

---

## 4. Panel 4 — End-to-End Live Benchmarks

| Method / Probe | Target Domain | Verified Solves | Mean `ops30` (or `18b` Mean) | OLS `ops30` Slope `[95% CI]` | Peak RAM / Verdict `[pcc:unverified]` |
|---|---|---:|---:|---:|---|
| **`minrank_sm_r1_control`** | `24` primes `12..20b` | **`24/24`** (`100%`) | `11,230.38` | **`0.000246`** `[0.0000, 0.0004]` | `O(1)` recovery (unique `1D` SM kernel) `[pcc:unverified]` |
| **`minrank_sm_r2_hfe_control`** | `24` primes `12..20b` | **`24/24`** (`100%`) | `232,980.75` | **`0.000215`** `[0.0001, 0.0003]` | `O(1)` recovery (symmetric HFE rank-2) `[pcc:unverified]` |
| **`cold_ec_pollard_rho_w16_neg`** | `28` cold curves `12..18b` | **`112/112`** (`100%`) | `48,309.69` (`18b`, `1,387.7` steps) | **`0.550417`** `[0.4594, 0.6414]` | **`608 B`** (`O(1)` RAM, `0.1312 ms` at `18b`) `[pcc:unverified]` |
| **`cold_ec_support_minors_pencil_probe`** | `28` cold curves `12..18b` | **`0/28`** (`0%`) | `255,945.07` | `0.000089` (fixed probe) | Full column rank (`0` SM kernels) `[pcc:unverified]` |
| **`cold_ec_hankel_minrank_probe`** | `28` cold curves `12..18b` | **`0/28`** (`0%`) | `5,332.89` | `0.036419` (fixed probe) | **`84/84`** full rank (`0` KS kernels) `[pcc:unverified]` |

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`175` Public Theorems, `0 sorry`)

File: `lean/MinRankKipnisShamirSupportMinorsEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `3.64 s`, `0 sorry`, **all `175/175` public theorems audited strictly within `[propext, Quot.sound]` only**, zero `Classical.choice`) `[pcc:unverified]`:

- **Determinant Multilinearity & Rank-`1`/`2` Vanishing:** `det2_transpose`, `det2_swap_rows`, `det2_smul`, `det2_add_row0`, `det2_outer2_eq_zero`, `sm_r1_2x2_syzygy_row0`, `det3_transpose`, `det3_swap_r01`, `det3_swap_r12`, `det3_swap_r02`, `det3_outer3_eq_zero`, `det3_rank2Sum3_eq_zero`, `hfe_sym_rank2_det3_zero` `[pcc:unverified]`.
- **Exact `3x3` Laplace Cofactor / Support-Minors Syzygy & Kipnis–Shamir Wall:** `laplace3_row1_eq_det3`, `laplace3_row2_eq_det3`, `support_minors_3x3_syzygy_of_row_span`, `adj3_mulVec_v0/v1/v2`, `ks_kernel2_forces_det2_zero`, `ks_kernel3_forces_det3_zero`, `full_rank2_trivial_kernel`, **`full_rank3_trivial_kernel`** ($\det_3(M) \ne 0 \land M v = 0 \implies v = 0$), `det3_ne_zero_no_nonzero_ks_kernel` `[pcc:unverified]`.
- **$\mathbb{F}_p^+$ Additive Collapse vs Cold EC Invariance:** `additive_dlp_pencil2_det_zero`, `additive_dlp_pencil2_unique_root`, `additive_dlp_pencil2_ks_kernel`, `additive_dlp_ring_lift_det3_zero`, `hankel3_arith_ks_kernel`, `hankel3_arith_det3_zero`, `sm_ratio_recovers_secret`, `sm_ratio_scale_invariant`, `semaev_s3_symmetric_x1_x2`, `semaev_s3_negation_invariant` `[pcc:unverified]`.
- **Constructive Support-Minors Exponential Blowup & `secp256k1` Wall:** `sum_choose_eq_pow_two`, `choose_le_central`, **`four_pow_le_central_choose`** ($4^m \le (2m+1)\binom{2m}{m}$), `smCols_central_exp_lb`, **`sm_high_rank_underdetermined`** ($\forall n \ge 4,\, \text{smRows}(n, n-2) < \text{smCols}(n, n-2, n)$), `ecdlp_generic_sqrt_wall`, `secp256k1_generic_work_lb`, **`secp256k1_sm_blowup_over_rho`** ($2^{128} \cdot 2^{119} < \binom{256}{128}$), `secp256k1_smCols_exceeds_two_pow_255`, and `wave92c_minrank_ec_wall_master` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` SM `r=1`, `24/24` SM `r=2`, `48/48` KS checks, `|slope| <= 0.05` | `24/24`, `24/24`, `48/48` KS; slopes `0.000246` and `0.000121` | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` $\mathbb{F}_p^+$ add-DLP & `24/24` HFE sym `r=2`, `|slope| <= 0.05` | `24/24` (`0.000000`) and `24/24` (`0.000215`), `100%` sym & KS | **Confirmed** `[pcc:unverified]` |
| **P3** | `28,000/28,000` `S_3` parity, `0` $k$-drops, `|AUC-0.50|<0.015`, `MI_bc<0.005` | `28,000/28,000` parity & full rank, `AUC = 0.5011 / 0.5021`, `MI_bc = 0.0000` | **Confirmed** `[pcc:unverified]` |
| **P4** | `84/84` Hankel full rank, `0/28` SM `r<=2` kernels, blowup slope `[0.95, 1.15]` | `84/84` full rank, `0/28` SM kernels, blowup `1.0530 [1.042, 1.064]`, `6/6` underdet | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` `W=16` rho (`[0.42, 0.58]`, `< 2 KiB`), `0/28` cold EC probes | `112/112` rho (`0.5504 [0.459, 0.641]`, `608 B`), `0/28` SM & Hankel probes | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `>= 120` theorems, `0 sorry`, `[propext, Quot.sound]` only, `< 15 s` | `175` theorems, `0 sorry`, `[propext, Quot.sound]` only (`0` Classical.choice), `3.64 s` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PMQR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/MinRankKipnisShamirSupportMinorsEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1224Z-prime-minrank-kipnis-shamir-support-minors.json`, `benchmarks/20261225-prime-minrank-kipnis-shamir-support-minors/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave92c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
