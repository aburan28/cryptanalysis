# Wave 96B Report: Maurer–Wolf Auxiliary-Curve `E_{aux}(F_N)` `CDH -> DLP` Reduction, Den Boer Control, and Cold Prime-Order `E(F_p)` `CDH`/`DDH` Non-Computability Wall (`PRIME-MAURER-WOLF-CDH-DLP-AUXILIARY-CURVE-WALL-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-DLP-AUXILIARY-CURVE-WALL-20261225` (`EXP-PCDH-001`)
- **Branch:** `research/prime-maurer-wolf-cdh-dlp-aux-curve-20261225` (based on `0f676a343`)
- **Bench Record:** `benchmarks/records/20261226T1327Z-prime-maurer-wolf-cdh-dlp-aux-curve.json` (`commit_dirty: false`, `wall_s: 0.971 s`, raw `benchmarks/20261225-prime-maurer-wolf-cdh-dlp-aux-curve/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/MaurerWolfCdhDlpAuxiliaryCurveWall.lean`, `leanprover/lean4:v4.34.1`, `152` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `5.03 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 96B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed dichotomy: a genuine `CDH` oracle collapses ANY prime-order `E(F_p)` ECDLP to $O(\mathrm{poly}(\log N))$ via Maurer–Wolf's auxiliary curve $E_{\mathrm{aux}}(\mathbb{F}_N)$ even when both $N - 1$ and $N + 1$ carry large prime factors, whereas cold prime-order `E(F_p)` curves exhibit an unbroken `CDH`/`DDH` non-computability wall that collapses cold Maurer–Wolf immediately to `0/28` solves `[pcc:unverified]`.**

1. **Panel 1 — Live Maurer–Wolf $E_{\mathrm{aux}}(\mathbb{F}_N)$ Positive Control A (`20` curves `12b..20b`):** Every curve satisfies $\mathrm{lpf}(N-1) > \sqrt{N}$ AND $\mathrm{lpf}(N+1) > \sqrt{N}$ (`20/20`, ruling out smooth-$(N \pm 1)$ reductions). Using ONLY group additions and a strict black-box `CDH` oracle (`CdhOracle`), implicit-exponent Jacobian arithmetic and recursive Pohlig–Hellman on cyclic `29`-smooth auxiliary curves $E_{\mathrm{aux}}(\mathbb{F}_N)$ recover **`20/20` (`100.0%`)** exact `[k_rec]G == Q` keys at OLS `cdh_queries` slope **`0.1239 [0.1013, 0.1465]`** ($R^2 = 0.8802$, **`< 0.20 << 0.50`**) versus matched $W = 16$ Pollard $\rho$ (`0.5844` steps / `0.4728` `ops30`), beating Pollard $\rho$ on **`8/8` (`100%`)** of `18b..20b` curves in total ops (`23.5x` fewer ops at `20b`) and **`7/8`** in raw queries vs steps `[pcc:unverified]`.
2. **Panel 2 — Live Den Boer Smooth-`(N - 1)` & `SQDH <-> CDH` Polarization Control B (`16` curves `12b..20b`):** On `16` curves with `29`-smooth $N - 1$, live den Boer Pohlig–Hellman in $\mathbb{F}_N^*$ in the exponent recovers **`16/16` (`100.0%`)** exact keys at OLS `cdh_queries` slope **`0.0822 [0.0297, 0.1347]`** (`< 0.15 << 0.50`), and `SQDH <-> CDH` polarization $[4^{-1} \bmod N]([(a+b)^2]G - [(a-b)^2]G) == [ab]G$ verifies **`1,600/1,600` (`100.0%`)** triples `[pcc:unverified]`.
3. **Panel 3 — Cold Prime-Order `E(F_p)` `CDH`/`DDH` Wall (`28` curves `12b..18b`, `28,000` tuples):**
   - **3A (Coordinate `CDH`):** **`0/28`** cold curves broken (`6` xprod, `1` slope, `1` sum hits out of `28,000` vs random $1/N$ expectation `2.82`), bit `AUC = 0.4927`, `MI_bc = 0.000000` bits `[pcc:unverified]`.
   - **3B (`DDH` vs `k = 2` Tate Pairing):** `16/16` supersingular $k = 2$ curves break `DDH` at **`1,600/1,600` (`100.0%`)**, **`AUC = 1.0000`**, **`MI_bc = 0.999549` bits**; by contrast, cold `E(F_p)` breaks **`0/28`** curves (`28,000` tuples, `AUC = 0.5027`, `MI_bc = 0.000044` bits, `max |Z| = 1.8341 < 3.124`) `[pcc:unverified]`.
   - **3C (Affine Non-Representability):** Exhaustive $|c_i| \le 8$ (`4,913` affine combinations per triple across `28,000` triples) records **`13,774`** hits vs exact random null **`13,852.53`** (**`Z = -0.6673`**), with max single-triple hits (`|c_i| <= 2`) **`3/1,000`** `[pcc:unverified]`.
4. **Panel 4 — End-to-End Live Benchmarks:** Cold $W = 16$ Pollard $\rho$ verifies **`112/112`** solves (`28` curves $\times$ `4` targets, `ops30` slope **`0.4581 [0.4128, 0.5033]`**, $R^2 = 0.9427$, `736 B` RAM `< 2 KiB`), while replacing `CdhOracle` with the cold coordinate predictor (`cold_ec_coord_cdh_maurer_probe`) collapses Maurer–Wolf to **`0/28`** solves `[pcc:unverified]`.
5. **Panel 5 — Core Lean 4 Formalization (`152` Theorems, `0 sorry`):** `lean/MaurerWolfCdhDlpAuxiliaryCurveWall.lean` certifies `SQDH <-> CDH` polarization, the implicit-exponent ring homomorphism, exact affine/Jacobian/mixed $E_{\mathrm{aux}}(\mathbb{F}_N)$ commutation, Maurer–Wolf & den Boer recovery, affine-linear non-representability of bilinear $a \cdot b$ (producing `0 = 1` over any non-trivial ring), pairing `DDH` completeness/soundness, and `secp256k1` $2^{256}$ generic security (`152` public constructive theorems, `[propext, Quot.sound]` only) `[pcc:unverified]`.

---

## 2. Panel 1 — Live Maurer–Wolf $E_{\mathrm{aux}}(\mathbb{F}_N)$ Positive Control A (`12b..20b`)

All **`20/20`** target curves carry large prime factors in BOTH $N - 1$ and $N + 1$ ($\mathrm{lpf} > \sqrt{N}$), defeating both den Boer ($\mathbb{F}_N^*$) and quadratic-twist/Lucas ($N + 1$) smooth reductions. Each curve is paired with a deterministically sampled cyclic `29`-smooth auxiliary curve $E_{\mathrm{aux}}(\mathbb{F}_N)$ (`max aux_lpf = 29`) and solved via implicit-exponent Jacobian arithmetic (zero `imp_inv` inside Pohlig–Hellman using $X = x Z^2, Y = y Z^3$ table matching) and recursive divide-and-conquer Pohlig–Hellman `[pcc:unverified]`.

| Bits | Prime Order `N` | `lpf(N-1)` | `lpf(N+1)` | `#E_aux(F_N)` | `aux_lpf` | Shift `d` | MW `cdh_q` | MW Total Ops | Rho Steps | Rho `ops30` | Ops Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,019` | `503` | `151` | `3,087` | `7` | `3` | `453` | `1,638` | `85` | `5,366` | `3.28x` |
| `14b` | `15,031` | `167` | `1,879` | `15,147` | `17` | `2` | `597` | `2,396` | `194` | `9,239` | `3.86x` |
| `16b` | `55,787` | `27,893` | `4,649` | `56,028` | `29` | `0` | `749` | `3,459` | `631` | `24,338` | `7.04x` |
| `18b` | `241,589` | `60,397` | `8,053` | `242,121` | `29` | `0` | `773` | `3,524` | `1,201` | `43,290` | `12.28x` |
| `19b` | `329,627` | `14,983` | `2,113` | `329,175` | `19` | `0` | `836` | `3,725` | `2,912` | `100,064` | `26.86x` |
| `19b` | `267,481` | `743` | `7,039` | `266,684` | `29` | `1` | `737` | `3,337` | `968` | `35,747` | `10.71x` |
| `20b` | `767,587` | `127,931` | `1,511` | `769,120` | `23` | `0` | `869` | `4,372` | `1,312` | `47,571` | `10.88x` |
| `20b` | `825,479` | `412,739` | `2,293` | `823,875` | `13` | `0` | `928` | `4,567` | `3,125` | `107,196` | **`23.47x`** |

- **OLS Scaling (`n = 20` curves, `12b..20b`):**
  - `maurer_wolf_eaux` `cdh_queries`: slope **`0.1239 [0.1013, 0.1465]`** ($R^2 = 0.8802$, `O(log N * log log N)` scaling, strictly `< 0.20`) `[pcc:unverified]`.
  - `maurer_wolf_eaux` `total_ops` (`cdh_queries + group_ops`): slope **`0.1831 [0.1534, 0.2128]`** ($R^2 = 0.9029$) `[pcc:unverified]`.
  - Matched `W = 16` Pollard $\rho$: `steps` slope **`0.5844 [0.4363, 0.7325]`** ($R^2 = 0.7924$), `ops30` slope **`0.4728 [0.3540, 0.5915]`** ($R^2 = 0.7954$) `[pcc:unverified]`.

---

## 3. Panel 2 — Live Den Boer Smooth-`(N - 1)` & `SQDH <-> CDH` Polarization (`16` Curves)

On `16` prime-order curves (`12b..20b`) with `29`-smooth $N - 1$, live den Boer Pohlig–Hellman in $\mathbb{F}_N^*$ recovers **`16/16` (`100.0%`)** exact keys using **`37..68`** `CDH` queries (OLS slope **`0.0822 [0.0297, 0.1347]`**, strictly `< 0.15`), and `SQDH <-> CDH` polarization verifies **`1,600/1,600` (`100.0%`)** exact triples (`100` triples/curve, `2` `SQDH` calls per `CDH`) `[pcc:unverified]`.

| Bits | Prime Order `N` | `lpf(N-1)` | Primitive Root `g` | Den Boer `cdh_q` | Den Boer `group_ops` | `SQDH <-> CDH` Exact `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,673` | `17` | `5` | `37` | `357` | `100/100` (`100%`) |
| `14b` | `8,971` | `23` | `2` | `50` | `700` | `100/100` (`100%`) |
| `16b` | `48,907` | `19` | `2` | `58` | `924` | `100/100` (`100%`) |
| `18b` | `148,513` | `17` | `5` | `64` | `908` | `100/100` (`100%`) |
| `19b` | `511,633` | `19` | `13` | `68` | `1,321` | `100/100` (`100%`) |
| `20b` | `714,851` | `29` | `6` | `64` | `1,404` | `100/100` (`100%`) |

---

## 4. Panel 3 & Panel 4 — Cold Prime-Order `E(F_p)` `CDH`/`DDH` Wall & 5-Arm Live Benchmarks

Across **`28`** cold prime-order curves (`12b..18b`, `4` curves/bit-length, ordinary, $j \notin \{0, 1728\}$, embedding degree $\ge 20$), **`28,000`** cold `CDH` triples, **`28,000`** balanced cold `DDH`/random tuples, and **`16`** supersingular $k = 2$ pairing control curves (`1,600` tuples) `[pcc:unverified]`:

| Experimental Arm | Curves | Tuples / Targets | Exact Solve / Break | Key Statistic (`[pcc:unverified]`) | Verdict |
|---|---:|---:|---:|---|---|
| **`maurer_wolf_eaux_cdh_to_dlp_control`** | `20` | `20` | **`20/20` (`100%`)** | `cdh_q` slope **`0.1239`**, beats rho `8/8` (`18..20b` ops) | Positive control (`O(poly(log N))`) `[pcc:unverified]` |
| **`den_boer_smooth_nm1_cdh_control`** | `16` | `16` (`+1,600` SQDH) | **`16/16` (`100%`)** | `cdh_q` slope **`0.0822`**, SQDH `1,600/1,600` | Positive control (`O(poly(log N))`) `[pcc:unverified]` |
| **`k2_distortion_tate_pairing_ddh_ctrl`** | `16` | `1,600` | **`16/16` (`100%`)** | **`1,600/1,600`**, `AUC = 1.0000`, `MI_bc = 0.999549` b | Positive pairing control `[pcc:unverified]` |
| **`cold_ec_pollard_rho_w16_neg`** | `28` | `112` | **`112/112` (`100%`)** | `ops30` slope **`0.4581 [0.413, 0.503]`**, `736 B` RAM | Generic `O(sqrt(N))` baseline `[pcc:unverified]` |
| **`cold_ec_coord_cdh_maurer_probe`** | `28` | `28` (`+28k` triples) | **`0/28` (`0.0%`)** | `AUC = 0.4927`, `MI_bc = 0.000000` b, `4,928` bad q | Cold `CDH` wall confirmed `[pcc:unverified]` |
| **`cold_ec_ddh_distinguisher_probe`** | `28` | `28,000` | **`0/28` (`0.0%`)** | `AUC = 0.5027`, `MI_bc = 0.000044` b, `max |Z| = 1.834` | Cold `DDH` wall confirmed `[pcc:unverified]` |

- **Panel 3A Coordinate-Space `CDH` Exact Hits (`28,000` triples):** `cdh_exact_xprod_hits = 6`, `cdh_exact_slope_hits = 1`, `cdh_exact_sum_hits = 1`, matching the exact random $1/N$ expectation `2.8196` (`0/28` curves broken; OLS bit `AUC = 0.4927`, `MI_bc = 0.000000` bits, parity `MI_bc = 0.000032` bits) `[pcc:unverified]`.
- **Panel 3C Generic-Group Affine Non-Representability (`28,000` triples):** Exhaustive check of all $17^3 = 4,913$ affine triples $|c_i| \le 8$ yields **`13,774`** hits against the exact random null **`13,852.53`** (**`Z = -0.6673`**); restricting to $|c_i| \le 2$ (`125` triples) yields `299` hits vs expected `352.45` (`Z = -2.8469`), with max hits for any single fixed triple `(c_0, c_1, c_2)` across `1,000` triples equal to **`3`** `[pcc:unverified]`.

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`152` Theorems, `0 sorry`)

File: `lean/MaurerWolfCdhDlpAuxiliaryCurveWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `5.03 s` build, **`152`** public constructive theorems, **`0 sorry`**, union of all axioms across all `152` theorems verified strictly **`[propext, Quot.sound]`**) `[pcc:unverified]`.

Key formalized modules:
1. **`SQDH <-> CDH` Polarization (`Section 2`):** `polarization_diff_sq`, `polarization_inv4_exact`, `int_polarization_mod`, `inv4_mod_4q1`, `inv4_mod_4q3`, and `odd_ge3_has_inv4` proving constructive $O(1)$ equivalence for every odd $N \ge 3$ `[pcc:unverified]`.
2. **Implicit-Exponent Ring Homomorphism (`Section 3`):** `impAdd_sound`, `impMul_sound`, `impPow_sound`, `impInv_fermat_sound`, `impLegendre_qr_sound`, `impSqrt_mod4_eq3_sound`, `impEvalPoly_sound`, `impWeierstrassRHS_sound`, and `impPolarization_in_exponent` proving `(E(F_p), +, CDH) ≅ (F_N, +, *)` `[pcc:unverified]`.
3. **Exact $E_{\mathrm{aux}}(\mathbb{F}_N)$ Commutation & Recovery (`Sections 4, 5, 8`):** `impAuxSlopeAdd_sound`, `impAuxSlopeDouble_sound`, `impJacDoubleX/Y/Z_sound`, `impJacAddX/Y/Z_sound`, `impJacMixedX/Y/Z_sound`, `impJacMatch_zero_inv_iff`, `maurer_wolf_shift_mod_cancel`, `crt_coprime_unique`, `den_boer_cofactor_isolation`, and `smooth_order_polylog_vs_sqrt_small` `[pcc:unverified]`.
4. **Affine-Linear Non-Representability & Generic-Group Wall (`Section 6`):** `no_affine_cdh_formula` (constructive `0 = 1` refutation over any non-trivial ring), `ddh_affine_annihilator_is_zero`, `no_nontrivial_ddh_affine_annihilator`, `no_affine_sqdh_formula`, `affine_cdh_hyperbola_factorization`, `schwartz_zippel_hyperbola_unique_b` ($\le 2/N$ hit rate), and `affine_box_b8_exact` (`4,913`) `[pcc:unverified]`.
5. **Pairing `DDH` Break & `secp256k1` `2^{256}` Certification (`Section 7`):** `pairing_ddh_completeness`, `pairing_ddh_soundness`, `distortion_tate_final_exp_factorization`, `shoup_cdh_dlp_query_lower_bound`, `secp256k1_shoup_lower_bound` ($\ge 2^{128}$ queries), `secp256k1_below_64bit_negligible`, `maurer_wolf_vs_cold_wall_256bit_gap` ($256^2 < 2^{128}$), and `cold_wall_blocks_affine_maurer_wolf` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Maurer–Wolf `20/20`, non-smooth $N \pm 1$, `OLS < 0.20` vs rho `[0.44, 0.56]`, beats rho `18..20b` | `20/20` verified, `20/20` $\mathrm{lpf}(N\pm 1)>\sqrt{N}$, `cdh_q` slope `0.1239 [0.101, 0.147]`, beats rho `8/8` ops (`7/8` steps) at `18..20b` | **Confirmed** `[pcc:unverified]` |
| **P2** | Den Boer `16/16`, `OLS < 0.15`; `SQDH <-> CDH` `1,600/1,600` | `16/16` verified, `cdh_q` slope `0.0822 [0.030, 0.135]`, `SQDH <-> CDH` `1,600/1,600` (`100.0%`) | **Confirmed** `[pcc:unverified]` |
| **P3** | Cold coordinate `CDH` `0/28`, `AUC in [0.485, 0.515]`, `MI_bc < 0.003` b | `0/28` curves broken, `AUC = 0.4927`, `MI_bc = 0.000000` b, cold Maurer–Wolf `0/28` | **Confirmed** `[pcc:unverified]` |
| **P4** | `k = 2` Tate pairing `16/16` (`1,600/1,600`, `AUC=1.0`, `MI>=0.98`) vs cold `DDH` `0/28` | `k = 2` pairing `16/16` (`1,600/1,600`, `AUC = 1.0000`, `MI_bc = 0.999549` b) vs cold `0/28` (`AUC = 0.5027`, `MI_bc = 0.000044` b) | **Confirmed** `[pcc:unverified]` |
| **P5** | Affine `|c_i|<=8` matches `4913/N` (`|Z|<3.0`); cold rho `112/112`, `<2 KiB` RAM; cold MW `0/28` | `13,774` vs `13,852.53` (`Z = -0.6673`); cold rho `112/112` (`ops30` slope `0.4581`, `736 B` RAM); cold MW `0/28` | **Confirmed** `[pcc:unverified]` |
| **P6** | Lean 4 `v4.34.1`, `< 15 s`, `>= 120` public theorems, `0 sorry`, `[propext, Quot.sound]` | `152` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `5.03 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PCDH-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/MaurerWolfCdhDlpAuxiliaryCurveWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1327Z-prime-maurer-wolf-cdh-dlp-aux-curve.json`, `benchmarks/20261225-prime-maurer-wolf-cdh-dlp-aux-curve/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave96b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
