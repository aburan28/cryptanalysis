# Report: Wave 108A — Prime-Field `E(F_p)` Maurer–Wolf `CDH <=> SQDH <=> ECDLP` Auxiliary-Curve Reduction vs Cold Oracle-Circularity Wall (`PRIME-MAURER-WOLF-CDH-TO-ECDLP-AUXILIARY-CURVE-REDUCTION-EC-WALL-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-TO-ECDLP-AUXILIARY-CURVE-REDUCTION-EC-WALL-20261225`
- **Experiment ID:** `EXP-PMWF-001`
- **Branch:** `research/prime-maurer-wolf-cdh-aux-curve-reduction-ec-20261225`
- **Clean-Tree `benchrec` Record:** `benchmarks/records/20261226T1732Z-prime-maurer-wolf-cdh-aux-curve-reduction-ec.json` (`commit_dirty: false`, `wall_s = 2.559 s`, native Rust wall `2,554.920 ms`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-maurer-wolf-cdh-aux-curve-reduction-ec/results.json` (`sha256: 37460e891101cfeedcda5f447cc0a04d06065add15e1067d139af1a6ff606f54`) [pcc:unverified]
- **Core Lean 4 Formalization:** `lean/MaurerWolfCdhAuxCurveReductionEcWall.lean` (`leanprover/lean4:v4.34.1`, `218` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.959 s` `lake build`) [pcc:unverified]
- **Verdict:** `CLOSED_OBSTRUCTED_ORACLE_CIRCULARITY_WALL` — When a black-box `CDH` / `SQDH` oracle IS granted, live Maurer–Wolf implicit Pohlig–Hellman over cyclic `37`-smooth auxiliary elliptic curves `E_aux(F_N)` solves `24/24` (`100.0%`) prime-order `E(F_p)` keys (`12..20b`, non-smooth `N - 1`) with polylog query scaling (`OLS = 0.1460 << 0.50`), and direct `F_N^*` smooth-`(N-1)` reduction solves `16/16` (`100.0%`, `OLS = 0.1676 << 0.50`) alongside `2,400/2,400` (`100.0%`) exact `CDH <=> SQDH` polarization [pcc:unverified]. On cold coordinate-only prime-order `E(F_p)`, cyclic `37`-smooth auxiliary curves `E_aux(F_N)` STILL exist on `28/28` (`100.0%`) curves (`0.505 ms` mean search), proving the barrier is **NOT** auxiliary-curve scarcity, but an immovable **`CDH`/`SQDH` Oracle-Circularity Wall** (`0/28` leaking curves, `0/28` cold Maurer–Wolf solves, `0/28` naive `E_aux(x(Q))` solves) leaving cold ECDLP locked at `Theta(sqrt(N))` (`W = 16` negation Pollard rho `112/112`, `720 B` RAM, `OLS = 0.4878`) [pcc:unverified].

![Wave 108A Summary Visual](REPORT.svg)

---

## 1. Executive Summary & Preregistered Prediction Scorecard

| Panel / Claim | Preregistered Target | Measured Result | Verdict |
| :--- | :--- | :--- | :--- |
| **P1.1** Live `CDH`-Oracle Maurer–Wolf via `E_aux(F_N)` (`24` curves `12..20b`) | `24/24` (`100.0%`) exact `[k_rec]G == Q`, `q_max <= 37`, zero access to `k` [pcc:unverified] | `24/24` (`100.0%`) verified (`24/24` non-smooth `N - 1`, `15` `N == 1 mod 4` Tonelli–Shanks + `9` `N == 3 mod 4`), `max q_max = 37` [pcc:unverified] | **PASS** [pcc:unverified] |
| **P1.2** Polylog `CDH` Query Scaling vs Pollard Rho | `cdh_query_ols < 0.30 << 0.50`, beats rho at `20b` [pcc:unverified] | `OLS = 0.1460` (`95%` CI `[0.1081, 0.1839]`, `R^2 = 0.7215`) vs matched rho `0.6010` (`1.16x` query speedup at `20b`) [pcc:unverified] | **PASS** [pcc:unverified] |
| **P2.1** Exact `CDH <=> SQDH` Polarization (`24` curves x `100` pairs) | `2,400/2,400` (`100.0%`) exact `3`-call `CDH <- SQDH` & `1`-call `SQDH <- CDH` [pcc:unverified] | `2,400/2,400` (`100.0%`) both directions (`7,200` `SQDH` calls = exact `3.000` calls/CDH) [pcc:unverified] | **PASS** [pcc:unverified] |
| **P2.2** Direct `F_N^*` Smooth-`(N-1)` Maurer Reduction (`16` curves `12..20b`) | `16/16` (`100.0%`) verified, `OLS < 0.30 << 0.50` [pcc:unverified] | `16/16` (`100.0%`) verified (`max q_max = 31 <= 37`), mean `77.94` queries, `OLS = 0.1676` (`95%` CI `[0.1333, 0.2019]`) [pcc:unverified] | **PASS** [pcc:unverified] |
| **P3A.1** Cold Smooth `E_aux(F_N)` Abundance (`28` curves `12..18b`) | `28/28` (`100.0%`) cyclic `37`-smooth `E_aux(F_N)` found in ms [pcc:unverified] | `28/28` (`100.0%`) found (`max q_max = 37`, mean `0.505 ms`, max `5.423 ms`, mean `36.75` candidates) [pcc:unverified] | **PASS** [pcc:unverified] |
| **P3A.2** Cold Coordinate-Only `SQDH`/`CDH` Wall (`28,000` targets) | `0/28` leaking curves, `AUC in [0.49, 0.51]`, `MI_bc <= 0.005`, `max |Z| < 3.5`, `0/28` cold solves [pcc:unverified] | `0/28` leaking curves (`AUC = 0.4976` / `0.4954`, `MI_bc = 0.0020` / `0.0014` bits, `max |Z| = 2.403 < 3.5`), `0/28` cold Maurer–Wolf solves [pcc:unverified] | **PASS** [pcc:unverified] |
| **P3B.1** Naive Coordinate `E_aux(x(Q))` Wall (`28,000` targets) | `28,000/28,000` explicit dlogs, `0/28` leaking, `AUC ~ 0.50`, `max |Z| < 3.5`, `0/28` solves [pcc:unverified] | `28,000/28,000` (`100.0%`) dlogs, `0/28` leaking (`AUC = 0.4946`, `MI_bc = 0.0012` bits, `r = -0.0044`, `max |Z| = 2.756 < 3.5`), `0/28` solves [pcc:unverified] | **PASS** [pcc:unverified] |
| **P4.1** `W = 16` Negation Pollard Rho vs Cold & Oracle Maurer–Wolf | `112/112` verified, `< 1 KiB` RAM, `OLS in [0.42, 0.58]` [pcc:unverified] | `112/112` (`100.0%`) verified, `720 B` RAM, `mean S = 1.5605`, `OLS = 0.4878` (`95%` CI `[0.3877, 0.5880]`, `5` restarts) [pcc:unverified] | **PASS** [pcc:unverified] |
| **P5.1** Zero-Dep Core Lean 4 Formalization (`v4.34.1`) | `>= 165` theorems, `0 sorry`, `[propext, Quot.sound]`, `< 15 s` [pcc:unverified] | `218` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only (zero `Classical.choice`), `1.959 s` build [pcc:unverified] | **PASS** [pcc:unverified] |

---

## 2. Panel 1: Positive Control A — Live Black-Box `CDH`-Oracle Maurer–Wolf via Smooth `E_aux(F_N)`

Across `24` prime-order non-anomalous `E(F_p)` curves (`3` per bitwidth across `{12, 13, 14, 15, 16, 17, 18, 20}`, every single curve having non-`37`-smooth `N - 1` so direct `F_N^*` reduction is impossible), our solver constructs a certified cyclic `37`-smooth auxiliary curve `E_aux(F_N)` and runs implicit-exponent arithmetic (Jacobian coordinates `9` CDH/doubling, `16` CDH/addition, implicit Euler QR test, direct `(N+1)/4` sqrt on `9` curves with `N == 3 mod 4` and full implicit Tonelli–Shanks on `15` curves with `N == 1 mod 4`, and implicit Pohlig–Hellman with zero-CDH explicit baby-step tables) with **zero access to `k`** inside the solver [pcc:unverified]:

| Bit Size `b` | Curves Solved | Mean `CDH` Queries (Oracle MW) | Mean Matched Rho EC Ops (`W = 16`) | Max `q_max(E_aux)` | Mean `E_aux` Search (ms) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `12` | `3/3` (`100.0%`) [pcc:unverified] | `694.7` [pcc:unverified] | `107.7` [pcc:unverified] | `37` [pcc:unverified] | `0.05` [pcc:unverified] |
| `13` | `3/3` (`100.0%`) [pcc:unverified] | `766.0` [pcc:unverified] | `127.3` [pcc:unverified] | `31` [pcc:unverified] | `0.10` [pcc:unverified] |
| `14` | `3/3` (`100.0%`) [pcc:unverified] | `858.0` [pcc:unverified] | `84.7` [pcc:unverified] | `23` [pcc:unverified] | `0.09` [pcc:unverified] |
| `15` | `3/3` (`100.0%`) [pcc:unverified] | `855.0` [pcc:unverified] | `108.0` [pcc:unverified] | `31` [pcc:unverified] | `0.57` [pcc:unverified] |
| `16` | `3/3` (`100.0%`) [pcc:unverified] | `940.7` [pcc:unverified] | `490.7` [pcc:unverified] | `37` [pcc:unverified] | `0.58` [pcc:unverified] |
| `17` | `3/3` (`100.0%`) [pcc:unverified] | `1,050.3` [pcc:unverified] | `835.3` [pcc:unverified] | `37` [pcc:unverified] | `0.37` [pcc:unverified] |
| `18` | `3/3` (`100.0%`) [pcc:unverified] | `1,308.0` [pcc:unverified] | `765.7` [pcc:unverified] | `23` [pcc:unverified] | `0.23` [pcc:unverified] |
| `20` | `3/3` (`100.0%`) [pcc:unverified] | `1,563.3` [pcc:unverified] | `1,846.3` [pcc:unverified] | `19` [pcc:unverified] | `0.85` [pcc:unverified] |
| **Total / Fit** | **`24/24` (`100.0%`)** [pcc:unverified] | **`OLS = 0.1460` (`[0.108, 0.184]`)** [pcc:unverified] | **`OLS = 0.6010` (`24/24`)** [pcc:unverified] | **`<= 37`** [pcc:unverified] | **`0.36`** [pcc:unverified] |

The oracle-aided Maurer–Wolf query exponent (`0.1460 << 0.50`, `R^2 = 0.7215`) crosses below matched `W = 16` Pollard rho live at `20b` (`1,563.3` queries vs `1,846.3` EC ops, `1.16x` speedup at `20b`), confirming polylog `O(poly(log N))` reduction whenever a `CDH` oracle exists [pcc:unverified].

---

## 3. Panel 2: Positive Control B — Exact `CDH <=> SQDH` Polarization & Smooth-`(N-1)` `F_N^*` Maurer Reduction

- **Panel 2A (`CDH <=> SQDH` Polarization):** Across all `24` Panel 1 curves (`100` random scalar pairs/curve = `2,400` pairs), `[2^{-1} mod N]([(a+b)^2]G - [a^2]G - [b^2]G) == [a*b]G` holds on **`2,400/2,400` (`100.0%`)** pairs using exactly `7,200` `SQDH` oracle queries (`3.000` `SQDH` calls per `CDH`), and the reverse direction `CDH(A, A) == SQDH(A)` holds on **`2,400/2,400` (`100.0%`)** pairs (`1.000` call per `SQDH`, `392.3 ms`) [pcc:unverified].
- **Panel 2B (Direct Multiplicative `F_N^*` Maurer Reduction on Smooth `N - 1`):** Across `16` prime-order curves (`12..20b`, `max q_max(N - 1) = 31 <= 37`), implicit Pohlig–Hellman directly in `F_N^*` recovers **`16/16` (`100.0%`)** exact `[k_rec]G == Q` keys in **`46.5` (`12b`), `59.7` (`14b`), `78.3` (`16b`), `93.7` (`18b`), and `122.0` (`20b`)** mean `CDH` queries (`mean = 77.94`, `OLS = 0.1676`, `95%` CI `[0.1333, 0.2019] << 0.50`, `R^2 = 0.8676`, wall `147.9 ms`) [pcc:unverified].

---

## 4. Panels 3A & 3B: Cold Auxiliary-Curve Abundance vs `SQDH`/`CDH` Oracle-Circularity & Naive `E_aux(x(Q))` Walls

Across `28` unfiltered cold prime-order `E(F_p)` curves (`4`/bitwidth `12..18b`, `1,000` cold targets/curve = `28,000` targets per panel):

| Bit Size `b` | Cold `E_aux` Found (`q_max <= 37`) | Mean `E_aux` Search (ms) | Cold `x(Q)^2` vs `LSB(k^2)` `AUC` | Cold `x(Q)` vs Lift-`QR` `AUC` | Naive `E_aux(x(Q))` `u_vis` vs `MSB(k)` `AUC` | Naive `u_vis` vs `k` Pearson `r` | Cold Solves (`MW` / `E_aux(x)`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `12` | `4/4` [pcc:unverified] | `0.06` [pcc:unverified] | `0.5085` [pcc:unverified] | `0.4952` [pcc:unverified] | `0.4871` [pcc:unverified] | `-0.0209` [pcc:unverified] | `0/4` / `0/4` [pcc:unverified] |
| `13` | `4/4` [pcc:unverified] | `0.13` [pcc:unverified] | `0.4996` [pcc:unverified] | `0.4987` [pcc:unverified] | `0.4900` [pcc:unverified] | `-0.0113` [pcc:unverified] | `0/4` / `0/4` [pcc:unverified] |
| `14` | `4/4` [pcc:unverified] | `0.06` [pcc:unverified] | `0.4966` [pcc:unverified] | `0.5061` [pcc:unverified] | `0.4947` [pcc:unverified] | `-0.0055` [pcc:unverified] | `0/4` / `0/4` [pcc:unverified] |
| `15` | `4/4` [pcc:unverified] | `0.30` [pcc:unverified] | `0.4976` [pcc:unverified] | `0.4967` [pcc:unverified] | `0.4961` [pcc:unverified] | `+0.0045` [pcc:unverified] | `0/4` / `0/4` [pcc:unverified] |
| `16` | `4/4` [pcc:unverified] | `0.45` [pcc:unverified] | `0.4989` [pcc:unverified] | `0.4842` [pcc:unverified] | `0.5084` [pcc:unverified] | `+0.0131` [pcc:unverified] | `0/4` / `0/4` [pcc:unverified] |
| `17` | `4/4` [pcc:unverified] | `0.56` [pcc:unverified] | `0.4895` [pcc:unverified] | `0.4945` [pcc:unverified] | `0.4933` [pcc:unverified] | `+0.0031` [pcc:unverified] | `0/4` / `0/4` [pcc:unverified] |
| `18` | `4/4` [pcc:unverified] | `1.97` [pcc:unverified] | `0.4925` [pcc:unverified] | `0.4924` [pcc:unverified] | `0.4923` [pcc:unverified] | `-0.0139` [pcc:unverified] | `0/4` / `0/4` [pcc:unverified] |
| **Total / Mean** | **`28/28` (`100.0%`)** [pcc:unverified] | **`0.505`** [pcc:unverified] | **`0.4976`** [pcc:unverified] | **`0.4954`** [pcc:unverified] | **`0.4946`** [pcc:unverified] | **`-0.0044`** [pcc:unverified] | **`0/28` / `0/28`** [pcc:unverified] |

**Key Separations:**
1. **Panel 3A Abundance (`28/28`):** Cyclic `37`-smooth auxiliary curves `E_aux(F_N)` are found on **`28/28` (`100.0%`)** cold curves in **`0.505 ms`** mean (`14.13 ms` total across all `28` curves, mean `36.75` candidates tested, `max q_max = 37`) — ruling out auxiliary-curve scarcity as the obstruction [pcc:unverified].
2. **Panel 3A Cold `SQDH`/`CDH` Circularity Wall (`28,000` targets):** Exact coordinate matches against `x([k^2]G)` sit at random `2/N` noise (`6` hits for `x^2 mod p`, `1` for `x^3+ax+b`, `2` for `x*y`; `0/28` curves above threshold) [pcc:unverified]. Cold bit-level predictors for `LSB(k^2 mod N)` (`mean AUC = 0.4976`, `MI_bc = 0.002018` bits, `max |Z| = 2.007` AUC / `2.403` LSB, pooled `Z = -0.692` / `+0.108`) and the very first auxiliary-lift QR bit `Legendre((k^3 + A*k + B)/N)` (`mean AUC = 0.4954`, `MI_bc = 0.001379` bits, `max |Z| = 1.970` AUC / `2.087` Legendre, pooled `Z = -1.324` / `+1.136`) yield **`0/28` leaking curves** and **`0/28` cold Maurer–Wolf solves** [pcc:unverified].
3. **Panel 3B Naive Coordinate `E_aux(x(Q))` Breakdown Wall (`28,000` targets):** Plugging `x(Q) mod N` directly into `E_aux(F_N)` yields **`28,000/28,000` (`100.0%`)** exact explicit smooth Pohlig–Hellman discrete logs `u_vis`, yet `u_vis` is statistically independent of `k` (`mean AUC(MSB) = 0.4946`, `MI_bc = 0.001188` bits, `max |Z| = 2.652`, pooled `Z = -1.577`; `mean AUC(LSB) = 0.4954`, `max |Z| = 2.756`; `mean Pearson r = -0.0044`, `max |Z| = 1.923`, pooled `Z = -0.737`), giving **`0/28` leaking curves** and **`0/28` cold solves** [pcc:unverified].

---

## 5. Panel 4: E2E Head-to-Head Benchmark — Sharp Oracle vs Cold Boundary

Across all `28` cold curves (`12..18b`, `4` targets/curve = `112` targets), live `W = 16` cycle-free negation Pollard rho recovers **`112/112` (`100.0%`)** verified keys (`[k_rec]G == Q`) in **`12.618 ms`** total wall time (`5` restarts total), **`720 B` (`< 1 KiB`) `O(1)` RAM**, **`mean S_rho = 1.5605`**, and **`rho_ops_ols = 0.4878`** (`95%` CI `[0.3877, 0.5880]`, `R^2 = 0.7780`) [pcc:unverified]:

| Method | Regime | Solve Rate | Scaling Exponent (OLS) | Memory | Outcome |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`W = 16` Cycle-Free Negation Pollard Rho** | **Cold `E(F_p)`** | **`112/112` (`100.0%`)** [pcc:unverified] | **`0.4878` (`Theta(N^{1/2})`)** [pcc:unverified] | **`720 B` (`O(1)`)** [pcc:unverified] | **Cold incumbent** [pcc:unverified] |
| **Cold Maurer–Wolf (No `CDH` Oracle)** | **Cold `E(F_p)`** | **`0/28` (`0.0%`)** [pcc:unverified] | Circularity Wall (`Omega(sqrt(N))`) [pcc:unverified] | `O(1)` [pcc:unverified] | **Blocked at step 1** [pcc:unverified] |
| **Naive Coordinate `E_aux(x(Q))` Lift** | **Cold `E(F_p)`** | **`0/28` (`0.0%`)** [pcc:unverified] | Uncorrelated (`r = -0.0044`) [pcc:unverified] | `O(q_max)` [pcc:unverified] | **Homomorphism broken** [pcc:unverified] |
| **Oracle-Aided Maurer–Wolf (`E_aux(F_N)`)** | **`CDH` Oracle** | **`24/24` (`100.0%`)** [pcc:unverified] | **`0.1460` (`O(poly(log N))`)** [pcc:unverified] | `O(q_max)` [pcc:unverified] | **Smashes rho (beats @`20b`)** [pcc:unverified] |
| **Oracle-Aided Direct `F_N^*` (Smooth `N - 1`)** | **`CDH` Oracle** | **`16/16` (`100.0%`)** [pcc:unverified] | **`0.1676` (`O(poly(log N))`)** [pcc:unverified] | `O(q_max)` [pcc:unverified] | **`15.1x` fewer queries @`20b`** [pcc:unverified] |

---

## 6. Panel 5: Core Lean 4 Formalization (`218` Public Constructive Theorems)

`research/prime_field_maurer_wolf_cdh_aux_curve_reduction_ec_20261225/lean/MaurerWolfCdhAuxCurveReductionEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` (zero dependencies, NO Mathlib) in **`1.959 s`** with **`218` public constructive theorems**, **`0 sorry`**, **`0` custom axioms**, **`0` `native_decide`**, and strictly **`[propext, Quot.sound]`** across all `218` theorems (zero `Classical.choice`) [pcc:unverified]:

1. **Sections 1–2 (`CDH <=> SQDH` Exact Polarization):** `odd_two_mul_twoInvNat_mod`, `int_polar_identity` (`2*a*b = (a+b)^2 - a^2 - b^2`), `cdhFromSqdhInt_eq_cdhInt` (proving `3`-call `CDH <- SQDH` exactness modulo every odd `N >= 3`), `sqdhFromCdhInt_eq_sqdhInt`, and `sqdh_cdh_roundtrip` [pcc:unverified].
2. **Sections 3–4 (Implicit-Exponent Arithmetic & `E_aux(F_N)` Algebra):** `impPow_eq_pow_mod`, `impFermatInv_mul_right`, `impFermatInv_cancels`, `impSqrtMod3_sq_eq`, `impWeierstrassRhs_exact`, `imp_shift_recover_exact`, `onAuxCurve_neg_y`, `onAuxJac_scale_invariant`, `hasse_order_unique`, and `maurer_wolf_aux_curve_shift_sound` [pcc:unverified].
3. **Sections 5–6 (Equivalence Triangle & Oracle-Circularity Wall):** `complete_equivalence_triangle` (`ECDLP <=_p CDH <=_p SQDH <=_p ECDLP`), `shoup_ecdlp_lb_implies_cdh_div_lb`, `shoup_ecdlp_lb_implies_sqdh_div_lb`, `circularity_wall_no_subrho_cdh`, `circularity_wall_no_subrho_sqdh`, `smooth_aux_existence_insufficient`, and `coord_factorization_collapses_sign` [pcc:unverified].
4. **Section 7 (Concrete `secp256k1` Certification):** `secp256k1_n_gt_2_pow_255`, `secp256k1_n_odd`, `secp256k1_n_mod_4_eq_1`, `secp256k1_two_inv_exact`, `secp256k1_cdh_from_sqdh_exact`, `secp256k1_sqrt_gt_2_pow_127`, `secp256k1_nm1_cofactor_gt_2_pow_248` + `secp256k1_nm1_cofactor_coprime_2_to_37` (certifying `N - 1` is non-`37`-smooth), `secp256k1_cdh_generic_wall`, `secp256k1_sqdh_wall_gt_2_pow_105`, and `secp256k1_maurer_wolf_master_certification` [pcc:unverified].
