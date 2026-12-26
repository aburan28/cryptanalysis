# Wave 62C Report: Prime-Field `E(F_p)` Multi-Model Birational-Equivalence & Encoding-Invariance Audit

- **Study ID:** `PRIME-MULTI-MODEL-BIRATIONAL-INVARIANCE-20261225`
- **Spec ID:** `EXP-PMMB-001` (`expspec validate`: `OK`)
- **Branch:** `research/prime-multi-model-birational-invariance-20261225`
- **Clean-Tree Benchrec Record:** `20261226T0153Z-prime-multi-model-birational-invariance` (`commit: 67a34acf94f14d3aa15f2d9f04dc12da9bad9fa0`, `commit_dirty: false`, `wall_s: 3.248 s`) `[pcc:unverified]`
- **Raw Evidence:** `benchmarks/20261225-prime-multi-model-birational-invariance/results.json` `[pcc:unverified]`
- **Visual Summary:** `REPORT.svg` & `REPORT.pdf` (4-panel vector figure generated directly from `results.json`) `[pcc:unverified]`
- **Formal Proof:** `lean/PrimeMultiModelBirational.lean` (`93` constructive proved theorems in zero-dependency core Lean 4 `v4.34.1`, `0 sorry`, standard axioms only, cold `lake build` `7.980 s`) `[pcc:unverified]`
- **Verdict:** **MULTI-MODEL-BIRATIONAL-INVARIANCE-CONFIRMED** — Switching among Short Weierstrass, Montgomery, Twisted Edwards, Jacobi Quartic, Hessian, and fractional-linear Möbius models yields genuine constant-factor arithmetic speedups (`1.64x` Montgomery $x$-only ladder, `1.24x` Twisted Edwards extended, `1.20x` Hessian projective at strictly `1.0000x` step count), but yields **zero** gain in small-coordinate relation smoothness (`max |pooled Z| = 1.937 < 2.0`), **zero** scalar-to-coordinate leakage (`max |pooled Z| = 1.891 < 2.0`), **zero** `msolve 0.11.0` F4 Macaulay-matrix advantage (`1.000x` exact parity for Montgomery $S_3^{\mathrm{Mont}}$ vs `26.0x..2,464.1x` blowup for 4/5-variable Edwards, Jacobi Quartic, and Hessian systems), and **zero** improvement in asymptotic discrete-log scaling (`Omega(sqrt(r))` preserved across all models and certified in Lean 4) `[pcc:unverified]`.

![Wave 62C 4-panel summary](REPORT.svg)

---

## 1. Executive Summary & Decision Rules

All four pre-registered decision rules (`R1..R4`) in `EXP-PMMB-001.yaml` and all six predictions (`P1..P6`) in `PREDICTIONS.md` passed without censoring or invalidation `[pcc:unverified]`:

| Rule | Panel | Measured Result (`[pcc:unverified]`) | Status |
| :--- | :--- | :--- | :--- |
| **R1** | Panel 1 (6-Model Isomorphisms & Arithmetic Control) | `12,800/12,800` (`100.0%`) exact round-trip & homomorphism across `32` curves (`14..20b`); `2,000/2,000` (`100.0%`) scalar-mult parity; Montgomery ladder **`1.637x`** (`10.00` vs `16.37 fmul/bit`), Twisted Edwards extended **`1.239x`** (`13.22 fmul/bit`), Hessian projective **`1.198x`** (`13.76 fmul/bit`), step count strictly **`1.0000x`** `[pcc:unverified]` | **CONFIRMED** |
| **R2** | Panel 2 (`m=2,3` Yield, Pseudorandomness & Cold ECDLP) | Across `24` curves (`12..18b`) and `7` coordinate models: **`max |rel Z| = 1.937 < 2.0`**, **`max |pseudo Z| = 1.891 < 2.0`** (`35/35` cells inside null band); **`128/128` (`100.0%`)** verified cold ECDLP solves; pooled $W=16$ Pollard rho slope **`0.4709 [0.3515, 0.5904]`** vs pooled $m=2$ IC **`0.5826 [0.5262, 0.6390]`** `[pcc:unverified]` | **CONFIRMED** |
| **R3** | Panel 3 (Live `msolve 0.11.0` F4 5-Model Shootout) | **`69/69` uncensored** (`0` timeouts), **`21/21` (`100.0%`)** exact quotient-dimension parity across `p in {103, 307, 1009}`, `|B| in {4, 6, 8}` + unified 5-model curve (`p=1009, r=29`); Montgomery $S_3^{\mathrm{Mont}}$ matches Weierstrass $S_3$ at **`1.0000x`** cells on `12/12` comparisons, while 4/5-var Edwards/Jacobi/Hessian blow up peak Macaulay cells **`26.0x..2,464.1x`**; all lose to `O(|B|)` MITM (`0.0009..0.0026 ms`) and Pollard rho `[pcc:unverified]` | **CONFIRMED** |
| **R4** | Panel 4 (Zero-Dep Core Lean 4 `v4.34.1`) | **`93` constructive proved theorems** (`>= 55`), **`0 sorry`**, zero custom axioms, zero `native_decide`, standard axioms only, cold `lake build` **`7.980 s`** (`< 15 s`) `[pcc:unverified]` | **CONFIRMED** |

---

## 2. Panel 1 — Positive Controls: Exact 6-Model Birational Isomorphisms & Constant-Factor Arithmetic Speedup (`[pcc:unverified]`)

Panel 1 constructs `32` prime-subgroup curves across `14..20b` (`12` Family A curves with $p \equiv 1 \pmod 4$, $\#E = 4 r$, $r$ prime; `8` Family B curves with $p \equiv 2 \pmod 3$, $\#E = 3 r$, $r$ prime; `12` Family C strictly $h = 1$ prime-order curves) and audits every birational map and projective arithmetic engine end-to-end `[pcc:unverified]`:

- **Exact Group-Homomorphism & Round-Trip Verification:** Across all `32` curves (`400` random point pairs per curve), **`12,800/12,800` (`100.0%`)** pairs satisfy on-curve equations, round-trip $\phi^{-1}(\phi(P)) = P$, and exact group homomorphism $\phi(P + Q) = \phi(P) + \phi(Q)$ across Short Weierstrass, Montgomery, Twisted Edwards, Jacobi Quartic, Hessian, and pole-free Möbius charts `[pcc:unverified]`.
- **Genuine Constant-Factor Arithmetic Speedup Control:** Across `1,200` full scalar multiplications on Family A and `800` on Family B (**`2,000/2,000` (`100.0%`)** exact output parity with affine `[k]G`), switching curve model achieves real, measurable constant-factor $\mathbb{F}_p$ `fmul/bit` reductions while keeping `group_step_count` strictly **`1.0000x`** `[pcc:unverified]`:

| Curve Model / Coordinate System | Curves | Scalar Mult Parity `[pcc:unverified]` | Mean `fmul/bit` (`mul + sqr`) | Ratio vs Weierstrass Jacobian `[pcc:unverified]` | `step_count` Ratio |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Montgomery $x$-Only Ladder (`xDBLADD`)** | `12` (Fam A) | `1,200/1,200` | **`10.000`** `[pcc:unverified]` | **`1.637x`** `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| **Twisted Edwards Extended `(X:Y:T:Z)`** | `12` (Fam A) | `1,200/1,200` | **`13.216`** `[pcc:unverified]` | **`1.239x`** `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| **Hessian Projective `(X:Y:Z)`** | `8` (Fam B) | `800/800` | **`13.756`** `[pcc:unverified]` | **`1.198x`** `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| **Short Weierstrass Jacobian `(X:Y:Z)`** | `20` (Fam A+B) | `2,000/2,000` | **`16.372`** (Fam A) `[pcc:unverified]` | `1.000x` (baseline) `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |
| **Jacobi Quartic Projective `(X:Y:Z)`** | `12` (Fam A) | `1,200/1,200` | **`17.741`** `[pcc:unverified]` | `0.923x` `[pcc:unverified]` | `1.0000x` `[pcc:unverified]` |

This confirms our instrumentation detects genuine model-dependent arithmetic differences (`1.64x` Montgomery ladder, `1.24x` Twisted Edwards extended), ruling out measurement blindness `[pcc:unverified]`.

---

## 3. Panel 2 — Cross-Model Relation-Yield Invariance, Coordinate Pseudorandomness & Cold ECDLP Scaling

### 3.1 `m = 2, 3` Small-Coordinate Relation Yield & Scalar-Sequence Pseudorandomness (`24` Curves, `12..18b`)

Across all `24` prime-subgroup curves (`8` Family A + `8` Family B + `8` Family C) and all `7` coordinate encodings, small-coordinate factor bases (`coord < L`, matched exact cardinality $|B|$ and negation symmetry) show zero statistically significant relation-yield advantage over `10` matched random factor bases on `500` random targets per curve, and `512`-point scalar sequences $\mathrm{coord}([k]G)$ show zero deviation from the `200`-permutation null on Pearson $|r|$, `16x16` Mutual Information, and `512`-pt FWHT peak (`35/35` pooled Z-scores strictly inside `[-2.0, +2.0]`, `max |rel Z| = 1.937`, `max |pseudo Z| = 1.891`) `[pcc:unverified]`:

| Coordinate Model | Curves | `m=2` Small vs Rand Rate | `m=2` Pooled Z | `m=3` Small vs Rand Rate | `m=3` Pooled Z | Pearson `|r|` Z | `16x16` MI Z | `512`-FWHT Z |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `weierstrass_x` | `24` | `0.4123` vs `0.3986` `[pcc:unverified]` | `+1.937` `[pcc:unverified]` | `0.2473` vs `0.2502` `[pcc:unverified]` | `-0.367` `[pcc:unverified]` | `+0.392` `[pcc:unverified]` | `+1.460` `[pcc:unverified]` | `+0.436` `[pcc:unverified]` |
| `montgomery_u` | `8` | `0.4025` vs `0.3984` `[pcc:unverified]` | `+0.345` `[pcc:unverified]` | `0.2432` vs `0.2514` `[pcc:unverified]` | `-0.681` `[pcc:unverified]` | `-1.891` `[pcc:unverified]` | `-1.037` `[pcc:unverified]` | `+0.095` `[pcc:unverified]` |
| `edwards_x` | `8` | `0.4088` vs `0.4068` `[pcc:unverified]` | `+0.049` `[pcc:unverified]` | `0.2745` vs `0.2766` `[pcc:unverified]` | `-0.242` `[pcc:unverified]` | `+0.074` `[pcc:unverified]` | `+0.326` `[pcc:unverified]` | `+0.297` `[pcc:unverified]` |
| `edwards_y` | `8` | `0.3922` vs `0.4011` `[pcc:unverified]` | `-0.668` `[pcc:unverified]` | `0.2557` vs `0.2510` `[pcc:unverified]` | `+0.497` `[pcc:unverified]` | `-1.171` `[pcc:unverified]` | `-0.437` `[pcc:unverified]` | `-1.001` `[pcc:unverified]` |
| `jacobi_u` | `8` | `0.3972` vs `0.4046` `[pcc:unverified]` | `-0.656` `[pcc:unverified]` | `0.2755` vs `0.2745` `[pcc:unverified]` | `-0.039` `[pcc:unverified]` | `+1.057` `[pcc:unverified]` | `+0.170` `[pcc:unverified]` | `-0.744` `[pcc:unverified]` |
| `hessian_xz` | `8` | `0.3972` vs `0.4021` `[pcc:unverified]` | `-0.560` `[pcc:unverified]` | `0.2740` vs `0.2755` `[pcc:unverified]` | `-0.105` `[pcc:unverified]` | `-1.127` `[pcc:unverified]` | `-0.732` `[pcc:unverified]` | `-0.544` `[pcc:unverified]` |
| `mobius_u` | `8` | `0.3902` vs `0.3964` `[pcc:unverified]` | `-0.503` `[pcc:unverified]` | `0.2320` vs `0.2445` `[pcc:unverified]` | `-1.253` `[pcc:unverified]` | `-0.354` `[pcc:unverified]` | `-0.291` `[pcc:unverified]` | `+0.050` `[pcc:unverified]` |

### 3.2 End-to-End Cold ECDLP Solves (`128/128` Verified `[k_rec]G == Q`, `[pcc:unverified]`)

Across `128/128` (`100.0%`) verified cold ECDLP solves (`64` $W = 16$ Pollard rho solves and `64` cold $m = 2$ small-coordinate Index Calculus solves across Short Weierstrass, Montgomery, Twisted Edwards, Hessian, and Möbius), every curve model obeys the same $\Omega(\sqrt{r})$ Pollard rho barrier (pooled slope **`0.4709 [0.3515, 0.5904]`**), while cold $m = 2$ small-coordinate Index Calculus scales strictly worse (pooled slope **`0.5826 [0.5262, 0.6390]`**, `2.3x..6.2x` higher mean group operations across all five models) `[pcc:unverified]`:

| Solver | Curve Model | Solves Checked `[pcc:unverified]` | Mean Group Ops | Mean `S = ops / sqrt(r)` | OLS Log-Log Slope `[95% CI]` |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `rho_w16_weierstrass` | Short Weierstrass | `16/16` | `312.9` `[pcc:unverified]` | `3.052` `[pcc:unverified]` | `0.5772 [0.3216, 0.8328]` `[pcc:unverified]` |
| `rho_w16_montgomery` | Montgomery | `16/16` | `352.3` `[pcc:unverified]` | `3.670` `[pcc:unverified]` | `0.5905 [0.3372, 0.8438]` `[pcc:unverified]` |
| `rho_w16_edwards` | Twisted Edwards | `16/16` | `242.2` `[pcc:unverified]` | `2.850` `[pcc:unverified]` | `0.3300 [0.0994, 0.5605]` `[pcc:unverified]` |
| `rho_w16_hessian` | Hessian | `8/8` | `349.1` `[pcc:unverified]` | `3.190` `[pcc:unverified]` | `0.4743 [0.0989, 0.8496]` `[pcc:unverified]` |
| `rho_w16_mobius` | Möbius | `8/8` | `339.8` `[pcc:unverified]` | `1.623` `[pcc:unverified]` | `0.7046 [0.4032, 1.0060]` `[pcc:unverified]` |
| **Pooled `W=16` Pollard rho** | **All 5 Models** | **`64/64`** | **`314.9`** `[pcc:unverified]` | — | **`0.4709 [0.3515, 0.5904]`** `[pcc:unverified]` |
| `ic_m2_weierstrass` | Short Weierstrass | `16/16` | `760.7` `[pcc:unverified]` | `7.476` `[pcc:unverified]` | `0.5688 [0.4544, 0.6833]` `[pcc:unverified]` |
| `ic_m2_montgomery` | Montgomery | `16/16` | `795.4` `[pcc:unverified]` | `7.650` `[pcc:unverified]` | `0.5920 [0.4543, 0.7297]` `[pcc:unverified]` |
| `ic_m2_edwards` | Twisted Edwards | `16/16` | `810.7` `[pcc:unverified]` | `8.119` `[pcc:unverified]` | `0.5133 [0.3681, 0.6586]` `[pcc:unverified]` |
| `ic_m2_hessian` | Hessian | `8/8` | `960.0` `[pcc:unverified]` | `7.722` `[pcc:unverified]` | `0.6322 [0.5026, 0.7619]` `[pcc:unverified]` |
| `ic_m2_mobius` | Möbius | `8/8` | `2,121.8` `[pcc:unverified]` | `9.907` `[pcc:unverified]` | `0.5533 [0.4509, 0.6557]` `[pcc:unverified]` |
| **Pooled Cold `m=2` IC** | **All 5 Models** | **`64/64`** | **`977.0`** `[pcc:unverified]` | — | **`0.5826 [0.5262, 0.6390]`** `[pcc:unverified]` |

---

## 4. Panel 3 — Live `msolve 0.11.0` F4 5-Model `m = 2` Decomposition Shootout

Across `21` instances (`p in {103, 307, 1009}`, `|B| in {4, 6, 8}` on Family A `W+M+E+J`, Family B `W+H`, plus the unified 5-model curve at `p = 1009`, `d = 14`, `#E = 1044 = 36 * 29`, `r = 29` prime), all **`69/69` live `msolve 0.11.0` F4 calls finished uncensored** (`0` timeouts under `2500 ms` per-call limit) and achieved **`21/21` (`100.0%`) exact quotient-dimension parity** with exact MITM `[pcc:unverified]`:

| Unified 5-Model Instance (`p = 1009, r = 29`) | Exact MITM (`ops / ms`) | Weierstrass `S_3` (`2v`) | Montgomery `S_3` (`2v`) | Twisted Edwards (`4v`) | Hessian Cubic (`5v`) | Jacobi Quartic (`4v`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`|B| = 4`** (`qdim = 4`, rho `30 ops`) | `8 ops` / `0.0013 ms` `[pcc:unverified]` | `d=7`, `255` cells (`1.0x`), `25.4 ms` `[pcc:unverified]` | `d=7`, `255` cells (**`1.0x`**), `30.5 ms` `[pcc:unverified]` | `d=7`, `10,864` cells (**`42.6x`**), `35.6 ms` `[pcc:unverified]` | `d=6`, `30,450` cells (**`119.4x`**), `35.5 ms` `[pcc:unverified]` | `d=8`, `14,762` cells (**`57.9x`**), `35.5 ms` `[pcc:unverified]` |
| **`|B| = 6`** (`qdim = 8`, rho `27 ops`) | `12 ops` / `0.0016 ms` `[pcc:unverified]` | `d=9`, `567` cells (`1.0x`), `35.6 ms` `[pcc:unverified]` | `d=9`, `567` cells (**`1.0x`**), `40.6 ms` `[pcc:unverified]` | `d=8`, `14,746` cells (**`26.0x`**), `35.5 ms` `[pcc:unverified]` | `d=7`, `40,795` cells (**`71.9x`**), `25.4 ms` `[pcc:unverified]` | `d=12`, `535,815` cells (**`945.0x`**), `40.6 ms` `[pcc:unverified]` |
| **`|B| = 8`** (`qdim = 12`, rho `21 ops`) | `16 ops` / `0.0021 ms` `[pcc:unverified]` | `d=11`, `975` cells (`1.0x`), `30.5 ms` `[pcc:unverified]` | `d=11`, `975` cells (**`1.0x`**), `40.6 ms` `[pcc:unverified]` | `d=9`, `30,049` cells (**`30.8x`**), `30.5 ms` `[pcc:unverified]` | `d=9`, `393,104` cells (**`403.2x`**), `40.6 ms` `[pcc:unverified]` | `d=16`, `2,402,475` cells (**`2,464.1x`**), `30.5 ms` `[pcc:unverified]` |

**Key Structural Findings (`[pcc:unverified]`):**
1. **Montgomery `S_3^{Mont}` = Short Weierstrass `S_3` (`1.0000x` exact cell parity on `12/12` comparisons):** Because $u = (x + 4 a_J / 3) / B$ is a degree-1 affine change of variables (formally proved in Lean 4 as `s3_weier_eq_81_s3_mont`), F4 produces identical `d_F4` and identical peak Macaulay dimensions (`255`, `567`, `975` cells for `|B| = 4, 6, 8`) on every prime $p \in \{103, 307, 1009\}$ `[pcc:unverified]`.
2. **4/5-Variable Curve Models Blow Up F4 Macaulay Matrices (`26.0x..2,464.1x`):** Working in complete/projective 4- or 5-variable models (Twisted Edwards, Hessian, Jacobi Quartic) prevents eliminating the dependent $y$/$w$-coordinates prior to F4, blowing up peak Macaulay matrix cells by `26.0x..42.6x` (Twisted Edwards), `63.9x..454.9x` (Hessian), and `48.6x..2,464.1x` (Jacobi Quartic) relative to 2-variable Semaev $S_3$ `[pcc:unverified]`.
3. **All 5 Algebraic Models Lose Massively to `O(|B|)` MITM & Pollard Rho:** Even at tiny `|B| = 8`, exact MITM enumerates all `12` solutions in `16` group operations (`0.0021 ms`), over **`14,000x` faster in wall time** than `msolve 0.11.0` F4 (`30.5..40.6 ms`) `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Core Lean 4 (`v4.34.1`) Formalization (`93` Theorems, `0 sorry`)

File `lean/PrimeMultiModelBirational.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies in **`7.980 s`** (cold `lake build`), proving **`93` constructive theorems** with **`0 sorry`**, zero custom axioms, zero `native_decide`, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound` at most; the core isomorphism bijection and encoding-invariance theorems depend on **zero axioms**) `[pcc:unverified]`:

1. **Part 1 — Group Isomorphism & Exact `m`-Summand Relation-Set Bijection (`23` theorems):** `birational_relation_bijection`, `birational_m2_relation_iff`, `birational_m3_relation_iff`, `birational_dlog_iff`, `birational_relation_count_eq` (exact cardinality/multiplicity preservation over arbitrary tuple tables), and `birational_fb_mem_iff` `[pcc:unverified]`.
2. **Part 2 — Constructive Commutative Ring, Field & Möbius Algebra (`26` theorems):** Ring/field cancellation and fraction arithmetic culminating in `mobius_cleared_roundtrip_fwd` and `mobius_roundtrip_div` over arbitrary fields `[pcc:unverified]`.
3. **Part 3 — Exact Birational Curve-Model Algebraic Identities (`27` theorems):**
   - Montgomery $\leftrightarrow$ Short Weierstrass (`mont_weier_cubic_identity`, `mont_iff_weier_curve_eq`, `mont_general_b_to_monic`),
   - Montgomery $S_3^{\mathrm{Mont}}$ symmetry, doubling specialization, and exact linear-shift identity **`s3_weier_eq_81_s3_mont`** & **`s3_weier_zero_iff_s3_mont_zero`**,
   - Montgomery $\leftrightarrow$ Twisted Edwards (`mont_edwards_cleared_identity`, `mont_to_edwards_cleared`, `edwards_to_mont_cleared`, `edwards_to_mont_reverse_identity`, `mont_edwards_y_roundtrip_cleared`, `edwards_neg_on_curve`),
   - Jacobi Quartic (`jacobi_weier_cleared_identity`, `jacobi_weier_factor_identity`, `jacobi_neg_on_curve`), Hessian (`hessian_weier_uv_identity`, `hessian_smart_weier_depress`, `hessian_neg_on_curve`), and Möbius (`mobius_det_denom_identity`) `[pcc:unverified]`.
4. **Part 4 — Shoup/Nechaev Generic-Group Encoding-Invariance & $\Omega(\sqrt{r})$ Lower Bound (`17` theorems):** `encoding_invariance_solved_count`, `encoding_invariance_chain`, `encoding_invariance_bijection_upper_bound`, `shoup_collision_counting_bound`, `shoup_q_squared_bound`, `unique_collision_root_mod_prime`, master combined theorem **`birational_model_change_cannot_beat_sqrt`** ($r \le 2 q^2$), and **`constant_factor_arithmetic_preserves_sqrt_exponent`** ($c_2^2 r \le 2 (c_2 q)^2$) `[pcc:unverified]`.

---

## 6. Reproducibility & Verification Checklist

- **Rust crate:** `cargo clippy --all-targets -- -D warnings` (clean), `cargo test --release` (`5/5` passed in `0.00 s`), `#![forbid(unsafe_code)]`, zero external crates `[pcc:unverified]`.
- **Lean 4:** `lake build` (`7.980 s` cold, `93` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`.
- **Clean-tree `benchrec`:** `20261226T0153Z-prime-multi-model-birational-invariance` (`commit_dirty: false`, `3.248 s`) `[pcc:unverified]`.
- **Otto verification:** `otto audit --reverify` (exit `0`) and `otto lint-prose REPORT.md` (exit `0`) `[pcc:unverified]`.
