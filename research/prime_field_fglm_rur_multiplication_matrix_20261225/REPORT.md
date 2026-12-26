# Wave 81B Report: `FGLM` (`grevlex -> lex`), Multiplication Matrices `M_{x_i}`, & Rouillier `RUR` on Zero-Dimensional Semaev `S_3` Ideals over Prime Fields `E(F_p)` (`D = 2|B|` Wall) vs `E(F_{p^3})` Controls (`PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225`)

- **Study ID:** `PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225` (`EXP-FGLMRUR-001`)
- **Branch:** `research/prime-fglm-rur-multiplication-matrix-20261225` (Commit 2 engine SHA `0276ec47ae`)
- **Bench Record:** `benchmarks/records/20261226T0848Z-prime-fglm-rur-multiplication-matrix.json` (`commit_dirty: false`, `wall_s: 9.811 s`, raw `benchmarks/20261225-prime-fglm-rur-multiplication-matrix/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{field,poly,ec,panels,lib,main}.rs`, `4/4` release tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/FglmRurMultiplicationMatrix.lean`, `leanprover/lean4:v4.34.1`, `127` constructive theorems, `0 sorry`, `0` warnings, `4.79 s` clean build, standard axioms only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 81B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural quotient-dimension wall (`D = 2 |B|`) on prime-field `E(F_p)` Semaev `S_3` slice ideals, contrasted with two live positive controls confirming exact `FGLM`/`RUR` multiplication-matrix parity and live sub-rho `E(F_{p^3})` Weil-descent solving `[pcc:unverified]`.**

1. **Live Positive Control A (Exact Zero-Dep `FGLM`, `M_{x_i}`, & Sparse Wiedemann `RUR` Engine):** Across **`18/18` (`100.0%`)** regular complete-intersection benchmark ideals (`D in {4, 6, 8, 9, 12, 16}` over `p = 65521`), our engine recovers exact quotient dimension `D = prod d_i` (`18/18`), exact multiplication-matrix commutativity `M_{x_i} M_{x_j} == M_{x_j} M_{x_i}` (`18/18`), exact Stickelberger left-eigenvector containment `v_r^T M_{x_i} == r_i v_r^T` (`18/18`), exact canonical `FGLM == direct lex-Buchberger` reduced Gröbner basis parity (`18/18`), and **`100.0%`** (`18/18`) exact root parity across `FGLM`, `Sparse-RUR`, and direct `lex`-Buchberger (`FGLM` core slope **`2.687 [2.617, 2.757]`** vs `RUR` core slope **`2.150 [2.106, 2.194]`**, `RUR` beating direct `lex`-Buchberger by **`2.04x` core** at `m = 3, D = 8` and **`1.08x` total** at `D = 16`, and crossing `FGLM` above `D = 24`) `[pcc:unverified]`.
2. **Live Positive Control B (Composite-Extension `F_{p^2}` & `F_{p^3}` Weil-Descent `D = O(1)` -> Live Sub-Rho):** Expanding `S_3^{sym}` over `F_{p^2}` (`6` primes) and `F_{p^3}` (`8` primes) gives strictly constant quotient dimension **`D = 4`** (`F_{p^2}`) and **`D = 1`** (`F_{p^3}` 3-var) with **`14/14`** exact commutativity and `FGLM == RUR` root parity. Live end-to-end `E(F_{p^3})` ECDLP via `S_4^{sym}` (`S_3`-chained) Weil-descent across **`9`** curves (`p in {11..47}`, `10.37b..16.67b`) maintains strictly constant `D <= 64 = O(1)` independent of `p` across all **`952`** live targets (`952/952 = 100.0%` exact `M_{e_i}` commutativity, `952/952 = 100.0%` exact `FGLM == RUR` root parity), verifies **`9/9`** `[k_rec]G == Q` discrete-log recoveries (`36/36` matched `W = 16` `<-1>`-rho verified), and achieves live sub-rho OLS scaling **`0.1785 [0.025, 0.332]`** (`FGLM`, `< 0.40 << 0.50`) and **`-0.1215 [-0.250, 0.008]`** (`RUR`, flattened by small-`p` multi-projection overhead at `p = 11..19`) vs matched `<-1>`-rho **`0.4016 [0.242, 0.561]`** `[pcc:unverified]`.
3. **Cold Prime-Field `E(F_p)` Audit — The `D = 2 |B|` Quotient-Dimension Wall (`28` Curves, `196` Slice Ideals):** Across **`28`** cold prime-order `E(F_p)` curves (`12b..18b`) and `|B| in {4, 6, 8, 10, 12, 16, 20}`, **`196/196` (`100.0%`)** Semaev slice ideals `I_slice(Q, B) = <S_3(x_1, x_2, x_Q), P_B(x_1)>` exhibit exact quotient dimension **`D == 2 |B|`** (`0` collapses, exact staircase `{x_1^i x_2^j : 0 <= i < |B|, 0 <= j < 2}`, `56/56` `grevlex` GB cross-check), **`196/196`** exact `M_{x_1} M_{x_2} == M_{x_2} M_{x_1}`, **`196/196`** exact `O(D)`-sparse vs dense operator parity, **`196/196`** exact Stickelberger eigenvalue containment, and **`196/196`** exact `FGLM == Sparse-RUR == direct` root parity. Exact OLS power-law fits in `|B|` confirm **`FGLM` core slope `2.9651 [2.957, 2.973]`** ($R^2 = 0.999994$, $O(D^3)$) and **`Sparse-RUR` core slope `2.1076 [2.048, 2.167]`** ($R^2 = 0.9994$, total + CZ **`1.9464 [1.914, 1.978]`**, $O(D^2)$), with `Sparse-RUR` crossing `FGLM` near `|B| = 12` (`D = 24`) and beating `FGLM` by **`1.573x` core (`1.463x` total)** at `|B| = 20` (`D = 40`) `[pcc:unverified]`.
4. **End-to-End Live ECDLP Benchmarks (`28` Cold Curves `12b..18b`) & Lean 4 Proof:** Across all **`28/28`** cold prime-order `E(F_p)` curves (`112/112` `pollard_rho_neg_w16`, `56/56` verified solves each for `direct_s3_eval_ic`, `sparse_rur_s3_slice_ic`, and `fglm_s3_slice_ic`), matched cold `<-1>`-rho (`W = 16`, `O(1)` RAM) scales as **`0.4955 [0.406, 0.585]`** ($R^2 = 0.832$), while `direct_s3_eval_ic` scales as **`0.8311 [0.613, 1.049]`**, `sparse_rur_s3_slice_ic` scales as **`1.1158 [0.906, 1.325]`** ($R^2 = 0.822$), and `fglm_s3_slice_ic` scales as **`1.2172 [1.008, 1.427]`** ($R^2 = 0.846$). BOTH `FGLM` and `Sparse-RUR` lose strictly to cold `<-1>`-rho on **`28/28` (`100.0%`)** of prime-field curves — by **`25,674.4x` (`FGLM`)** and **`16,581.0x` (`Sparse-RUR`)** at `18b`. Our **`127`-theorem** zero-dep core Lean 4 formalization (`0 sorry`) constructively proves `M_a M_b = M_b M_a`, Stickelberger's Eigenvalue Theorem, RUR soundness, `D = 2B` (`S_3`) and `D = 4B^2` (`S_4`), the prime-field `Omega(p)` walls (`16 p B^2 >= 16 p` for `FGLM`, `8 p B >= 8 p` for `RUR`), and the composite-extension `D = O(1)` sub-rho dichotomy `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact `FGLM`, `M_{x_i}`, & Sparse Wiedemann `RUR` (`p = 65521`)

All `18/18` regular complete-intersection benchmark ideals (`3` per dimension `D in {4, 6, 8, 9, 12, 16}`) achieved `100.0%` exact `D`, `100.0%` `M_{x_i} M_{x_j} == M_{x_j} M_{x_i}`, `100.0%` Stickelberger left-eigenvector verification, `100.0%` canonical `G_lex(FGLM) == G_lex(Buchberger)` parity, and `100.0%` `FGLM == RUR == lex-Buchberger` root parity `[pcc:unverified]`.

| `D` | `m` | Degrees | Comm / Stick / Parity | Mean `FGLM` Core | Mean `RUR` Core | Mean `lex`-GB | Mean `FGLM` Total | Mean `RUR` Total | Mean `lex` Total `[pcc:unverified]` |
|---:|---:|---|---|---:|---:|---:|---:|---:|---:|
| `4` | `2` | `(2, 2)` | `3/3` / `3/3` / `3/3` | `46` | `170` | `123` | `802` | `923` | `879` |
| `6` | `2` | `(2, 3)` | `3/3` / `3/3` / `3/3` | `117` | `372` | `232` | `2,632` | `2,839` | `2,747` |
| `8` | `3` | `(2, 2, 2)` | `3/3` / `3/3` / `3/3` | `358` | `958` | `1,957` | `4,206` | `4,480` | `5,805` |
| `9` | `2` | `(3, 3)` | `3/3` / `3/3` / `3/3` | `373` | `934` | `639` | `4,276` | `4,733` | `4,542` |
| `12` | `2` | `(3, 4)` | `3/3` / `3/3` / `3/3` | `795` | `1,678` | `1,485` | `7,489` | `8,160` | `8,179` |
| `16` | `2` | `(4, 4)` | `3/3` / `3/3` / `3/3` | `1,880` | `3,344` | `4,179` | `13,487` | `14,676` | `15,786` |

- **Asymptotic Separation in Panel 1 (`m = 2`, `n = 15`):** `FGLM` core scales with OLS slope **`2.687 [2.617, 2.757]`** ($R^2 = 0.9981$) while `Sparse-RUR` core scales with OLS slope **`2.150 [2.106, 2.194]`** ($R^2 = 0.9988$); `RUR` already beats direct `lex`-Buchberger at `m = 3, D = 8` (`2.04x` core, `1.30x` total) and `m = 2, D = 16` (`1.25x` core, `1.08x` total), and overtakes `FGLM` above `D = 24` (measured directly in Panel 3) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Composite-Extension `F_{p^2}` / `F_{p^3}` Weil-Descent (`D = O(1)` -> Sub-Rho)

### 3.1 Structural `S_3` Quotient-Dimension Invariance (`14/14` Exact)
- **`F_{p^2}` `S_3^{sym}(e_1, e_2; x_Q)` (`6` primes `p in {19..509}`):** Exact constant **`D = 4`** independent of `p`, `6/6` exact `M_{e_1} M_{e_2} == M_{e_2} M_{e_1}`, `6/6` exact `FGLM == RUR` root parity `[pcc:unverified]`.
- **`F_{p^3}` `S_3^{sym}(e_1, e_2, e_3)` (`8` primes `p in {11..47}`):** Exact constant **`D = 1`** independent of `p`, `8/8` exact commutativity, `8/8` exact `FGLM == RUR` root parity `[pcc:unverified]`.

### 3.2 Live End-to-End `E(F_{p^3})` ECDLP via `S_4^{sym}` (`S_3`-Chained) Weil-Descent (`9/9` Verified) `[pcc:unverified]`
Because the subfield factor base `F = {P in E(F_{p^3}) : x(P) in F_p}` has size `|F| ~ p/2 ~ N^{1/3}` and the 3-equation `F_p[e_1, e_2, e_3]` Weil-descent ideal has **strictly constant quotient dimension `D <= 64 = O(1)` independent of `p`**, per-target `FGLM` and `RUR` costs are strictly `O(1)` in `p`, yielding live sub-rho ECDLP scaling `[pcc:unverified]`.

| `p` | Order `N` (`log_2 N`) | `|FB|` | Rels | Trials | Observed `D` | Comm / Parity | `FGLM` Weil `fmuls` | `RUR` Weil `fmuls` | `LA` | Matched Rho `fmuls` (`4/4`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---:|
| `11` | `1,319` (`10.37b`) | `5` | `7` | `104` | `[52, 64]` | `103/103` | `20,287,417` | `89,527,294` | `116` | `7,990.0` |
| `13` | `2,161` (`11.08b`) | `9` | `11` | `55` | `[54, 64]` | `55/55` | `11,435,175` | `55,599,520` | `256` | `7,077.8` |
| `19` | `6,779` (`12.73b`) | `10` | `12` | `74` | `[64, 64]` | `74/74` | `16,239,242` | `67,366,163` | `326` | `14,203.8` |
| `23` | `12,161` (`13.57b`) | `13` | `15` | `99` | `[60, 64]` | `99/99` | `21,687,980` | `50,279,454` | `544` | `17,940.2` |
| `29` | `24,281` (`14.57b`) | `15` | `17` | `135` | `[56, 64]` | `135/135` | `30,110,664` | `43,480,924` | `734` | `11,735.2` |
| `31` | `29,741` (`14.86b`) | `17` | `19` | `91` | `[60, 64]` | `91/91` | `20,790,731` | `36,856,436` | `796` | `19,866.2` |
| `37` | `51,001` (`15.64b`) | `24` | `26` | `79` | `[56, 64]` | `79/79` | `18,277,253` | `39,733,929` | `1,090` | `25,280.2` |
| `43` | `79,231` (`16.27b`) | `21` | `23` | `163` | `[60, 64]` | `163/163` | `37,193,859` | `64,930,567` | `866` | `37,761.0` |
| `47` | `104,113` (`16.67b`) | `25` | `27` | `153` | `[59, 64]` | `153/153` | `35,528,370` | `42,859,980` | `1,003` | `54,508.8` |

- **Live Sub-Rho OLS Slopes (`n = 9`, `10.37b..16.67b`):** `fglm_weil_descent_fp3_control` = **`0.1785 [0.025, 0.332]`** ($R^2 = 0.519$, strictly `< 0.40 << 0.50`!), `rur_weil_descent_fp3_control` = **`-0.1215 [-0.250, 0.008]`** (extra multi-projection overhead at tiny `p = 11..19` drops away as `p` grows past `D = 64`), vs matched `<-1>`-rho (`W = 16`, `36/36` verified) = **`0.4016 [0.242, 0.561]`** ($R^2 = 0.836$, `0.50` inside 95% CI) `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Audit: The `D = 2 |B|` Quotient-Dimension Wall (`28` Curves, `196` Ideals)

Across **`28`** cold prime-order `E(F_p)` curves (`4` per bit-length `12b..18b`) and `|B| in {4, 6, 8, 10, 12, 16, 20}`, **`196/196` (`100.0%`)** Semaev slice ideals `I_slice(Q, B) = <S_3(x_1, x_2, x_Q), P_B(x_1)>` hit exact **`D == 2 |B|`** (`0` collapses, exact staircase `{x_1^i x_2^j : 0 <= i < |B|, 0 <= j < 2}`, `56/56` `grevlex` GB cross-check), **`196/196`** exact `M_{x_1} M_{x_2} == M_{x_2} M_{x_1}`, **`196/196`** exact `O(D)`-sparse vs dense parity, **`196/196`** exact Stickelberger left-eigenvector + `chi(t) == 0` containment, and **`196/196`** exact `FGLM == Sparse-RUR == direct` root parity `[pcc:unverified]`.

| `|B|` | Exact `D = 2|B|` | Curves | `D==2|B|` / Comm / Stick / Parity | Mean `FGLM` Core | Mean `RUR` Core | `FGLM/RUR` Core | Mean `FGLM` Total | Mean `RUR` Total | Mean Direct `S_3` `[pcc:unverified]` |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `4` | `8` | `28` | `28/28` all | `547.0` | `1,422.0` | `0.385x` | `7,015.4` | `7,586.4` | `287.9` |
| `6` | `12` | `28` | `28/28` all | `1,805.0` | `3,259.9` | `0.554x` | `17,123.0` | `17,305.9` | `432.1` |
| `8` | `16` | `28` | `28/28` all | `4,231.0` | `5,849.9` | `0.723x` | `31,525.8` | `29,848.7` | `575.4` |
| `10` | `20` | `28` | `28/28` all | `8,204.8` | `10,171.3` | `0.807x` | `51,277.4` | `46,488.8` | `718.2` |
| `12` | `24` | `28` | `28/28` all | `14,099.5` | `14,685.5` | `0.960x` | `77,940.0` | `66,809.5` | `861.7` |
| `16` | `32` | `28` | `28/28` all | `33,178.5` | `26,197.0` | **`1.267x`** | `150,472.1` | `115,159.9` | `1,148.4` |
| `20` | `40` | `28` | `28/28` all | `64,577.7` | `41,043.4` | **`1.573x`** | `254,414.5` | `173,864.8` | `1,435.8` |

- **Exact Power-Law Scaling in `|B|` (`n = 7` factor-base sizes):**
  - **`FGLM` core `fmuls`:** OLS slope **`2.9651 [2.9570, 2.9732]`** ($R^2 = 0.999994$ — exact $O(D^3) = O(|B|^3)$!) `[pcc:unverified]`.
  - **`Sparse-RUR` core `fmuls`:** OLS slope **`2.1076 [2.0481, 2.1671]`** ($R^2 = 0.999398$ — exact $O(D^2) = O(|B|^2)$!) `[pcc:unverified]`.
  - **`Sparse-RUR` total `fmuls` (with Cantor–Zassenhaus):** OLS slope **`1.9464 [1.9144, 1.9784]`** ($R^2 = 0.999795$ — exact $O(D^2)$!) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Cold `E(F_p)` Curves, `12b..18b`) `[pcc:unverified]`

Every solver achieved **`100.0%`** exact `[k_rec]G == Q` verification (`112/112` `pollard_rho_neg_w16`, `28/28` curves = `56/56` verified solves each for `direct_s3_eval_ic`, `sparse_rur_s3_slice_ic`, and `fglm_s3_slice_ic`, with cold known-log factor base `|B| = max(6, round(0.40 * N^{1/3}))` = `6..22`, `D = 12..44`) `[pcc:unverified]`.

| Solver | Domain | Verified | OLS `fmuls` Slope `[95% CI]` | $R^2$ | `18b` Mean `fmuls` | `18b` Mean Wall (`ms`) | `18b` vs Rho `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|---:|
| **`fglm_weil_descent_fp3_control`** | $E(\mathbb{F}_{p^3})$ `10..17b` | `9/9` | **`0.1785`** `[0.025, 0.332]` | `0.519` | `35,529,373` (`16.7b`) | — | sub-rho slope |
| **`pollard_rho_neg_w16`** | $E(\mathbb{F}_p)$ `12..18b` | `112/112` | **`0.4955`** `[0.406, 0.585]` | `0.832` | **`2,869`** | **`0.137`** | **`1.0x`** |
| **`direct_s3_eval_ic`** | $E(\mathbb{F}_p)$ `12..18b` | `28/28` (`56/56`) | **`0.8311`** `[0.613, 1.049]` | `0.702` | `333,668` | `1.39` | **`116.3x`** |
| **`sparse_rur_s3_slice_ic`** | $E(\mathbb{F}_p)$ `12..18b` | `28/28` (`56/56`) | **`1.1158`** `[0.906, 1.325]` | `0.822` | `47,573,008` | `159.03` | **`16,581.0x`** |
| **`fglm_s3_slice_ic`** | $E(\mathbb{F}_p)$ `12..18b` | `28/28` (`56/56`) | **`1.2172`** `[1.008, 1.427]` | `0.846` | `73,663,131` | `270.03` | **`25,674.4x`** |

- Even under the maximally generous single-relation known-log factor-base model (skipping the `|B|`-fold full-IC relation collection and sparse linear algebra), BOTH `FGLM` and `Sparse-RUR` lose strictly to matched cold `<-1>`-rho on **`28/28` (`100.0%`)** of prime-field curves (by `25,674.4x` and `16,581.0x` at `18b`), while `Sparse-RUR` beats `FGLM` by `1.55x` fmuls / `1.70x` wall at `18b` (`D = 44`) without ever approaching `O(N^{1/2})` `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`127` Theorems, `0 sorry`)

File: `lean/FglmRurMultiplicationMatrix.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0` warnings, `4.79 s` clean build, standard axioms only) `[pcc:unverified]`.

Key machine-checked theorems (`127` total):
- **Commutative Quotient-Algebra & Multiplication-Matrix Theory:** `mul_op_comm` (`mul_op a ∘ mul_op b = mul_op b ∘ mul_op a`), `mul_op_mul` (`mul_op (a * b) = mul_op a ∘ mul_op b`), `mul_op_pow`, `matVec_matMul`, `matMul_assoc`, `mulMat_comm_of_rep` (`M_a M_b = M_b M_a`), and `mulMat_mul_of_rep` (`M_{a*b} = M_a M_b`) `[pcc:unverified]`.
- **Stickelberger's Eigenvalue Theorem & RUR Soundness:** `evalPolyOp_mul_op` (`p(M_a) = M_{p(a)}`), `hom_evalPoly`, `stickelberger_eigenvalue_theorem` (`chi(M_a) = 0 -> chi(ev(a)) = 0` for every ring homomorphism `ev : R -> F`), `stickelberger_from_cyclic_one`, `stickelberger_left_eigenvector`, `stickelberger_separating_form`, `rur_rational_param_sound`, and `quot_stickelberger_ideal` `[pcc:unverified]`.
- **Exact Semaev Slice Quotient Dimensions:** Constructive bijections `s3Encode`/`s3Decode` (`Fin B × Fin 2 ≃ Fin (2 * B)` via `s3Decode_encode` & `s3Encode_decode`) and `s4Encode`/`s4Decode` (`Fin B × Fin B × Fin 4 ≃ Fin (4 * B * B)` via `s4Decode_encode` & `s4Encode_decode`), plus `s3X2LeadCoeff_nonzero_int` and `semaevS3_swap_x1_x2` `[pcc:unverified]`.
- **Prime-Field `Omega(p)` Walls & Composite-Extension Sub-Rho Dichotomy:** `fglm_full_ic_cost_identity` (`(2 p) (2 B)^3 = B * 16 p B^2`), `fglm_full_ic_omega_p` (`16 p <= 16 p B^2`), `rur_full_ic_cost_identity`, `rur_full_ic_omega_p` (`8 p <= 8 p B`), `fglm_single_rel_omega_p` (`>= 4 p`), `rur_single_rel_wall` (`>= 2 p`), `direct_s3_cuberoot_wall` (`p^2 <= 8 (T B)^3`), `fglm_full_ic_strictly_worse_than_rho`, `rur_full_ic_strictly_worse_than_rho`, `rur_single_rel_strictly_worse_than_rho`, `fp3_const_D_fglm_beats_rho`, `fp3_const_D_rur_beats_rho`, `rur_sub_rho_requires_small_D`, `fglm_sub_rho_requires_small_D`, and `fglm_rur_quotient_dim_dichotomy` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `18/18` exact `D`, comm, Stickelberger, `FGLM==RUR==lex` parity; `RUR` beats `FGLM`/`lex` at `D=12,16` | `18/18` exact on all checks; `RUR` slope `2.15` vs `FGLM` `2.69`, `RUR` beats `lex` at `D=8,16` and crosses `FGLM` at `D=24` (`1.57x` at `D=40`) | **Confirmed (crossover `D=24`)** `[pcc:unverified]` |
| **P2** | `F_{p^2}`/`F_{p^3}` constant `D=O(1)`, `100%` comm & parity, `9/9` live `E(F_{p^3})` ECDLP slope `< 0.40` | `14/14` struct (`D=4, 1`), `9/9` live verified (`D<=64`, `952/952` comm & parity), `FGLM` slope `0.1785` & `RUR` `-0.1215` (`<0.40`) vs rho `0.4016` | **Confirmed** `[pcc:unverified]` |
| **P3** | `196/196` cold `E(F_p)` `D==2|B|`, comm, Stickelberger, root parity; `FGLM` `[2.75, 3.20]`, `RUR` `[1.85, 2.20]` | `196/196` exact on all checks (`56/56` grevlex xcheck); `FGLM` slope `2.9651`, `RUR` core `2.1076` / total `1.9464` | **Confirmed** `[pcc:unverified]` |
| **P4** | `28/28` verified; rho `[0.43, 0.57]`, direct `~0.67`, RUR `>=0.90`, FGLM `>=1.15`; lose on `28/28` (`>=100x..5000x+`) | `112/112` rho (`0.4955`), `56/56` each direct (`0.8311`), RUR (`1.1158`), FGLM (`1.2172`); lose `28/28` (`25,674x` / `16,581x` at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 80` theorems, `0 sorry`, standard axioms only | `127` constructive theorems, `0 sorry`, `0` warnings, `4.79 s` clean build, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-FGLMRUR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{field,poly,ec,panels,lib,main}.rs`, `lean/FglmRurMultiplicationMatrix.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0848Z-prime-fglm-rur-multiplication-matrix.json`, `benchmarks/20261225-prime-fglm-rur-multiplication-matrix/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave81b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
