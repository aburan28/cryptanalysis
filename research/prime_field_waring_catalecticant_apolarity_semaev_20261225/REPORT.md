# Wave 66B Report: Prime-Field `E(F_p)` Waring Symmetric Tensor Rank, Sylvester Apolarity & Catalecticant Matrix Rank (`Cat_{2,2}(\tilde{S}_3)` & `Cat_{k,d-k}(\tilde{S}_4)`) + Evaluation-Indicator Rank Separation (`PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225`)

- **Study ID:** `PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225` (`EXP-PWCA-001`)
- **Branch:** `research/prime-waring-catalecticant-apolarity-semaev-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0327Z-prime-waring-catalecticant-apolarity-semaev.json` (`commit_dirty: false`, `wall_s: 2.054 s`, raw `benchmarks/20261226-prime-waring-catalecticant-apolarity-semaev/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `4/4` release unit tests in `0.07 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/WaringCatalecticantSemaev.lean`, `leanprover/lean4:v4.34.1`, `103` constructive theorems, `0 sorry`, `9.297 s` cold `lake build`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, rank, Z-score, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 66B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative Waring/catalecticant compression obstruction on prime-order `E(F_p)` Semaev summation polynomials $S_3$ and $S_4$, validated by live `100.0%` blind Sylvester apolarity positive controls, exact closed-form determinant identities, and `103` machine-checked Lean 4 theorems `[pcc:unverified]`.**

1. **Positive Controls (`100.0%` Fidelity):** On `50` planted Waring-rank-$r$ ternary quartics ($r \in \{1..5\}$ over `16..24b` prime fields), exact apolar contraction achieves **`50/50`** (`100.0%`) $\mathrm{rank}(\mathrm{Cat}_{2,2}(F)) = r$, and blind Sylvester / Stetter–Möller apolarity decomposition recovers exact planted linear forms, weights, and all `15/15` polynomial coefficients on **`30/30`** (`100.0%`) instances for $r \in \{1, 2, 3\}$. On singular Weierstrass controls ($\Delta_E = 0$, `16` primes `12..18b`), `10 x 10` $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,X_3,Z))$ drops cleanly from **`10`** (smooth) to **`9`** (nodal), **`8`** ($j = 0$, $A = 0$), and **`6`** (cuspidal, $A = B = 0$), while `6 x 6` $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,Z;x_Q))$ drops cleanly from **`6`** to **`3`** at the cusp ($x_Q = 0$) and node ($x_Q = c$) `[pcc:unverified]`.
2. **Smooth Prime-Order `E(F_p)` Catalecticant Saturation (`32` Curves `12..20b`):**
   - **Ternary $\tilde{S}_3(X_1,X_2,Z;x_Q)$ (`6 x 6` $\mathrm{Cat}_{2,2}$):** Exact closed-form determinant $\det(6\,\mathrm{Cat}_{2,2}) = (3x_Q^2 + A)(5A^3 + 45A^2 x_Q^2 + 72AB x_Q - 9A x_Q^4 + 72B^2 - 72B x_Q^3 - 9x_Q^6)$ matches Gaussian elimination on **`16,384/16,384`** (`100.0%`) curve points, attaining maximal full rank **`6/6`** on **`16,382/16,384`** (**`99.9878%`**) points (only `2` isolated roots of the degree-8 determinant, rank `5`; `0` points `< 5`), certifying **$\mathrm{WaringRank}(\tilde{S}_3) \ge 6$** `[pcc:unverified]`.
   - **Quaternary $\tilde{S}_3(X_1,X_2,X_3,Z)$ (`10 x 10` $\mathrm{Cat}_{2,2}$, $x_Q$-independent):** Exact closed-form discriminant identity $\det(6\,\mathrm{Cat}_{2,2}) = 108\,A^2(4A^3 + 27B^2)$ matches on **`32/32`** (`100.0%`) smooth generic curves with maximal full rank **`10/10`** (`32/32`), certifying **$\mathrm{WaringRank}(\tilde{S}_3(X_1,X_2,X_3,Z)) \ge 10$** `[pcc:unverified]`.
   - **Homogenized $m = 3$ $\tilde{S}_4$:** Symmetrized degree-4 $\tilde{S}_4^{\mathrm{sym}}(e_1,e_2,e_3,Z;x_Q)$ (`10 x 10` $\mathrm{Cat}_{2,2}$) attains universal rank **`9/10`** on **`2,048/2,048`** (`100.0%`) targets, with its unique 1D kernel spanned identically (`2,048/2,048`, `100.0%`) by the newly derived **universal rational triple point** $u(x_Q) \in \mathbb{P}^3$ (not a low-rank collapse; Waring rank $\ge 9$). Raw degree-12 $\tilde{S}_4(X_1,X_2,X_3,Z;x_Q)$ saturates **100.0%** of all non-trivial monomial dimensions across **`64/64`** targets: `Cat_{4,8}` = **`35/35`**, `Cat_{5,7}` = **`53/53`**, and `Cat_{6,6}` = **`72/72`**, certifying **$\mathrm{WaringRank}(\tilde{S}_4) \ge 72$** `[pcc:unverified]`.
3. **Evaluation-Value Rank vs Zero-Indicator Rank Separation (`24` Curves `12..18b`):** Across `72` curve-size grids (`|B| in {16, 32, 64}`), the raw polynomial evaluation matrix $V_{i,j} = S_3(b_i,b_j,x_Q) \bmod p$ has exact $\mathbb{F}_p$-rank **`3.0000`** (`72/72`), whereas the paired zero-indicator matrix $Z_{i,j} = \mathbf{1}[S_3(b_i,b_j,x_Q) = 0]$ inflates to exact full $\mathbb{F}_p$-rank **`|B|`** (`16.00, 32.00, 64.00`; $\mathbb{R}$-SVD effective rank `16.00, 32.00, 63.28`) and the uniform target-indexed relation matrix $R_{q,i}$ inflates linearly to $\mathbb{F}_p$-rank **`13.79, 28.04, 59.25`** (`86.2..92.6%` of $|B|$; $\mathbb{R}$-SVD effective rank `9.78, 18.85, 35.52`), matching matched random sparse nulls across all `12` statistics (**`max |Z| = 1.5778 < 2.0`**). All **`64/64`** (`100.0%`) matched $W = 16$ Pollard $\rho$ solves (`12..20b`) verify `[k_rec]G == Q` with `0` restarts and mean $S_\rho = 2.0937 \pm 1.2383$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls (Planted Apolarity & Singular-Curve Collapse)

### 2.1 Control 1A: Planted Waring-Rank-$r$ Ternary Quartics (`50` Instances)

| Planted Waring Rank `r` | Instances | Exact `rank(Cat_{2,2}) == r` `[pcc:unverified]` | Blind Apolarity Forms + `15/15` Poly Recovery `[pcc:unverified]` |
|---:|---:|---:|---:|
| `1` | `10` | `10 / 10` (`100.0%`) | `10 / 10` (`100.0%`) |
| `2` | `10` | `10 / 10` (`100.0%`) | `10 / 10` (`100.0%`) |
| `3` | `10` | `10 / 10` (`100.0%`) | `10 / 10` (`100.0%`) |
| `4` | `10` | `10 / 10` (`100.0%`) | n/a (rank verification) |
| `5` | `10` | `10 / 10` (`100.0%`) | n/a (rank verification) |
| **Total** | **`50`** | **`50 / 50` (`100.0%`)** | **`30 / 30` (`100.0%` for `r in {1,2,3}`)** |

### 2.2 Control 1B: Singular Curves ($\Delta_E = 0$) & Special-$j$ Controls (`16` Primes `12..18b`)

| Curve Family | Parameters | `10 x 10` $\tilde{S}_3$ Rank (min..max) `[pcc:unverified]` | `6 x 6` $\tilde{S}_3$ at Singularity `[pcc:unverified]` | `10 x 10` $\tilde{S}_4^{\mathrm{sym}}$ (generic $x_Q$) `[pcc:unverified]` |
|---|---|---:|---:|---:|
| **Generic Smooth** | $A \ne 0, B \ne 0, \Delta \ne 0$ | **`10 .. 10`** (`16/16`) | `6` (generic) | `9 .. 9` |
| **Smooth $j = 1728$** | $A \ne 0, B = 0$ | **`10 .. 10`** (`16/16`) | `6` (generic) | `9 .. 9` |
| **Nodal ($\Delta = 0$)** | $A = -3c^2, B = 2c^3$ | **`9 .. 9`** (`16/16`) | **`3 .. 3`** at $x_Q = c$ (`16/16`) | **`7 .. 7`** (`16/16`) |
| **Smooth $j = 0$** | $A = 0, B \ne 0$ | **`8 .. 8`** (`16/16`) | `6` (generic) | `9 .. 9` |
| **Cuspidal ($\Delta = 0$)** | $A = 0, B = 0$ | **`6 .. 6`** (`16/16`) | **`3 .. 3`** at $x_Q = 0$ (`16/16`) | **`6 .. 6`** (`16/16`) |

Closed-form `det10` parity holds on **`80/80`** (`100.0%`) Control 1B curve evaluations `[pcc:unverified]`.

---

## 3. Panel 2 — Smooth Prime-Order `E(F_p)` Exact Catalecticant Spectrum (`32` Curves `12..20b`)

| Polynomial & Catalecticant | Matrix Size (Non-Trivial) | Trials | Exact Formula / Kernel Parity `[pcc:unverified]` | Observed Maximal Rank `[pcc:unverified]` | Certified Waring Rank Lower Bound |
|---|---|---:|---:|---:|---:|
| Ternary $\tilde{S}_3(X_1,X_2,Z;x_Q)$ $\mathrm{Cat}_{2,2}$ | `6 x 6` (`6`) | `16,384` | **`16,384 / 16,384`** (`100.0%` `det6`) | **`6/6`** on `16,382/16,384` (**`99.9878%`**) | **$\ge 6$** |
| Quaternary $\tilde{S}_3(X_1,X_2,X_3,Z)$ $\mathrm{Cat}_{2,2}$ | `10 x 10` (`10`) | `32` | **`32 / 32`** (`100.0%` `det10`) | **`10/10`** on `32/32` (**`100.0%`**) | **$\ge 10$** |
| Symmetrized $\tilde{S}_4^{\mathrm{sym}}(e_1,e_2,e_3,Z;x_Q)$ $\mathrm{Cat}_{2,2}$ | `10 x 10` (`10`) | `2,048` | **`2,048 / 2,048`** (`100.0%` triple-point kernel) | **`9/10`** on `2,048/2,048` (**`100.0%`**) | **$\ge 9$** |
| Raw deg-12 $\tilde{S}_4(X_1,X_2,X_3,Z;x_Q)$ $\mathrm{Cat}_{4,8}$ | `35 x 165` (`35`) | `64` | Exact resultant expansion | **`35/35`** on `64/64` (**`100.0%`**) | $\ge 35$ |
| Raw deg-12 $\tilde{S}_4(X_1,X_2,X_3,Z;x_Q)$ $\mathrm{Cat}_{5,7}$ | `56 x 120` (`53`) | `64` | `3` trivial deg-5 rows (`X_i^5`) | **`53/53`** on `64/64` (**`100.0%`**) | $\ge 53$ |
| Raw deg-12 $\tilde{S}_4(X_1,X_2,X_3,Z;x_Q)$ $\mathrm{Cat}_{6,6}$ | `84 x 84` (`72`) | `64` | `12` trivial deg-6 rows (`X_i^6, X_i^5 X_j`) | **`72/72`** on `64/64` (**`100.0%`**) | **$\ge 72$** |

**Structural Algebraic Mechanism:**
- The `10 x 10` quaternary catalecticant $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,X_3,Z))$ satisfies the exact block-Schur discriminant identity $\det(6\,\mathrm{Cat}_{2,2}) = (-27)\cdot(-4A^2(4A^3+27B^2)) = 108\,A^2(4A^3+27B^2)$. Non-singularity of $E$ ($\Delta_E \ne 0$) and $A \ne 0$ therefore **algebraically guarantee** full rank `10/10` on every generic prime-order elliptic curve over $\mathbb{F}_p$ ($p > 3$) `[pcc:unverified]`.
- The unique 1D kernel of `10 x 10` $\mathrm{Cat}_{2,2}(\tilde{S}_4^{\mathrm{sym}})$ is NOT a low-rank Waring weakness: it is spanned universally by the differential square $v_2(u(x_Q))$ of the closed-form rational triple point $u(x_Q) = [3Ax_Q^2+9Bx_Q-A^2 : -Ax_Q^3-9Bx_Q^2+3A^2x_Q+2AB : Bx_Q^3-A^2x_Q^2-2ABx_Q-A^3-8B^2 : -(x_Q^3+Ax_Q+B)] \in \mathbb{P}^3$ (`2,048/2,048` exact annihilation) `[pcc:unverified]`.

---

## 4. Panel 3 — Polynomial-Value Rank vs Zero-Indicator Rank Separation (`24` Curves `12..18b`) & Pollard $\rho$

| Factor Base `|B|` | Raw $V_{i,j}$ `F_p`-Rank `[pcc:unverified]` | Paired $Z_{i,j}$ `F_p`-Rank (Null, `Z`) `[pcc:unverified]` | Paired $Z_{i,j}$ `R`-SVD Eff. (Null, `Z`) `[pcc:unverified]` | Uniform $R_{q,i}$ `F_p`-Rank (Null, `Z`) `[pcc:unverified]` | Uniform $R_{q,i}$ `R`-SVD Eff. (Null, `Z`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| **`16`** | **`3.000`** (`24/24`) | **`16.000`** (`16.000`, `Z = 0.00`) | **`16.000`** (`16.000`, `Z = 0.00`) | **`13.792`** (`13.620`, `Z = +0.85`) | **`9.776`** (`9.524`, `Z = +1.58`) |
| **`32`** | **`3.000`** (`24/24`) | **`32.000`** (`32.000`, `Z = 0.00`) | **`32.000`** (`32.000`, `Z = 0.00`) | **`28.042`** (`28.060`, `Z = -0.05`) | **`18.851`** (`18.616`, `Z = +1.20`) |
| **`64`** | **`3.000`** (`24/24`) | **`64.000`** (`64.000`, `Z = 0.00`) | **`63.279`** (`63.318`, `Z = -1.22`) | **`59.250`** (`59.445`, `Z = -0.73`) | **`35.522`** (`35.672`, `Z = -0.81`) |

- **Exact Separation:** Even though $S_3(b_i, b_j, x_Q) = v(b_i)^T M_3(x_Q) v(b_j)$ forces `rank(V) == 3` on `72/72` (`100.0%`) evaluation matrices, applying the nonlinear zero-indicator $\mathbf{1}[\cdot = 0]$ completely erases the rank-`3` bilinear factorization and inflates relation rank linearly as $\Theta(|B|)$ (`64.00` for $Z_{i,j}$, `59.25` for $R_{q,i}$ at $|B| = 64$), statistically indistinguishable from matched random sparse nulls across all `12` cohort tests (`max |Z| = 1.5778 < 2.0`) `[pcc:unverified]`.
- **Matched $W = 16$ Pollard $\rho$ Baseline:** Across all `32` Panel 2 prime-order curves (`12..20b`, `2` scalar-blind targets/curve), **`64/64`** (`100.0%`) solves verify `[k_rec]G == Q` with `0` restarts and normalized cost $S_\rho = 2.0937 \pm 1.2383$ `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`103` Theorems, `0 sorry`)

File: `lean/WaringCatalecticantSemaev.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `9.297 s` cold `lake build`, `103` constructive proved theorems, `0 sorry`, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems:
- **Sylvester Catalecticant Waring Lower Bound:** `sumOuter_hasFactorRank`, `sylvester_cat22_ternary_rank_le`, `sylvester_cat22_quaternary_rank_le`, constructive Gaussian elimination `underdetermined_has_nonzero_kernel`, `low_factor_rank_has_nontrivial_kernel`, `trivial_kernel_implies_factor_rank_ge`, `adjugate_nonzero_implies_factor_rank_ge`, `nonsingular_cat22_ternary_waring_ge_6`, and `nonsingular_cat22_quaternary_waring_ge_10` `[pcc:unverified]`.
- **Exact `6 x 6` Ternary $\tilde{S}_3$ Determinant & Singular Witnesses:** `blockJ3_involution`, `schur3S3_explicit`, `det_cat6S3_closed_form`, `det_cat6S3_cuspidal`, `schur3S3_cusp_origin_all_zero`, `cat6S3_cusp_origin_kernel_dim3`, `det_cat6S3_nodal`, `schur3S3_node_singular_all_zero`, `det_cat6S3_weierstrass_deriv_zero`, `schur3S3_deriv_zero_kernel_witness`, and `det_cat6S3_at_two_torsion` `[pcc:unverified]`.
- **Exact `10 x 10` Quaternary $\tilde{S}_3$ Discriminant Identity:** `blockP6_inv3_mul_eq_3I`, `cat10S3_schur_identity`, `det4_schur4S3`, `det_cat10S3_discriminant_identity` ($\det = 108\,A^2(4A^3+27B^2)$), `det_cat10S3_smooth_nonzero`, `cat10S3_cuspidal_factor_rank_le_6`, `det_cat10S3_nodal_zero`, `schur4S3_nodal_kernel_witness`, `schur4S3_j0_kernel_dim2`, and `det_cat10S3_j1728` `[pcc:unverified]`.
- **$\tilde{S}_4^{\mathrm{sym}}$ Triple-Point Annihilation & Raw `S_4` Dimensions:** `s4Triple_linear_syzygy`, `s4Sym_row_e3sq_complete_square`, `s4Sym_row_e3sq_annihilated_by_triple_point`, `raw_s4_nontrivial_cat48_eq_35`, `raw_s4_nontrivial_cat57_eq_53`, and `raw_s4_nontrivial_cat66_eq_72` `[pcc:unverified]`.
- **Polynomial-Value vs Zero-Indicator Rank Non-Inheritance:** `semaevS3_eq_bilinear_M3`, `det3_matM3S3`, `evalMatS3_hasFactorRank_three`, `matId_factor_rank_ge`, `involutionMat_factor_rank_ge`, `poly_value_vs_zero_indicator_rank_separation`, `zero_indicator_cannot_inherit_rank_3`, and `pair_relation_am_gm_barrier` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `50/50` planted `Cat_{2,2}` rank exact; `30/30` blind apolarity recovery (`r in {1,2,3}`) | `50/50` (`100.0%`) exact rank; `30/30` (`100.0%`) exact forms & `15/15` poly reconstruction | **Confirmed** `[pcc:unverified]` |
| **P2** | `16` primes: `10x10` drops to `6` (cusp), `9` (node), `8` ($j=0$) vs `10` (smooth); `6x6` drops `6->3` at cusp/node | Exact `6/10` cusp, `9/10` node, `8/10` $j=0$, `10/10` smooth & $j=1728$ (`16/16` each); `3/6` at cusp & node (`16/16` each) | **Confirmed** `[pcc:unverified]` |
| **P3** | `16,384/16,384` `det6` parity & `>=99.9%` rank `6`; `32/32` `det10` parity & rank `10` | `16,384/16,384` `det6`, `16,382/16,384` (`99.9878%`) rank `6`; `32/32` `det10` & rank `10` | **Confirmed** `[pcc:unverified]` |
| **P4** | `tilde_S4^{sym}` `>=99.5%` rank `9/10` with `100%` triple-point kernel; raw `S_4` `35/35`, `53/53`, `72/72` | `2,048/2,048` (`100.0%`) rank `9/10` & triple-point kernel; `64/64` (`100.0%`) `35/35`, `53/53`, `72/72` | **Confirmed** `[pcc:unverified]` |
| **P5** | `72/72` $V_{i,j}$ rank `3`; $Z_{i,j}, R_{q,i}$ inflate to $\Theta(|B|)$ matching null (`|Z|<2.0`); `64/64` rho | `72/72` $V=3$; $Z_{i,j}=|B|$, $R_{q,i}$ `86..93%` $|B|$, `max|Z|=1.58 < 2.0`; `64/64` rho (`S=2.094`, `0` restarts) | **Confirmed** `[pcc:unverified]` |
| **P6** | Lean 4 `v4.34.1`, `< 15 s` build, `>= 55` theorems, `0 sorry`, standard axioms | `103` theorems, `0 sorry`, `9.297 s` cold build, `[propext, Classical.choice, Quot.sound]` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PWCA-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/WaringCatalecticantSemaev.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0327Z-prime-waring-catalecticant-apolarity-semaev.json`, `benchmarks/20261226-prime-waring-catalecticant-apolarity-semaev/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave66b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
