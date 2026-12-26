# Wave 87B Report: Projective Plane-Curve Interpolation (`d = 1, 2, 3`), Cayley–Bacharach Rigidity, & `Omega(p)` / Semaev `S_3` Wall on Prime-Field `E(F_p)` (`PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225`)

- **Study ID:** `PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225` (`EXP-PPCB-001`)
- **Branch:** `research/prime-cayley-bacharach-plane-curve-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1052Z-prime-cayley-bacharach-plane-curve.json` (`commit_dirty: false`, `wall_s: 3.788 s`, raw `benchmarks/20261225-prime-cayley-bacharach-plane-curve/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `4/4` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/CayleyBacharachPlaneCurveWall.lean`, `leanprover/lean4:v4.34.1`, `130` theorems, `0 sorry`, `1.74 s` clean build, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 87B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Negative prime-field obstruction confirmed across all five panels: higher-degree $\mathbb{P}^2$ plane-curve interpolation ($d = 2$ conics, $d = 3$ Cayley–Bacharach cubics, and $1$-parameter pencils) cannot break $O(\sqrt{N})$ on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.**

1. **Positive Controls Calibrated (`100.0%` Exact):** Across `28` prime-order curves (`12b..18b`), our zero-dependency $\mathbb{F}_p$ interpolation engine achieves **`2,800/2,800`** $d = 1$ secant-line checks ($P_1 + P_2 + P_3 = \mathcal{O}$), **`1,400/1,400`** $d = 2$ conic checks ($\sum_{i=1}^6 P_i = \mathcal{O}$, zero remainder mod $\prod_{i=1}^5 (x - x_i)$), **`560/560`** $d = 3$ cubic checks ($\sum_{i=1}^9 P_i = \mathcal{O}$), and **`560/560`** exact **Cayley–Bacharach $9$-point uniqueness** checks across independent cubics in the $2$-dimensional $8 \times 10$ $\mathbb{P}^2$ nullspace (`[pcc:unverified]`). On `12` small dense-FB curves (`9b..11b`, $|B| \approx p/4$), geometric relation harvesting + exact $\mathbb{F}_N$ linear algebra recovers **`12/12`** exact `[k_rec]G == Q` solves for ALL THREE degrees `d in {1, 2, 3}` (**`36/36`**, `100.0%`) `[pcc:unverified]`.
2. **Degree-Invariant `1`-Residual Hit Rate & `2`-Residual Pencil `S_3` Equivalence:** Across **`84,000`** cold `1`-residual interpolations (`28,000` per degree $d \in \{1, 2, 3\}$), empirical hit probabilities match uniform $|B|/p$ with **zero smoothness boost**: `obs/thy = 1.0217` ($Z = +0.925$) for $d = 1$, `0.9994` ($Z = -0.039$) for $d = 2$, and `1.0263` ($Z = +1.123$) for $d = 3$ (`max |Z| = 1.123 < 2.0`), while per-trial cost escalates **`11.2x`** (`368.9 ops30`) for conics and **`23.3x`** (`768.9 ops30`) for cubics over secant lines (`33.0 ops30`) `[pcc:unverified]`. Across **`112,000`** $1$-parameter pencil trials ($d \in \{2, 3\}$), **`2,800/2,800`** (`100.0%`) split pairs satisfy exact $P_a(t) + P_b(t) = -Q_{\text{fixed}}$ and $S_3(x_a, x_b, x_{\text{sum}}) = 0$, with unconditional hit rates matching exact $S_3$ density $(|B|/p)^2 / 2$ (`1.0133`, $Z = +0.374$ for $d = 2$; `0.9618`, $Z = -1.071$ for $d = 3$) `[pcc:unverified]`.
3. **Sparse $\mathbb{F}_N$ Linear-Algebra Density & `2`-Core Lock-In:** At matched dimension (`M = 128`, `R / M = 0.85` across `28` curves), moving from $d = 1$ to $d = 2, 3$ inflates row weight strictly **`3.0 -> 6.0 -> 9.0`** nonzeros/row and drives `2`-core column survival from **`12.81%`** ($d = 1$) to **`95.79%`** ($d = 2$) and **`99.61%`** ($d = 3$), eliminating singleton peeling `[pcc:unverified]`.
4. **End-to-End Cold ECDLP Wall (`28` Curves `12b..18b`):** `pollard_rho_w16_neg` (**`112/112`** verified, **`768 B`** $O(1)$ RAM, OLS `fmul_eq` slope **`0.4962 [0.424, 0.583]`**) beats all three plane-curve IC solvers on **`28/28`** curves, with strict ordering `pollard_rho_w16_neg < line_d1_ic < conic_d2_ic < cubic_d3_cayley_bacharach_ic` on **`28/28`** curves; at `18b`, $d = 1, 2, 3$ IC cost **`434.7x`**, **`1,292.6x`**, and **`2,799.3x`** more `ops30` than `<-1>`-Pollard $\rho$ (`OLS` slopes `0.9138`, `0.9783`, `0.9908`) `[pcc:unverified]`.
5. **Machine-Checked Formal Wall (Core Lean 4):** `lean/CayleyBacharachPlaneCurveWall.lean` proves **`130`** theorems (`0 sorry`) certifying the exact Bézout quotient dimension `monomialCount d - monomialCount (d - 3) = 3 * d`, abstract abelian-group Cayley–Bacharach uniqueness, exact $|B|$-cancellation `(|B| * p) / |B| = p > sqrt(p)`, `2`-residual pencil reduction to $S_3$ with $\Omega(p^{4/3})$ three-term AM-GM barrier, and strict $3d$ / $O(d^3)$ cost monotonicity `[pcc:unverified]`.

---

## 2. Panels 1 & 2 — Positive Controls (Exact $\mathbb{P}^2$ Interpolation & Dense-FB IC)

| Control Panel | Metric | Verified / Total | Rate | Per-Interp `ops30` `[pcc:unverified]` |
|---|---|---:|---:|---:|
| **Panel 1** (`28` curves `12b..18b`) | `d = 1` Secant Line ($P_1 + P_2 + P_3 = \mathcal{O}$) | `2,800 / 2,800` | `100.0%` | `33.00` |
| **Panel 1** (`28` curves `12b..18b`) | `d = 2` Conic ($5 \times 6$ nullspace, zero rem, $\sum_{i=1}^6 P_i = \mathcal{O}$) | `1,400 / 1,400` | `100.0%` | `368.99` |
| **Panel 1** (`28` curves `12b..18b`) | `d = 3` Cubic ($8 \times 9$ mod $E$, zero rem, $\sum_{i=1}^9 P_i = \mathcal{O}$) | `560 / 560` | `100.0%` | `768.92` |
| **Panel 1** (`28` curves `12b..18b`) | **Cayley–Bacharach `9`-Point Uniqueness** ($8 \times 10$ dim-2 nullspace) | `560 / 560` | `100.0%` | — |
| **Panel 2** (`12` curves `9b..11b`) | Dense-FB (`|B| ~ p/4`) `d = 1` / `d = 2` / `d = 3` `[k_rec]G == Q` | `12/12`, `12/12`, `12/12` (`36/36`) | `100.0%` | calibrated |

Every $d = 2$ conic and $d = 3$ cubic quotient interpolation satisfied exact polynomial division $R_d(x) = U_d(x)^2 - (x^3 + Ax + B) V_d(x)^2 \equiv 0 \pmod{\prod_{i=1}^{3d-1}(x - x_i)}$ with zero remainder, confirming Riemann–Roch rigidity ($\ell(3d\mathcal{O} - \sum_{i=1}^{3d-1} P_i) = 1$) without a single rank-deficiency failure `[pcc:unverified]`.

---

## 3. Panel 3 — Cold Prime-Field `E(F_p)` Structural Audit (`28` Curves `12b..18b`)

### 3.1 Panel 3A: Degree-Invariant `1`-Residual Hit Rate (`84,000` Trials, `|B| ~ p / 16`)

| Degree | Fixed Pts | Trials | Observed Hits | Expected (`|B|/p`) | `obs / thy` | Binomial `Z` | `fmul`/Trial | `ops30`/Trial `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`d = 1` Line** | `2` | `28,000` | `1,785` | `1,747.1` | **`1.0217`** | `+0.925` | `3.0` | **`33.0`** (`1.0x`) |
| **`d = 2` Conic** | `5` | `28,000` | `1,746` | `1,747.1` | **`0.9994`** | `-0.039` | `159.0` | **`368.9`** (`11.2x`) |
| **`d = 3` Cubic** | `8` | `28,000` | `1,793` | `1,747.1` | **`1.0263`** | `+1.123` | `468.9` | **`768.9`** (`23.3x`) |

### 3.2 Panel 3B: `2`-Residual Pencil `S_3` Equivalence (`112,000` Trials, `|B| ~ p / 6`)

| Pencil Degree | Fixed Pts | Trials | $\mathbb{F}_p$ Splits | `P_a+P_b == -Q` | `S_3 == 0` | `2`-Res Hits | Expected `(|B|/p)^2/2` | `obs / thy` | `Z` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`d = 2` Conic Pencil** | `4` | `56,000` | `28,075` | `1,400 / 1,400` | `1,400 / 1,400` | `787` | `776.6` | **`1.0133`** | `+0.374` |
| **`d = 3` Cubic Pencil** | `7` | `56,000` | `27,914` | `1,400 / 1,400` | `1,400 / 1,400` | `747` | `776.6` | **`0.9618`** | `-1.071` |

### 3.3 Panel 3C: Exact `3d` Row-Weight & `2`-Core LA Penalty (`M = 128`, `R / M = 0.85`, `28` Curves)

| Degree | Theoretical Weight `3d` | Measured Mean Weight | `2`-Core Column Survival | `2`-Core Row Survival `[pcc:unverified]` |
|---|---:|---:|---:|---:|
| **`d = 1` Secant Line** | `3` | **`3.0000`** | **`12.81%`** | **`12.85%`** |
| **`d = 2` Conic** | `6` | **`6.0000`** (`2.0x`) | **`95.79%`** | **`95.64%`** |
| **`d = 3` Cubic** | `9` | **`9.0000`** (`3.0x`) | **`99.61%`** | **`99.54%`** |

Because `R / M = 0.85` sits just above the `3`-uniform hypergraph `2`-core threshold ($c_3 \approx 0.8185$), $d = 1$ sheds `87.2%` of columns during singleton peeling, whereas $d = 2$ and $d = 3$ have average degrees `5.1` and `7.65`, locking `95.8%` and `99.6%` of columns into dense rigid `2`-cores with `2x` and `3x` higher row weight `[pcc:unverified]`.

---

## 4. Panel 4 — End-to-End Cold Benchmarks (`28` Curves `12b..18b`, `100%` Verified `[pcc:unverified]`)

In Panel 4, `conic_d2_ic` and `cubic_d3_cayley_bacharach_ic` were generously granted compact factor bases $M_{\text{fb}} = \max(36, \lceil 2 N^{1/3} \rceil)$ (minimizing LA cost), while `line_d1_ic` used $M_{\text{fb}} = \lceil 1.25 \sqrt{N} \rceil$ with sparse Lanczos / GE and adaptive expansion if the $3$-hypergraph saturated. Even with this compact-LA advantage for $d = 2, 3$, all three IC solvers hit the degree-independent $\Omega(p)$ harvest wall and lose on **`28/28`** curves `[pcc:unverified]`.

| Solver | Verified | `ops30` OLS Slope `[95% Boot CI]` | `ops30` $R^2$ | `fmul` Slope | `wall_ms` Slope | `18b` Mean `ops30` | `18b` vs Rho | `18b` Wall (`ms`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16_neg`** | **`112/112`** | **`0.4962`** `[0.424, 0.583]` | `0.8212` | `0.4979` | `0.3455` | **`30,004`** | **`1.0x`** | **`0.139`** (`768 B`) |
| **`line_d1_ic`** | **`28/28`** | **`0.9138`** `[0.806, 1.041]` | `0.9030` | `1.1683` | `0.9419` | `13,043,726` | **`434.7x`** | `44.46` |
| **`conic_d2_ic`** | **`28/28`** | **`0.9783`** `[0.952, 1.003]` | `0.9942` | `0.9765` | `1.0336` | `38,783,740` | **`1,292.6x`** | `115.24` |
| **`cubic_d3_cayley_bacharach_ic`** | **`28/28`** | **`0.9908`** `[0.953, 1.035]` | `0.9925` | `0.9902` | `1.0354` | `83,987,947` | **`2,799.3x`** | `199.95` |

- **Win rates (`28` cold curves `12b..18b`):** `pollard_rho_w16_neg` beats all three IC solvers on **`28/28`** curves (`100%`), and the strict ordering `pollard_rho_w16_neg < line_d1_ic < conic_d2_ic < cubic_d3_cayley_bacharach_ic` holds on **`28/28`** curves (`100%`) `[pcc:unverified]`.
- **Why `line_d1_ic` `fmul` slope (`1.1683`) slightly exceeds `1.0`:** For $d = 1$, sparse Lanczos over $M_{\text{fb}} \propto \sqrt{N}$ adds $O(M_{\text{fb}}^2) = O(N)$ pure multiplications alongside the $O(N)$ harvest inversions (`ops30` stays `0.9138`), whereas for $d = 2, 3$ the $\Omega(p)$ harvest completely dominates both `fmul` and `ops30` (`0.978` and `0.991`, $R^2 > 0.992$) `[pcc:unverified]`.

---

## 5. Panel 5 — Core Lean 4 Formalization (`130` Theorems, `0 sorry`)

File: `lean/CayleyBacharachPlaneCurveWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `1.74 s` clean build, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked results (`130` public theorems total):
- **Bézout / Riemann–Roch Plane-Curve Dimension (`28` theorems):** `two_mul_monomialCount`, `bezout_quotient_dim_ge3` ($\binom{d+2}{2} - \binom{d-1}{2} = 3d$ for all $d \ge 3$), `quotientDim_eq_three_mul` (`3d` for all $d \ge 1$), `uv_basis_count_eq_three_mul` ($\dim U + \dim V = 3d$), `resultantDeg_eq_three_mul` ($\max(2\deg U, 3 + 2\deg V) = 3d$), `interp_leaves_one_residual`, `pencil_leaves_two_residuals`, and `cubic_p2_nullspace_dim` (`10 - 8 = 2`) `[pcc:unverified]`.
- **Abstract Abelian-Group Cayley–Bacharach Rigidity (`27` theorems):** `cayley_bacharach_unique`, `cayley_bacharach_list_unique`, `cayley_bacharach_depends_only_on_sum`, `secant_d1_unique`, `conic_d2_unique`, `cubic_d3_cayley_bacharach_unique`, `residual_eq_neg_groupSum`, `relation_neg_invariant`, and `log_hom_annihilates_relation` `[pcc:unverified]`.
- **Degree-Independent `1`-Residual `Omega(p)` Harvest Wall (`22` theorems):** `harvest_trials_cancel` (`(B * p) / B = p`), `harvest_trials_independent_of_B`, `harvest_trials_gt_sqrt` ($s^2 \le p \land 2 \le p \implies s < (B p)/B$), `harvest_work_strict_mono_in_cost`, `degree_lift_no_trial_reduction`, and `d1_relation_availability_floor` (`3p <= 4 M^2`) `[pcc:unverified]`.
- **`2`-Residual Pencil Reduction to `S_3` & AM-GM Wall (`21` theorems):** `pencil_reduces_to_s3`, `pencil_sum_invariant`, `pencil_partner_unique`, `pencil_s3_degree_independent`, `semaevS3_symm_ab`, `am_gm_two_nat`, `pencil_exceeds_2p`, `am_gm_three_nat`, and `pencil_la_harvest_four_thirds_wall` ($27 p^4 \le (B^2 + 2h)^3$) `[pcc:unverified]`.
- **`3d` LA Row-Density & `O(d^3)` Cost Monotonicity (`32` theorems):** `rowWeight_strict_mono`, `conic_double_line_weight`, `cubic_triple_line_weight`, `interpCubicCost_strict_mono`, `sparseLaCost_strict_mono`, `totalPlaneCurveCost_ordering_d1_d2_d3`, and `master_plane_curve_obstruction_wall` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P7`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `2,800` lines, `1,400` conics, `560` cubics, `560` CB unique (`100%`) | `2,800/2,800`, `1,400/1,400`, `560/560`, `560/560` (`100.0%`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `12/12` dense-FB ECDLP recovery for `d = 1, 2, 3` (`36/36`) | `12/12`, `12/12`, `12/12` (`36/36`, `100.0%`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `84,000` `1`-res trials: `obs/thy in [0.95, 1.05]`, `max |Z| < 2.0`, rising ops | `1.022 / 0.999 / 1.026`, `max |Z| = 1.123`, `33.0 < 368.9 < 768.9` | **Confirmed** `[pcc:unverified]` |
| **P4** | `2,800/2,800` pencil `S_3 = 0`, rate `~(|B|/p)^2/2` (`[0.90, 1.10]`, `|Z| < 2.5`) | `2,800/2,800` exact, `1.013` (`Z=+0.37`) & `0.962` (`Z=-1.07`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Row weight `~3, ~6, ~9` and strictly rising `2`-core survival `d=1 < d=2 < d=3` | `3.00 / 6.00 / 9.00` nnz; `12.81% < 95.79% < 99.61%` survival | **Confirmed** `[pcc:unverified]` |
| **P6** | `112/112` rho (`[0.45, 0.55]`, `<2 KiB`), `28/28` IC (`[0.80, 1.10]`), `rho < d1 < d2 < d3` on `28/28` | `112/112` rho (`0.4962`, `768 B`), `28/28` each (`0.914, 0.978, 0.991`), `28/28` ordered | **Confirmed** `[pcc:unverified]` |
| **P7** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s`, standard axioms | `130` theorems, `0 sorry`, `1.74 s`, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PPCB-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/CayleyBacharachPlaneCurveWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1052Z-prime-cayley-bacharach-plane-curve.json`, `benchmarks/20261225-prime-cayley-bacharach-plane-curve/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave87b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
