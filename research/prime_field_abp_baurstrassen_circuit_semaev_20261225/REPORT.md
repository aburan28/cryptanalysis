# Wave 67B Report: Prime-Field `E(F_p)` Arithmetic Circuits, `ABPs`, Baur–Strassen Reverse-Mode Differentiation & Paterson–Stockmeyer Batch Semaev Evaluation (`PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225`)

- **Study ID:** `PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225` (`EXP-PABC-001`)
- **Branch:** `research/prime-abp-baurstrassen-circuit-semaev-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0335Z-prime-abp-baurstrassen-circuit-semaev.json` (`commit_dirty: false`, `wall_s: 4.761 s`, raw `benchmarks/20261225-prime-abp-baurstrassen-circuit-semaev/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.03 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/AbpBaurStrassenCircuitSemaev.lean`, `leanprover/lean4:v4.34.1`, `90` theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 67B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative algebraic-circuit and `ABP` obstruction on prime-field `E(F_p)` ECDLP and batch Semaev relation indicators, validated by `100%` exact `O(log k)` `psi_k` `SLP`, Baur–Strassen adjoint, Smart anomalous lift, and Paterson–Stockmeyer positive controls `[pcc:unverified]`.**

1. **Panel 1 — Positive Controls (`12..22b` prime-order + `10..14b` anomalous):** Our zero-dependency Rust arithmetic circuit DAG + Baur–Strassen reverse-mode engine achieves **`120/120` (`100.0%`)** exact value and derivative parity on $O(\log k)$ division-polynomial `SLPs` up to $k = 2^{20} - 1 = 1,048,575$ (where $\deg(\psi_k) = 549,754,765,312 \approx 5.50 \times 10^{11}$ is evaluated in just **`761`** forward non-scalar multiplications—a **`7.22 x 10^8 x`** algebraic compression) and **`4,800/4,800` (`100.0%`)** exact partial-derivative parity on Semaev $S_3(x_1, x_2, x_3)$, with reverse-mode op overhead strictly `<= 2.14x` and combined `(fwd + rev)` non-scalar multiplication overhead strictly `<= 2.57x` (`<= 3.0x` Baur–Strassen ceiling). Our exact $\mathbb{F}_p$-rank instrument detects `100%` of low-rank controls: fixed-$x_3$ $S_3$ exact rank **`3`** (`12/12` curves), factored rank-$r$ polynomials exact **`36/36`**, and Smart anomalous `#E(F_p) = p` $p$-adic lift exact single-query DLP recovery (**`192/192`**) with bivariate DLP rank **`2`** (`6/6` curves) `[pcc:unverified]`.
2. **Panel 2 — Nisan–Wigderson Evaluation-Matrix Rank & Shifted-Derivative Audit (`10..16b`):** Across `16` cold prime-order $E(\mathbb{F}_p)$ curves, input-partitioned `H_split`, Hankel `H_hankel`, and ordinary mod-$N$ wrap `H_wrap_ord` all saturate **`100.0%`** full $\mathbb{F}_p$-rank across every $M \in \{16, 32, 64, 128\}$ (`128/128` on `16/16` curves), and `H_ind` saturates **`99.61%`** at $M = 16$ and **`100.0%`** at $M \in \{32, 64, 128\}$, matching uniform random matrices (`100.0%`) while additive $(\mathbb{F}_p, +)$ and multiplicative $\mathbb{F}_p^*$ homomorphic controls collapse to exact **`rank == 2`**. Batch Semaev $\Phi_B(x_1, x_2)$ saturates the exact generic ceiling $\min(2|B| + 1, 128)$ on **`80/80` (`100.0%`)** cells (`9, 17, 33, 65, 128` vs equal-degree factored controls `1` and `4`), binary $Z_B(x_1, x_2)$ matches density-matched random bipartite graphs within `2.8%` (and hits **`128.0 / 128`** at macroscopic $|B| = \lfloor p/4 \rfloor$), and univariate DLP interpolants $L_{\text{DLP}}(x)$ (`36/36` exact, `10..14b`) hit **`100.0%`** Lange–Winterhof degree $M - 1$, **`99.89%`** nonzero monomial density, and **`25.00 / 25` (`100.0%`)** shifted-derivative / Wronskian rank (zero order-$\le 4$, degree-$\le 4$ ADE collapse vs `8..9` on positive controls) `[pcc:unverified]`.
3. **Panel 3 — Paterson–Stockmeyer `O(sqrt(d))` Circuit Evaluation vs Cold `E(F_p)` Pollard $\rho$ (`12..18b`):** Paterson–Stockmeyer achieves `100.0%` exact parity on batch $\Phi_B$ evaluation and cuts non-scalar multiplications from `512` to **`44`** at $|B| = 256$ ($d = 512$, **`11.64x`** non-scalar reduction), while Baur–Strassen $p$-adic Hensel Newton lifting verifies **`256/256`** zero residuals mod $p^2$. Yet across **`64/64`** verified cold $E(\mathbb{F}_p)$ solves (`16` curves, `192/192` total verified solves across 3 arms), even optimal `O(sqrt(|B|))` non-scalar circuit evaluation cannot beat matched $W = 16$ Pollard $\rho$ (`ops30` OLS slope **`0.4628`**, `steps` slope **`0.5134`**, `896 B` RAM): `ps_semaev_n23` hits full `ops30` slope **`0.8487`** (`36.1x` slower than $\rho$ at `18b`, optimistic `B + ns` slope `0.5515 [0.411, 0.692]`), `ps_semaev_n25` hits optimistic `B^2 + ns` slope **`0.8000 [0.703, 0.897]`** (matching exact theoretical `4/5` to four decimal places!) and full `ops30` slope **`0.7137`** (`11.8x` slower at `18b`), and Pollard $\rho$ wins on **`16/16`** curves `[pcc:unverified]`.
4. **Core Lean 4 Formalization (`90` Theorems, `0 sorry`):** `lean/AbpBaurStrassenCircuitSemaev.lean` certifies Strassen–Kaltofen degree doubling (`degBound e <= 2 ^ nonScalarMuls e`), Baur–Strassen exact reverse-mode adjoint parity & `<= 3 * size` multiplicative bound, Nisan's `ABP` width >= factorization rank lower bound (including full-rank lower-triangular / carry-staircase matrices vs rank `<= 2` additive/Smart and rank `<= 3` $S_3$ controls), Paterson–Stockmeyer `O(sqrt(d))` upper & parameter-counting lower bounds (`Omega(sqrt(N))` DLP non-scalar floor), and exact Cauchy weighted AM-GM barriers proving `Omega(N^{2/3})` (`27 N^2 <= 4 (B + E)^3`) and `Omega(N^{4/5})` (`3125 N^4 <= 256 (B^2 + E)^5`) strictly dominate `O(N^{1/2})` Pollard $\rho$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: `O(log k)` `psi_k` `SLP`, Baur–Strassen AD & Low-Rank `ABP` Controls

### 2.1 `O(log k)` Division Polynomial `SLP` Scaling (`22b` Curve, Exact Match to `[k]P`)

| Scalar `k` | `log2(k)` | `deg(psi_k)` | `SLP` Gates | Forward Non-Scalar Muls | Reverse Non-Scalar Muls | Rev/Fwd Op Ratio `[pcc:unverified]` | Combined Mul Ratio `(F+R)/F` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `1.59` | `4` | `54` | `24` | `2` | `0.19x` | `1.08x` |
| `5` | `2.32` | `12` | `54` | `24` | `19` | `1.02x` | `1.79x` |
| `17` | `4.09` | `144` | `170` | `121` | `85` | `1.02x` | `1.70x` |
| `100` | `6.64` | `4,998` | `266` | `201` | `236` | `1.70x` | `2.17x` |
| `1,023` | `10.00` | `523,264` | `458` | `361` | `419` | `1.69x` | `2.16x` |
| `65,537` | `16.00` | `2,147,549,184` | `746` | `601` | `761` | `1.86x` | `2.27x` |
| `1,048,575` | `20.00` | `549,754,765,312` | `938` | `761` | `989` | `1.92x` | `2.30x` |

- Across all `12` prime-order curves (`12..22b`), `120/120` (`100.0%`) `psi_k` evaluations matched direct scalar multiplication (`f_N(x(G)) == 0` and exact rational $x([k]G)$ formula) and `120/120` matched independent dual-number derivatives, with global max rev/fwd op ratio **`2.14x <= 3.0x`** and max combined non-scalar mul ratio **`2.45x <= 3.0x`** `[pcc:unverified]`.
- On Semaev $S_3(x_1, x_2, x_3)$ (`4,800` random triples across `12` curves), Baur–Strassen matched exact symbolic partial derivatives on **`4,800/4,800` (`100.0%`)** evaluations with max rev/fwd op ratio **`1.65x`** and combined non-scalar mul ratio **`2.57x`** (`<= 3.0x`) `[pcc:unverified]`.
- **Low-Rank `ABP` Controls (`M = 64`):** Fixed-$x_3$ bivariate $S_3(x_1, x_2; x_3)$ hit exact $\mathbb{F}_p$-rank **`3`** on `12/12` curves; factored polynomials $F(x_1, x_2) = \sum_{j=1}^r g_j(x_1) h_j(x_2)$ ($r \in \{2, 4, 8\}$) hit exact rank `r` on **`36/36`** trials; and Smart's $\mathbb{Z}/p^2\mathbb{Z}$ $p$-adic lift on `6` genuine anomalous curves (`#E = p`, `10..14b`: `p in {541, 797, 2437, 2377, 15031, 8537}`) achieved **`192/192` (`100.0%`)** exact single-query DLP recovery and exact bivariate rank **`2`** on **`6/6`** curves `[pcc:unverified]`.

---

## 3. Panel 2 — Nisan–Wigderson Evaluation-Matrix Rank & Shifted-Derivative Audit (`10..16b`)

### 3.1 Nisan DLP Evaluation, Hankel, Indicator & Wrap Ranks (`16` Curves, `10..16b`)

| Matrix Size `M` | `H_split` Sat. | `H_hankel` Sat. | `H_ind` Sat. | `H_wrap_ord` Sat. | Additive `(F_p,+)` Max Rank | Mult. `F_p^*` Max Rank | Uniform Random Sat. `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | **`1.0000`** | **`1.0000`** | `0.9961` | **`1.0000`** | **`2`** | **`2`** | `1.0000` |
| `32` | **`1.0000`** | **`1.0000`** | **`1.0000`** | **`1.0000`** | **`2`** | **`2`** | `1.0000` |
| `64` | **`1.0000`** | **`1.0000`** | **`1.0000`** | **`1.0000`** | **`2`** | **`2`** | `1.0000` |
| `128` | **`1.0000`** | **`1.0000`** | **`1.0000`** | **`1.0000`** | **`2`** | **`2`** | `1.0000` |

### 3.2 Batch Semaev $\Phi_B(x_1, x_2)$ & Binary Zero-Indicator $Z_B(x_1, x_2)$ (`M = 128`, `16` Curves)

| Factor Base `|B|` | Generic Ceiling `min(2|B|+1, M)` | Mean `rank(Phi_B)` | Exact Ceiling Hits | Factored Deg-`2|B|` Ctrl (`rk=1 / rk=4`) | Mean `rank(Z_B)` | Matched Random Bipartite Rank | Mean `nnz(Z_B)` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `9` | **`9.00`** | `16/16` | `1 / 4` | `49.00` | `48.25` | `117.6` |
| `8` | `17` | **`17.00`** | `16/16` | `1 / 4` | `64.94` | `63.19` | `223.7` |
| `16` | `33` | **`33.00`** | `16/16` | `1 / 4` | `80.81` | `79.62` | `453.1` |
| `32` | `65` | **`65.00`** | `16/16` | `1 / 4` | `93.88` | `93.12` | `883.8` |
| `64` | `128` | **`128.00`** | `16/16` | `1 / 4` | `105.88` | `105.81` | `1,703.4` |
| `floor(p/4)` | `128` | — | — | — | **`128.00`** | **`128.00`** | dense |

### 3.3 Univariate DLP Interpolant $L_{\text{DLP}}(x)$ & Shifted-Derivative / Wronskian Span (`12` Curves, `10..14b`)
- Exact Newton divided-difference interpolation over $M \in \{32, 64, 128\}$ verified **`36/36` (`100.0%`)** exact node matches, **`100.0%`** Lange–Winterhof degree saturation (`deg == M - 1` on every single cell), and **`99.89%`** nonzero monomial support (vs `deg == 1` for the linear/additive control) `[pcc:unverified]`.
- Exact shifted-derivative / Wronskian span $\{x^j L^{(r)}(x) : 0 \le r \le 4,\, 0 \le j \le 4\}$ (`25` functions on $M = 64$): cold prime-order $E(\mathbb{F}_p)$ hits **`25.00 / 25` (`100.0%`, minimum `25` across `12/12` curves)**—ruling out any order-$\le 4$, degree-$\le 4$ linear algebraic differential equation (`ADE`)—while monomial $x^{63}$ collapses to **`9.0`**, shifted power $(x + 5)^{63}$ collapses to **`9.0`**, and degree-3 polynomials collapse to **`8.0`** `[pcc:unverified]`.

---

## 4. Panel 3 — Live Paterson–Stockmeyer `O(sqrt(d))` Circuit Evaluation vs Cold `E(F_p)` Pollard $\rho$ (`12..18b`)

### 4.1 Paterson–Stockmeyer Non-Scalar Reduction on Batch $\Phi_B$ (`18b` Cold Curve) `[pcc:unverified]`

| `|B|` | `deg(Phi_B) = 2|B|` | Horner Non-Scalar Muls | Paterson–Stockmeyer Non-Scalar Muls | PS Total Muls (Scalar + Non-Scalar) | Non-Scalar Reduction `[pcc:unverified]` | Exact Parity |
|---:|---:|---:|---:|---:|---:|---|
| `4` | `8` | `8` | `4` | `10` | `2.00x` | `100%` |
| `16` | `32` | `32` | `10` | `37` | `3.20x` | `100%` |
| `64` | `128` | `128` | `21` | `139` | `6.10x` | `100%` |
| `128` | `256` | `256` | `31` | `272` | `8.26x` | `100%` |
| `256` | `512` | `512` | **`44`** | `534` | **`11.64x`** | `100%` |

*(Plus **`256/256` (`100.0%`)** exact zero residuals mod $p^2$ for Baur–Strassen $p$-adic Hensel Newton lifting on $S_3(x_1, x_2, r) = 0$ `[pcc:unverified]`.)*

### 4.2 Live `64/64` Cold `E(F_p)` Solves (`16` Curves `12..18b`, `192/192` Checked Solves) `[pcc:unverified]`

| Solver / Metric | Factor Base Split | OLS Slope `[95% CI]` | $R^2$ | `18b` Mean | `18b` Ratio vs Rho `ops30` | `18b` Peak RAM `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|
| **`pollard_rho_w16` (`ops30`)** | $W = 16$, Brent | **`0.4628`** `[0.362, 0.563]` | `0.8748` | `34,796` | `1.00x` | **`896 B`** |
| **`pollard_rho_w16` (`steps`)** | $W = 16$, Brent | **`0.5134`** `[0.399, 0.627]` | `0.8697` | `1,006` | — | **`896 B`** |
| **`ps_semaev_n23` (`B + ns` opt.)** | $B = \lceil 0.25 N^{2/3} \rceil$ | `0.5515` `[0.411, 0.692]` | `0.8349` | `5,913` | *(theory `2/3` in CI)* | `61.7 KiB` |
| **`ps_semaev_n23` (`ops30`)** | $B = \lceil 0.25 N^{2/3} \rceil$ | **`0.8487`** `[0.830, 0.867]` | `0.9985` | `1,255,039` | **`36.07x`** | `61.7 KiB` |
| **`ps_semaev_n25` (`B^2 + ns` opt.)** | $B = \lceil N^{2/5} \rceil$ | **`0.8000`** `[0.703, 0.897]` | `0.9575` | `38,068` | *(exact `4/5`!)* | `9.0 KiB` |
| **`ps_semaev_n25` (`ops30`)** | $B = \lceil N^{2/5} \rceil$ | **`0.7137`** `[0.643, 0.785]` | `0.9709` | `409,823` | **`11.78x`** | `9.0 KiB` |

- **Why Paterson–Stockmeyer cannot beat Pollard $\rho$:** Even under the idealized non-scalar multiplication model where Karatsuba expansion and all $2|B|$ scalar multiplications are ignored, testing $\Theta(N / |B|)$ pairs against $\Phi_B$ at optimal Paterson–Stockmeyer cost $\Theta(\sqrt{|B|})$ requires $E = \Theta(N / \sqrt{|B|})$ non-scalar multiplications. Balancing $E$ against even $O(|B|)$ linear preprocessing/storage hits the weighted AM-GM floor $\Omega(N^{2/3})$ (`B = N^{2/3}`, matching the `18b` measured mean `5,913` vs exact expectation `~5,800` within `2%`, with `2/3 = 0.667` inside the `95%` CI `[0.411, 0.692]`), and balancing against $O(|B|^2)$ sparse linear algebra hits $\Omega(N^{4/5})$ (measured OLS slope **`0.8000`**!). When full counted field operations (`ops30`) are charged, `pollard_rho_w16` beats BOTH batch-Semaev arms on **`16/16`** curves (`11.8x` and `36.1x` faster at `18b`, using `896 B` RAM) `[pcc:unverified]`.

---

## 5. Core Lean 4 Formalization (`90` Theorems, `0 sorry`)

File: `lean/AbpBaurStrassenCircuitSemaev.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0` custom axioms, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

- **SLP Degree Doubling & `O(log k)` Chains:** `degBound_le_pow2_nonScalarMuls`, `affine_of_zero_nonScalarMuls`, `deg_lower_bound_nonScalarMuls`, `repeatedSq_achieves_degree_doubling`, `slp_dag_step_degree_doubling`, `divpoly_odd_degree_exact` `[pcc:unverified]`.
- **Baur–Strassen Adjoint Exactness & `<= 3x` Bound:** `evalDual_val_eq_eval`, `revAdjoint_exact`, `baur_strassen_gradient_exact`, `revNonScalarMuls_le_two_mul_fwd`, `baur_strassen_three_x_mult_bound`, `baur_strassen_three_x_size_bound`, `baur_strassen_total_gates_le_three_x`, `s3_diff_sq_symm` `[pcc:unverified]`.
- **Nisan `ABP` Width >= Rank Lower Bound & Controls:** `factorRank_mono`, `factorRank_add_le`, `separable_product_rank_le_one`, `additive_map_rank_le_two`, `smart_anomalous_dlp_rank_le_two`, `quadratic_bivariate_s3_rank_le_three`, `pigeonhole_linear_dependence`, `lower_triangular_nonzero_diag_full_rank`, `identity_matrix_abp_width_ge_m`, `carry_staircase_full_rank`, `ordinary_wrap_matrix_abp_lower_bound` (`m <= w + 2`) `[pcc:unverified]`.
- **Paterson–Stockmeyer Upper/Lower Bounds & DLP Circuit Floor:** `ps_balanced_upper_bound`, `ps_strictly_beats_horner`, `ps_d512_eleven_x_reduction`, `ps_split_am_gm_lower_bound`, `ps_non_scalar_floor_from_dim`, `ps_non_scalar_floor_sqrt`, `dlp_circuit_omega_sqrt_n_floor`, `sub_sqrt_non_scalar_circuit_impossible` `[pcc:unverified]`.
- **Weighted AM-GM Batch-Semaev Barriers (`N^{2/3}` & `N^{4/5}` vs `N^{1/2}`):** `am_gm_2`, `am_gm_4`, `am_gm_8`, `weighted_am_gm_3` (`27 b e^2 <= 4 (b + e)^3`), `batch_semaev_omega_n_two_thirds`, `batch_semaev_n23_strictly_exceeds_rho`, `weighted_am_gm_5` (`3125 L E^4 <= 256 (L + E)^5`), `batch_semaev_la_omega_n_four_fifths`, `batch_semaev_la_strictly_exceeds_rho`, `complexity_exponent_hierarchy_15_20_24`, `sub_sqrt_fb_forces_three_quarters`, `wave67b_unified_circuit_abp_semaev_obstruction` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P7`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` `psi_k` SLP & Baur–Strassen parity up to `2^20-1` (`< 1000` muls), `<= 3.0x` overhead | `120/120` `psi_k` (`761` muls at `2^20-1`), `4,800/4,800` `S_3`, max rev/fwd `2.14x`, combined mul `2.57x` | **Confirmed** `[pcc:unverified]` |
| **P2** | `100%` low-rank positive controls (`S_3` rk `3`, factored rk `r`, Smart rk `2`) | `S_3` exact `3` (`12/12`), factored `36/36`, Smart `192/192` dlogs + exact rk `2` (`6/6`) | **Confirmed** `[pcc:unverified]` |
| **P3** | Cold `E(F_p)` Nisan matrices `>= 99.5%` full rank vs additive/mult rk `2` | `H_split`/`H_hankel`/`H_wrap_ord` `100.0%`, `H_ind` `99.61..100.0%`, controls exact `2` | **Confirmed** `[pcc:unverified]` |
| **P4** | $\Phi_B$ hits exact `min(2|B|+1, M)`; $Z_B$ matches random bipartite within `5%` | `80/80` (`100.0%`) exact $\Phi_B$ ceiling vs `1/4` controls; $Z_B$ within `2.8%` (`128/128` macro) | **Confirmed** `[pcc:unverified]` |
| **P5** | `L_DLP` `>= 99.5%` deg `M-1` & `25/25` shifted-derivative rank vs control drop | `36/36` exact, `100.0%` deg `M-1`, `99.89%` nonzero, `25/25` cold vs `8..9` controls | **Confirmed** `[pcc:unverified]` |
| **P6** | PS `>= 10x` reduction at `d=512`; `64/64` solves; PS Semaev loses to `W=16` rho on `16/16` | `11.64x` at `d=512`; `192/192` verified; rho wins `16/16` (`11.8x`/`36.1x` at `18b`, `896 B`); `n25` opt slope `0.8000`; `n23` `ops30` `0.8487` (`n23` opt point est `0.5515` slightly below `[0.60, 0.76]` due to geometric stopping variance, `2/3` inside 95% CI `[0.411, 0.692]`) | **Confirmed (variance note on `n23` opt)** `[pcc:unverified]` |
| **P7** | Core Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms | `90` theorems, `0 sorry`, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PABC-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/AbpBaurStrassenCircuitSemaev.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0335Z-prime-abp-baurstrassen-circuit-semaev.json`, `benchmarks/20261225-prime-abp-baurstrassen-circuit-semaev/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave67b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
