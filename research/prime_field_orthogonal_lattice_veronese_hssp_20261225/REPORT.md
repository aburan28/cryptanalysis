# Wave 61D Report: Prime-Field `E(F_p)` Nguyen–Stern Orthogonal Lattices, Coordinate Subset-Sum LLL Decoupling & Veronese Riemann–Roch Kernel Audit (`PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225`)

- **Study ID:** `PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225` (`EXP-POLV-001`)
- **Branch:** `research/prime-orthogonal-lattice-veronese-hssp-20261225` (based on `548d30322e`)
- **Bench Record:** `benchmarks/records/20261226T0140Z-prime-orthogonal-lattice-veronese-hssp.json` (`commit_dirty: false`, `wall_s: 1.841 s`, raw `benchmarks/20261225-prime-orthogonal-lattice-veronese-hssp/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{bigint,lll,ec,lib,main}.rs`, exact arbitrary-precision Cohen Algorithm 2.6.7 integral LLL, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PrimeOrthogonalVeroneseHssp.lean`, `leanprover/lean4:v4.34.1`, `97` constructive theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 61D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural decoupling and negative obstruction on prime-order `E(F_p)` across orthogonal lattices, coordinate subset-sum LLL, and degree-`2`/`3` Veronese Riemann–Roch embeddings, validated against `100.0%` live positive controls `[pcc:unverified]`.**

1. **Panel 1 — Live Positive Controls (`100.0%` Exact Recovery):** Our exact arbitrary-precision integer Cohen LLL engine (`delta = 99/100`, zero floating-point Gram–Schmidt) achieves **`48/48` (`100.0%`)** exact Stage 1 integer orthogonality ($V C = 0$ over $\mathbb{Z}$) and **`48/48` (`100.0%`)** blind Stage 2 recovery of $(C, x)$ on Nguyen–Stern Hidden Subset Sum instances (`28..36b`, `n in {2, 3, 4}`, `m in {10, 12, 16}`, mean `0.241 ms`), **`48/48` (`100.0%`)** exact secret-key recovery on Kannan-embedded biased-nonce HNP (`24..32b`, `8..12` known MSBs, mean `3.193 ms`), and **`240/240` (`100.0%`)** exact detection (`0` false positives) of planted `E(F_p)` collinear triples via the $3 \times 3$ Veronese $(1, x, y)$ determinant `[pcc:unverified]`.
2. **Panel 2 — Prime-Order `E(F_p)` Coordinate Orthogonal-Lattice & Subset-Sum Decoupling (`24` Curves `16..28b`):** Across **`12,096`** exact LLL-reduced basis vectors (`6,048` from $L^\perp(x) \bmod p$ + `6,048` from joint $L^\perp(x, y) \bmod p$, `100.0%` verified orthogonal mod $p$ and `100.0%` verified `[s_v]G == R_v`), we observe **`0/12,096`** cold group-zero hits (`R_v == O`), exact null small-$x$ smoothness (`x(R_v) < p/16`: **`6.250%`** for $L^\perp(x)$ with `Z_null = 0.00`, `Z_rand = +0.72`; **`6.200%`** for $L^\perp(x, y)$ with `Z_null = -0.16`, `Z_rand = +0.23`), and uniform scalar residues $s_v \bmod N$ (KS $p = 0.956$ and $0.206$; $\chi^2_{15} = 5.78$ and $8.27$). Across **`1,380`** verified MITM ternary $x$-coordinate subset-sum hits ($v \in \{-1, 0, 1\}^{16}$) and **`653`** LLL subset-sum hits (`307` ternary), **`0/2,033` (`0.00%`)** transfer to $\sum v_i P_i = \pm Q$ `[pcc:unverified]`.
3. **Panel 3 — Veronese Riemann–Roch Embeddings & `64/64` Cold Solver Audit (`16` Curves `12..18b`):** Exact $\mathbb{F}_p$ Veronese determinants vanish on **`320/320` (`100.0%`)** planted `4`-point zero-sum tuples ($L(4\mathcal{O})$) and **`320/320` (`100.0%`)** planted `6`-point zero-sum tuples ($L(6\mathcal{O})$), versus **`0/320` (`0.0%`)** and **`0/320` (`0.0%`)** on random non-zero-sum tuples. Exact LLL on Veronese orthogonal lattices $L^\perp(\Phi_2)$ (`640` vectors) and $L^\perp(\Phi_3)$ (`768` vectors) yields `0` cold group-zero hits and null smoothness (`|Z| <= 1.96`). On **`64/64`** matched cold targets (`192/192` verified `[k_rec]G == Q`), `lll_filtered_ic` scales identically at $\Omega(N^{1/2})$ (OLS `ops30` slope **`0.554 [0.448, 0.660]`** vs **`0.542`** `pollard_rho_w16` and **`0.563`** `direct_ic`) while losing strictly on **`16/16`** curves (`64/64` targets in wall time, `62/64` in `ops30`), costing **`10.4x`** (`ops30`) / **`50.2x`** (`wall_ms`) more than `pollard_rho_w16` and **`14.6x`** / **`61.7x`** more than `direct_ic` at `18b` `[pcc:unverified]`.
4. **Panel 4 — Machine-Checked Core Lean 4 Formalization (`97` Theorems, `0 sorry`):** `lean/PrimeOrthogonalVeroneseHssp.lean` certifies Nguyen–Stern exact lifting, bidirectional Riemann–Roch collinearity, degree-`3` Veronese $L(6\mathcal{O})$ two-line embedding, short-Weierstrass coordinate non-additivity ($L^\perp(x) \not\subseteq L_E$, $L^\perp(x, y) \not\subseteq L_E$, $L_E \not\subseteq L^\perp(x)$), Minkowski volume hierarchy ($p < p^2 < p^4 < p^6$), and $\Omega(\sqrt{N})$ complexity preservation `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls (`100.0%` Exact Live Recovery)

| Control | Regime & Parameters | Exact Recovery (`[pcc:unverified]`) | Mean Gap / Quality | Mean Wall (`ms`) |
|---|---|---:|---:|---:|
| **1A: Nguyen–Stern HSSP** (`n=2, m=10`) | `16` primes (`28..34b`), blind `L^perp(a)` LLL + kernel | **`16/16`** S1 (`V C = 0` over `Z`), **`16/16`** S2 (`C, x`) | `10,488.8x` norm gap | `0.064` |
| **1A: Nguyen–Stern HSSP** (`n=3, m=12`) | `16` primes (`30..36b`), blind `L^perp(a)` LLL + kernel | **`16/16`** S1 (`V C = 0` over `Z`), **`16/16`** S2 (`C, x`) | `431.2x` norm gap | `0.197` |
| **1A: Nguyen–Stern HSSP** (`n=4, m=16`) | `16` primes (`32..36b`), blind `L^perp(a)` LLL + kernel | **`16/16`** S1 (`V C = 0` over `Z`), **`16/16`** S2 (`C, x`) | `53.4x` norm gap | `0.463` |
| **1B: Kannan-Embedding HNP** | `48` primes (`24..32b`), `8..12` known MSBs, `10` samples | **`48/48` (`100.0%`)** exact secret key `d` | exact `12D` SVP hit | `3.193` |
| **1C: Collinear Riemann–Roch** | `24` prime-order curves (`16..28b`), `10` trials/curve, `m=8` | **`240/240` (`100.0%`)** planted triples | `0` false positives | `< 0.01` |

These positive controls confirm that our zero-dependency arbitrary-precision Cohen LLL engine and exact $\mathbb{F}_p$ Veronese determinant routines recover hidden linear modular and geometric structure with **`100.0%`** fidelity `[pcc:unverified]`.

---

## 3. Panel 2 — Prime-Order `E(F_p)` Coordinate Orthogonal-Lattice & Subset-Sum Decoupling (`24` Curves `16..28b`)

### 3.1 Aggregate Decoupling Metrics (`12,096` Exact LLL Vectors vs Norm-Identical `v_rand`)

| Lattice Arm | Vectors (`Orth & Parity`) | Cold `R_v = O` (`Orth / Rand`) | Smooth `x < p/16` (`Orth`) | Smooth `x < p/16` (`Rand`) | `Z` vs Rand | `Z` vs `1/16` Null | Scalar `chi^2_15` (`Z_WH`) | Scalar KS `D` (`p`) | Mean `||v|| / det^(1/m)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`L^perp(x) mod p`** | `6,048 / 6,048` (`100%`) | **`0 / 0`** | `378` (**`6.250%`**) | `359` (`5.936%`) | `+0.722` | **`0.000`** | `5.783` (`-2.115`) | `0.0066` (**`0.956`**) | `1.244` |
| **`L^perp(x,y) mod p`** | `6,048 / 6,048` (`100%`) | **`0 / 0`** | `375` (**`6.200%`**) | `369` (`6.101%`) | `+0.227` | **`-0.159`** | `8.270` (`-1.357`) | `0.0137` (**`0.206`**) | `1.240` |

*(Note: for `L^perp(x)`, the `chi^2_15 = 5.783` is below the expected `df = 15`, yielding a negative Wilson–Hilferty `Z = -2.115` and right-tail uniformity `p > 0.98`, confirming absence of any scalar-residue clustering `[pcc:unverified]`.)*

### 3.2 Breakdown by Lattice Dimension `m in {6, 8, 12, 16}` (`[pcc:unverified]`)

| Dimension `m` | Vectors / Arm | `L^perp(x)` `||v|| / p^(1/m)` | `L^perp(x,y)` `||v|| / p^(2/m)` | `L^perp(x)` Smooth | `L^perp(x,y)` Smooth | `v_rand` Smooth | Cold `R_v = O` (`x / xy`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `6` | `864` | `1.109` | `1.109` | `6.250%` | `5.903%` | `5.440%` | `0 / 0` |
| `8` | `1,152` | `1.143` | `1.136` | `5.903%` | `6.510%` | `5.642%` | `0 / 0` |
| `12` | `1,728` | `1.235` | `1.234` | `5.556%` | `6.944%` | `6.134%` | `0 / 0` |
| `16` | `2,304` | `1.351` | `1.346` | `6.944%` | `5.599%` | `6.120%` | `0 / 0` |

### 3.3 Exact `x`-Coordinate Subset-Sum Transfer Audit (`24` Curves `16..28b`)

- **Exact MITM Ternary Subset-Sum (`m = 16`, `240` Targets):** Harvested **`1,380`** verified exact solutions $v \in \{-1, 0, 1\}^{16}$ satisfying $\sum_{i=1}^{16} v_i x(P_i) \equiv x(Q) \pmod p$; **`0/1,380` (`0.00%`)** transferred to $\sum_{i=1}^{16} v_i P_i = \pm Q$ in $E(\mathbb{F}_p)$ `[pcc:unverified]`.
- **Lagarias–Odlyzko LLL Subset-Sum (`m = 16`, `96` Trials):** Exact Cohen LLL produced **`653`** short coordinate hits $\sum v_i x(P_i) \equiv x(Q) \pmod p$ (of which **`307`** were strictly ternary $v_i \in \{-1, 0, 1\}$); **`0/653` (`0.00%`)** transferred to $\sum v_i P_i = \pm Q$ `[pcc:unverified]`.

---

## 4. Panel 3 — Veronese Riemann–Roch Embeddings & `64/64` Cold Solver Audit (`16` Curves `12..18b`)

### 4.1 Sub-panels 3A & 3B — Veronese Kernel Exactness vs Column-Orthogonal Decoupling

- **Sub-panel 3A (Exact Row-Kernel Determinant Characterization):**
  - Degree-2 `L(4O)` `(1, x, y, x^2)`: **`320/320` (`100.0%`)** planted zero-sum `4`-tuples have $\det_{\mathbb{F}_p}(M_4) = 0$ versus **`0/320` (`0.0%`)** random non-zero-sum `4`-tuples `[pcc:unverified]`.
  - Degree-3 `L(6O)` `(1, x, y, x^2, xy, x^3)`: **`320/320` (`100.0%`)** planted zero-sum `6`-tuples have $\det_{\mathbb{F}_p}(M_6) = 0$ versus **`0/320` (`0.0%`)** random non-zero-sum `6`-tuples `[pcc:unverified]`.
  - **Algebraic Distinction:** The Riemann–Roch determinant detects a **row** nullvector ($\Phi_d c = 0$, a curve function vanishing at all $2d$ points) ONLY AFTER the $2d$-tuple already sums to $\mathcal{O}$. It provides zero shortcut to *find* such a tuple among random points `[pcc:unverified]`.
- **Sub-panel 3B (Veronese Orthogonal-Lattice LLL on Random `m`-Tuples):**
  - `L^perp(Phi_2)` (`r = 4, m = 10`, `640/640` verified orthogonal & group parity): **`0`** cold group-zero hits, small-$x$ smoothness `8.125%` vs `5.469%` `v_rand` (`Z_rand = +1.888`, `Z_null = +1.960`, both `|Z| < 2.0`), KS $p = 0.862$ `[pcc:unverified]`.
  - `L^perp(Phi_3)` (`r = 6, m = 12`, `768/768` verified orthogonal & group parity): **`0`** cold group-zero hits (`1` random hit on a `12b` curve), small-$x$ smoothness `5.469%` vs `7.292%` `v_rand` (`Z_rand = -1.462`, `Z_null = -0.894`), KS $p = 0.386$ `[pcc:unverified]`.

### 4.2 Sub-panel 3C — `64/64` Matched Cold ECDLP Solves (`12..18b`, `192/192` Checked `[pcc:unverified]`)

| Solver | Checked (`[k_rec]G == Q`, `[pcc:unverified]`) | OLS `ops30` Slope `[95% CI]` | OLS $R^2$ | `18b` Mean `ops30` | `18b` Mean Wall (`ms`) | `18b` Ratio vs Rho (`ops / wall`) |
|---|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16`** ($W = 16$, $O(1)$ RAM) | **`64/64`** | **`0.5416`** `[0.411, 0.672]` | `0.526` | `59,879` | `0.1806` | `1.00x / 1.00x` |
| **`direct_ic`** (`x < p/4` small-$x$ IC) | **`64/64`** | **`0.5634`** `[0.450, 0.676]` | `0.615` | `42,827` | `0.1469` | `0.72x / 0.81x` |
| **`lll_filtered_ic`** (`L^perp(x)` dim-8 LLL IC) | **`64/64`** | **`0.5543`** `[0.448, 0.660]` | `0.637` | **`625,365`** | **`9.0687`** | **`10.44x / 50.21x`** |

- Across all **`16/16` curves (`100.0%`)**, `lll_filtered_ic` loses strictly in BOTH mean `ops30` and mean `wall_ms` to BOTH `direct_ic` and `pollard_rho_w16` (and across individual targets: **`64/64`** in wall time, **`62/64`** in `ops30`, with the `2` remaining targets reflecting ordinary birthday-collision variance on single randomized runs) `[pcc:unverified]`.
- At `18b`, `lll_filtered_ic` is **`14.60x`** slower in `ops30` and **`61.73x`** slower in `wall_ms` than identical small-$x$ `direct_ic` without LLL filtering `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`97` Theorems, `0 sorry`)

File: `lean/PrimeOrthogonalVeroneseHssp.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`97`** constructive theorems, **`0 sorry`**, zero `native_decide`, `#print axioms` verified strictly within standard Lean 4 axioms `[propext, Quot.sound, Classical.choice]`, with `riemann_roch_collinear_iff` and `veronese3_product_of_two_lines_in_L6` axiom-free) `[pcc:unverified]`.

Core machine-checked results:
- **Nguyen–Stern Lifting & HNP Soundness:** `modOrth_zero`/`neg`/`add`/`smul` (lattice closure), `nguyen_stern_exact_lift` ($a \equiv C x \pmod M \land v \in L^\perp(a) \land |\langle v, C x \rangle| < M \implies \langle v, C x \rangle = 0$ over $\mathbb{Z}$), `nguyen_stern_hssp_column_orth_implies_modOrth`, `nguyen_stern_spurious_lower_bound`, `dot_natAbs_le_l1_mul_bound`, `kannan_hnp_unique_small_nonce`, and `kannan_hnp_centered_unique` `[pcc:unverified]`.
- **Riemann–Roch Collinearity & Degree-`2`/`3` Veronese Kernels:** `riemann_roch_collinear_of_line`, `riemann_roch_line_of_det3_zero`, `riemann_roch_collinear_iff` (full bidirectional field equivalence), `riemann_roch_l3_functional_vanishing`, `veronese2_parabola_kernel`, `veronese3_product_of_two_lines_in_L6`, and `veronese3_two_lines_vanish_left`/`right` `[pcc:unverified]`.
- **Short-Weierstrass Coordinate Non-Additivity & Lattice Incomparability:** `weierstrass_xAdd_defect` ($x(P+Q) - (x_1+x_2) = \lambda^2 - 2(x_1+x_2)$), `weierstrass_xAdd_eq_sum_iff`, `weierstrass_x_not_odd_homomorphism`, plus concrete prime-order $E(\mathbb{F}_{11})$ (`N = 13`) witnesses `weierstrass_x_nonadditive_witness_p11`, `weierstrass_y_nonadditive_witness_p11`, `coord_orth_not_sublattice_of_group_rel`, `joint_xy_orth_not_sublattice_of_group_rel`, `group_rel_not_sublattice_of_coord_orth`, `coord_and_group_lattices_incomparable`, `subset_sum_x_not_imply_group_sum`, and `veronese_col_orth_not_imply_row_ker` `[pcc:unverified]`.
- **Minkowski Volume Hierarchy & $\Omega(\sqrt{N})$ Complexity Preservation:** `minkowski_veronese_volume_hierarchy` ($p < p^2 < p^4 < p^6$), `minkowski_norm_power_grows_with_constraints`, `am_gm_nat`, `sqrt_lower_bound_of_product`, `sub_sqrt_birthday_pair_deficit`, `counting_independence_omega_sqrt`, `lll_filter_strictly_slower_than_direct`, and `orth_lattice_search_preserves_omega_sqrt` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P4`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `48/48` HSSP, `48/48` HNP, `240/240` collinear (`0` FP) | **`48/48`** HSSP (`S1 & S2`), **`48/48`** HNP, **`240/240`** collinear (`0` FP) | **Confirmed** `[pcc:unverified]` |
| **P2** | `12,096/12,096` orth & parity, `0` cold `R_v=O`, `|Z| < 2.0` smoothness, uniform `s_v`, `0.0%` subset-sum transfer | **`12,096/12,096`**, **`0`** `R_v=O`, `Z_rand = +0.72 / +0.23`, KS `p = 0.956 / 0.206` (`chi^2 = 5.78 / 8.27` super-uniform), **`0/1,380`** MITM & **`0/653`** LLL transfer | **Confirmed** `[pcc:unverified]` |
| **P3** | `320/320` planted vs `0/320` random `L(4O)` & `L(6O)`, `|Z| < 2.0` Veronese LLL, `lll_ic` strictly slower on `64/64`, slopes `[0.45, 0.65]` | **`320/320`** vs **`0/320`** each; Veronese LLL `|Z| <= 1.96`; `lll_ic` slower **`64/64`** wall & **`16/16`** curves (`62/64` single-target `ops30` due to 2 lucky birthday collisions); slopes `0.542 / 0.563 / 0.554` | **Confirmed** (`62/64` single-target `ops30` variance noted) `[pcc:unverified]` |
| **P4** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | **`97`** theorems, **`0 sorry`**, `14.6 s` cold build (`2.2 s` CPU), standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-POLV-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{bigint,lll,ec,lib,main}.rs`, `lean/PrimeOrthogonalVeroneseHssp.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0140Z-prime-orthogonal-lattice-veronese-hssp.json`, `benchmarks/20261225-prime-orthogonal-lattice-veronese-hssp/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave61d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
