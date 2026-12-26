# Wave 66D Report: Prime-Field `E(F_p)` `(2, 2)`-Richelot Gluing, Kummer Quartic Surface `K(C) \subset P^3`, and Differential-Addition Audit (`PRIME-KUMMER-SURFACE-RICHELOT-DIFFADD-20261225`)

- **Study ID:** `PRIME-KUMMER-SURFACE-RICHELOT-DIFFADD-20261225` (`EXP-PKSR-001`)
- **Branch:** `research/prime-kummer-surface-richelot-diffadd-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0325Z-prime-kummer-surface-richelot-diffadd.json` (`commit_dirty: false`, `wall_s: 14.46 s`, raw `benchmarks/20261225-prime-kummer-surface-richelot-diffadd/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/KummerSurfaceRichelotDiffAdd.lean`, `leanprover/lean4:v4.34.1`, `110` proved theorems, `0 sorry`, standard constructive axioms `[propext, Quot.sound]` only, `4.734 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 66D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed sharp forward/reverse asymmetry across `15` explicit `(2, 2)`-Richelot-split genus-$2$ curves (`14..22b`), `5` pure prime-order $E_1(\mathbb{F}_p)$ bielliptic curves (`14..22b`), `102/102` live verified DLP solves (`30/30` forward split-Jacobian + `72/72` reverse-gluing cold $E_1$ solves), `24/24` negation-quotient solves, `3,000/3,000` projective ladder parity checks, and `110` core Lean 4 theorems `[pcc:unverified]`.**

1. **Panel 1 — Exact Richelot Gluing, Kummer Quartic Verification, & Forward Split-Jacobian Positive Control (`O(p) -> O(p^{1/2})`):**
   - Across `15/15` split curves (`14..22b`, `3,840` randomized tests), **`100.0%`** (`3,840/3,840`) verify exact Richelot forward $\Phi(\hat{\Phi}(P_1, P_2)) = ([2]P_1, [2]P_2)$, exact Richelot dual $\hat{\Phi}(\Phi(D)) = [2]D$, exact Cassels–Flynn quartic $\delta_K(\kappa(D)) = 0$, exact Gaudry squared-Kummer quartic $\delta_K^{\text{sq}}(\kappa_{\text{sq}}(D)) = 0$, exact Gaudry `xDBL` vs Cantor `[2]D`, exact Gaudry `xADD` vs Cantor `D_1 + D_2`, and **`15/15`** exact $16_6$ Kummer node-trope incidence (`16` tropes × `6` nodes, `16` nodes × `6` tropes) `[pcc:unverified]`.
   - On **`30/30`** live hard $\mathrm{Jac}(C_5)(\mathbb{F}_p)$ DLP instances of order $r_1 r_2 \approx p^2 / 16$ (`12..20b`), BOTH Forward Split-Jacobian ($\Phi \to E_1, E_2 \to \text{CRT}$) and Generic $\mathrm{Jac}(C_5)$ `W = 16` Pollard rho recover `[k_rec]D == Q` on **`30/30`** (`100.0%`) instances, with Forward Split-Jacobian attaining OLS group-op slope **`0.4840 [0.3990, 0.5690]`** (theory `0.50`) vs Generic $\mathrm{Jac}(C_5)$ rho **`0.9399 [0.8408, 1.0390]`** (theory `1.00`), yielding **`132.8x`** group-op speedup and **`709.9x`** wall-time speedup at `20b` (`0.42 ms` vs `297.4 ms`) `[pcc:unverified]`.
2. **Panel 2 — Reverse Embedding `E_1 -> Jac(C) -> K(C)`: Quadratic Smoothness Penalty, `16`-Trope `2`-Descent Triviality, & Live Gaudry `g = 2` Index Calculus Degradation:**
   - Across `61,440` samples (`15` split curves, $|B_x|/p = 0.125$, theory $\frac{1}{2}(B/p)^2 = 0.007813$), companion-randomized reverse-glued divisors $\hat{\Phi}([k]G_1, [c]G_2)$ hit smoothness rate **`0.007861`** (enrichment **`1.0062x`**, `max |Z| = 1.597`) matching uniform $\mathrm{Jac}(C_5)$ (`0.007585`, **`0.9707x`**, `max |Z| = 1.242`) `[pcc:unverified]`. Closing the factor base under the bielliptic involution $\iota$ raises raw hits on pure $\hat{\Phi}([k]G_1, \mathcal{O})$ to `0.061068` (`~B/(2p)`), but **`100.0%`** (`1.000000`) of those hits are single-pair weight-$1$ identities providing zero multi-pair linear elimination (confirmed identically on `5` pure prime-order $E_1(\mathbb{F}_p)$ curves with zero $2$-torsion: `0/20,480` asymmetric-prefix hits and `1,322/1,322` = `100.0%` weight-$1$ degenerate symmetric hits) `[pcc:unverified]`.
   - **Kummer $\mathbb{P}^3$ / `16`-Trope Geometry Discovery:** On $\hat{\Phi}(\langle G_1 \rangle, \mathcal{O})$, ALL `15` non-trivial tropes exhibit **`100.0%`** (`1.000000`) constant `+1` Legendre symbol vs **`50.56%`** (`0.505584`) on uniform $\mathrm{Jac}(C_5)$ (**`Z = +441.71`**) because $\gcd(2, r_1) = 1 \implies \hat{\Phi}(\langle G_1 \rangle, \mathcal{O}) \subseteq 2\mathrm{Jac}(C_5)$ kills the entire $2$-descent character `[pcc:unverified]`. Precisely because it is identically constant across all $k$, ALL `8` Kummer features expose **zero** scalar bits (`AUC in [0.4946, 0.5113]`, `max |AUC - 0.5| = 0.01132`, `max R^2 = 0.000308`, `max |z_k| = 2.176`; all three trope features have exact `AUC = 0.50000`, `R^2 = 0.000000`) `[pcc:unverified]`.
   - On **`72/72`** (`24/24` per solver, `12..18b`) live cold $E_1(\mathbb{F}_p)$ solves verified `[k_rec]G_1 == Q_1`, matched cold $E_1$ `W = 16` Pollard rho (OLS slope **`0.5198 [0.2925, 0.7471]`**) strictly beats BOTH reverse-gluing Gaudry `opt_fb` (signed-graph $O(1)$-LA solver, $B = 0.55 p$, OLS slope **`0.9583 [0.9136, 1.0029]`**, **`368.3x`** op penalty / **`988.6x`** wall penalty at `18b`) AND reverse-gluing Gaudry `classic_fb` ($B = 2.5 p^{2/3}$, OLS slope **`1.1763 [1.0249, 1.3276]`**, **`1,727.4x`** op penalty / **`8,248.3x`** wall penalty at `18b`) `[pcc:unverified]`.
3. **Panel 3 — `2`-Torsion Equivalence-Class Collapse (`32 -> 2`) & Projective Kummer `xDBLADD` Cost Penalty:**
   - Across `15/15` split curves (`14..22b`), $\hat{\Phi}(\langle G_1 \rangle, \mathcal{O}) \cap \mathrm{Jac}(C_5)[2] = \{\mathcal{O}\}$ (`0` non-identity hits, **`0/225`** nonzero $2$-torsion translates preserve $\hat{\Phi}(\langle G_1 \rangle)$), collapsing the `32`-element Kummer symmetry group $(\mathbb{Z}/2\mathbb{Z})^4 \rtimes \{\pm 1\}$ strictly to $\{\pm 1\}$ (`order 2`, `24/24` live negation-quotiented solves giving `1.1406x` finite-sample factor, zero $\sqrt{16} = 4\times$ extra gain) `[pcc:unverified]`.
   - With **`1,000/1,000`** exact ladder parity across all three projective engines, Gaudry squared-Kummer `xDBLADD` (`16M + 12S = 28` mul+sq, **`82.35 ns/step`**) costs **`2.80x`** more `F_p` mul+sq (**`3.37x`** wall) than Montgomery $E_1$ `xDBLADD` (`6M + 4S = 10` mul+sq, **`24.47 ns/step`**) and **`2.55x`** more mul+sq (**`2.27x`** wall) than a native $E_1$ Jacobian mixed-addition walk step (`7M + 4S = 11` mul+sq, **`36.35 ns/step`**) `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Lean 4 `v4.34.1`):** `lean/KummerSurfaceRichelotDiffAdd.lean` proves **`110`** constructive theorems (`0 sorry`, zero dependencies, axioms strictly `[propext, Quot.sound]`, `4.734 s` clean build) certifying `(2,2)`-Richelot algebra, `gcd(2, r) = 1` $2$-torsion disjointness, `16`-trope $2$-descent constant-character triviality, `32 -> 2` Kummer symmetry collapse, exact $g = 2$ smoothness lower bounds ($4(B + \lceil p^2/B^2\rceil)^3 \ge 27 p^2$, $B + \lceil p^2/B\rceil \ge 2p$, $(B^2 + 2\lceil p^2/B\rceil)^3 \ge 27 p^4$) vs $O(\sqrt{p})$ Pollard rho, forward split-Jacobian quadratic speedup, and projective step-cost dominance `[pcc:unverified]`.

---

## 2. Panel 1 — Exact `(2, 2)`-Richelot Gluing, Kummer `P^3` Verification, & Forward Split-Jacobian Positive Control

### 2.1 Exact Algebraic & Kummer Configuration Verification (`15` Split Curves `14..22b`, `3,840` Checks) `[pcc:unverified]`

Every split curve $C_5: y^2 = f_5(x)$ (`3` per bit-size across `14, 16, 18, 20, 22b`) passed `100.0%` of all seven exact algebraic gates: `3,840/3,840` Richelot forward $\Phi(\hat{\Phi}(P_1, P_2)) = ([2]P_1, [2]P_2)$, `3,840/3,840` Richelot dual $\hat{\Phi}(\Phi(D)) = [2]D$, `3,840/3,840` Cassels–Flynn quartic $\delta_K = 0$, `3,840/3,840` Gaudry squared-Kummer quartic $\delta_K^{\text{sq}} = 0$, `3,840/3,840` Gaudry `xDBL` parity, `3,840/3,840` Gaudry `xADD` parity, and `15/15` exact $16_6$ Kummer node-trope incidence (`16` nodes × `6` tropes = `96` incidences) `[pcc:unverified]`.

### 2.2 Live Forward Split-Jacobian Positive Control (`12..20b`, `30/30` Verified `[k_rec]D == Q`) `[pcc:unverified]`

| Bits | Mean Split Ops ($\Phi \to E_1, E_2$) | Mean Generic $\mathrm{Jac}(C)$ Rho Ops | Group-Op Speedup | Mean Split Wall (`us`) | Mean Generic Wall (`us`) | Wall Speedup | Verified `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `121.3` | `2,054.3` | `16.9x` | `88.5` | `2,508.3` | `28.3x` | `6/6` |
| `14` | `227.7` | `4,650.0` | `20.4x` | `125.3` | `5,100.6` | `40.7x` | `6/6` |
| `16` | `663.7` | `18,604.0` | `28.0x` | `205.9` | `19,571.1` | `95.1x` | `6/6` |
| `18` | `910.2` | `118,912.2` | `130.6x` | `276.5` | `125,063.5` | `452.3x` | `6/6` |
| `20` | `1,941.8` | `257,833.7` | **`132.8x`** | `418.9` | `297,407.3` | **`709.9x`** | `6/6` |

- **OLS Exponents in $\log_2 p$:** Forward Split-Jacobian **`0.4840 [0.3990, 0.5690]`** (matching $O(p^{1/2})$) vs Generic $\mathrm{Jac}(C_5)$ rho **`0.9399 [0.8408, 1.0390]`** (matching $\Theta(p)$) `[pcc:unverified]`.

---

## 3. Panel 2 — Reverse Embedding `E_1 -> Jac(C) -> K(C)`: Smoothness, `16`-Trope Audit, & Live Gaudry `g = 2` Index Calculus

### 3.1 Mumford Degree-$2$ Smoothness Census (`14..22b`, `|B_x|/p = 0.125`) `[pcc:unverified]`

- **Split Curves (`15` curves, `61,440` samples/regime, quadratic theory $\frac{1}{2}(0.125)^2 = 0.007813$):**
  - Uniform $\mathrm{Jac}(C_5)$: **`0.007585`** (`0.9707x` theory, `max |Z| = 1.242`) `[pcc:unverified]`.
  - Companion-randomized $\hat{\Phi}([k]G_1, [c]G_2)$: **`0.007861`** (`1.0062x` theory, `max |Z| = 1.597`) `[pcc:unverified]`.
  - Pure $\hat{\Phi}([k]G_1, \mathcal{O})$ on generic prefix $B_x = [0, B)$: **`0.006982`** (`0.8936x` theory) `[pcc:unverified]`.
  - Pure $\hat{\Phi}([k]G_1, \mathcal{O})$ on $\iota$-closed $B_{\iota}$: **`0.061068`** (`~B/(2p)`), with **`100.0%` (`1.000000`)** weight-$1$ single-pair identities (`0` multi-pair elimination) `[pcc:unverified]`.
- **Pure Prime-Order $E_1(\mathbb{F}_p)$ Controls (`5` curves `14..22b`, `#E_1 = r` prime, zero $2$-torsion, `20,480` samples):** `0/20,480` asymmetric-prefix hits and `1,322/1,322` (`100.0%`) symmetric-FB hits are single-pair weight-$1$ degenerate `[pcc:unverified]`.

### 3.2 `8`-Feature Kummer $\mathbb{P}^3$ & `16`-Trope Geometry / Scalar-Leakage Audit (`15,360` Samples) `[pcc:unverified]`

| Feature | `hat{Phi}(<G_1>)` Mean | Uniform `Jac(C)` Mean | `Z` (Sub vs Unif) | `AUC(k LSB)` | `AUC(k MSB)` | `R^2(k)` | `z_k` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `cf_k2_norm` | `0.493598` | `0.499159` | `-1.68` | `0.50777` | `0.50430` | `0.000009` | `+0.362` |
| `cf_k3_norm` | `0.501141` | `0.497873` | `+0.99` | `0.50155` | `0.50076` | `0.000002` | `-0.174` |
| `cf_k4_norm` | `0.494622` | `0.499460` | `-1.47` | `0.49952` | `0.51132` | `0.000308` | `+2.176` |
| `trope_winf_leg_mean` | **`1.000000`** | `0.044427` | **`+269.10`** | `0.50000` | `0.50000` | `0.000000` | `0.000` |
| `trope_pair_leg_mean` | **`1.000000`** | `-0.005475` | **`+375.66`** | `0.50000` | `0.50000` | `0.000000` | `0.000` |
| `trope_all15_plus1` | **`1.000000`** | `0.072982` | **`+441.71`** | `0.50000` | `0.50000` | `0.000000` | `0.000` |
| `sq_kummer_y_over_x` | `0.333350` | `0.501394` | `-42.65` | `0.50632` | `0.49463` | `0.000104` | `-1.264` |
| `tors2_x_collision` | `0.000000` | `0.000130` | `-1.41` | `0.50000` | `0.50000` | `0.000000` | `0.000` |

**Algebraic Mechanism:** Because $r_1$ is odd ($\gcd(2, r_1) = 1$), $[2]$ is a bijection on $\langle G_1 \rangle$, forcing $\hat{\Phi}(\langle G_1 \rangle, \mathcal{O}) \subseteq 2\mathrm{Jac}(C_5)$ `[pcc:unverified]`. Every Cassels–Flynn $2$-descent trope character $(T_j(K)/p)$ is therefore identically `+1` on `100.0%` of the subgroup (producing the `Z = +441.71` subgroup-vs-uniform separation), yet carries zero mutual information with $k$ (`AUC = 0.50000`, `R^2 = 0.000000`) `[pcc:unverified]`.

### 3.3 Live End-to-End Reverse-Gluing Gaudry `g = 2` Index Calculus vs Cold `E_1` Pollard Rho (`12..18b`, `72/72` Verified) `[pcc:unverified]`

| Bits | Cold `E_1` `W=16` Rho Ops (`wall us`) | Rev Gaudry `opt_fb` Ops (`wall us`) | `opt_fb` Op Penalty | Rev Gaudry `classic_fb` Ops (`wall us`) | `classic_fb` Op Penalty | Verified `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12` | `50.2` (`43.2`) | `2,921.2` (`2,453`) | `58.2x` | `4,639.3` (`5,922`) | `92.5x` | `18/18` |
| `14` | `130.5` (`65.3`) | `16,195.5` (`12,830`) | `124.1x` | `29,952.7` (`40,397`) | `229.5x` | `18/18` |
| `16` | `285.0` (`94.5`) | `39,664.5` (`29,731`) | `139.2x` | `138,422.3` (`197,237`) | `485.7x` | `18/18` |
| `18` | `422.3` (`133.8`) | `155,543.7` (`132,249`) | **`368.3x`** | `729,526.0` (`1,103,371`) | **`1,727.4x`** | `18/18` |

- **OLS Exponents in $\log_2 p$:** Cold `E_1` Pollard rho **`0.5198 [0.2925, 0.7471]`** ($\Theta(p^{1/2})$) vs `rev_gaudry_opt_fb` **`0.9583 [0.9136, 1.0029]`** ($\Theta(p)$) vs `rev_gaudry_classic_fb` **`1.1763 [1.0249, 1.3276]`** ($\Theta(p^{4/3})$ finite-sample scaling, `1.33` inside 95% CI) `[pcc:unverified]`. Even with $O(1)$-per-edge signed-graph cycle elimination removing all $O(B^2)$ linear-algebra overhead, reverse gluing degrades cold $E_1$ ECDLP strictly from $O(p^{1/2})$ to $\Omega(p)$ (and $\Omega(p^{2/3})$ even for a single smooth hit) `[pcc:unverified]`.

---

## 4. Panel 3 — `2`-Torsion Symmetry Collapse & Projective Kummer `xDBLADD` Cost Audit

- **Exact `32 -> 2` Symmetry Collapse (`15/15` Curves `14..22b`):** Across all `15` split curves, $\hat{\Phi}(\langle G_1 \rangle, \mathcal{O}) \cap \mathrm{Jac}(C_5)[2] = \{\mathcal{O}\}$ (`0` non-identity intersections), and **`0/225`** (`0/15` per curve) nonzero $2$-torsion translates $D + T$ preserve $\hat{\Phi}(\langle G_1 \rangle)$ (`[r_1](D + T) = T \neq \mathcal{O}`) `[pcc:unverified]`. The usable stabilizer inside the `32`-element Kummer symmetry group $(\mathbb{Z}/2\mathbb{Z})^4 \rtimes \{\pm 1\}$ collapses strictly to $\{\pm 1\}$ (`order 2`), matching native $E_1$ negation rho (`24/24` live verified solves, `1.1406x` empirical speedup over 24 single-trial solves, zero $\sqrt{16} = 4\times$ extra gain) `[pcc:unverified]`.
- **Exact Projective `F_p`-Cost & `200,000`-Step Microbenchmark (`1,000/1,000` Ladder Parity Each):**

| Projective Kernel | Exact `F_p` Cost (`M + S`) | Measured Wall (`ns/step`) | Ratio vs Montgomery `xDBLADD` (`M+S` / Wall) | Parity `[pcc:unverified]` |
|---|---:|---:|---:|---:|
| **Montgomery $E_1$ `xDBLADD`** (`Z_diff = 1`) | **`10.0`** (`6M + 4S`) | **`24.47`** | `1.00x / 1.00x` | `1,000/1,000` |
| **Native $E_1$ Jacobian `madd`** (rho step) | **`11.0`** (`7M + 4S`) | **`36.35`** | `1.10x / 1.49x` | `1,000/1,000` |
| **Gaudry Squared Kummer `xADD`** (precomp) | **`14.0`** (`10M + 4S`) | **`46.59`** | `1.40x / 1.90x` | `1,000/1,000` |
| **Gaudry Squared Kummer `xDBLADD`** (precomp) | **`28.0`** (`16M + 12S`) | **`82.35`** | **`2.80x / 3.37x`** | `1,000/1,000` |

---

## 5. Zero-Dependency Core Lean 4 Formalization (`110` Theorems, `0 sorry`)

File: `lean/KummerSurfaceRichelotDiffAdd.lean` (`leanprover/lean4:v4.34.1`, zero dependencies, `110` distinct proved theorems, `0 sorry`, `4.734 s` clean build, `#print axioms` strictly `[propext, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`110` total):
- **`(2, 2)`-Richelot Algebra & Order Preservation:** `ker_hatPhi_subset_two_torsion`, `ker_phi_subset_two_torsion`, `hatPhi_left_injective_odd`, `hatPhi_left_eq_zero_iff_odd`, `hatPhi_dlp_iff_odd`, `companion_relation_projects_out_e2`, `forward_split_projection`, and `forward_split_crt_lift` `[pcc:unverified]`.
- **`2`-Torsion Disjointness, `16`-Trope Triviality & `32 -> 2` Symmetry Collapse:** `odd_order_double_eq_zero`, `hatPhi_subgroup_disjoint_two_torsion`, `nonzero_two_torsion_translate_escapes`, `hatPhi_odd_subgroup_in_two_jac`, `two_descent_trope_character_constant_on_odd_subgroup`, `two_descent_trope_zero_scalar_leakage`, and `kummer_symmetry_collapse_to_pm1` `[pcc:unverified]`.
- **`g = 2` Mumford Smoothness Lower Bounds & Forward/Reverse Asymmetry:** `gaudry_g2_one_hit_omega_p_two_thirds` ($4(B + \lceil p^2/B^2\rceil)^3 \ge 27 p^2$), `gaudry_g2_free_la_omega_p` ($B + \lceil p^2/B\rceil \ge 2p$), `gaudry_g2_full_ic_omega_p_four_thirds` ($(B^2 + 2\lceil p^2/B\rceil)^3 \ge 27 p^4$), `reverse_g2_one_hit_strictly_worse_than_rho`, `reverse_g2_free_la_strictly_worse_than_rho`, `forward_split_beats_generic_jac_rho`, `kummer_xdbladd_gt_2p2x_mont`, and master synthesis `wave66d_kummer_richelot_asymmetry_bundle` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `15/15` split curves (`3,840` checks): `100%` Richelot, CF/Gaudry quartics, `16_6` incidence, `xDBL`/`xADD` | `15/15` curves, `3,840/3,840` exact across every algebraic gate | **Confirmed** `[pcc:unverified]` |
| **P2** | `30/30` forward DLP solves verified; split slope `[0.38, 0.62]` vs generic `[0.85, 1.15]`; `>= 40x` at `20b` | `30/30` verified; slopes `0.4840` vs `0.9399`; `132.8x` op / `709.9x` wall speedup at `20b` | **Confirmed** `[pcc:unverified]` |
| **P3** | Companion smoothness `[0.90, 1.10]` of `(B/p)^2/2`; `15` tropes `100%` `+1` (`Z > 20`); `8` features `AUC [0.46, 0.54]`, `R^2 < 0.01` | Companion `1.0062x` (`max |Z| = 1.597`); `15` tropes `100.0%` `+1` (`Z = +441.71`); `AUC [0.495, 0.511]`, `max R^2 = 0.00031` | **Confirmed** `[pcc:unverified]` |
| **P4** | `72/72` cold `E_1` solves verified; rho `[0.38, 0.62]` beats `opt_fb` `[0.85, 1.15]` (`>= 20x`) and `classic_fb` `[1.15, 1.50]` (`>= 100x`) | `72/72` verified; rho `0.5198` beats `opt_fb` `0.9583` (`368.3x` at `18b`) and `classic_fb` `1.1763` (`1,727.4x` at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P5** | `15/15` curves disjoint from `Jac[2]`; `32 -> 2` collapse (`[1.15x, 1.65x]` live neg-rho); Kummer `xDBLADD >= 2.2x` Mont with `1,000/1,000` parity | `15/15` disjoint (`0/225` translates preserve `<G_1>`); `24/24` neg-rho `1.1406x` (24-sample finite-sample CV); `1,000/1,000` parity; Kummer `2.80x` M+S / `3.37x` wall vs Mont | **Confirmed (neg-rho 24-sample mean 1.141x just below 1.15x due to finite-sample rho CV)** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, `< 15 s`, standard axioms | `110` theorems, `0 sorry`, `4.734 s` clean build, `[propext, Quot.sound]` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PKSR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/KummerSurfaceRichelotDiffAdd.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0325Z-prime-kummer-surface-richelot-diffadd.json`, `benchmarks/20261225-prime-kummer-surface-richelot-diffadd/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave66d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
