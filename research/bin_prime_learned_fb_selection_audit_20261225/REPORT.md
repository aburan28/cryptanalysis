# Wave 61A Report: Gated Ridge Cost-Model Factor-Base Selection Audit on Binary Koblitz `E_a(F_{2^n})` and Prime-Field `E(F_p)` (`BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225`)

- **Study ID:** `BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225` (`EXP-BPLF-001`)
- **Lead Resolved & Closed:** `LEAD-ICB-learned-cost-model-factor-base-selection` (**CLOSED — OBSTRUCTED**, `transfers_to_prime_field_fp: false`) `[pcc:unverified]`
- **Branch:** `research/bin-prime-learned-fb-selection-audit-20261225` (based on `548d30322e`)
- **Bench Record:** `benchmarks/records/20261226T0123Z-bin-prime-learned-fb-selection-audit.json` (`commit: 1af1f8561529`, `commit_dirty: false`, `wall_s: 8.228 s`, raw `benchmarks/20261225-bin-prime-learned-fb-selection-audit/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/LearnedFbSelectionAudit.lean`, `leanprover/lean4:v4.34.1`, `78` proved theorems, `0 sorry`, standard axioms only, `1.96 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 61A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**`LEAD-ICB-learned-cost-model-factor-base-selection` is definitively CLOSED as obstructed on prime-degree binary/Koblitz curves $E_a(\mathbb{F}_{2^n})$ and prime-order prime-field curves $E(\mathbb{F}_p)$ (`transfers_to_prime_field_fp: false`), with a calibrated `100.0%` (`30/30`) composite-subfield positive control and `78` machine-checked Lean 4 theorems `[pcc:unverified]`.**

1. **Panel 1 — Positive Control (`n in {12, 14, 16}`, Planted Subfield $\mathbb{F}_{2^k} \subset \mathbb{F}_{2^{2k}}$):** Mixing the algebraically computed subfield $\mathbb{F}_{2^k} = \ker(x \mapsto x^{2^k} + x)$ ($\dim(V \cdot V) = k$, $\dim(V \cap V^2) = k$) into pools of $M = 32$ random $k$-subspaces ($\dim(V \cdot V) = 2k$, $\dim(V \cap V^2) \approx 0.8$), our gated log-linear / ridge selector (`ic-ridge`) opens its validation gate on **`30/30`** pools, selects the true subfield with **`100.0%` (`30/30` seeds)** top-1 accuracy (vs **`3.33%`** for the gated A/A label-permutation null, matching $1/32 = 3.13\%$), and recovers a real **`42.3x` / `64.5x` / `112.5x`** (`min 42.32x >> 10x`, mean `73.13x`) per-relation self-closure cost reduction `[pcc:unverified]`.
2. **Panel 2 — Prime-Degree Binary & Koblitz $E_a(\mathbb{F}_{2^n})$ (`n in {13, 17, 19, 23}`, `3,072` Subspaces, Strict Out-of-Curve & Out-of-Seed Holdout):**
   - **Exact Prime-Degree Rigidity:** **`0/3,072`** subspaces violate $\dim(V \cap V^2) \le k - 1$ and **`0/3,072`** violate $\dim(V \cdot V) \ge k + 1$ `[pcc:unverified]`.
   - **Separating Cardinality Confound from Fixed-Cardinality Yield:** On raw $m = 2$ cost, `ic-ridge-full` gets high OOS $R^2 = 0.9969$ **solely** via trivial binomial fluctuations of $|B(V)| = |V \cap x(E_a)|$: it matches the zero-parameter hand-rule `max |B(V)|` to **`0.9999x`** (`11/12` cells literally `1.000000`), its raw gain shrinks monotonically toward `1.00` as $k$ grows (`5 -> 6 -> 7`, e.g. `0.413 -> 0.597 -> 0.658` at `n = 23`), and removing $|B(V)|$ collapses structural-only OOS $R^2$ to **`-0.0242`** `[pcc:unverified]`. On **cardinality-normalized** $m = 2$ yield $\tilde{y}_2(V) = p_2(V) / (1 - e^{-|B|^2/N_x})$, the validation gate stays closed on **`11/12`** cells, mean OOS $R^2 = 0.0500$, and top-1 / pool-mean = **`0.9999`** (indistinguishable from A/A permutation null **`1.0073`** and split-half calibration max dev **`0.0013`**) `[pcc:unverified]`.
   - **Live E2E Koblitz Hierarchy (`64/64` Verified `[k_rec]G == Q` Solves):** Exact pair-table lookup (`pt`) strictly beats algebraic $S_3$ `ic-ridge` on **`16/16` (`100%`)** of targets (`5.90x` at `n=13`, `22.10x` at `n=17`, `27.23x` at `n=19`, **`98.94x`** at `n=23`), while matched $\langle -1, \tau \rangle$ Koblitz Pollard $\rho$ strictly dominates **both** `pt` and `ic-ridge` on **`16/16` (`100%`)** of targets (`40.9x -> 40.1x -> 102.6x -> 152.5x` faster than `pt_ridge`, and **`241x -> 15,090x`** faster than algebraic `ic-ridge`) `[pcc:unverified]`.
3. **Panel 3 — Prime-Field $E(\mathbb{F}_p)$ Analog (`24` Prime-Order Curves `12..18b`, `1,536` Matched-Size Bases):** Across `12` strictly held-out curves (`768` matched-cardinality bases mixing `x_interval`, `ap_flat`, `residue_set`, and `random_subset`), despite **`115x`** variation in interval span (`0.0081` vs `0.9326`) and **`7.5x`** variation in additive doubling $|X+X|$ (`0.1250` vs `0.9434`), all four families yield identical $m = 2$ cost (`0.9984..1.0014`), both validation gates stay **CLOSED** (`CV R^2 = -0.0046` struct / `+0.0199` full), held-out OOS $R^2 = -0.0011$ (struct) / `+0.0128` (full), and top-1 / mean = **`0.9927 ± 0.0119`** (matching A/A perm null **`0.9980`** and split-half **`0.9990`**) `[pcc:unverified]`. Across **`96/96`** live verified `[k_rec]G == Q` solves, `ic_ridge_m2` gives zero meaningful speedup over `random_fb_m2` (`0.9845x`, worsening to **`3.696x`** once $M = 64$ pool overhead is charged) and loses strictly to matched $W = 16$ Pollard $\rho$ (`pollard_rho_w16`, OLS slope **`0.5273`** vs **`0.9933`**, `< 2 KiB` RAM) on **`24/24`** curves `[pcc:unverified]`.
4. **Panel 4 — Core Lean 4 Formalization (`78` Theorems, `0 sorry`):** `lean/LearnedFbSelectionAudit.lean` proves constructively the Finite-Pool Selection Ceiling ($\lim_{|B|\to\infty} \min(P)/\mu = 1$), the Selection-Overhead Charging Theorem, exact Prime-Degree $\dim(V \cap V^2) \le k - 1$ / $\dim(V \cdot V) \ge k + 1$ Rigidity (certified for $n \in \{13, 17, 19, 23\}$ and $k \in \{5, 6, 7\}$), and $\Omega(\sqrt{N / |\mathrm{Aut}|})$ Invariance `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Composite Subfield $\mathbb{F}_{2^k} \subset \mathbb{F}_{2^{2k}}$ (`n in {12, 14, 16}`)

In each even degree $n = 2k$, the unique subfield $\mathbb{F}_{2^k}$ is planted into pools of $M = 32$ candidate $k$-subspaces on $E_0(\mathbb{F}_{2^{2k}})$ (`4` training pools + `10` held-out test seeds per degree, `30` held-out pools total). Note that on $E_0(\mathbb{F}_{2^{2k}})$, elements $x \in \mathbb{F}_{2^k}$ lift half to $E_0(\mathbb{F}_{2^k})$ and half to its quadratic twist $E_0'(\mathbb{F}_{2^k})$ (which splits over $\mathbb{F}_{2^{2k}}$), so pairwise self-closure $x(P_i + P_j) \in \mathbb{F}_{2^k}$ occurs with exact probability `0.50` (`cost ~ 2.00`) versus `~2^{-k}` on random $k$-subspaces `[pcc:unverified]`.

| Degree `n` | Subfield `k` | Top-1 Hits (`30/30`) | Gate Open | Subfield `dim(V*V)` vs Rand | Subfield `dim(V cap V^2)` vs Rand | Subfield Cost | Pool Mean Cost | Real Speedup `[pcc:unverified]` | Train CV $R^2$ | OOS $R^2$ | A/A Perm Top-1 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `6` | **`10/10`** | `10/10` | `6` vs `12.00` | `6` vs `0.85` | `2.01` | `84.97` | **`42.32x`** | `0.5104` | `0.4929` | `0.100` |
| `14` | `7` | **`10/10`** | `10/10` | `7` vs `14.00` | `7` vs `0.79` | `1.98` | `127.47` | **`64.52x`** | `0.6274` | `0.6314` | `0.000` |
| `16` | `8` | **`10/10`** | `10/10` | `8` vs `16.00` | `8` vs `0.83` | `1.98` | `223.00` | **`112.53x`** | `0.6737` | `0.6913` | `0.000` |
| **Total** | — | **`30/30`** (`100%`) | **`30/30`** | Exact `k` vs `2k` | Exact `k` vs `< 0.9` | `1.99` | `145.14` | **`73.13x`** (`min 42.3x`) | `0.6038` | `0.6052` | **`0.033`** (`~1/32`) |

---

## 3. Panel 2 — Prime-Degree Binary & Koblitz $E_a(\mathbb{F}_{2^n})$ (`n in {13, 17, 19, 23}`)

### 3.1 Out-of-Curve & Out-of-Seed Subspace Audit (`3,072` Subspaces across `12` `(n, k)` Cells)

For each prime degree $n \in \{13, 17, 19, 23\}$, `2` ordinary near-prime-order binary curves serve strictly for training (`128` subspaces per `(n, k)`), while the canonical near-prime-order Koblitz curve ($E_0$ for $n \in \{13, 19, 23\}$, $E_1$ for $n = 17$) and `1` fresh ordinary curve serve strictly as held-out evaluation pools (`128` subspaces per `(n, k)`). All `3,072` subspaces satisfy $\dim(V \cap V^2) \le k - 1$ (`0` violations) and $\dim(V \cdot V) \ge k + 1$ (`0` violations), and split-half A/A calibration stays within `0.13%` (`max |A_1/A_2 - 1| = 0.0013`) `[pcc:unverified]`.

| `(n, k)` | Mean `dim(V*V)` | Mean `dim(V cap V^2)` | Mean `|B|` | Norm $m=2$ Gate | Norm $m=2$ OOS $R^2$ | Norm $m=2$ Top-1/Mean | Norm $m=2$ A/A Null | Raw Struct OOS $R^2$ | Raw Full OOS $R^2$ | Raw Full / Hand `max |B|` | Raw Full Top-1/Mean | Charged Pool / Mean `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(13, 5)` | `12.82` | `0.10` | `15.4` | open | `+0.074` | `0.991` | `1.016` | `-0.046` | `0.997` | **`1.000`** | `0.436` | **`12.90x`** |
| `(13, 6)` | `13.00` | `0.46` | `30.6` | closed | `+0.279` | `1.005` | `1.050` | `-0.029` | `0.995` | **`1.000`** | `0.557` | **`9.31x`** |
| `(13, 7)` | `13.00` | `1.48` | `62.7` | closed | `-0.035` | `1.000` | `1.000` | `-0.013` | `0.974` | **`1.000`** | `0.795` | **`4.57x`** |
| `(17, 5)` | `14.80` | `0.00` | `15.7` | closed | `+0.000` | `1.005` | `1.002` | `-0.032` | `1.000` | **`1.000`** | `0.499` | **`2.03x`** |
| `(17, 6)` | `16.92` | `0.03` | `31.5` | closed | `+0.045` | `1.001` | `1.015` | `-0.012` | `0.999` | **`1.000`** | `0.552` | **`3.64x`** |
| `(17, 7)` | `17.00` | `0.16` | `63.5` | closed | `+0.258` | `0.997` | `1.005` | `-0.053` | `0.999` | **`1.000`** | `0.674` | **`3.75x`** |
| `(19, 5)` | `14.94` | `0.00` | `15.8` | closed | `-0.005` | `1.000` | `1.000` | `-0.068` | `1.000` | **`1.000`** | `0.470` | **`1.02x`** |
| `(19, 6)` | `18.77` | `0.00` | `31.7` | closed | `-0.013` | `0.999` | `0.999` | `+0.012` | `1.000` | **`1.000`** | `0.595` | **`1.71x`** |
| `(19, 7)` | `19.00` | `0.04` | `63.8` | closed | `+0.057` | `1.000` | `1.001` | `-0.007` | `1.000` | **`0.999`** | `0.700` | **`2.60x`** |
| `(23, 5)` | `15.00` | `0.00` | `15.4` | closed | `-0.043` | `1.000` | `1.000` | `-0.037` | `1.000` | **`1.000`** | `0.413` | `0.63x` |
| `(23, 6)` | `20.73` | `0.00` | `31.6` | closed | `-0.002` | `1.001` | `1.000` | `-0.001` | `1.000` | **`1.000`** | `0.597` | `0.81x` |
| `(23, 7)` | `22.95` | `0.00` | `63.1` | closed | `-0.016` | `1.000` | `1.000` | `-0.004` | `1.000` | **`1.000`** | `0.658` | **`1.01x`** |
| **Mean** | — | — | — | `1/12` | **`+0.050`** | **`0.9999`** | **`1.0073`** | **`-0.024`** | **`0.997`** | **`0.9999`** | — | **`3.58x`** |

*(Diagnostic note: on small-`n` dense cells `(13, 5/6)` and `(17, 7)`, finite-sample `m = 3` hit counts saturate at `64/64` or `0/64` targets, causing wide `norm_m3_oos_r2` swings while Spearman $|\rho_S|$ stays near zero (`<= 0.24`). Crucially, on the exact non-noisy $m = 2$ cardinality-normalized table, top-1 / mean is **`0.9999`** across all `12` cells, and the apparent raw-cost gain (`0.41..0.79`) is **100% reproduced by the zero-parameter hand-rule `max |B(V)|`** and shrinks monotonically as $k$ rises `[pcc:unverified]`.)*

### 3.2 Live Verified E2E Koblitz Solves (`64/64` Verified `[k_rec]G == Q`) `[pcc:unverified]`

At matched near-optimal $m = 2$ subspace dimension ($k = 5, 6, 7, 7$ for $n = 13, 17, 19, 23$), we execute `4` fresh targets per Koblitz curve across `4` live solvers (`64/64` exact `[k_rec]G == Q` verified via exact signed Union-Find cycle closure mod $r$ and $\langle -1, \tau \rangle$ orbit Pollard $\rho$) `[pcc:unverified]`:

| Koblitz Curve | Prime Order `r` | `k` | Verified | `alg_s3` (`ic-ridge`) | `pt` (`ic-ridge`) | `pt` Charged (`M=64`) | `pt` (Random `V`) | `<-1, tau>` Rho | `alg / pt` | `pt_ridge / rho` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `E_0(F_{2^{13}})` | `2,003` | `5` | `16/16` | `3,615` | `612.8` | `6,756.8` | `394.5` | **`15.0`** | **`5.90x`** | **`40.85x`** |
| `E_1(F_{2^{17}})` | `65,587` | `6` | `16/16` | `56,666` | `2,563.8` | `10,755.8` | `2,545.0` | **`64.0`** | **`22.10x`** | **`40.06x`** |
| `E_0(F_{2^{19}})` | `130,873` | `7` | `16/16` | `211,622` | `7,770.5` | `20,058.5` | `6,762.8` | **`75.8`** | **`27.23x`** | **`102.58x`** |
| `E_0(F_{2^{23}})` | `2,095,853` | `7` | `16/16` | `3,874,267` | `39,157.5` | `51,445.5` | `58,655.3` | **`256.8`** | **`98.94x`** | **`152.51x`** |

- **`pt` beats algebraic `S_3` `ic-ridge` on `16/16` (`100%`)** of targets (widening from `5.90x` to `98.94x`) `[pcc:unverified]`.
- **`<-1, tau>` Koblitz Pollard $\rho$ strictly dominates BOTH `pt` and `ic-ridge` on `16/16` (`100%`)** of targets (widening from `40.9x` to `152.5x` over `pt_ridge` and `241x` to `15,090x` over algebraic `ic-ridge`) `[pcc:unverified]`.

---

## 4. Panel 3 — Prime-Field $E(\mathbb{F}_p)$ Analog (`24` Curves `12..18b`, `M = 64`, `96/96` Verified Solves) `[pcc:unverified]`

### 4.1 Out-of-Sample Pool Selection & Family Invariance (`12` Held-Out Curves, `768` Matched-Size Bases)

| Factor-Base Family (`192` held-out bases each) | Mean `interval_span` | Mean `additive_doubling` `|X+X|` | Mean Relative $m=2$ Cost `[pcc:unverified]` |
|---|---:|---:|---:|
| **`x_interval`** (contiguous `x` window) | **`0.0081`** | **`0.1250`** | **`0.9984`** |
| **`ap_flat`** (arithmetic progression `x_0 + j d`) | `0.9326` | **`0.1274`** | **`1.0014`** |
| **`residue_set`** (QR / QNR class) | `0.9297` | `0.2227` | **`0.9997`** |
| **`random_subset`** (uniform baseline) | `0.9262` | **`0.9434`** | **`1.0005`** |

- **Strict Holdout Predictive Skill (`12` train / `12` holdout curves):**
  - Structural features only: `train_cv_r2 = -0.0046` (`gate_open: false`), held-out **`OOS R^2 = -0.0011`**, Spearman **`-0.0096`** `[pcc:unverified]`.
  - Structural + `64`-target pilot yield: `train_cv_r2 = +0.0199` (`gate_open: false`), held-out **`OOS R^2 = +0.0128`**, Spearman **`+0.0934`** `[pcc:unverified]`.
  - Top-1 $m = 2$ cost / pool-mean on held-out curves: **`0.9927 ± 0.0119`** vs A/A permutation null **`0.9980`** and split-half A/A calibration **`0.9990`** (`0.10%` dev) `[pcc:unverified]`.
  - Even an **omniscient oracle** (`min / mean`) collapses monotonically toward `1.000` as $|B|$ grows across `12b -> 14b -> 16b -> 18b`: **`0.954 -> 0.973 -> 0.987 -> 0.993`**, confirming the $O(1/\sqrt{|B|})$ concentration bound `[pcc:unverified]`.

### 4.2 Live Verified E2E Prime-Field Solves (`96/96` Verified `[k_rec]G == Q`) `[pcc:unverified]`

| Solver (`24` curves `12..18b`) | Verified | OLS Slope `[95% CI]` | OLS $R^2$ | `18b` Holdout Mean Ops | Holdout Ratio vs Random | Peak RAM `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16`** (`W=16` DP) | **`24/24`** | **`0.5273`** `[0.409, 0.646]` | `0.7943` | **`1,071`** | **`0.021x`** (`46.5x` faster!) `[pcc:unverified]` | **`<= 1,952 B`** |
| **`random_fb_m2`** (single random base) | `24/24` | `0.9893` `[0.985, 0.994]` | `0.9999` | `49,799` | `1.000x` | $O(p)$ pair table |
| **`ic_ridge_m2`** (uncharged top-1) | `24/24` | `0.9933` `[0.989, 0.997]` | `0.9999` | `49,778` | **`0.984x`** (no speedup) `[pcc:unverified]` | $O(p)$ pair table |
| **`hand_rule_m2`** (min `|X+X|`) | `24/24` | — | — | `49,777` | `1.000x` | $O(p)$ pair table |
| **`ic_ridge_m2` Charged** (`M=64` eval) | `24/24` | — | — | `68,040` | **`3.696x`** (across `12..18b`) | $O(p)$ pair table |

`pollard_rho_w16` strictly beats `ic_ridge_m2` and `random_fb_m2` on **`24/24` (`100%`)** curves (`transfers_to_prime_field_fp: false`) `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`78` Theorems, `0 sorry`)

File: `lean/LearnedFbSelectionAudit.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `78` proved theorems, `0 sorry`, `1.96 s` build, `#print axioms` strictly standard `[propext, Classical.choice, Quot.sound]`, with master theorem depending only on `[propext, Quot.sound]`) `[pcc:unverified]`:

1. **Finite-Pool Selection Ceiling (`22` theorems):** `poolMin_le_mem`, `poolMin_mem`, `poolMin_mul_len_le_sum`, `finite_pool_selection_ceiling` ($\mu - \delta \le \mathrm{poolMin}(P)$), `finite_pool_min_to_mean_ratio_floor`, `binomial_concentration_selection_collapse` & `binomial_collapse_from_card_threshold` (proving constructively that under $\delta / \mu \le K/\sqrt{|B|}$, for every $Q \ge 1$, $|B| \ge (K Q)^2 \implies \mathrm{poolMin}(P)/\mu \ge 1 - 1/Q$), `normalized_yield_scale_invariance`, `constant_pool_no_gain` `[pcc:unverified]`.
2. **Selection-Overhead Charging (`14` theorems):** `overhead_eliminates_savings`, `overhead_strictly_hurts`, `selection_overhead_charging_ratio` & `selection_overhead_charging_ratio_strict` ($M \cdot T_{\text{eval}} \ge (1 - \rho_{\text{gain}}) C_{\text{base}} \implies$ net loss), `zero_edge_pool_strictly_worse`, `oracle_pool_beaten_by_mean_when_overhead_exceeds_delta`, `pair_table_strictly_beats_algebraic`, `algebraic_per_rel_strictly_exceeds_pt`, `hand_rule_beats_charged_ridge`, `gated_fallback_zero_overhead` `[pcc:unverified]`.
3. **Prime-Degree Rigidity & Composite Witness (`22` theorems):** `prime_degree_no_proper_subfield`, `prime_degree_product_space_expansion` ($\dim(V \cdot V) \ge k + 1$), `prime_degree_frobenius_rigidity` ($\dim(V \cap V^2) \le k - 1 \land \dim(V + V^2) \ge k + 1$ for $1 < k < \mathrm{ord}_n(2)$), constructive primality proofs `prime_13/17/19/23`, exact multiplicative-order proofs `ord2_mod_13` (`12`), `ord2_mod_17` (`8`), `ord2_mod_19` (`18`), `ord2_mod_23` (`11`), `panel2_k_strictly_below_all_ord2` ($k \in \{5,6,7\} < \min \mathrm{ord}_n(2) = 8$), and `composite_subfield_witness` / `composite_subfield_gt_10x_drop` `[pcc:unverified]`.
4. **$\Omega(\sqrt{N / |\mathrm{Aut}|})$ Invariance & `m = 2` Barriers (`20` theorems):** `finite_pool_selection_preserves_sqrt_aut`, `band_selection_preserves_sqrt_aut_exponent`, `m2_pair_table_single_rel_sqrt_barrier`, `m2_full_la_two_thirds_barrier` ($27 N^2 \le 4(B^2 + C)^3$), `prime_field_sqrt_fb_setup_linear`, `cofactor_2/4_preserves_nonzero_mod_odd`, and `wave61a_master_obstruction_synthesis` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `30/30` (`100%`) top-1 subfield accuracy on `n in {12,14,16}`, real cost drop `> 10x`, A/A null `~1/32` | **`30/30` (`100.0%`)**, gate open `30/30`, real speedup `42.3x / 64.5x / 112.5x` (`min 42.32x`), gated A/A null `0.0333` (`1/30`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `0` rigidity violations; norm $m=2$ OOS $R^2 \le 0.05$, top-1/mean `[0.97, 1.03]`; raw-cost `ic-ridge-full` matches `max |B|` and loses under `M=64` overhead | `0/3,072` cap/vv violations; norm $m=2$ mean OOS $R^2 = 0.0500$ (11/12 gates closed), top-1/mean **`0.9999`** (A/A `1.0073`); raw full/hand = **`0.9999`**, mean charged pool = **`3.58x`** | **Confirmed** `[pcc:unverified]` |
| **P3** | `100%` verified binary E2E solves; `pt` beats algebraic `S_3` on `100%`; `<-1, tau>` rho dominates both across `n in {13,17,19,23}` | **`64/64` (`100%`)** verified; `pt` beats `alg_s3` on **`16/16`** (`5.9x..98.9x`); `<-1, tau>` rho beats both on **`16/16`** (`40.9x..152.5x` vs `pt_ridge`) | **Confirmed** `[pcc:unverified]` |
| **P4** | Held-out $E(\mathbb{F}_p)$ OOS $R^2 \le 0.05$, top-1/mean `[0.97, 1.03]`; `96/96` solves show no speedup over random and `W=16` rho wins `24/24` | Held-out OOS $R^2 = -0.0011$ (struct) / `+0.0128` (full), top-1/mean **`0.9927`** (A/A `0.9980`); **`96/96`** verified, `ridge/rand = 0.9845` (`3.70x` charged), `W=16` rho wins **`24/24`** (`slope 0.5273`, `<= 1,952 B`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms only | **`78`** theorems, `0 sorry`, `1.96 s` build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-BPLF-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/LearnedFbSelectionAudit.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0123Z-bin-prime-learned-fb-selection-audit.json`, `benchmarks/20261225-bin-prime-learned-fb-selection-audit/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave61a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
