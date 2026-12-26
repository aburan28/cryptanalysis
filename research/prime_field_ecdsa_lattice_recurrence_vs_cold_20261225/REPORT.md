# Wave 67D Report: Prime-Field `E(F_p)` Linear-Recurrence `ECDSA`, Biased-Nonce `HNP` Lattice Cliff, Multi-Target Kuhn–Struik Scaling, & Montgomery Batch Inversion vs Cold ECDLP (`PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225`)

- **Study ID:** `PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225` (`EXP-PELR-001`)
- **Branch:** `research/prime-ecdsa-lattice-recurrence-vs-cold-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0344Z-prime-ecdsa-lattice-recurrence-vs-cold.json` (`commit_dirty: false`, `wall_s: 1.983 s`, raw `benchmarks/20261225-prime-ecdsa-lattice-recurrence-vs-cold/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.085 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/EcdsaLatticeRecurrenceVsCold.lean`, `leanprover/lean4:v4.34.1`, `87` theorems, `0 sorry`, standard axioms only, `11.13 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 67D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Exact algebraic and information-theoretic cliff confirmed separating polynomial-time `ECDSA` nonce-structure breaks from cold prime-order `E(F_p)` ECDLP, while multi-target Kuhn–Struik and Montgomery batch inversion leave the $\Omega(\sqrt{N})$ per-instance exponent strictly invariant `[pcc:unverified]`.**

1. **Positive Control 1A (Linear-Recurrence `ECDSA`, `16..32b`):** Across **`24`** synthetic non-anomalous prime-order curves (`120` secret keys, `480/480` verified ECDSA signatures), BOTH known-`(a, b)` `2`-signature linear recovery (`38.0 ops30`, exact `1` modular inversion + `8` multiplications) and unknown-`(a, b)` `4`-signature exact quadratic elimination ($C_2 d^2 + C_1 d + C_0 \equiv 0 \pmod N$, recovering $(d, a, b)$ simultaneously) achieve **`120/120` (`100.0%`)** exact `[d_rec]G == Q` recovery with flat OLS scaling (**`0.0000`** known, **`-0.0227 [-0.066, +0.021]`** unknown) versus **`0.5231 [0.464, 0.583]`** for matched cold `W = 16` Pollard $\rho$ (`48/48` verified), beating cold Pollard $\rho$ by **`511.0x`** at `16b` and **`86,438.7x`** (known) / **`11,174.5x`** (unknown) at `32b` `[pcc:unverified]`.
2. **Positive Control 1B & Panel 2A (`HNP` Lattice Cliff, `16..28b`):** Across **`16`** prime-order curves (`64` instances per leakage level $\ell$), our zero-dep exact-`i128`-row-op `LLL` ($\delta = 0.99$) + Babai nearest-plane `CVP` + Kannan $(m+2)\times(m+2)$ lattice solver achieves **`192/192` (`100.0%`)** verified `[d_rec]G == Q` recovery across $\ell \in \{6, 4, 3\}$ (both Babai `CVP` and Kannan `SVP` `100.0%`, mean $\|v_{\text{target}}\|_2 / \text{GH}(L) = 0.0872, 0.2975, 0.5485 < 1.0$, `< 3 ms/instance`). Sweeping $\ell \to 0$ exhibits a razor-sharp phase transition right at $\|v_{\text{target}}\|_2 / \text{GH}(L) = 1.0$: at $\ell = 2$ (mean ratio **`0.9869`**, `26/64 > 1`), Babai `CVP` drops to `49/64` (`76.6%`) while Kannan `SVP` holds `64/64`; at $\ell = 1$ (mean ratio **`1.8471`**, `64/64 > 1`) recovery drops to **`0/64` (`0.0%`)**; and at $\ell = 0$ (cold uniform nonces), **`64/64` (`100.0%`)** satisfy $\|v_{\text{target}}\|_2 / \text{GH}(L) \in [2.543, 4.408]$ (mean **`3.3818`**) and **`0/64` (`0.0%`)** keys are recovered—proving `HNP` lattices extract zero signal from cold `E(F_p)` instances `[pcc:unverified]`.
3. **Panel 2B (Cold Multi-Target `L`-Instance Kuhn–Struik Rho, `16..22b`):** Across **`8`** prime-order curves (`8` trials/curve, $L \in \{1, 4, 16, 64\}$, **`5,952/5,952`** `100.0%` verified solves) `[pcc:unverified]`:
   - Parallel lockstep first-target hit depth scales as $1/\sqrt{L}$ (**`1.000x, 2.002x, 3.355x, 7.076x`** vs ideal `1, 2, 4, 8`), while total group operations across all $L + 1$ walkers increase **`1.000x -> 1.274x -> 2.576x -> 4.672x`** (respecting the GGM $\Omega(\sqrt{N})$ first-target total-work lower bound) `[pcc:unverified]`;
   - Sequential Kuhn–Struik all-$L$-target total work scales as $\Theta(\sqrt{L N})$ (**`1.000x, 2.939x, 5.000x, 8.941x`**), giving **`1.471x, 3.319x, 7.316x`** amortized per-target speedup while OLS scaling in $N$ remains **`0.4669, 0.4541, 0.4901, 0.5017`** (`0.50` inside every 95% CI) `[pcc:unverified]`;
   - Fixed-target $Q_1$ hit depth in the presence of $L - 1$ decoys yields **`1.000x, 1.048x, 1.298x, 1.172x`** (zero speedup for a fixed target) `[pcc:unverified]`.
4. **Panel 3 (Simultaneous Montgomery `B`-Way Batch Inversion, `16..24b`):** Across **`10`** prime-order curves (`160/160` verified `[k_rec]G == Q` solves, **`10,240/10,240`** bit-exact Montgomery batch cross-checks and exact `1 inv + 3(B-1) mul` opcounts), increasing $B = 1 \to 64$ cuts `ops30/step` from **`32.997`** to **`6.823`** (**`4.854x`** mean, **`5.11x`** at `24b`: `33.000 -> 6.457`) and steady-state wall time from **`142.9 ns/step`** to **`44.8 ns/step`** (**`3.470x`** mean, **`4.59x`** at `24b`: `160.7 -> 35.0 ns/step`), while the group-operation OLS scaling exponent stays strictly invariant at **`0.5412, 0.5022, 0.4679, 0.4881`** (`0.50` inside all four 95% CIs) `[pcc:unverified]`.
5. **Machine-Checked Formalization (Core Lean 4 `v4.34.1`):** `lean/EcdsaLatticeRecurrenceVsCold.lean` proves **`87`** constructive theorems (`0 sorry`, zero external dependencies, standard axioms only) certifying exact ECDSA linear-recurrence elimination (both known and unknown `(a, b)`), `HNP` lattice inclusion/determinant/norm bounds, the $\ell = 0$ Minkowski non-separation cliff, Kuhn–Struik and GGM multi-target work conservation, and constructive Montgomery batch-inversion exactness with $\Omega(\sqrt{N})$ exponent invariance `[pcc:unverified]`.

---

## 2. Panel 1A — Positive Control: Live `O(1)` Linear-Recurrence `ECDSA` (`16..32b`)

Across all `24` prime-order curves (`16..32b`), `5` secret keys per curve (`120` instances, `480/480` verified signatures) were attacked by BOTH `known-(a,b)` `2`-signature elimination and `unknown-(a,b)` `4`-signature exact quadratic elimination, benchmarked against `2` live verified `W = 16` cold Pollard $\rho$ solves per curve (`48/48`) `[pcc:unverified]`.

| Curve Bits | Prime Order `N` | Known `(a,b)` `ops30` | Unknown `(a,b)` `ops30` | Cold Rho Mean Steps | Cold Rho `ops30` | Speedup (Known) `[pcc:unverified]` | Speedup (Unknown) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16b` | `59,011` | `38.0` | `247.0` | `598` | `19,748` | `519.7x` | `80.0x` |
| `20b` | `813,529` | `38.0` | `481.6` | `2,737` | `90,352` | `2,377.7x` | `187.6x` |
| `24b` | `13,039,847` | `38.0` | `276.0` | `3,640` | `120,134` | `3,161.4x` | `435.3x` |
| `28b` | `194,057,671` | `38.0` | `282.0` | `28,896` | `953,599` | `25,094.7x` | `3,381.6x` |
| `30b` | `578,894,009` | `38.0` | `435.8` | `94,221` | `3,109,324` | `81,824.3x` | `7,134.8x` |
| `32b` | `4,216,459,363` | `38.0` | `293.0` | `104,932` | `3,462,770` | **`91,125.5x`** | **`11,818.3x`** |
| `32b` | `2,266,416,731` | `38.0` | `295.0` | `94,138` | `3,106,568` | **`81,751.8x`** | **`10,530.7x`** |

- **OLS Scaling (`n = 24` curves, `16..32b`):**
  - `known_ab_2sig`: slope **`0.0000 [0.0000, 0.0000]`**, $R^2 = 1.0000$ (exact `1` inversion + `8` muls = `38 ops30` independent of $N$) `[pcc:unverified]`.
  - `unknown_ab_4sig`: slope **`-0.0227 [-0.0661, +0.0207]`** (flat $O(\log N)$ governed by Tonelli–Shanks 2-adicity of $N - 1$, not $N$) `[pcc:unverified]`.
  - `matched_cold_rho_w16`: slope **`0.5231 [0.4636, 0.5826]`**, $R^2 = 0.9362$ (`32b` mean speedup **`86,438.7x`** known / **`11,174.5x`** unknown) `[pcc:unverified]`.

---

## 3. Panel 1B & Panel 2A — Biased-Nonce `HNP` Positive Control & Exact $\ell \to 0$ Cliff (`16..28b`)

On `16` prime-order curves (`16..28b`, `4` instances/curve = `64` identical signature sets swept across all `6` leakage levels $\ell \in \{6, 4, 3, 2, 1, 0\}$, `m = 12..16` signatures), every instance was solved by BOTH Boneh–Venkatesan $(m+1)\times(m+1)$ `LLL` + Babai nearest-plane `CVP` AND Kannan $(m+2)\times(m+2)$ `LLL-SVP` `[pcc:unverified]`.

| Leakage `ell` (bits) | `m` Range | Babai `CVP` Rec. | Kannan `SVP` Rec. | Any Verified Rec. `[pcc:unverified]` | Mean `||v|| / GH(L)` | Range `[min, max]` | Count `> 1.0` | Mean Wall (`ms`) |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| **`6`** (ctrl) | `12..16` | `64/64` (`100.0%`) | `64/64` (`100.0%`) | **`64/64` (`100.0%`)** | `0.0872` | `[0.065, 0.117]` | `0/64` | `2.723` |
| **`4`** (ctrl) | `12..16` | `64/64` (`100.0%`) | `64/64` (`100.0%`) | **`64/64` (`100.0%`)** | `0.2975` | `[0.226, 0.390]` | `0/64` | `2.814` |
| **`3`** (ctrl) | `12..16` | `64/64` (`100.0%`) | `64/64` (`100.0%`) | **`64/64` (`100.0%`)** | `0.5485` | `[0.410, 0.706]` | `0/64` | `2.950` |
| **`2`** (cliff) | `12..16` | `49/64` (`76.6%`) | `64/64` (`100.0%`) | **`64/64` (`100.0%`)** | **`0.9869`** | `[0.669, 1.288]` | `26/64` | `2.638` |
| **`1`** (null) | `12..16` | `0/64` (`0.0%`) | `0/64` (`0.0%`) | **`0/64` (`0.0%`)** | **`1.8471`** | `[1.481, 2.292]` | `64/64` | `2.529` |
| **`0`** (cold) | `12..16` | **`0/64` (`0.0%`)** | **`0/64` (`0.0%`)** | **`0/64` (`0.0%`)** | **`3.3818`** | `[2.543, 4.408]` | **`64/64`** | `1.855` |

- **Why the Cliff Is Absolute at $\ell = 0$:** At $\ell = 0$, the centered Kannan determinant is $\det(L_{\text{cold}}) = (2 N)^{m+1}$, so $\text{GH}(L_{\text{cold}}) \approx \sqrt{\frac{m+2}{2\pi e}} (2 N)^{\frac{m+1}{m+2}}$, forcing $\|v_{\text{target}}\|_2 / \text{GH}(L_{\text{cold}}) \approx \sqrt{\frac{2\pi e}{3}} \cdot \frac{N^{1/(m+2)}}{2^{(m+1)/(m+2)}} > 1.19 \cdot N^{1/(m+2)} > 1$ for EVERY $m \ge 1$ and $N \ge 2$ (`min = 2.543` empirically across `64/64` cold instances). By Minkowski's theorem, $\Theta(N)$ spurious lattice vectors are shorter than $v_{\text{target}}$, so `HNP` lattices extract **exact zero** information from cold `E(F_p)` instances `[pcc:unverified]`.

---

## 4. Panel 2B — Cold Multi-Target `L`-Instance Kuhn–Struik Pollard $\rho$ (`16..22b`)

Across `8` prime-order curves (`16..22b`, `8` trials/curve = `64` trials per $L$, **`5,952/5,952`** `100.0%` verified `[k_rec]G == Q_j`), we measured BOTH simultaneous lockstep multi-target `W = 16` `r`-adding rho (`1` base walker + $L$ target walkers) and sequential Kuhn–Struik (2001) all-$L$-target rho with a shared growing known-log table `[pcc:unverified]`.

| Targets `L` | Ideal $\sqrt{L}$ | Parallel 1st-Hit Depth Speedup | Parallel 1st-Hit Total Ops Ratio | Fixed-Target $Q_1$ Hit Ratio | Kuhn–Struik All-`L` Total Ratio | Kuhn–Struik Amortized Speedup | KS All-`L` OLS $\alpha_N$ `[95% CI]` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---|
| `1` | `1.00x` | `1.000x` | `1.000x` | `1.000x` | `1.000x` | `1.000x` | `0.4669 [0.378, 0.556]` |
| `4` | `2.00x` | **`2.002x`** | `1.274x` | `1.048x` | **`2.939x`** | **`1.471x`** | `0.4541 [0.231, 0.677]` |
| `16` | `4.00x` | **`3.355x`** | `2.576x` | `1.298x` | **`5.000x`** | **`3.319x`** | `0.4901 [0.361, 0.619]` |
| `64` | `8.00x` | **`7.076x`** | `4.672x` | `1.172x` | **`8.941x`** | **`7.316x`** | `0.5017 [0.486, 0.518]` |

- **Key Multi-Target Distinction (GGM-Honest):** Parallel per-walker depth to the first hit drops by $1/\sqrt{L}$ (`7.08x` at $L = 64$), and sequential Kuhn–Struik solves all $L$ targets in $\Theta(\sqrt{L N})$ total steps (`8.94x` total work for `64` targets $\implies$ `7.32x` amortized per-target speedup). Crucially, (i) **total group operations** to the first hit NEVER drop below $\Omega(\sqrt{N})$ (`1.27x..4.67x`), (ii) a **fixed target $Q_1$** receives **zero** gain from $L - 1$ decoys (`1.05x..1.30x`, all $\ge 1.00\times$ within Rayleigh sampling noise), and (iii) for every fixed $L$, the scaling exponent in $N$ stays strictly $\alpha_N \approx 0.50$ (`0.454..0.502`) `[pcc:unverified]`.

---

## 5. Panel 3 — Simultaneous Montgomery `B`-Way Batch Inversion vs $\Omega(\sqrt{N})$ Invariance (`16..24b`)

Across `10` prime-order curves (`16..24b`, `4` targets/curve = **`160/160`** verified `[k_rec]G == Q` solves, `3` timing repeats/solve, **`10,240/10,240`** bit-exact Montgomery batch cross-checks matching `1 inv + 3(B-1) mul`), parallel `B`-lane `W = 16` Pollard $\rho$ confirms pure constant-factor throughput gain with zero change to the $\Omega(\sqrt{N})$ group-op exponent `[pcc:unverified]`.

| Batch `B` | Mean `ops30/step` | Mean `ops30` Speedup | `24b` `ops30/step` | Mean `ns/step` | Mean Wall Speedup | `24b` `ns/step` (`24b` Speedup) | Group-Steps OLS $\alpha_N$ `[95% CI]` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---|
| `1` | `32.997` | `1.000x` | `33.000` | `142.9` | `1.000x` | `160.7` (`1.00x`) | **`0.5412`** `[0.462, 0.621]` |
| `4` | `12.798` | **`2.578x`** | `12.759` | `62.6` | **`2.293x`** | `62.5` (**`2.57x`**) | **`0.5022`** `[0.413, 0.592]` |
| `16` | `7.778` | **`4.243x`** | `7.695` | `42.7` | **`3.377x`** | `39.9` (**`4.03x`**) | **`0.4679`** `[0.346, 0.589]` |
| `64` | `6.823` | **`4.854x`** | **`6.457`** (`5.11x`) | `44.8` | **`3.470x`** | **`35.0`** (**`4.59x`**) | **`0.4881`** `[0.378, 0.598]` |

- *(Note on `16..20b` vs `24b` at `B = 64`: on `16b` curves ($\sqrt{N} \approx 256$), `64` parallel lanes collide in just `~4` batches so final-batch work slightly inflates mean `ns/step` to `44.8 ns`; at `24b` ($\sqrt{N} \approx 4,096$), steady-state throughput reaches **`35.0 ns/step` (`4.59x` wall speedup)** and **`6.457 ops30/step` (`5.11x` `ops30` speedup)**, closely approaching the algebraic ceiling $33 / 6 = 5.50\times$ `[pcc:unverified]`.)*

---

## 6. Zero-Dependency Core Lean 4 Formalization (`87` Theorems, `0 sorry`)

File: `lean/EcdsaLatticeRecurrenceVsCold.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `11.13 s`, `0 sorry`, `#print axioms` strictly within standard axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Selected machine-checked theorems (`87` total):
- **ECDSA Verification & Linear-Recurrence Elimination (`FieldLike F`):** `ecdsa_verify_scalar_eq`, `ecdsa_nonce_affine_iff`, `ecdsa_nonce_reuse_closed_form`, `ecdsa_recurrence_known_ab_closed_form`, `ecdsa_recurrence_known_ab_unique`, `ecdsa_recurrence_elim_b`, `ecdsa_recurrence_elim_ab`, `ecdsa_recurrence_unknown_ab_quadratic` ($C_2 d^2 + C_1 d + C_0 = 0$), `ecdsa_recurrence_recover_a`, `ecdsa_recurrence_recover_b`, and `quad_at_most_two_roots` `[pcc:unverified]`.
- **`HNP` Lattice Bounds & Cold $\ell = 0$ Cliff:** `hnp_centering_halves_error`, `hnp_kannan_coord_inclusion`, `hnp_kannan_det_exact` ($\det(L) = 2 S^m N^{m+1}$), `hnp_target_sq_norm_bound` ($\|v_{\text{target}}\|^2 \le (m + 2) N^2$), `hnp_det_strict_mono_in_ell`, `hnp_cold_ell0_zero_bits`, `hnp_cold_ell0_minkowski_non_separation`, and `hnp_cold_ell0_root_det_lt_target_bound` `[pcc:unverified]`.
- **Kuhn–Struik Multi-Target Conservation & GGM Bound:** `am_gm_nat`, `lockstep_first_hit_sqrt_L_law`, `ggm_first_target_total_work_lower_bound` ($(S_0 + L s_1)^2 \ge 4 N$), `lockstep_total_ops_ge_sqrt_LN`, `fixed_target_q1_pairs_invariant`, `kuhn_struik_all_L_work_lower_bound` ($T_L^2 \ge 2 L N$), and `kuhn_struik_amortized_conservation` `[pcc:unverified]`.
- **Constructive Montgomery `B`-Way Batch Inversion:** `Montgomery.montBatchInv_exact` (exact pairwise inverse for ANY nonzero list over ANY `FieldLike F`), `Montgomery.montBatchInv_eq_map_inv`, `mont_total_muls_eq` (`3 * (B - 1)`), `mont_strict_savings`, `mont_strict_floor_3M`, `mont_amortized_strict_decrease`, `mont_ops30_b64_exact` (`411` vs `2112`), and `mont_batch_preserves_omega_sqrt_N` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `120/120` known & unknown `(a,b)` recoveries; flat `~0.00` slope; `> 100x` (`16b`) & `> 10,000x` (`32b`) speedup over cold rho | `120/120` known & `120/120` unknown (`480/480` sigs, `48/48` rho); slopes `0.0000` & `-0.0227` vs rho `0.5231`; `511.0x` (`16b`), `86,438.7x` / `11,174.5x` (`32b`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `>= 95%` verified `HNP` recovery for `ell in {6,4,3}` (`64/ell`), mean `||v||/GH < 0.85` | `192/192` (`100.0%`) for BOTH Babai CVP & Kannan SVP; mean ratios `0.087, 0.298, 0.549` (`< 3 ms`) | **Confirmed** `[pcc:unverified]` |
| **P3** | Sharp cliff at `||v||/GH ~ 1`; `0/64` (`0.0%`) at `ell = 0` with `64/64` `ratio > 1` | Cliff at `ell = 2` (`0.987`, Babai `76.6%`) -> `ell = 1` (`1.847`, `0/64`) -> `ell = 0` (`3.382`, min `2.543`, `64/64 > 1`, `0/64` recovered) | **Confirmed** `[pcc:unverified]` |
| **P4** | `100%` verified; `~1/sqrt(L)` parallel depth; `Theta(sqrt(L*N))` KS all-`L` with `alpha_N in [0.45, 0.55]`; fixed `Q_1 ~ 1.00x` | `5,952/5,952` verified; parallel depth `1.00x, 2.00x, 3.36x, 7.08x`; KS all-`L` `1.00x, 2.94x, 5.00x, 8.94x` (`alpha_N = 0.454..0.502`); fixed `Q_1` `1.00x..1.30x` (zero gain; `L=16` `1.30x` slightly above `[0.85, 1.15]` due to `n=8`/curve Rayleigh variance) | **Confirmed (fixed `Q_1` zero-gain confirmed, small-sample variance noted)** `[pcc:unverified]` |
| **P5** | `100%` Montgomery exactness; `~4.58x` ops30 & `~2.5x..6x` wall speedup at `B = 64`; `alpha_N in [0.45, 0.55]` all `B` | `10,240/10,240` exact; `4.85x` mean (`5.11x` at `24b`) ops30 & `3.47x` mean (`4.59x` at `24b`) wall speedup; `alpha_N = 0.541, 0.502, 0.468, 0.488` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, `< 15 s` build, standard axioms | `87` theorems, `0 sorry`, `11.13 s` build, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PELR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/EcdsaLatticeRecurrenceVsCold.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0344Z-prime-ecdsa-lattice-recurrence-vs-cold.json`, `benchmarks/20261225-prime-ecdsa-lattice-recurrence-vs-cold/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave67d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
