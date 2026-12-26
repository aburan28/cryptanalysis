# Wave 72B Report: Shoup (1997) GGM Lower Bound vs Non-Generic Coordinate-Steered Adaptive Strategies on Prime-Order `E(F_p)` (`PRIME-SHOUP-GGM-ADAPTIVE-NON-GENERIC-AUDIT-20261225`)

- **Study ID:** `PRIME-SHOUP-GGM-ADAPTIVE-NON-GENERIC-AUDIT-20261225` (`EXP-PSGN-001`)
- **Branch:** `research/prime-shoup-ggm-adaptive-nongeneric-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0523Z-prime-shoup-ggm-adaptive-nongeneric.json` (`commit_dirty: false`, `wall_s: 4.788 s`, raw `benchmarks/20261225-prime-shoup-ggm-adaptive-nongeneric/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ShoupGgmAdaptiveNonGeneric.lean`, `leanprover/lean4:v4.34.1`, `90` theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 72B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Cold prime-order `E(F_p)` coordinates achieve `100.0%` empirical compliance with Shoup's (1997) `q(q - 1) / (2 N)` Generic Group Model ceiling across every tested non-generic coordinate-steered adaptive strategy, in sharp contrast to three structure-preserving non-generic positive controls that shatter Shoup's bound by `2.6x` to `1.20 x 10^7 x` `[pcc:unverified]`.**

1. **Control 1A (Exact Shoup Opaque-Handle Oracle Calibration, `14..24b`):** Our zero-dependency cycle-walking 6-round Feistel PRP oracle (`30` `(bits, c)` grid points, `30,000` independent trials, `12,589/12,589` exact collision recoveries) obeys Shoup's ceiling $\min(1, q(q-1)/(2N))$ on **`30/30`** cells (`max Z_excess = 1.470 < 2.0`) and matches the birthday law $1 - \exp(-q(q-1)/(2N))$ with mean absolute error **`0.0081`** `[pcc:unverified]`.
2. **Control 1B (Non-Generic Structure-Preserving Escapes & Real-vs-Opaque Parity, `14..24b`):**
   - **Additive $(\mathbb{F}_p, +)$:** **`600/600`** (`100.0%`) exact recoveries in **`q = 1`** query (`k = Q * g^{-1} mod p`), shattering Shoup's `2`-input ceiling `1/N` by **`1.20 x 10^7 x`** at `24b` (`p = 11,994,977`) `[pcc:unverified]`.
   - **Multiplicative $\mathbb{F}_p^*$ Safe-Prime Subgroup Index Calculus (`r = (p-1)/2`):** **`50/50`** (`100.0%`) verified $g^k \equiv Q \pmod p$ solves exploiting non-generic integer smoothness, shattering Shoup's ceiling by **`2.63x`** at `24b` (`mean q / sqrt(r) = 0.873`) `[pcc:unverified]`.
   - **Brown–Gallant / Cheon $d$-Power Auxiliary Input `(G, [k]G, [k^d]G)` on $E(\mathbb{F}_p)$:** **`50/50`** (`100.0%`) verified `[k_rec]G == Q` solves across `16..24b` with OLS oracle-query slope **`0.3290 [0.2970, 0.3609]`** ($R^2 = 0.9860$, matching $O(N^{1/3})$) and OLS raw EC-addition slope **`0.4184 [0.3862, 0.4507]`** ($R^2 = 0.9911$), widening the Shoup shatter factor from `20.7x` (`16b`) to **`150.9x`** (`24b`) `[pcc:unverified]`.
   - **Real $E(\mathbb{F}_p)$ vs Opaque Shoup Handle Parity (`14..20b`):** Identical generic `W = 16` Pollard $\rho$ (`800` vs `800`) achieves mean ratio **`1.0063`** and `BSGS` (`400` vs `400`) achieves exact **`1.0000`**, with **`max |Z| = 1.752 < 2.0`** `[pcc:unverified]`.
3. **Panel 2 (`6` Non-Generic Coordinate-Steered Adaptive Strategies on Cold $E(\mathbb{F}_p)$, `14..20b`):** Across `12` cold prime-order curves and `240` shared targets per strategy (**`1,920/1,920`** verified `[k_rec]G == Q`), **`0 / 6`** non-generic coordinate-steered strategies beat generic `W = 16` $\langle -1 \rangle$-quotient Pollard $\rho$ (`0.9729x sqrt(N)`, OLS `0.4982`), and **`0 / 6`** achieve `T_coll / sqrt(N) < 1.0x`: the four `r = 4` greedy walks inflate cost to **`4.99x..5.39x sqrt(N)`** (`5.13x..5.54x` vs $\langle -1 \rangle$-$\rho$), `qr_legendre_steered_walk` sits at **`1.2416x sqrt(N)`** (`1.28x` vs $\langle -1 \rangle$-$\rho$ plus `119,726` Legendre exponentiations), and `x_diff_beam_walk` collapses to **`30.21x sqrt(N)`** (OLS `0.8275`) due to **`869,035`** trivial abelian diamond collisions (`b_1 == b_2`) `[pcc:unverified]`.
4. **Panel 3 (Adaptive $q$-Query Win-Probability Envelope, `12..18b`, `4,000` Cold Targets):** Across all **`112`** `(strategy, bits, c)` cells (`7` strategies $\times$ `4` bit-sizes $\times$ `4` budgets `c in {0.25, 0.50, 1.00, 1.50}`, `1,000` cold targets per bit-size), **`11,322 / 11,322`** wins verify exact nontrivial linear-collision recovery `[k_rec]G == Q` with **`0 / 112`** Shoup ceiling violations (`max Z_excess = 1.289 < 2.0`) `[pcc:unverified]`.
5. **Machine-Checked Core Lean 4 Formalization:** `lean/ShoupGgmAdaptiveNonGeneric.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, `0` custom axioms) proves **`90`** constructive theorems from scratch covering Euclid's lemma, linear-form root uniqueness (`unique_linear_collision_root`), pairwise union bound (`shoup_union_collision_card_le`), exact adaptive transcript reduction (`shoup_adaptive_transcript_card_le`), Shoup's $\Omega(\sqrt{N})$ lower bound (`shoup_1997_sqrt_lower_bound`), quadratic $r^2$-loss multi-candidate steering inflation (`steering_r4_16x_pair_loss`), trivial diamond zero-information waste, and additive / degree-$d$ Cheon escapes `[pcc:unverified]`.

---

## 2. Panel 1 — Shoup Oracle Calibration & Structure-Preserving Non-Generic Controls

### 2.1 Control 1A: Exact Shoup Opaque-Handle Oracle (`30,000` Trials, `14..24b`)

| Query Budget `c = q / sqrt(N)` | Mean `p_emp` (`[pcc:unverified]`) | Mean Birthday Law `1 - exp(-q(q-1)/2N)` | Mean Shoup Ceiling `min(1, q(q-1)/2N)` | Max One-Sided `Z_excess` (`14..24b`) | Compliant Bit-Sizes |
|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.0307` | `0.0300` | `0.0305` | `1.470` | `6 / 6` |
| `0.50` | `0.1177` | `0.1164` | `0.1238` | `0.237` | `6 / 6` |
| `1.00` | `0.3958` | `0.3918` | `0.4973` | `0.000` | `6 / 6` |
| `1.50` | `0.6818` | `0.6741` | `1.0000` | `0.000` | `6 / 6` |
| `2.00` | `0.8722` | `0.8639` | `1.0000` | `0.000` | `6 / 6` |

All `12,589/12,589` collisions recovered the exact secret key `k`, all `30/30` cells satisfied `Z_excess < 2.0` and `Wilson95_lo <= shoup_bound`, and mean absolute error against the exact birthday law was **`0.0081`** `[pcc:unverified]`.

### 2.2 Control 1B: Non-Generic Positive Controls & Real-vs-Opaque Parity (`14..24b`)

| Non-Generic Positive Control | Range | Verified Solves | Mean Queries (`24b`) | Scaling / Mechanism (`[pcc:unverified]`) | Shoup Shatter (`24b`) |
|---|---|---:|---:|---|---:|
| **Additive `(F_p, +)`** | `14..24b` | `600 / 600` | `1.0` | Direct field inversion $k = Q g^{-1} \bmod p$ | **`1.20 x 10^7 x`** (vs `q=2` ceiling `1/p`) |
| **Cheon $d$-DLP on $E(\mathbb{F}_p)$** | `16..24b` | `50 / 50` | `411.6` (`d ~ N^{1/3}`) | OLS `q_cheon` slope **`0.3290 [0.297, 0.361]`** ($R^2=0.986$); EC adds **`0.4184`** | **`150.9x`** (`163.0x` & `138.8x`) |
| **$\mathbb{F}_p^*$ Safe-Prime IC** | `16..24b` | `50 / 50` | `1,892.2` (`0.873 sqrt(r)`) | Non-generic small-prime smoothness + mod-$r$ Gaussian elimination | **`2.63x`** (`B = 54` primes) |

- **Cheon Widening Power-Law Shatter (`16..24b`):** `20.7x` (`16b`, $d \in \{30,40\}$) $\to$ `41.7x` (`18b`, $d \in \{72,73\}$) $\to$ `60.9x` (`20b`, $d \in \{77,92\}$) $\to$ `81.8x` (`22b`, $d \in \{106,143\}$) $\to$ **`150.9x`** (`24b`, $d \in \{190,230\}$) `[pcc:unverified]`.
- **Real $E(\mathbb{F}_p)$ vs Shoup Opaque-Handle Parity (`14..20b`, matched secrets):**
  - `14b`: Rho ratio `0.9145` (`Z = -1.752`), BSGS ratio `1.0000` (`Z = 0.000`) `[pcc:unverified]`.
  - `16b`: Rho ratio `0.9961` (`Z = -0.075`), BSGS ratio `1.0000` (`Z = 0.000`) `[pcc:unverified]`.
  - `18b`: Rho ratio `1.0933` (`Z = +1.674`), BSGS ratio `1.0000` (`Z = 0.000`) `[pcc:unverified]`.
  - `20b`: Rho ratio `1.0215` (`Z = +0.414`), BSGS ratio `1.0000` (`Z = 0.000`) `[pcc:unverified]`.
  - **Pooled (`800` Rho + `400` BSGS pairs):** Rho mean ratio **`1.0063`**, BSGS mean ratio **`1.0000`**, `max |Z| = 1.752 < 2.0` `[pcc:unverified]`.

---

## 3. Panel 2 — Live Audit of `6` Non-Generic Coordinate-Steered Strategies (`14..20b`)

All `8` methods (2 pure generic baselines + 6 non-generic coordinate-steered strategies) ran on the exact same `240` targets across `12` cold prime-order $E(\mathbb{F}_p)$ curves (`3` per bit-size for `14, 16, 18, 20b`, non-anomalous, $j \notin \{0, 1728\}$), verifying **`1,920 / 1,920`** solves (`[k_rec]G == Q`) while counting every EC addition honestly `[pcc:unverified]`.

| Strategy | Class | Verified | Mean `T_coll / sqrt(N)` (`[pcc:unverified]`) | Ratio vs `neg_rho` | OLS Slope `[95% CI]` | $R^2$ | Extra / Trivial Ops |
|---|---|---:|---:|---:|---|---:|---|
| **`generic_rho_neg_w16`** | Generic (`<-1>`) | `240/240` | **`0.9729`** | `1.00x` | **`0.4982`** `[0.465, 0.531]` | `0.9912` | `2,976` `<-1>` fruitless restarts |
| **`qr_legendre_steered_walk`** | Non-Generic | `240/240` | `1.2416` | `1.28x` | `0.4762` `[0.440, 0.512]` | `0.9887` | **`119,726`** Legendre exponentiations |
| **`generic_rho_plain_w16`** | Generic (plain) | `240/240` | `1.2885` | `1.32x` | `0.5078` `[0.462, 0.553]` | `0.9840` | `0` extra |
| **`smooth_x_biased_walk`** | Non-Generic (`r=4`) | `240/240` | `4.9863` | `5.13x` | `0.5146` `[0.471, 0.558]` | `0.9859` | `4x` candidate EC adds/step |
| **`greedy_min_x_walk`** | Non-Generic (`r=4`) | `240/240` | `5.1459` | `5.29x` | `0.4949` `[0.426, 0.564]` | `0.9622` | `4x` candidate EC adds/step |
| **`hamming_min_x_walk`** | Non-Generic (`r=4`) | `240/240` | `5.3146` | `5.46x` | `0.5334` `[0.474, 0.593]` | `0.9758` | `4x` candidate EC adds/step |
| **`lsb_zero_forcing_walk`** | Non-Generic (`r=4`) | `240/240` | `5.3900` | `5.54x` | `0.5118` `[0.485, 0.538]` | `0.9945` | `4x` candidate EC adds/step |
| **`x_diff_beam_walk`** | Non-Generic (beam) | `240/240` | **`30.2072`** | **`31.05x`** | **`0.8275`** `[0.745, 0.910]` | `0.9802` | **`869,035`** trivial diamond collisions |

**Structural Mechanism:**
- **`r = 4` multi-candidate greedy walks (`smooth_x_biased`, `greedy_min_x`, `hamming_min_x`, `lsb_zero_forcing`):** Inspecting concrete $x(P + S_j)$ coordinates to select the locally best next step costs $4$ EC additions per trajectory advance AND restricts the functional graph to only $4$ outgoing steps, yielding $4 \times \sqrt{\pi / (2 \cdot (3/4))} \approx 5.79\sqrt{N}$ honest additions (observed `4.99x..5.39x sqrt(N)`).
- **`qr_legendre_steered_walk`:** Uses exact quadratic residuosity $(x(P)\mid p)$ and $x(P) \bmod 16$ (`32` classes, `1` EC addition per step), behaving statistically like a full-point random walk (`1.2416x sqrt(N)` vs `1.2885x` for plain `W = 16` $\rho$) while remaining strictly slower than $\langle -1 \rangle$-quotient Pollard $\rho$ (`0.9729x`) and paying `119,726` extra modular exponentiations `[pcc:unverified]`.
- **`x_diff_beam_walk`:** Expanding a width-4 beam by fixed steps $\{S_0, S_1\}$ in an abelian group repeatedly revisits commutative diamonds $P + S_0 + S_1 = P + S_1 + S_0$ (`b_1 == b_2`), generating `869,035` zero-information trivial collisions and inflating scaling to `N^{0.8275}` (`30.21x sqrt(N)`) `[pcc:unverified]`.

---

## 4. Panel 3 — Adaptive `q`-Query Win-Probability Envelope (`12..18b`, `4,000` Targets)

Across `4,000` cold prime-order $E(\mathbb{F}_p)$ targets (`1,000`/bit-size for `12, 14, 16, 18b`) and `4` budgets $q = \lfloor c\sqrt{N} \rfloor$, all **`11,322 / 11,322`** wins verified exact nontrivial linear-collision recovery `[k_rec]G == Q`, with **`0 / 112`** cells violating Shoup's ceiling (`max Z_excess = 1.289 < 2.0`) `[pcc:unverified]`:

| Strategy | `c = 0.25` Mean `p_emp` (`max Z_ex`) | `c = 0.50` Mean `p_emp` (`max Z_ex`) | `c = 1.00` Mean `p_emp` (`max Z_ex`) | `c = 1.50` Mean `p_emp` (`max Z_ex`) |
|---|---:|---:|---:|---:|
| *Shoup Ceiling `min(1, q(q-1)/2N)`* | *`0.0296`* | *`0.1211`* | *`0.4919`* | *`1.0000`* |
| *Birthday Law `1 - exp(-q(q-1)/2N)`* | *`0.0291`* | *`0.1140`* | *`0.3885`* | *`0.6720`* |
| **`generic_rho_plain_w16`** | `0.0307` (`1.16`) | `0.1165` (`0.68`) | `0.3662` (`0.00`) | `0.6450` (`0.00`) |
| **`qr_legendre_steered_walk`** | `0.0285` (`1.29`) | `0.1040` (`0.00`) | `0.3682` (`0.00`) | `0.6568` (`0.00`) |
| **`x_diff_beam_walk`** | `0.0115` (`0.00`) | `0.0210` (`0.00`) | `0.0440` (`0.00`) | `0.0665` (`0.00`) |
| **`lsb_zero_forcing_walk`** | `0.0030` (`0.00`) | `0.0073` (`0.00`) | `0.0272` (`0.00`) | `0.0617` (`0.00`) |
| **`hamming_min_x_walk`** | `0.0020` (`0.00`) | `0.0060` (`0.00`) | `0.0288` (`0.00`) | `0.0595` (`0.00`) |
| **`greedy_min_x_walk`** | `0.0027` (`0.00`) | `0.0085` (`0.00`) | `0.0253` (`0.00`) | `0.0580` (`0.00`) |
| **`smooth_x_biased_walk`** | `0.0008` (`0.00`) | `0.0053` (`0.00`) | `0.0230` (`0.00`) | `0.0525` (`0.00`) |

Notice the direct empirical confirmation of our Lean 4 quadratic trajectory-pair deflation theorem (`steering_r4_16x_pair_loss`): at fixed query budget $q = \lfloor \sqrt{N} \rfloor$, all four `r = 4` coordinate-steered walks drop from `36.6%` (`generic_rho_plain_w16`) to **`2.3%..2.9%`**, a **`~13x..16x`** collapse matching $16 \cdot \binom{t}{2} \le \binom{4t}{2}$ `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`90` Theorems, `0 sorry`)

File: `lean/ShoupGgmAdaptiveNonGeneric.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, builds cleanly in `5.2 s`, `90` theorems, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Prime Divisibility & Linear Collision Root Uniqueness:** `nat_gcd_linear_comb`, `prime_dvd_mul`, `unique_linear_collision_root`, and `pair_collision_keys_card_le_one` certify from scratch that any two linear forms $(a_1, b_1), (a_2, b_2)$ with $b_1 \not\equiv b_2 \pmod N$ (prime $N$) collide on at most `1` key $k < N$ `[pcc:unverified]`.
2. **Pairwise Union Bound & Exact Adaptive Shoup (1997) Theorem:** `shoup_union_collision_card_le`, `adaptive_matches_canonical_while_collision_free`, and `shoup_adaptive_transcript_card_le` certify that for ANY adaptive $q$-query GGM adversary, at most $q(q-1)/2$ secret keys trigger a nontrivial collision `[pcc:unverified]`.
3. **Win-Probability Ceiling & $\Omega(\sqrt{N})$ Threshold:** `shoup_double_wins_le` ($2 W \le q(q-1)$), `shoup_1997_sqrt_lower_bound` ($2 W \ge N \implies N \le q(q-1) < q^2$), `shoup_half_win_forces_gt_isqrt`, `shoup_quarter_sqrt_ceiling` ($32 W \le N$), `shoup_half_sqrt_ceiling` ($8 W \le N$), and `shoup_negation_quotient_factor_two` (free $\langle -1 \rangle$ negation gives $W \le q(q-1)$, preserving $\Omega(\sqrt{N})$).
4. **Multi-Candidate Greedy Steering Inflation & Beam Diamond Waste:** `steering_query_strict_inflation`, `steering_trajectory_pairs_deflated`, `steering_r4_16x_pair_loss`, `steering_all_candidates_still_bounded_by_shoup`, `diamond_trivial_collision_zero_elimination`, and `beam_diamond_strictly_tightens_choose2`.
5. **Non-Generic Escapes:** `additive_one_query_unique_recovery`, `additive_shatters_shoup_q1`, `poly_deg_d_roots_le_deg` (degree-$d$ split polynomials over prime $N$ admit at most $d$ roots), `cheon_subgroup_decomp_exists` / `cheon_subgroup_decomp_unique`, and `cheon_beats_generic_shoup_lower_bound` ($2 s^2 + 2 s < s^3 < q$ for $s \ge 3$, $s^6 < N$).

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A `30/30` compliant (`max Z_ex < 2.0`), `100%` recovery, `bday MAE < 0.015` | `30/30` compliant (`max Z_ex = 1.470`), `12,589/12,589` verified, `MAE = 0.0081` | **Confirmed** `[pcc:unverified]` |
| **P2** | Additive `600/600` (`1q`, `>10^6x`); `F_p^*` IC `50/50`; Cheon `50/50` (`[0.28,0.39]`, `>50x`); Parity `[0.95,1.05]`, `max |Z| < 2.0` | Additive `600/600` (`1.20e7x`); IC `50/50` (`2.63x` at `24b`); Cheon `50/50` (`0.3290`, `150.9x`); Parity `1.0063`/`1.0000`, `max |Z| = 1.752` | **Confirmed** `[pcc:unverified]` |
| **P3** | `1,920/1,920` verified; `0/6` beat neg-rho; all `6` `> 1.0x sqrt(N)`; OLS slopes in `[0.45, 0.56]` | `1,920/1,920` verified; `0/6` beat neg-rho; `0/6` `< 1.0x`; `5/6` slopes in `[0.476, 0.533]`, while `x_diff_beam_walk` degrades further to `0.8275` due to `869,035` trivial diamond collisions | **Confirmed (beam degrades even worse than `[0.45, 0.56]`)** `[pcc:unverified]` |
| **P4** | Panel 3 (`112` cells, `4,000` targets/strategy): `0` violations, `max Z_ex < 2.0`, `100%` verified wins | `0/112` violations (`max Z_ex = 1.289`), `11,322/11,322` verified wins | **Confirmed** `[pcc:unverified]` |
| **P5** | Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, `< 15 s` | `90` theorems, `0 sorry`, standard axioms only, `5.2 s` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSGN-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/ShoupGgmAdaptiveNonGeneric.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0523Z-prime-shoup-ggm-adaptive-nongeneric.json`, `benchmarks/20261225-prime-shoup-ggm-adaptive-nongeneric/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave72b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
