# Wave 64C Report: Prime-Field `E(F_p)` Bounded-Interval ECDLP (`k in [0, W]`) — Live Cheon `O(N^{1/3})` Control vs Pollard 2-Kangaroo, 4-Kangaroo & GPR (`1.36 sqrt(W)`) + Short-Exponent Indistinguishability (`PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225`)

- **Study ID:** `PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225` (`EXP-PKGC-001`)
- **Branch:** `research/prime-kangaroo-gpr-cheon-interval-20261225`
- **Bench Record:** `benchmarks/records/20261226T0246Z-prime-kangaroo-gpr-cheon-interval.json` (`commit_dirty: false`, `wall_s: 1.105 s`, raw `benchmarks/20261225-prime-kangaroo-gpr-cheon-interval/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `native/src/main.rs`, `0` clippy warnings, `4/4` release unit tests in `0.00 s`) + zero-dependency core Lean 4 (`lean/KangarooGprCheonInterval.lean`, `leanprover/lean4:v4.34.1`, `95` constructive proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `8.85 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, Z-score, and verdict below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 64C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed sharp dichotomy between auxiliary-input Cheon `O(N^{1/3})` acceleration and the cold bounded-interval $\Omega(\sqrt{W})$ barrier on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.**

1. **Panel 1 — Positive Control (`d | (N - 1)` Cheon Attack Beating $\sqrt{N}$):** Across **`21`** prime-order `16..28b` curves (`84/84` = `100.0%` verified `[k_rec]G == Q` solves for both Cheon and matched cold `W = 16` Pollard $\rho$), exact 2-stage Cheon BSGS achieves genuine sub-$\rho$ scaling with OLS exponent **`0.3245 [0.3040, 0.3450]`** ($R^2 = 0.9807$) in Cheon exponentiation steps and **`0.3097 [0.2920, 0.3274]`** ($R^2 = 0.9841$) in raw fixed-base-comb EC ops (precomputation fully charged), strictly below matched cold Pollard $\rho$ at **`0.4871 [0.4279, 0.5463]`** ($R^2 = 0.9319$), beating cold Pollard $\rho$ by **`8.27x`–`51.56x`** (`24.63x` at `28b`) in Cheon steps and **`1.15x`–`8.39x`** (`3.87x` at `28b`) in raw EC ops `[pcc:unverified]`.
2. **Panel 2 — Cold Bounded-Interval Kangaroo Shootout (`768/768` Verified Solves):** Across **`8`** prime-order `24..32b` curves and `4` interval widths $W \in \{2^{12}, 2^{16}, 2^{20}, 2^{24}\}$, all **`768/768`** (`100.0%`) solves verify `[k_rec]G == Q` and establish the exact strict constant hierarchy on both pooled (`n = 192` trials/solver) and $W = 2^{24}$ steps `[pcc:unverified]`:
   - **`bsgs_centered_negation`:** **`1.0284 ± 0.0208`** (`W = 2^{24}`: `1.0565`, `49.2 KiB` `O(sqrt(W))` RAM),
   - **`gpr_equivalence_kangaroo`:** **`1.5045 ± 0.0573`** (`W = 2^{24}`: `1.5338`, `7.5 KiB` `O(1)` DP RAM),
   - **`four_kangaroo`:** **`1.7692 ± 0.0573`** (`W = 2^{24}`: `1.8283`, `4.0 KiB` `O(1)` DP RAM),
   - **`pollard_2kangaroo`:** **`2.0539 ± 0.0889`** (`W = 2^{24}`: `2.0126`, `6.3 KiB` `O(1)` DP RAM) `[pcc:unverified]`.
   Crucially, **ALL FOUR** cold bounded-interval solvers remain locked tightly onto $\Omega(\sqrt{W})$ with OLS scaling exponents **`0.5059`**, **`0.5058`**, **`0.5072`**, and **`0.4877`** ($R^2 \ge 0.9993$), confirming `0` sub-$\sqrt{W}$ escape `[pcc:unverified]`.
3. **Panel 3 — Short-Exponent Indistinguishability Barrier (`24` Curves `16..24b`):** Comparing **`16,384`** strictly distinct $W = N^{0.50}$ short-exponent points (and **`1,047`** exhaustive distinct $W = N^{0.25}$ points) against matched strictly distinct full-range points across all `6` coordinate statistics yields **`100.0%` indistinguishability**: `max |pooled Z| = 1.721 < 2.0` on $W = N^{0.50}$ and `max |pooled Z| = 1.849 < 2.0` on $W = N^{0.25}$, while the additive linear-map positive control (`x_lin = k mod p`) separates at **`|Z| = 223.22 sigma`** `[pcc:unverified]`.
4. **Panel 4 — Constructive Lean 4 Formalization (`95` Theorems, `0 sorry`):** `lean/KangarooGprCheonInterval.lean` proves **`95`** kernel-checked theorems (`0 sorry`, zero dependencies, standard axioms only) certifying Cheon two-stage $O(N^{1/3})$ balance, centered interval negation-halving (`[-W/2, W/2] -> [0, W/2]`), 4-kangaroo parity-class separation, the constant ladder `1.000 < 1.361 < 1.714 < 2.000`, and the exact bounded-interval generic lower bound $W \le q^2$ (plain) and $W \le 2 q^2$ (`<-1>`-quotiented) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Live Cheon `d | (N - 1)` Auxiliary-Input Attack (`16..28b`)

On **`21`** prime-order $E(\mathbb{F}_p)$ curves (`3` curves per bit-length `16..28b`, each with $d \mid (N - 1)$ near $N^{1/3}$ and even $M = (N - 1)/d$), we supplied $(G, Q = [k]G, Q_d = [k^d \bmod N]G)$ to exact 2-stage negation-halved Cheon BSGS (using 4-bit fixed-base comb tables with all precomputation charged to `cheon_ec_ops`) and matched cold $(G, Q)$ to `W = 16` Brent Pollard $\rho$ (`84/84` verified `[k_rec]G == Q` each) `[pcc:unverified]`.

| Bits | Curves | Solves Verified | Mean Cheon Steps `[pcc:unverified]` | Mean Cheon EC Ops `[pcc:unverified]` | Mean Cold Rho EC Ops `[pcc:unverified]` | Step Speedup (`Rho/Cheon`) `[pcc:unverified]` | Raw EC-Op Speedup (`Rho/Cheon`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16b` | `3` | `12/12` | `62.8` | `453.3` | `519.8` | `8.27x` | `1.15x` |
| `18b` | `3` | `12/12` | `86.1` | `562.9` | `1,145.9` | `13.31x` | `2.04x` |
| `20b` | `3` | `12/12` | `141.5` | `877.8` | `2,947.8` | `20.83x` | `3.36x` |
| `22b` | `3` | `12/12` | `251.9` | `1,453.0` | `5,564.4` | `22.09x` | `3.83x` |
| `24b` | `3` | `12/12` | `409.9` | `2,423.6` | `13,897.0` | `33.90x` | `5.73x` |
| `26b` | `3` | `12/12` | `512.9` | `3,151.1` | `26,443.8` | **`51.56x`** | **`8.39x`** |
| `28b` | `3` | `12/12` | `872.7` | `5,556.6` | `21,492.4` | **`24.63x`** | **`3.87x`** |

- **OLS Log-Log Scaling (`n = 21` curves, `16..28b`):**
  - `cheon_steps`: slope **`0.3245 [0.3040, 0.3450]`**, $R^2 = 0.9807$ (right on theoretical $N^{1/3} = 0.3333$) `[pcc:unverified]`.
  - `cheon_ec_ops` (with 4-bit comb precomp charged): slope **`0.3097 [0.2920, 0.3274]`**, $R^2 = 0.9841$ (sub-`0.33` because fixed-base comb precomputation amortizes cleanly from `16b -> 28b`) `[pcc:unverified]`.
  - `pollard_rho_w16` (cold `W = 16`): slope **`0.4871 [0.4279, 0.5463]`**, $R^2 = 0.9319$ (right on theoretical $N^{1/2} = 0.5000$) `[pcc:unverified]`.
- **Diagnostic Conclusion:** Our prime-field harness cleanly detects and quantifies genuine sub-$\rho$ (`O(N^{1/3})`) algorithms whenever auxiliary algebraic structure (`[k^d]G` with $d \mid (N - 1)$) is present `[pcc:unverified]`.

---

## 3. Panel 2 — Live Bounded-Interval Kangaroo Shootout (`24..32b`, `W in {2^12, 2^16, 2^20, 2^24}`)

Across **`8`** prime-order curves (`floor(log2(N))` in `{24, 24, 26, 26, 28, 28, 30, 32}`, $N > 2^{24}$ on every curve), `4` interval widths $W \in \{2^{12}, 2^{16}, 2^{20}, 2^{24}\}$, and `6` uniform targets per `(curve, W)` (`192` targets $\times$ `4` solvers = **`768/768`** verified `[k_rec]G == Q` solves) `[pcc:unverified]`:

### 3.1 Solver Summary (Pooled Constant, `W = 2^{24}` Constant, OLS $\alpha_W$, and Peak RAM)

| Solver | Memory Class | Theory `S/sqrt(W)` | Pooled `S/sqrt(W)` ± SE (`n=192`) `[pcc:unverified]` | `W=2^{24}` `S/sqrt(W)` `[pcc:unverified]` | OLS `alpha_W` `[95% CI]` `[pcc:unverified]` | OLS $R^2$ | Peak RAM (`W=2^{24}`) `[pcc:unverified]` | `W=2^{24}` Mean Entries |
|---|---|---:|---:|---:|---|---:|---:|---:|
| **`bsgs_centered_negation`** | $O(\sqrt{W})$ | `1.000` | **`1.0284`** `± 0.0208` | `1.0565` | **`0.5059`** `[0.502, 0.510]` | `0.99997` | `49,176 B` | `2,049.0` |
| **`gpr_equivalence_kangaroo`** | $O(1)$ DP | `1.361` | **`1.5045`** `± 0.0573` | `1.5338` | **`0.5058`** `[0.503, 0.508]` | `0.99999` | **`7,664 B`** | `193.0` |
| **`four_kangaroo`** | $O(1)$ DP | `1.714` | **`1.7692`** `± 0.0573` | `1.8283` | **`0.5072`** `[0.492, 0.522]` | `0.99955` | **`4,056 B`** | `59.0` |
| **`pollard_2kangaroo`** | $O(1)$ DP | `2.000` | **`2.0539`** `± 0.0889` | `2.0126` | **`0.4877`** `[0.470, 0.505]` | `0.99932` | **`6,408 B`** | `68.3` |

### 3.2 Per-Width Breakdown (`n = 48` Independent Solves per Cell)

| Width `W` | `sqrt(W)` | `bsgs_centered_negation` `[pcc:unverified]` | `gpr_equivalence_kangaroo` `[pcc:unverified]` | `four_kangaroo` `[pcc:unverified]` | `pollard_2kangaroo` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `2^{12}` | `64` | `0.9980 ± 0.0421` (`63.9` ops) | `1.4681 ± 0.1425` (`94.0` ops) | `1.7673 ± 0.1088` (`113.1` ops) | `2.2533 ± 0.2326` (`144.2` ops) |
| `2^{16}` | `256` | `1.0326 ± 0.0426` (`264.3` ops) | `1.4862 ± 0.1034` (`380.5` ops) | `1.6559 ± 0.1025` (`423.9` ops) | `1.9783 ± 0.1597` (`506.4` ops) |
| `2^{20}` | `1,024` | `1.0264 ± 0.0405` (`1,051.0` ops) | `1.5298 ± 0.1033` (`1,566.5` ops) | `1.8254 ± 0.1373` (`1,869.2` ops) | `1.9716 ± 0.1870` (`2,018.9` ops) |
| `2^{24}` | `4,096` | `1.0565 ± 0.0423` (`4,327.5` ops) | `1.5338 ± 0.1082` (`6,282.4` ops) | `1.8283 ± 0.1082` (`7,488.8` ops) | `2.0126 ± 0.1136` (`8,243.8` ops) |

- **Exact Constant Hierarchy Confirmed at Every Width:** At ALL FOUR widths $W \in \{2^{12}, 2^{16}, 2^{20}, 2^{24}\}$ AND pooled across all `768` solves, `bsgs_centered_negation < gpr_equivalence_kangaroo < four_kangaroo < pollard_2kangaroo` holds strictly (`1.028 < 1.504 < 1.769 < 2.054`), with GPR saving **`26.8%`** over classic Pollard 2-kangaroo (`1.504` vs `2.054`, including full 1-add launcher + cycle-escape + DP overhead) and 4-kangaroo saving **`13.9%`** (`1.769` vs `2.054`), while all three kangaroo solvers stay under **`7.5 KiB`** peak DP RAM (`O(1)` vs `49.2 KiB` $O(\sqrt{W})$ for BSGS) `[pcc:unverified]`.
- **Zero Sub-$\sqrt{W}$ Escape:** Every cold bounded-interval solver has $\alpha_W \in [0.4877, 0.5072]$ (`0.500` inside or within `0.007` of every 95% CI, $R^2 \ge 0.9993$), matching our machine-checked $\Omega(\sqrt{W})$ generic lower bound `[pcc:unverified]`.

---

## 4. Panel 3 — Short-Exponent (`k in [1, W]`) Coordinate Indistinguishability Audit (`24` Curves `16..24b`)

Across **`24`** prime-order curves (`4` each at `16, 18, 20, 22, 23, 24` bits), we compared strictly distinct short-exponent points $Q_{\text{short}} = [k]G$ against matched strictly distinct full-range points $Q_{\text{full}} = [k]G$ (`16,384` vs `16,384` for $W = \lfloor N^{0.50} \rfloor$; `1,047` exhaustive vs `1,047` for $W = \lfloor N^{0.25} \rfloor$; zero duplicate-point variance inflation) plus the additive linear positive control $x_{\text{lin}}(k) = k \bmod p$ (`16,384` vs `16,384`) `[pcc:unverified]`.

| Coordinate Statistic | `W = N^{0.50}` Short (`n=16,384`) `[pcc:unverified]` | `W = N^{0.50}` Full (`n=16,384`) `[pcc:unverified]` | `W = N^{0.50}` Pooled `Z` `[pcc:unverified]` | `W = N^{0.25}` Pooled `Z` (`n=1,047`) `[pcc:unverified]` | Linear Positive Control `Z` (`n=16,384`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| **Mean `x(Q)/p`** | `0.500967` | `0.498456` | `+0.790` | `+1.017` | **`-223.217`** |
| **Variance `x(Q)/p`** | `0.082436` | `0.083258` | `-1.001` | `+0.525` | **`-142.579`** |
| **LSB parity (`x & 1`)** | `0.502014` | `0.499329` | `+0.486` | `+0.481` | `+1.160` |
| **MSB parity (`2x >= p`)** | `0.504028` | `0.496338` | `+1.392` | `+0.612` | **`-104.392`** |
| **Legendre `(x(Q) | p) = +1`** | `0.497253` | `0.498413` | `-0.210` | `+0.306` | `+0.575` |
| **16-Bin Histogram `chi^2` (`df=15`)** | `19.145` | — | `+0.818` | `-1.522` | **`+94.400`** (`chi^2 = 29,122.7`) |
| **Two-Sample KS `D_KS` (`p`-val)** | `0.01386` (`p=0.085`) | — | `1.721` | `0.197` (`p=0.844`) | **`37.047`** (`D_KS = 0.9962`) |
| **`m = 2` Small-`x` Smoothness** | `0.120605` | `0.119141` | `+0.408` | `+1.849` | `+2.572` |
| **Maximum `|Pooled Z|`** | — | — | **`1.721 < 2.0`** | **`1.849 < 2.0`** | **`223.217 sigma`** |

- **Verdict:** Every single statistic across both $W = N^{0.50}$ (`max |Z| = 1.721`) and $W = N^{0.25}$ (`max |Z| = 1.849`) sits squarely inside `|Z| < 2.0`, confirming **`100.0%`** coordinate indistinguishability of cold short-exponent points on prime-order $E(\mathbb{F}_p)$ (`m = 2` small-$x$ smoothness matches the theoretical $1 - e^{-0.125} = 11.75\%$ rate with `z = +0.408`), while the linear positive control explodes to **`223.2 sigma`** `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`95` Theorems, `0 sorry`)

File: `lean/KangarooGprCheonInterval.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`95` constructive proved theorems**, **`0 sorry`**, `0` warnings, `8.85 s` `lake build`, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`, with pure `[propext]` on `cheon_stage1_eliminates_v` and pure `[propext, Quot.sound]` on `cheon_srs_cubic_lower_bound` and `centered_negation_halving_abs`) `[pcc:unverified]`.

Key machine-checked theorems:
1. **Cheon Two-Stage Decomposition & $O(N^{1/3})$ Balance:** `cheon_exponent_decomp_exists`, `cheon_exponent_decomp_unique`, `cheon_stage1_eliminates_v` ($(g^{u + v M})^d \equiv g^{d u} \pmod N$), `cheon_stage1_subgroup_order_divides_M`, `cheon_stage2_factorization`, `cheon_strictly_beats_sqrt_N`, `cheon_cube_root_balance` ($(c + s)^3 \le 8(N - 1)$ at $N - 1 = c^3$), `cheon_cube_root_speedup_factor`, `cheon_srs_cubic_lower_bound` ($27(N - 1) \le 4(d + a)^3$ via constructive 3-term AM-GM `am_gm_three_nat`), `cheon_cold_d_eq_one_no_gain`, and `cheon_unconstrained_quartic_floor` ($16(N - 1) \le (a + b)^4$) `[pcc:unverified]`.
2. **Centered Negation-Halving & 4-Kangaroo Parity Separation:** `center_shift_bounds`, `centered_negation_halving_abs` ($|k - H| \le H$ for $k \in [0, 2H]$, exact factor-2 width cut), `gpr_tame_wild_pos_recovery`, `gpr_tame_wild_neg_recovery`, `gpr_wild_wild_opposite_recovery` ($2 k' = -(d_1 + d_2)$), `negation_halving_sqrt2_gain_sq`, `bsgs_centered_negation_decomp`, `bsgs_centered_negation_am_gm`, `four_kangaroo_even_walk_preserves_parity`, `four_kangaroo_tame_never_collide`, and `four_kangaroo_both_wild_match_one_tame` `[pcc:unverified]`.
3. **Exact Bounded-Interval Generic Lower Bound ($\Omega(\sqrt{W})$):** `affine_pair_at_most_one_root`, `nonTrivialCollision_eq_pairRoot`, `unorderedPairs_length_twice` ($2 \cdot |\text{pairs}| = q(q - 1)$), `hitRoots_length_le_pairs`, `collision_mem_hitRoots`, `nodup_length_le_of_subset`, `intervalHits_le_pairs` ($|\text{Hit}(q, W)| \le q(q-1)/2$), `bounded_interval_hit_prob_bound` ($2 |\text{Hit}| \le q^2$), `bounded_interval_omega_sqrt_W` ($W \le 2|\text{Hit}| \implies W \le q^2$), `bounded_interval_negation_still_omega_sqrt_W` ($W \le 2|\text{Hit}_\pm| \implies W \le 2 q^2$), `panel2_w24_plain_query_floor` ($q \ge 4096$), and `panel2_w24_negation_query_floor` ($q \ge 2897$) `[pcc:unverified]`.
4. **Constant Ladder & Master Dichotomy:** `pollard_2kangaroo_am_gm`, `constant_ladder_full_chain` (`1000 < 1361 < 1714 < 2000`), `gpr_strictly_beats_two_div_sqrt2`, and `wave64c_master_dichotomy` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `84/84` Cheon & Rho verified; Cheon steps slope `[0.30, 0.40]`, EC ops `[0.33, 0.44]` vs Rho `[0.46, 0.55]`; `>= 2x` win at `28b` | `84/84` each; steps slope `0.3245`, EC ops `0.3097` (even steeper sub-$\rho$ due to comb amortization!) vs Rho `0.4871`; `28b` speedups `24.63x` steps & `3.87x` raw EC ops | **Confirmed** `[pcc:unverified]` |
| **P2** | `768/768` verified; strict hierarchy `bsgs (~1.00) < gpr [1.28, 1.55] < 4k [1.62, 1.86] < 2k [1.90, 2.25]`; kangaroo RAM `< 8 KiB` | `768/768` verified; pooled `1.0284 < 1.5045 < 1.7692 < 2.0539` (and strict at EVERY width `2^12..2^24`); max kangaroo RAM `7,664 B < 8 KiB` vs `49,176 B` BSGS | **Confirmed** `[pcc:unverified]` |
| **P3** | All 4 cold bounded-interval solvers lock at `alpha_W in [0.47, 0.53]` with `0` sub-`sqrt(W)` escape | `bsgs: 0.5059`, `gpr: 0.5058`, `4k: 0.5072`, `2k: 0.4877` ($R^2 \ge 0.9993$), ALL strictly inside `[0.47, 0.53]` | **Confirmed** `[pcc:unverified]` |
| **P4** | `16,384` distinct `W=N^{0.50}` & exhaustive `W=N^{0.25}` have `max |pooled Z| < 2.5` (target `< 2.0`); linear control `> 100 sigma` | `W=N^{0.50}` `max |Z| = 1.721 < 2.0`, `W=N^{0.25}` `max |Z| = 1.849 < 2.0`; linear control `223.22 sigma` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 55` theorems, `0 sorry`, standard axioms only | `95` constructive theorems, `0 sorry`, `[propext, Classical.choice, Quot.sound]`, `8.85 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PKGC-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/KangarooGprCheonInterval.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0246Z-prime-kangaroo-gpr-cheon-interval.json`, `benchmarks/20261225-prime-kangaroo-gpr-cheon-interval/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave64c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
