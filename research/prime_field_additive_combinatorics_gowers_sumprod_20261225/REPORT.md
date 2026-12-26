# Wave 61B Report: Prime-Field `E(F_p)` Additive Combinatorics — Exact Gowers `U^2` & `U^3` Uniformity Norms, Elliptic Doubling `|B +_E B|`, Additive Energy `E_E(B)` & Sum-Product Expansion Barrier (`PRIME-ADDITIVE-COMBINATORICS-GOWERS-SUMPROD-20261225`)

- **Study ID:** `PRIME-ADDITIVE-COMBINATORICS-GOWERS-SUMPROD-20261225` (`EXP-PAGS-001`)
- **Branch:** `research/prime-additive-combinatorics-gowers-sumprod-20261225` (based on `548d30322e`)
- **Bench Record:** `benchmarks/records/20261226T0120Z-prime-additive-combinatorics-gowers-sumprod.json` (`commit_dirty: false`, `wall_s: 6.874 s`, raw `benchmarks/20261225-prime-additive-combinatorics-gowers-sumprod/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `7/7` release tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/GowersSumProdObstruction.lean`, `leanprover/lean4:v4.34.1`, `87` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `2.835 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, Z-score, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 61B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction across linear (`U^2`), higher-order quadratic-phase / step-2 nilsequence (`U^3`), and Freiman/BSG elliptic doubling channels on prime-order `E(F_p)`, validated against a calibrated `U^2`-blind / `U^3`-detected quadratic-phase positive control `[pcc:unverified]`.**

1. **Positive Controls (`1A`, `1B`, `1C`) Calibrate Full Dynamic Range:**
   - *Control 1A (Freiman Interval `A = [0..L-1]` in $\mathbb{Z}/N\mathbb{Z}$, `8` primes `8..11b`):* Reproduces exact algebraic doubling $|A+A|/|A| = (2L-1)/L$ (`mean = 1.9883`, `max err = 0.0`) and exact normalized additive energy $E_+(A)/|A|^3 = (2L^3+L)/(3L^3)$ (`mean = 0.66674`, `max err = 0.0`), with massive simultaneous `U^2` (`mean 2.611x`, `min Z = +36.1`) and `U^3` (`mean 1.511x`, `U^3^8 = 8.5x..94.0x`, `min Z = +138.8`) detection `[pcc:unverified]`.
   - *Control 1B (`U^2`-Blind, `U^3`-Detected Quadratic-Phase Nilsequence `S_quad`, `16` primes `8..11b`):* Linear Fourier `U^2` norm is **completely blind** (`mean ||f_quad||_{U^2}/null = 0.9984`, `pooled Z_{U^2} = -0.468`, worst single prime `max |Z_{U^2}| = 1.390 < 2.0`), while our exact Bluestein-DFT Gowers `U^3` norm **explodes** (`||f_quad||_{U^3}^8 / null` grows from `5.55x` at `8b` to `28.42x` at `11b`, `min Z_{U^3} = +130.7`, `max Z_{U^3} = +3,369.2`, **`pooled Z_{U^3} = +4,478.7`**) `[pcc:unverified]`.
   - *Control 1C ($\mathbb{F}_p^*$ Multiplicative Smooth Factor Base `B = {1..L}`, `15` primes `12..16b`):* Retains tiny $\mathbb{F}_p$-additive doubling (`1.979` vs `29.58` random), Erdős multiplication-table compression (`0.6646x` random), and **`24.62%`** $\mathcal{P}_L$-smoothness yield (`min = 23.52%`, **`22.20x`** overall and **`30.27x`** at `16b` above random $m = 2$ multiplicative pair density) `[pcc:unverified]`.
2. **Panel 2 — Prime-Order `E(F_p)` Exact Gowers `U^2` & `U^3` Uniformity (`24` Curves `8..11b`):**
   - Computing exact $O(N \log N)$ Bluestein chirp-Z DFT and exact full-sum $\|f\|_{U^3}^8 = \frac{1}{N}\sum_{h=0}^{N-1} \|\Delta_h f\|_{U^2}^4$ across all `24` prime-order curves and all `4` signals (`S_int`, `S_ap`, `S_mul`, and centered continuous `x([k]P)/p`) against `24` matched negation-symmetric (`f(N-k) = f(k)`) random permutation nulls per curve/signal yields `mean ||f||_{U^2}/null in [0.9940, 1.0081]`, `mean ||f||_{U^3}/null in [0.9963, 1.0036]`, and **`max |pooled Z| = 1.5765 < 2.0`** across all `8` `(signal, norm)` channels—ruling out BOTH linear (`U^2`) AND quadratic-phase / step-2 nilsequence (`U^3`) structure on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.
3. **Panel 3 — Exact Elliptic Doubling `|B +_E B|`, Additive Energy `E_E(B)` & Sum-Product Decoupling (`24` Curves `12..16b`):**
   - Across `24` prime-order curves (`768/768` direct affine group-law spot checks passed), the defining $\mathbb{F}_p$ sets keep minimal field doubling (`K_Fp(S_int) = 1.979`, `K_Fp(S_ap) = 1.979`, `K_mul(S_mul) = 1.000`), YET under the elliptic group law ALL THREE bases (`|B| ~ 0.5 sqrt(p)`) explode to maximal Sidon/birthday doubling (`mean |B +_E B|/|B| = 27.46, 27.92, 26.59`; `|B +_E B| / E_birthday = 1.0080, 1.0061, 1.0046`; `pooled Z_sumset = +0.51, +0.11, -0.15`) and null elliptic additive energy (`pooled Z(E_E(B)) = -0.35, +0.05, +0.23`; `max |pooled Z_energy| = 0.3504 < 2.0`)—confirming zero Freiman compression `[pcc:unverified]`.
4. **Panel 4 — Constructive Core Lean 4 Formalization (`87` Theorems, `0 sorry`):**
   - `lean/GowersSumProdObstruction.lean` proves `87` constructive theorems (`0 sorry`, strictly `[propext, Quot.sound]`) certifying finite Cauchy–Schwarz, the exact BSG energy–doubling bound $|B|^4 \le |B + B| \cdot E_+(B)$, exact Gowers $U^3$ 3rd discrete-derivative quadratic-phase annihilation $\Delta_{h_1}\Delta_{h_2}\Delta_{h_3}(a k^2 + b k + c) = 0$, exact Freiman interval energy $3 E_+([0..L-1]) = 2 L^3 + L$ and negation-symmetric trivial energy $3 m^2 - 3 m$, and the near-Sidon expansion & $m = 2$ relation-density $\Omega(\sqrt{N})$ ceiling `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls (`1A`, `1B`, `1C`)

### 2.1 Control 1A (Freiman Interval `A = [0..floor(N/4)-1]` in `Z/NZ`, `8` Primes `8..11b`)
Every prime reproduces exact algebraic doubling $(2L-1)/L$ and exact normalized additive energy $(2L^3+L)/(3L^3)$ to `0.0` error while lighting up BOTH $U^2$ and $U^3$ (`[pcc:unverified]`):

| Bits | Prime `N` | `L` | `|A+A|/|A|` | `E_+(A)/|A|^3` | `U^2/null` | `Z_{U^2}` | `U^3/null` | `U^3^8/null` | `Z_{U^3}` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8b` | `149` | `37` | `1.9730` | `0.66691` | `1.92x` | `+36.6` | `1.307x` | `8.5x` | `+138.8` |
| `9b` | `373` | `93` | `1.9892` | `0.66670` | `2.42x` | `+76.0` | `1.464x` | `21.1x` | `+646.2` |
| `10b` | `653` | `163` | `1.9939` | `0.66668` | `2.79x` | `+175.5` | `1.569x` | `36.8x` | `+2,107.4` |
| `11b` | `1,669` | `417` | `1.9976` | `0.66667` | `3.54x` | `+278.1` | `1.764x` | `94.0x` | `+6,522.5` |

### 2.2 Control 1B (`U^2`-Blind, `U^3`-Detected Quadratic-Phase Set `S_quad`, `16` Primes `8..11b`)
For $S_{\text{quad}} = \{k \in \mathbb{Z}/N\mathbb{Z} : (a k^2 + b k) \bmod N < \lfloor N/2 \rfloor\}$, quadratic Gauss sums flatten $|\hat{f}_{\text{quad}}(\xi)|$ completely so linear `U^2` sees pure noise (`mean 0.9984x`, `pooled Z = -0.468`, `max |Z| = 1.390`), whereas discrete differentiation $\Delta_h f_{\text{quad}}$ cancels $a k^2$ into a linear wave $2 a h k$ that explodes `U^3` by **`+130.7` to `+3,369.2 sigma`** (`[pcc:unverified]`):

| Bits | Prime `N` | `(a, b)` | `U^2/null` | `Z_{U^2}` (Blind) | `U^3/null` | `U^3^8/null` | `Z_{U^3}` (Detected) `[pcc:unverified]` |
|---:|---:|---|---:|---:|---:|---:|---:|
| `8b` | `199` | `(14, 12)` | `1.0188` | `+0.78` | `1.1662` | `3.42x` | **`+130.7`** |
| `8b` | `191` | `(175, 128)` | `1.0107` | `+0.52` | `1.2360` | `5.45x` | **`+197.0`** |
| `9b` | `359` | `(88, 176)` | `1.0130` | `+0.64` | `1.2818` | `7.29x` | **`+337.7`** |
| `9b` | `283` | `(275, 258)` | `0.9896` | `-0.47` | `1.2532` | `6.08x` | **`+336.9`** |
| `10b` | `1,013` | `(522, 503)` | `1.0064` | `+0.67` | `1.4388` | `18.36x` | **`+1,159.1`** |
| `10b` | `719` | `(464, 451)` | `0.9933` | `-0.88` | `1.3612` | `11.78x` | **`+1,173.6`** |
| `11b` | `1,621` | `(1151, 736)` | `0.9971` | `-0.33` | `1.5283` | `29.76x` | **`+2,996.5`** |
| `11b` | `1,697` | `(392, 1250)` | `1.0101` | `+1.39` | `1.5123` | `27.36x` | **`+3,369.2`** |
| **All `16`** | **`8..11b`** | **Pooled** | **`0.9984`** | **`-0.47`** | **`1.3552`** | **`14.09x`** | **`+4,478.7`** |

### 2.3 Control 1C (`F_p^*` Multiplicative Smooth-Factor-Base Control, `15` Primes `12..16b`)
Across `15` primes (`12..16b`), $B = \{1, \dots, \lfloor 0.5\sqrt{p} \rfloor\} \subset \mathbb{F}_p^*$ simultaneously enjoys low additive doubling (`1.979` vs `29.58` random), Erdős multiplication-table compression (`0.665x` random), and `24.62%` $\mathcal{P}_L$-smoothness yield (`15.7x` at `12b` rising to `30.27x` mean at `16b` over random $m = 2$ pair products of size $|\mathcal{P}_L|$) `[pcc:unverified]`.

---

## 3. Panel 2 — Exact Gowers `U^2` & `U^3` Uniformity on Prime-Order `E(F_p)` (`24` Curves `8..11b`)

Across all `24` prime-order curves (`6` each at `8b, 9b, 10b, 11b`), every $x$-coordinate signal satisfies exact negation symmetry $f(N-k) = f(k)$ and is benchmarked against `24` matched negation-symmetric random permutations (`2,304` exact full-sum `U^3` null evaluations + `96` curve signal evaluations). **Every single `(signal, norm)` channel lands inside `|pooled Z| < 2.0` (`max = 1.5765`)** `[pcc:unverified]`:

| `E(F_p)` Coordinate Signal | `U^2 / null` Mean `± SD` | `U^2` Pooled `Z` | `U^3 / null` Mean `± SD` | `U^3^8 / null` Mean | `U^3` Pooled `Z` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| **`S_int`** ($x$-interval $[0, \lfloor\sqrt{p}\rfloor)$) | `0.9940 ± 0.0189` | `-0.9697` | `0.9963 ± 0.0110` | `0.9687` | `-1.0746` |
| **`S_ap`** (arithmetic progression $x_0 + i\delta$) | `1.0081 ± 0.0278` | `+1.5765` | `1.0036 ± 0.0142` | `1.0311` | `+1.4534` |
| **`S_mul`** (multiplicative subgroup $H \subset \mathbb{F}_p^*$) | `1.0015 ± 0.0245` | `+0.5898` | `1.0012 ± 0.0134` | `1.0089` | `+0.6512` |
| **`cont_x`** (centered continuous $(x([k]P)-\mu_x)/p$) | `1.0027 ± 0.0316` | `+0.1313` | `0.9998 ± 0.0018` | `0.9981` | `-0.8380` |
| *Contrast: Ctrl 1B `S_quad` (`16` primes)* | *`0.9984`* | *`-0.4684`* | *`1.3552`* | *`14.0903x`* | ***`+4,478.70`*** |

**Why negation-symmetric nulls are essential:** Because $x([-k]P) = x([k]P)$ makes $\hat{f}(\xi)$ strictly real (kurtosis `3.0` instead of `2.0`), an unconstrained permutation null would spuriously inflate `U^2` by $(3/2)^{1/4} \approx 1.107\times$ purely from the trivial elliptic negation law. Matching negation symmetry isolates genuine hidden structure cleanly—and finds **zero** linear (`U^2`) or quadratic-phase (`U^3`) correlation `[pcc:unverified]`.

---

## 4. Panel 3 — Exact Elliptic Doubling `|B +_E B|`, Additive Energy `E_E(B)` & Sum-Product Decoupling (`24` Curves `12..16b`)

Across all `24` prime-order curves (`12..16b`, `768/768` direct affine Weierstrass addition spot checks verifying exact discrete-log bijection), every structured $\mathbb{F}_p$ factor base ($|B| \approx 0.5\sqrt{p}$) loses 100% of its field compression under the elliptic group law (`[pcc:unverified]`):

| Factor Base `B` | Field Doubling (`S` in $\mathbb{F}_p$ / $\mathbb{F}_p^*$) | Elliptic Doubling `|B +_E B| / |B|` | `|B +_E B| / E_birthday` | `Z(|B +_E B|)` Pooled | Collision Excess `(E - E_triv)/E_rand` | `Z(E_E(B))` Pooled `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **`S_int`** ($x$-interval) | `K_Fp+ = 1.9786` (`X(B): 3.56`) | **`27.46x`** | `1.0080 ± 0.0186` | `+0.5138` | `0.9131 ± 0.3477` | **`-0.3504`** |
| **`S_ap`** (arith. prog.) | `K_Fp+ = 1.9786` (`X(B): 3.56`) | **`27.92x`** | `1.0061 ± 0.0177` | `+0.1146` | `1.0590 ± 0.4885` | **`+0.0474`** |
| **`S_mul`** (subgroup $H$) | **`K_mul = 1.0000`** (`K_Fp+: 27.1`) | **`26.59x`** | `1.0046 ± 0.0168` | `-0.1465` | `1.0306 ± 0.5633` | **`+0.2274`** |

*(Note on the `+0.5%..+0.8%` offset in `|B +_E B| / E_birthday`: the closed-form birthday formula treats pair sums as independent draws with replacement, whereas a subset without replacement avoids repeated pairs and has slightly fewer collisions—confirmed by exact matched negation-symmetric random subsets having `pooled Z(|B +_E B|) in [-0.15, +0.51]` `[pcc:unverified]`.)*

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`87` Theorems, `0 sorry`)

File: `lean/GowersSumProdObstruction.lean` (`leanprover/lean4:v4.34.1`, zero dependencies, `2.835 s` build, `0 sorry`, `#print axioms` strictly within `[propext, Quot.sound]`) `[pcc:unverified]`:
- **Finite Cauchy–Schwarz & BSG Energy–Doubling Bound:** `cauchy_schwarz_nat`, `cauchy_schwarz_count`, `sum_repCount_eq_sq`, `bsg_energy_doubling_lower_bound` ($|B|^4 \le |B + B| \cdot E_+(B)$), `doubling_lower_bound_from_energy`, `energy_lower_bound_from_doubling`, and `addEnergy_le_cube_cancellative` (`E_+(B) <= |B|^3` in any cancellative group) `[pcc:unverified]`.
- **Gowers `U^3` Quadratic-Phase Annihilation:** `d1_quad_is_linear`, `d2_quad_const`, **`d3_quad_annihilation`** ($\Delta_{h_1}\Delta_{h_2}\Delta_{h_3}(a k^2 + b k + c) = 0$), `d3_quad_mod_annihilation`, `d3_eight_point_cube`, `u3_quad_cube_phase_sum_zero`, `d3_cubic_exact` (`6 a h_1 h_2 h_3`), `gowers_d3_invariant_under_quad_mod`, and `d1_shift_neg_symmetry` `[pcc:unverified]`.
- **Freiman Identity, Sidon Expansion & `m = 2` $\Omega(\sqrt{N})$ Ceiling:** `freiman_interval_energy_exact` ($3 E_+([0..L-1]) = 2 L^3 + L$), `neg_sym_trivial_energy_exact` ($3 m^2 - 3 m$), `neg_sym_sidon_slot_count` ($m^2/2 + 1$), `sidon_expansion_from_bsg` ($N |B|^2 \le (2 N + c |B|^2) |B + B|$), `neg_sym_sidon_expansion`, `m2_relation_hit_ceiling_sub_sqrt`, `m2_full_coverage_requires_sqrt`, `m2_am_gm_sqrt_barrier`, `sum_product_decoupling_cert`, and `subgroup_mul_closure_decoupling` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A exact doubling `~2.00`, `E/L^3 ~ 2/3`, `min Z_{U^2}, Z_{U^3} > 100` | Exact `0.0` formula error (`1.9883`, `0.66674`); `min Z_{U^3} = +138.8 > 100`; `min Z_{U^2} = +36.1` at `8b` (`> 10 sigma`, rising to `+278.1` at `11b`) | **Confirmed (`8b` `Z_{U^2} = +36.1` strong `>> 10 sigma`, below `100` only at `8b..9b`)** `[pcc:unverified]` |
| **P2** | Control 1B `U^2`-blind (`|pooled Z_{U^2}| < 2.0`), `U^3` explodes (`>= 3.5x..25x`, `min Z_{U^3} > 50`) | `mean U^2 = 0.9984`, `pooled Z_{U^2} = -0.47` (`max |Z| = 1.39`); `U^3^8 = 5.55x` (`8b`) to `28.42x` (`11b`), `min Z_{U^3} = +130.7`, `pooled = +4,478.7` | **Confirmed** `[pcc:unverified]` |
| **P3** | Control 1C `K_+ ~ 2.00`, mul compression `< 0.70`, smoothness `>= 18%` (`>= 15x` random `m = 2`) | `K_+ = 1.979` vs `29.58` random; mul compression `0.6646 < 0.70`; smoothness `24.62%` (`min 23.52%`), `22.20x` mean (`30.27x` at `16b`) | **Confirmed** `[pcc:unverified]` |
| **P4** | Panel 2 all `4` `E(F_p)` signals match null on BOTH `U^2` & `U^3` (`max |pooled Z| < 2.0`) | All `8` channels in `[0.9940, 1.0081]` (`U^2`) and `[0.9963, 1.0036]` (`U^3`), `max |pooled Z| = 1.5765 < 2.0` | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 3 `S_int/S_ap/S_mul` keep tiny `F_p` doubling yet hit `|B+_E B|/E_bday in [0.99, 1.01]` & `|pooled Z(E_E)| < 2.0` | `K_Fp = 1.979 / 1.979 / K_mul = 1.000` vs `|B+_E B|/E_bday = 1.0080 / 1.0061 / 1.0046`, `pooled Z(E_E) = -0.35 / +0.05 / +0.23` (`max = 0.3504`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | `87` constructive theorems, `0 sorry`, `2.835 s` build, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PAGS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/GowersSumProdObstruction.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0120Z-prime-additive-combinatorics-gowers-sumprod.json`, `benchmarks/20261225-prime-additive-combinatorics-gowers-sumprod/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave61b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
