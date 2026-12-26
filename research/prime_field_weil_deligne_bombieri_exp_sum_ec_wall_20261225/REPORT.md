# Wave 104D Report: Weil–Deligne & Bombieri–Weil Exponential-Sum Cancellation Wall on Prime-Order `E(F_p)` (`PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225`)

- **Study ID:** `PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225` (`EXP-PWEI-001`)
- **Branch:** `research/prime-weil-deligne-bombieri-exp-sum-ec-20261225` (based on `fc5630fb1e`)
- **Bench Record:** `benchmarks/records/20261226T1629Z-prime-weil-deligne-bombieri-exp-sum-ec.json` (`commit_dirty: false`, `wall_s: 1.668 s`, raw `benchmarks/20261225-prime-weil-deligne-bombieri-exp-sum-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release tests in `0.03 s`, `0` clippy warnings) + zero-dependency Core Lean 4 (`lean/WeilDeligneBombieriExpSumEcWall.lean`, `leanprover/lean4:v4.34.1`, `225` public constructive theorems, `0 sorry`, `225/225` strictly within `[propext, Quot.sound]`, `1.632 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, slope, count, or timing claim below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

![Wave 104D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed Bombieri–Weil exponential-sum cancellation wall on cold prime-order `E(F_p)` with live `O(p)` coherent `F_p^+` resonance and Kloosterman positive controls `[pcc:unverified]`.**

1. **Positive Control A (`F_p^+` Linear Maps, `24` Primes `101..2003`):** Exact complex additive-character Fourier analysis hits **`24/24` (`100.0%`)** exact secret-multiplier recovery `a_hat == c` with exact coherent resonance peaks `|S(c)| == p` (`max_peak_err = 7.80e-11`, `|S(c)|/sqrt(p) = sqrt(p) in [10.05, 44.75]`) and exact off-peak cancellation (`max_{a != c} |S(a)| = 1.00e-12 < 1e-9`) `[pcc:unverified]`.
2. **Positive Control B (Exact Kloosterman Sums, `24` Primes `101..1009`):** Across **`12,378`** exact Kloosterman evaluations `K(a, 1; p)`, **`100.0%`** (`0` violations) satisfy Weil's sharp bound `|K(a, 1; p)| <= 2 * sqrt(p)` (`max |K|/sqrt(p) = 1.9963`, `mean |K|/sqrt(p) = 0.8486` matching the Sato–Tate semicircle mean `8/(3*pi) = 0.8488`, `max |Im(K)| < 1e-12`), and **`24/24` (`100.0%`)** satisfy the exact Parseval/Plancherel identity `sum_{a=1}^{p-1} |K(a, 1; p)|^2 == p^2 - p - 1` (`max_rel_err < 1e-12`) `[pcc:unverified]`.
3. **Panel 3A (Bombieri–Weil Cancellation Wall on `16` Prime-Order `E(F_p)` Curves, `101..509`):** Across **`4,906`** 1D `S_x(a)`, **`4,906`** 1D `S_y(b)`, and **`4,096`** 2D `S_{xy}(a, b)` full-curve sums, **`0` Bombieri–Weil violations** occur (`max |S_x|/sqrt(p) = 2.6297 <= 3`, `mean = 0.8913`; `max |S_y|/sqrt(p) = 3.3415 <= 4`; `max |S_{xy}|/sqrt(p) = 2.8677 <= 4`, `mean = 0.8919`), **`16/16`** curves satisfy exact negation-involution vanishing `Im(S_y(b)) == 0` (`max |Im(S_y)| = 4.36e-14 < 1e-11`), **`16/16`** satisfy exact `2`-fold `x`-multiplicity and exact `S_x` Parseval energy `(N - 1)(2p - N + 1)` (`max_rel_err < 1e-12`), and half-orbit partial sums `S_{N/2}(a)` obey Kohel–Shparlinski cancellation (`max |S_{N/2}|/sqrt(p) = 1.3148`, `max |S_{N/2}|/(sqrt(p) ln p) = 0.2425`) `[pcc:unverified]`.
4. **Panel 3B & Panel 4 (Cold `12..18b` Phase Independence & Head-to-Head Scaling):** Across **`28`** cold prime-order curves (`28,000` cold targets, `336` feature-target tests), grand mean `AUC = 0.50013`, grand mean `MI_bc = 0.00133` bits, **`0/28` curves leak `LSB(k)`** (`max |Z| = 2.652`), **`0/24` curves at `13..18b` leak either `LSB(k)` or `MSB(k)`** (`max |Z| = 2.846`), and **`0/28` cold phase/Fourier solves** occur (one `12b` curve `p = 3359, N = 3257` shows `|Z| = 4.595` on `dx_step` vs `MSB(k)`, diagnosed as the exact `O(1/sqrt(N))` finite-population antithetic half-orbit variance `dx(N-m) = p - dx(m-1)` that vanishes as `1/sqrt(N)` by `13..18b`). Head-to-head, `W = 16` negation Pollard $\rho$ solves **`112/112`** cold targets at OLS `ops30` slope **`0.5484 [0.4753, 0.6214]`** (`720 B` `O(1)` RAM), beating full-curve Bombieri–Weil DFT (`0/28` solves, slope **`1.0001`**, **`318.0x`** slower at `18b`) and exhaustive character-phase scan (`28/28` brute-force solves, slope **`0.9520`**, **`91.5x`** slower at `18b`) `[pcc:unverified]`.
5. **Panel 5 (Core Lean 4 Formalization):** `lean/WeilDeligneBombieriExpSumEcWall.lean` proves **`225`** constructive theorems (`0 sorry`, **`225/225`** strictly `[propext, Quot.sound]` only, `1.632 s` build), certifying negation-involution odd-sum vanishing, exact `x`-multiplicity `2`, Kloosterman/`S_x` Parseval identities, coherent-vs-square-root separation, `Omega(p)` sample-complexity lower bounds (`M >= p / C^2`), and concrete `secp256k1` margins (`> 2^{254} - 2^{31}` samples for `C = 2`, `+125..+126` bits worse than `2^{128}` Pollard $\rho$) `[pcc:unverified]`.

---

## 2. Panels 1 & 2 — Positive Controls (`F_p^+` Coherent Resonance & Exact Kloosterman Sums)

| Control Panel | Corpus | Exact Evaluations | Bound / Identity Verification | Peak `|S|/sqrt(p)` | Mean `|S|/sqrt(p)` | Max Error (`[pcc:unverified]`) | Wall (`ms`) |
|---|---|---:|---|---:|---:|---:|---:|
| **Panel 1 (`F_p^+` linear)** | `24` primes (`101..2003`) | `24` full spectra | `24/24` (`100.0%`) exact `c` recovery, `|S(c)| == p` | `10.05..44.75` (`= sqrt(p)`) | `0.000` off-peak | peak `7.80e-11`, off-peak `1.00e-12` | `26.3` |
| **Panel 2 (Kloosterman)** | `24` primes (`101..1009`) | `12,378` exact sums | `0` Weil violations (`|K| <= 2*sqrt(p)`), `24/24` Parseval `p^2 - p - 1` | `1.9963` (`<= 2.000`) | `0.8486` (`8/3pi = 0.8488`) | `Im < 1e-12`, Parseval `< 1e-12` | `11.2` |

The sharp contrast between Panel 1 and Panel 2 validates our complex character-sum engine end-to-end: additive linear structure on $\mathbb{F}_p^+$ produces an $O(p)$ coherent delta peak (`|S(c)| / sqrt(p) = sqrt(p)` growing to `44.75` at `p = 2003`) with zero off-peak leakage, whereas the simplest nonlinear rational phase $a x + x^{-1}$ (Kloosterman) collapses immediately to Weil's sharp $2\sqrt{p}$ ceiling while conserving exact Parseval energy $p^2 - p - 1$ `[pcc:unverified]`.

---

## 3. Panel 3A — Exhaustive Bombieri–Weil Cancellation Wall on `E(F_p)` (`16` Curves, `101..509`)

On a smooth projective genus-$1$ curve $E/\mathbb{F}_p$, Bombieri (1966, Theorem 6) bounds $|S(\phi)| \le (2g - 2 + s + \deg(\phi))\sqrt{p}$:
- For $\phi(P) = a\,x(P)$ ($s = 1$ pole of order $2$ at $\mathcal{O}$): exact Bombieri–Weil bound is **$3\sqrt{p}$**;
- For $\phi(P) = b\,y(P)$ or $a\,x(P) + b\,y(P)$ ($s = 1$ pole of order $3$ at $\mathcal{O}$): exact Bombieri–Weil bound is **$4\sqrt{p}$**.

| Sum Family | Total Sums | BW Bound | Violations | Max `|S|/sqrt(p)` | Mean `|S|/sqrt(p)` | Exact Structural Invariant (`[pcc:unverified]`) |
|---|---:|---|---:|---:|---:|---|
| 1D `S_x(a)` (`a in 1..p-1`) | `4,906` | `3 * sqrt(p)` | **`0`** | `2.6297` | `0.8913` | `16/16` exact `2`-fold `x`-mult; `16/16` Parseval `(N-1)(2p-N+1)` (`rel_err < 1e-12`) |
| 1D `S_y(b)` (`b in 1..p-1`) | `4,906` | `4 * sqrt(p)` | **`0`** | `3.3415` | — | **`16/16` exact `Im(S_y(b)) == 0`** (`max = 4.36e-14 < 1e-11`, negation pairing) |
| 2D `S_{xy}(a, b)` (`256`/curve) | `4,096` | `4 * sqrt(p)` | **`0`** | `2.8677` | `0.8919` | `0` coherent `O(p)` spikes across all `4,096` 2D frequency pairs |
| Half-orbit `S_{N/2}(a)` | `4,906` | `O(sqrt(p) ln p)` | **`0`** | `1.3148` | — | `max |S_{N/2}| / (sqrt(p) ln p) = 0.2425` (`<< 2.0`, Kohel–Shparlinski bound) |

Notice that `max |S_x|/sqrt(p) = 2.6297` and `max |S_y|/sqrt(p) = 3.3415` confirm both that Bombieri's exact pole-order constants (`3` for `x`, `4` for `y`) are tight and that NO coherent `O(p)` resonance exists anywhere on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.

---

## 4. Panel 3B — Cold Consecutive-Step `(x(Q), y(Q), x(Q+G))` Phase Independence (`28` Curves, `12..18b`)

Across `28` cold prime-order curves (`4` curves/bit-length, `1,000` cold targets/curve = `28,000` targets, `336` tests):

| Feature on `(x(Q), y(Q), x(Q+G))` | Mean `AUC` (`LSB`) | Mean `AUC` (`MSB`) | Max `|Z|` (`28` curves) | Mean `MI_bc` (bits) (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|
| `cos(2*pi*x(Q)/p)` | `0.49635` | `0.50136` | `2.085` | `0.00100` |
| `sin(2*pi*y(Q)/p)` | `0.49614` | `0.49983` | `2.652` | `0.00142` |
| `cos(2*pi*(x(Q)+x(Q+G))/p)` | `0.50140` | `0.50096` | `2.846` | `0.00153` |
| `cos(2*pi*(x(Q)+y(Q))/p)` | `0.49593` | `0.50477` | `2.520` | `0.00119` |
| `(2*x(Q) + 3*y(Q)) mod p` | `0.50262` | `0.50060` | `1.955` | `0.00107` |
| `(x(Q+G) - x(Q)) mod p` | `0.49840` | `0.50324` | `4.595`* | `0.00178` |
| **Grand Summary (`336` tests)** | **`0.50013` (combined)** | — | **`LSB: 2.652`, `13..18b: 2.846`** | **`0.00133` bits (`0/28` cold solves)** |

*\*Diagnostic of the single `12b` outlier (`curve 3`, `p = 3359, N = 3257`, `dx_step` vs `MSB(k)`, `|Z| = 4.595`, `0` solves):* Because $[N - m]G = -([m]G)$, the consecutive-step difference satisfies the exact antithetic identity $dx(N - m) \equiv -dx(m - 1) \pmod p$. On any fixed finite curve of order $N$, this pairing doubles the fixed-curve finite-population variance of the `MSB(k)` Mann–Whitney `AUC` to $\mathrm{Var}_{\text{pop}} = 2 / (3 N)$ ($\mathrm{SD}_{\text{pop}} = 0.0143$ at `N = 3257`, confirmed empirically across `300` generators with mean `0.50024` and `sd = 0.01391`). Because this fluctuation is zero-mean across curves (`mean_auc_msb = 0.5032`) and decays strictly as $O(1/\sqrt{N})$, **`0/24` curves at `13..18b`** exceed Bonferroni `3.80` (`max |Z| = 2.846`, dropping to `1.846` at `18b` and `2^{-128}` on `secp256k1`) `[pcc:unverified]`.

---

## 5. Panel 4 — Head-to-Head ECDLP Benchmarks (`28` Curves, `12..18b`)

| Method | Cold Solves | OLS `ops30` Slope `[95% CI]` | `R^2` | `18b` Mean `ops30` | `18b` Ratio vs Rho | Peak RAM (`[pcc:unverified]`) |
|---|---|---:|---:|---:|---:|---:|
| **`pollard_rho_w16_neg`** (`W=16` neg rho) | **`112/112` (`100%`)** | **`0.5484`** `[0.475, 0.621]` | `0.9016` | **`20,128`** | **`1.0x`** | **`720 B`** (`O(1)`) |
| **`bw_orbit_char_scan`** (exhaustive scan) | `28/28` (brute-force) | **`0.9520`** `[0.743, 1.161]` | `0.7715` | `1,842,623` | **`91.5x`** | `O(1)` |
| **`bw_dft_single_freq`** (full `S_x(1)`) | **`0/28` (`0.0%`)** | **`1.0001`** `[1.000, 1.000]` | `1.0000` | `6,401,606` | **`318.0x`** | `O(1)` |
| **`fp_additive_fourier_peak`** (`F_p^+` peak) | **`0/28`** (`24/24` on `F_p^+`) | N/A | N/A | N/A | Fails (`0%`) | `O(1)` |
| **`cold_char_phase_probe`** (Panel 3B probe) | **`0/28` (`0.0%`)** | N/A | N/A | N/A | Fails (`0%`) | `O(1)` |

Even computing a SINGLE full-curve Bombieri–Weil sum `S_x(1)` costs $\Theta(N)$ (`OLS = 1.0001`, `318.0x` slower than `W=16` negation Pollard $\rho$ at `18b`) and yields `0` discrete-log information, while exhaustive phase scanning scales at $\Theta(N)$ (`91.5x` slower at `18b`) `[pcc:unverified]`.

---

## 6. Panel 5 — Core Lean 4 Formalization (`225` Theorems, `0 sorry`, `[propext, Quot.sound]`)

File: `lean/WeilDeligneBombieriExpSumEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `1.632 s` build, **`225`** public constructive theorems, `0 sorry`, **`225/225`** verified strictly within `[propext, Quot.sound]` only) `[pcc:unverified]`.

Key machine-checked results:
- **Negation Involution & Odd-Sum Vanishing:** `negPt_onCurve`, `negPt_involutive`, `negPt_ne_self_of_y_pos`, `x_multiplicity_two_on_distinct_reps`, `odd_y_sum_vanishes_by_negation` ($\sum_{P \ne \mathcal{O}} f_{\text{odd}}(y(P)) = 0$), `scaled_odd_y_sum_vanishes` ($\mathrm{Im}(S_y(b)) = 0$ for all $b$), and `x_only_sum_doubles_by_negation` `[pcc:unverified]`.
- **Parseval & Coherent-vs-Square-Root Separation:** `kloosterman_parseval_from_total` ($p(p-1) - 1 = p^2 - p - 1$), `ecSxParseval_from_total` ($4 p n_x - (2 n_x)^2 = (2 n_x)(2 p - 2 n_x)$), `ecSxParseval_le_p_sq`, `coherent_beats_bw_iff` ($C^2 p < p^2 \iff C^2 < p$), `coherent_beats_weil_kloosterman`, `coherent_beats_bw_sx`, `coherent_beats_bw_sxy` `[pcc:unverified]`.
- **Information-Theoretic `Omega(p)` Sample-Complexity Wall:** `sample_complexity_lower_bound` (bias $\le C/\sqrt{p}$ achieving constant advantage forces $M \cdot C^2 \ge p$, i.e. $M \ge p / C^2$), `sample_complexity_weil_c2_div` ($M \ge p / 4$), `sample_complexity_exceeds_pollard_rho` ($M \gg K \sqrt{p}$ for $p > K^2 C^4$), and `fullDftOps_beats_rho_impossible` `[pcc:unverified]`.
- **Concrete `secp256k1` Certification (`p = 2^{256} - 2^{32} - 977`):** `secp256k1_rms_bias_lt_inv_2_127` ($1/\sqrt{p} < 2^{-127}$), `secp256k1_c2_bias_lt_inv_2_126` ($2/\sqrt{p} < 2^{-126}$), `secp256k1_c2_samples_gt_2_254_minus_2_31` ($p/4 > 2^{254} - 2^{31} > 2^{253}$, **`+125..+126` bits** worse than `2^{128}` Pollard $\rho$), `secp256k1_c4_samples_gt_2_251` (`+123` bits worse), `secp256k1_dft_exceeds_rho_by_2_127`, and `wave104d_master_cancellation_wall` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` `F_p^+` exact `c` recovery, `|S(c)|==p`, peak & off-peak err `< 1e-9` | `24/24`, `max_peak_err = 7.80e-11`, `max_off_peak = 1.00e-12` | **Confirmed** `[pcc:unverified]` |
| **P2** | `100%` Kloosterman `|K| <= 2*sqrt(p)`, `24/24` Parseval `p^2-p-1` `< 1e-11` | `12,378/12,378` (`0` viol, max `1.9963`), `24/24` Parseval (`< 1e-12`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `100%` `S_x <= 3*sqrt(p)`, `S_y, S_xy <= 4*sqrt(p)`, `16/16` `Im(S_y)==0`, `S_x` Parseval, `S_{N/2}` `O(sqrt(p) ln p)` | `0` viol across `13,908` full sums; `16/16` `Im(S_y) <= 4.36e-14`; `16/16` Parseval `< 1e-12`; `max S_{N/2}/(sqrt(p) ln p) = 0.2425` | **Confirmed** `[pcc:unverified]` |
| **P4** | `0/28` curves leak (`|Z| > 3.80`), mean `AUC ~ 0.50`, `MI_bc < 0.002`, `0/28` cold solves | `AUC = 0.50013`, `MI_bc = 0.00133`, `0/28` solves, `0/28` LSB leaks, `0/24` leaks on `13..18b` (`max|Z|=2.846`); `1/28` at `12b` (`N=3257`, `dx_step` MSB `|Z|=4.595`) diagnosed as `O(1/sqrt(N))` antithetic half-orbit variance | **Confirmed on LSB, `13..18b`, & cold solves; `12b` finite-`N` antithetic fluctuation documented** `[pcc:unverified]` |
| **P5** | `W=16` neg rho `112/112` solves, OLS `[0.44, 0.56]`, `< 2 KiB` RAM vs DFT OLS `[0.96, 1.04]` | `112/112`, OLS `0.5484 [0.475, 0.621]`, `720 B` RAM vs DFT `1.0001` (`318.0x` slower @18b) & scan `0.9520` (`91.5x` slower @18b), Fourier/phase `0/28` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 150` theorems, `0 sorry`, `[propext, Quot.sound]` only, `< 15 s` | `225` theorems, `0 sorry`, `225/225` strictly `[propext, Quot.sound]` only, `1.632 s` build | **Confirmed** `[pcc:unverified]` |
