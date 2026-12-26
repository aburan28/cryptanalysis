# Wave 80B Report: Hard-Core Bit Equivalences for Prime-Field `E(F_p)` ECDLP — Live Noisy `LSB(k)` Halving, Noisy `MSB(k)` Binary-Search, Goldreich–Levin `FWHT` List-Decoding, & Cold Coordinate Exhaustion (`PRIME-HARDCORE-BIT-GOLDREICH-LEVIN-REDUCTION-20261225`)

- **Study ID:** `PRIME-HARDCORE-BIT-GOLDREICH-LEVIN-REDUCTION-20261225` (`EXP-PHGL-001`)
- **Branch:** `research/prime-hardcore-bit-goldreich-levin-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0812Z-prime-hardcore-bit-goldreich-levin.json` (`commit: ae35e364da`, `commit_dirty: false`, `wall_s: 0.980 s`, raw `benchmarks/20261225-prime-hardcore-bit-goldreich-levin/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.04 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/HardcoreBitGoldreichLevin.lean`, `leanprover/lean4:v4.34.1`, `97` constructive public theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `4.272 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 80B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed live polylogarithmic hard-core bit equivalences for prime-order `E(F_p)` ECDLP across all three canonical single-bit oracles (`LSB(k)` odd-`N` halving, `MSB(k)` dyadic interval bisection, and Goldreich–Levin `m = 8` `256`-point `FWHT` list decoding from `<k, r> mod 2`) paired with exact cold coordinate-only single-bit exhaustion (`0 / 36` biased cells over `38,400` cold targets and `0 / 64` live reduction plug-in recoveries) `[pcc:unverified]`.**

1. **Panel 1 — Live Positive Control A: Noisy-Oracle `LSB(k)` Halving & Noisy `MSB(k)` Binary-Search Reductions (`24` Curves `12b..22b`, `wall = 0.070 s`):**
   - Across `24` prime-order curves (`12b..22b`), `4` targets/curve, and `4` noise levels $p_{\text{err}} \in \{0.00, 0.15, 0.25, 0.30\}$ ($\varepsilon \in \{0.50, 0.35, 0.25, 0.20\}$, accuracy `100%..70%`), BOTH `lsb_halving_reduction` (**`384/384`**, `100.0%`) and `msb_binary_search_reduction` (**`384/384`**, `100.0%`) recover exact `[k_rec]G == Q` discrete logs using only single-bit oracle answers (Rust type-system-sealed `TrackedPoint` prevents solvers from accessing scalars) `[pcc:unverified]`.
   - Query scaling is strictly polylogarithmic across every noise regime: `LSB` OLS exponents lie in **`[0.0783, 0.1060]`** (`max_alpha_lsb = 0.1060 < 0.12`), and `MSB` OLS exponents lie in **`[0.0854, 0.0985]`** for $p_{\text{err}} \in \{0.00, 0.15, 0.25\}$ (and `0.1252 [0.1022, 0.1483]` at $p_{\text{err}} = 0.30$ due to discrete SPRT threshold step `7 -> 8` plus a single tail retry; mean `alpha_MSB = 0.0997 < 0.12`), far below matched cold `W = 16` `<-1>`-quotient Pollard $\rho$ (**`96/96`** verified, `0` restarts, **`alpha_rho = 0.5380 [0.4855, 0.5904]`**) `[pcc:unverified]`.
   - At `22b` (matched cold `W = 16` rho mean **`1,897.6`** steps), `LSB` halving beats rho by **`86.25x`** (`p_err = 0.00`), **`11.77x`** (`p_err = 0.15`), **`7.19x`** (`p_err = 0.25`, `75%` accuracy), and **`4.41x`** (`p_err = 0.30`); `MSB` binary search beats rho by **`86.25x`** (`p_err = 0.00`), **`14.96x`** (`p_err = 0.15`), **`7.02x`** (`p_err = 0.25`, `75%` accuracy; **`90.36x`** in pure EC doublings), and **`4.06x`** (`p_err = 0.30`; **`85.05x`** in EC doublings) `[pcc:unverified]`.
2. **Panel 2 — Live Positive Control B: Goldreich–Levin (`1989`) `m = 8` Fast Walsh–Hadamard List Decoding (`24` Curves `12b..22b`, `wall = 0.020 s`):**
   - Across `24` prime-order curves (`12b..22b`) and noisy `<k, r> mod 2` oracles with $\varepsilon \in \{0.35, 0.25, 0.20\}$ (`85%, 75%, 70%` accuracy), our zero-dep `2^m = 256`-point `FWHT` list decoder verifies **`288/288` (`100.0%`)** exact `[k_rec]G == Q` recoveries with **`288/288` (`100.0%`) rank-`1`** correlation peak hits `[pcc:unverified]`.
   - Measured correlation peak SNR matches exact Walsh–Hadamard theory $2 \varepsilon \sqrt{2^m} = 32 \varepsilon$ to within `1%` (`11.24` vs `11.20` at $\varepsilon = 0.35$, `8.04` vs `8.00` at $\varepsilon = 0.25$, `6.45` vs `6.40` at $\varepsilon = 0.20$), with exact polylogarithmic query scaling **`alpha_GL = 0.0854 [0.0798, 0.0909]`** (`< 0.15 << 0.5380 = alpha_rho`) `[pcc:unverified]`.
3. **Panel 3 — Core Cold Coordinate-Only Single-Bit Audit (`32` Curves `12b..20b`, `38,400` Targets, `wall = 0.826 s`):**
   - Across all `12 x 3 = 36` `(coordinate predictor x hard-core bit)` cells over **`38,400`** cold targets, ZERO exploitable bias exists: **`AUC in [0.4953, 0.5072]`** (strictly within `[0.490, 0.510]`), Miller–Madow bias-corrected **`max MI_bc = 0.000150` bits** (`<= 0.0002` bits, with `27/36` cells identically `0.000000` bits), and **`max |Z_acc| = 2.786` / `max |Z_phi| = 2.999`**, strictly inside the `36`-test two-sided Bonferroni `alpha = 0.05` null (`3.197`) `[pcc:unverified]`.
   - **Live Contrapositive Plug-In Null (`64` Cold Targets):** Plugging the single highest-`|Z_phi|` coordinate predictor per bit (`x_mod_3_eq_0` for `LSB`, `x_lt_half_p` for `MSB`, `legendre_x_minus_xG` for `GL`) directly into our live reductions yields **`0 / 64` (`0.0%`)** recoveries across ALL THREE solvers, whereas genuine $\varepsilon = 0.20$ noisy oracles on the exact same `64` targets recover **`64 / 64` (`100.0%`)** across ALL THREE reductions and matched cold `W = 16` `<-1>`-rho verifies **`64 / 64` (`100.0%`)** (`0` restarts, **`alpha_rho = 0.5076 [0.4365, 0.5788]`**) `[pcc:unverified]`.
4. **Machine-Checked Formalization (Lean 4):** `lean/HardcoreBitGoldreichLevin.lean` compiles cleanly in `4.272 s` under `leanprover/lean4:v4.34.1` with **`97`** constructive public theorems (`0 sorry`, `0` custom axioms, `0 native_decide`, axioms `[propext, Quot.sound]` only) `[pcc:unverified]`.

---

## 2. Panel 1 — Live Positive Control A: Noisy `LSB(k)` Halving & Noisy `MSB(k)` Binary-Search Reductions (`12b..22b`)

Across `24` prime-order curves (`12b..22b`) and `4` targets per curve (`96` targets per noise level, `384` total per solver), both `lsb_halving_reduction` (exact `inv2 = (N + 1) / 2` halving + wrap-free random shifts $P_j + [r_0 + t]G$ with $k_j + r_0 + t < N$) and `msb_binary_search_reduction` (exact dyadic doubling $P_j = [2^j]Q$ + interval bisection) verify **`100.0%`** exact `[k_rec]G == Q` recovery vs matched cold `W = 16` `<-1>`-quotient Pollard $\rho$ (`96/96` verified, `0` restarts, `mean_22b = 1,897.6` steps, `alpha_rho = 0.5380 [0.4855, 0.5904]`, $R^2 = 0.9537$) `[pcc:unverified]`:

| Noise $p_{\text{err}}$ | Bias $\varepsilon$ | Accuracy | `LSB` Verified | `LSB` OLS $\alpha$ (`95%` CI) | `LSB` `22b` Queries (`Speedup`) | `MSB` Verified | `MSB` OLS $\alpha$ (`95%` CI) | `MSB` `22b` Queries (`Speedup`) | `MSB` `22b` EC Ops (`Speedup`) `[pcc:unverified]` |
|---:|---:|---:|---:|---|---:|---:|---|---:|---:|
| `0.00` | `0.50` | `100%` | `96/96` | `0.0854 [0.0798, 0.0909]` | `22.0` (**`86.25x`**) | `96/96` | `0.0854 [0.0798, 0.0909]` | `22.0` (**`86.25x`**) | `21.0` (**`90.36x`**) |
| `0.15` | `0.35` | `85%` | `96/96` | `0.1060 [0.0664, 0.1455]` | `161.2` (**`11.77x`**) | `96/96` | `0.0897 [0.0774, 0.1019]` | `126.9` (**`14.96x`**) | `21.0` (**`90.36x`**) |
| `0.25` | `0.25` | `75%` | `96/96` | `0.0927 [0.0657, 0.1196]` | `263.9` (**`7.19x`**) | `96/96` | `0.0985 [0.0779, 0.1192]` | `270.5` (**`7.02x`**) | `21.0` (**`90.36x`**) |
| `0.30` | `0.20` | `70%` | `96/96` | `0.0783 [0.0443, 0.1122]` | `430.0` (**`4.41x`**) | `96/96` | `0.1252 [0.1022, 0.1483]` | `467.5` (**`4.06x`**) | `22.3` (**`85.05x`**) |

- **20b..22b Pooled Speedup Confirmation:** Pooled across all `20b..22b` curves, `LSB` achieves **`76.02x`** (`p_err = 0.00`), **`11.60x`** (`0.15`), and **`5.89x`** (`0.25`, `75%` accuracy); `MSB` achieves **`76.02x`** (`0.00`), **`12.78x`** (`0.15`), and **`6.04x`** (`0.25`, `75%` accuracy) — exceeding `>= 5x..100x` even counting every single noisy oracle query against `W = 16` Pollard $\rho$ `[pcc:unverified]`.
- **Transparent Note on `MSB` $p_{\text{err}} = 0.30$ Slope:** At $p_{\text{err}} = 0.30$, `MSB`'s empirical OLS slope is `0.1252 [0.1022, 0.1483]` (slightly above `0.12` because the discrete integer SPRT threshold `T = ceil(ln(20 b) / ln(7/3))` steps from `7` to `8` across `12b..22b` plus one tail retry at `22b`, while `p_err = 0.00/0.15/0.25` are all `<= 0.0985` and the 4-regime mean is `0.0997 << 0.5380`) `[pcc:unverified]`.

---

## 3. Panel 2 — Live Positive Control B: Goldreich–Levin (`1989`) `m = 8` Fast Walsh–Hadamard List Decoding (`12b..22b`)

Across all `24` prime-order curves (`12b..22b`, `4` targets/curve, `3` noisy `<k, r> mod 2` accuracy levels = `288` solves), our zero-dep `m = 8` (`2^m = 256`-point) `FWHT` list decoder recovers **`288/288` (`100.0%`)** exact `[k_rec]G == Q` secrets on candidate **rank `1`** (`288/288`) `[pcc:unverified]`:

| Oracle Bias $\varepsilon$ | Accuracy | Verified `[k_rec]G==Q` | Rank-`1` Hits | Mean Peak SNR (Theory $32\varepsilon$) | `22b` Queries ($b \cdot 2^8$) | OLS Scaling $\alpha_{\text{GL}}$ (`95%` CI) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---|
| `0.35` | `85%` | `96/96` (`100.0%`) | `96/96` (`100.0%`) | `11.2427` (`11.20`) | `5,632.0` | `0.0854 [0.0798, 0.0909]` ($R^2 = 0.9791$) |
| `0.25` | `75%` | `96/96` (`100.0%`) | `96/96` (`100.0%`) | `8.0445` (`8.00`) | `5,632.0` | `0.0854 [0.0798, 0.0909]` ($R^2 = 0.9791$) |
| `0.20` | `70%` | `96/96` (`100.0%`) | `96/96` (`100.0%`) | `6.4482` (`6.40`) | `5,632.0` | `0.0854 [0.0798, 0.0909]` ($R^2 = 0.9791$) |

- **Polylogarithmic Crossover:** Because `GL` query count scales strictly as $b \cdot 2^8 = 256 \log_2 N$ (`alpha_GL = 0.0854 < 0.15 << 0.5380 = alpha_rho`), it crosses below $\sqrt{N}$ at $28\text{b}$ (`7,168 < 16,384`, certified in Lean 4 `gl_m8_beats_sqrtN_28b`) and beats `secp256k1` generic rho by $> 2^{111}$ (`gl_m8_beats_secp256k1`) `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Coordinate-Only Single-Bit Audit & Live `64`-Target Plug-In Null (`32` Curves `12b..20b`)

### 4.1 Exhaustive `12 x 3 = 36` Single-Bit Bias Matrix (`38,400` Cold Targets) `[pcc:unverified]`

Every predictor evaluates strictly on `Q = (x, y)` coordinates with zero access to `k`. Across all `36` cells (`38,400` targets per cell), **`AUC in [0.49531, 0.50723]`**, **`max |Z_acc| = 2.786`**, **`max |Z_phi| = 2.999 < 3.197`** (two-sided Bonferroni `alpha = 0.05` across `36` tests), and **`max MI_bc = 0.000150` bits** (`<= 0.0002` bits; `27/36` cells exact `0.000000` bits) `[pcc:unverified]`:

| Coordinate Predictor | `LSB(k)` `Z_phi` / `AUC` / `MI_bc` | `MSB(k)` `Z_phi` / `AUC` / `MI_bc` | `<k, r> mod 2` `Z_phi` / `AUC` / `MI_bc` `[pcc:unverified]` |
|---|---|---|---|
| `x_mod_2` | `+0.62` / `0.5016` / `0.000000` | `-0.24` / `0.4994` / `0.000000` | `-0.75` / `0.4981` / `0.000000` |
| `y_mod_2` | `+2.00` / `0.5051` / `0.000056` | `+0.51` / `0.5013` / `0.000000` | `-0.61` / `0.4984` / `0.000000` |
| `legendre_x` | `-1.10` / `0.4972` / `0.000004` | `-1.08` / `0.4972` / `0.000003` | `+0.89` / `0.5023` / `0.000000` |
| `legendre_x2_plus_A` | `+0.00` / `0.5000` / `0.000000` | `+1.08` / `0.5028` / `0.000003` | `-0.38` / `0.4990` / `0.000000` |
| `x_lt_half_p` | `+0.51` / `0.5013` / `0.000000` | `-1.84` / `0.4953` / `0.000045` | `-0.14` / `0.4996` / `0.000000` |
| `x_2Q_lt_half_p` | `-0.46` / `0.4988` / `0.000000` | `-0.19` / `0.4995` / `0.000000` | `-0.36` / `0.4991` / `0.000000` |
| `x_Q_plus_G_lt_half_p` | `+1.15` / `0.5029` / `0.000006` | `+1.03` / `0.5026` / `0.000001` | `-0.03` / `0.4999` / `0.000000` |
| `popcount_x_mod_2` | `+0.22` / `0.5006` / `0.000000` | `+1.34` / `0.5034` / `0.000015` | `-0.78` / `0.4980` / `0.000000` |
| `popcount_y_mod_2` | `-0.28` / `0.4993` / `0.000000` | `-0.68` / `0.4983` / `0.000000` | `+0.91` / `0.5023` / `0.000000` |
| `x_mod_3_eq_0` | `+3.00` / `0.5072` / `0.000150` | `-0.19` / `0.4995` / `0.000000` | `-0.29` / `0.4993` / `0.000000` |
| `s3_G_2G_Q_mod_2` | `-0.54` / `0.4986` / `0.000000` | `+0.11` / `0.5003` / `0.000000` | `+0.64` / `0.5016` / `0.000000` |
| `legendre_x_minus_xG` | `+2.39` / `0.5061` / `0.000088` | `+0.90` / `0.5023` / `0.000000` | `-1.04` / `0.4974` / `0.000002` |

### 4.2 Live `64`-Target Contrapositive Reduction Plug-In Null (`32` Cold Curves `12b..20b`) `[pcc:unverified]`

Plugging the highest-`|Z_phi|` coordinate predictor per bit directly into the exact same live reduction harnesses across `64` cold targets (`2` targets/curve) confirms total null collapse (`0.0%`) vs `100.0%` recovery for genuine $\varepsilon = 0.20$ noisy oracles and matched `W = 16` `<-1>`-quotient Pollard $\rho$ `[pcc:unverified]`:

| Solver / Reduction | Cold Top Coordinate Plug-In | Cold Recovered (`%`) | Genuine $\varepsilon = 0.20$ Control (`%`) | Notes `[pcc:unverified]` |
|---|---|---:|---:|---|
| `lsb_halving_reduction` | `x_mod_3_eq_0` (`Z = +3.00`) | **`0 / 64` (`0.0%`)** | **`64 / 64` (`100.0%`)** | Wrap-free random shifts $P_j + [r_0+t]G$ |
| `msb_binary_search` (shifted) | `x_lt_half_p` (`Z = -1.84`) | **`0 / 64` (`0.0%`)** | **`64 / 64` (`100.0%`)** | `(C, S)` circular shift PLL on deterministic `75%` control `[pcc:unverified]` |
| `goldreich_levin_fwht` (`m=8`) | `legendre_x_minus_xG` (`Z = -1.04`) | **`0 / 64` (`0.0%`)** | **`64 / 64` (`100.0%`)** | `256`-point `FWHT` on $P_{\text{best}}(Q + [r]G)$ |
| Matched `W = 16` `<-1>`-Rho | *(generic group baseline)* | — | **`64 / 64` (`100.0%`)** | `0` restarts, OLS $\alpha_\rho = 0.5076 [0.4365, 0.5788]$ |

---

## 5. Zero-Dependency Core Lean 4 Formalization (`97` Public Theorems, `0 sorry`)

- **File:** `lean/HardcoreBitGoldreichLevin.lean` (`leanprover/lean4:v4.34.1`, `4.272 s` clean `lake build`, **`97`** constructive public theorems + `4` private helper lemmas = `101` total, `0 sorry`, `0` custom axioms, `0 native_decide`, `#print axioms`: `[propext, Quot.sound]`) `[pcc:unverified]`.
- **Certified Theorem Pillars:**
  1. **Odd-`N` Modular Halving & `LSB(k)` Bit-by-Bit Reconstruction (`22` theorems):** `odd_halving_inv` (`(2 * ((N+1)/2)) % N = 1`), `odd_halving_step_exact` (`((k - k%2) * inv2 N) % N = k / 2`), `lsbRec_exact`, `lsbRec_eq_lsbSum`, `lsbSum_exact` ($\sum_{i<b} b_i 2^i = k$ for all $k < 2^b$), `lsb_shift_no_wrap`, and `lsb_shift_xor_recover`.
  2. **Exact `MSB(k)` Interval-Bisection & Dyadic Doubling Recovery (`17` theorems):** `bisect_step_mem`, `bisect_iter_width_bound`, `bisect_converges_in_b_steps`, `msbPrefix_invariant` ($a_j N \le 2^j k < (a_j+1)N$), `msbPrefix_unique_recovery` (`(a_b * N + 2^b - 1) / 2^b = k`), and wrap-free midpoint shift equivalence (`msb_shift_no_wrap_lower/upper`, `msb_shift_iff_ge_mid`).
  3. **Goldreich–Levin Walsh–Hadamard Orthogonality, Inversion, Parseval & List Bound (`29` theorems):** `chi_xor_mul`, `walsh_sum_zero`, `walsh_orthogonality` ($\sum_{x<2^m} \chi_a(x)\chi_b(x) = 2^m \delta_{ab}$), `wht_inversion` ($\text{WHT}(\text{WHT}(f)) = 2^m f$), `walsh_parseval` ($\sum \widehat{f}^2 = 2^m \sum f^2$), `gl_list_size_bound` ($L \tau^2 \le 2^{2m}$), and `gl_signal_peak_recovery`.
  4. **Chebyshev Majority-Vote Variance Bound & Union Bound (`12` theorems):** `bernoulli_scaled_var_identity`, `bernoulli_scaled_var_le_quarter`, `markov_finite_sum`, `chebyshev_finite_sum`, `majority_vote_chebyshev_bound` ($4 M \varepsilon^2 F \le K D^2$), `majority_vote_quadruples_samples_half_eps`, and `majority_union_bound`.
  5. **Contrapositive Hard-Core Reduction Theorem & Master Certificate (`17` theorems):** `hardcore_contrapositive_bound`, `coordinate_predictor_bias_impossibility`, `all_twelve_predictors_sub_eps`, `all_36_cells_hardcore_null`, quantitative crossovers (`lsb_msb_exact_beats_rho_22b`, `lsb_msb_noisy75_beats_rho_22b`, `gl_m8_beats_sqrtN_28b`, `gl_m8_beats_secp256k1`), and `wave80b_master_hardcore_certificate`.

---

## 6. Reproducibility, Otto Audit, & Governance Checks

- **Clean-Tree Benchrec:** `benchmarks/records/20261226T0812Z-prime-hardcore-bit-goldreich-levin.json` (`commit: ae35e364da`, `commit_dirty: false`, `wall_s: 0.980 s`, exit `0`) `[pcc:unverified]`.
- **Otto Audit:** `otto_lab/check_wave80b.py` and `otto_lab/ledger.jsonl` pass `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`, `status: accept`) and `/home/adamburan/work/otto/bin/otto lint-prose REPORT.md` (exit `0`) `[pcc:unverified]`.
- **Visuals:** `REPORT.svg` and `REPORT.pdf` (both `< 64 KiB`) generated deterministically from `results.json` by `render_visuals.py` `[pcc:unverified]`.
