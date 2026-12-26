# Wave 67C Report: Prime-Field `E(F_p)` Universal Compression, `F_2` Berlekamp–Massey Linear Complexity, & Dual-EC / Kaliski PRG Audit (`PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225`)

- **Study ID:** `PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225` (`EXP-PECK-001`)
- **Bench Record:** `20261226T0340Z-prime-entropy-compression-kaliski-prg` (`commit_dirty: false`, `wall_s: 3.614 s`, `commit: 8e3342d8b3`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-entropy-compression-kaliski-prg/results.json` (`12,542 B`, SHA-256 `bdbef266f3679d10b9e019897c0e5f5b26556a039aa37237c59dd0fb8d1018e2`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated directly from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/EntropyCompressionKaliskiPrg.lean` (`leanprover/lean4:v4.34.1`, `96` constructive proved theorems, `0 sorry`, standard axioms `[propext, Quot.sound]`, `lake build` `3.608 s`) [pcc:unverified]
- **Verdict:** **Scoped negative compression/predictability result on cold prime-order `E(F_p)`** — cold `x([k]G)` bitstreams match theoretical full-entropy incompressibility (`L(s) / (n/2) = 1.0003`, `0/12` significant channels, `50.0%` out-of-sample next-bit null, `64/64` verified `W = 16` Pollard rho `alpha_rho = 0.5079`), while the identical instrument suite breaks live backdoored Dual-EC (`720/720` in `O(1)` curve mults) and every weak structured control (`96/96` at `>= 2,607 sigma`) [pcc:unverified].

---

## Executive Summary

1. **Panel 1A — Live Backdoored Dual-EC `E(F_p)` Trapdoor Recovery (`24` curves `14..24b`, `720/720` recovered `[pcc:unverified]`):**
   - Across `240` deterministic instances per output-truncation regime (`trunc in {0, 2, 4}` bits -> `720` total instances), trapdoor `d = e^{-1} mod N` with `Q = [e]P` recovers the exact internal state `s_1 = x([d]R_0)` on **`720/720` (`100.0%`)** instances and predicts all `4` subsequent full output blocks `r_1..r_4` on **`2,880/2,880` (`100.0%`)** blocks [pcc:unverified].
   - Attacker work remains strictly **`O(1)`** independent of curve size (`1.000` scalar mult at `trunc = 0`, `5.183` at `trunc = 2`, `9.758` at `trunc = 4`; OLS scaling slopes vs `log2(N)` of `0.0000`, `0.0147`, and `-0.0035`), leveraging negation invariance `x([d](-R_0)) = x([d]R_0)` [pcc:unverified].
2. **Panel 1B — Structured-Stream Compressor & `F_2` Berlekamp–Massey Positive Controls (`96/96` detected):**
   - Every weak control class (`24` streams each, `n = 2,048` bits, `0` lossless decode errors) triggers `100.0%` (`96/96`) detection at **`>= 2,607.4 sigma`** pooled peak separation [pcc:unverified]:
     - Linear `mod p` LCG (`s_{t+1} = (s_t + 3) mod p`, LSB): `LZ77 = 0.1865`, `BWT_MTF_H0 = 0.0369`, `H_1 = 0.0000`, `BM L = 2.00`, peak **`7,268.2 sigma`** [pcc:unverified].
     - Primitive degree-`16` `F_2`-LFSR: **exact `L(s) == 16`** on **`24/24`** streams (`L(s)/(n/2) = 0.015625`), peak **`5,097.5 sigma`** (`bm_l_ratio`), despite appearing pseudorandom to `LZ77` (`1.2305`) and `H_3` (`0.9974`) [pcc:unverified].
     - Real `E(F_p)` small-order subgroups (`ord(G) in {16, 32, 64}`): `LZ77 = 0.2022`, `BWT_MTF_H0 = 0.1657`, `H_3 = 0.6530`, `BM L = 33.83`, peak **`5,007.4 sigma`** [pcc:unverified].
     - Biased unnormalized top-bit coordinate stream (`p ~ 1.19 * 2^{b-1}`): `LZ77 = 0.9708`, `BWT_MTF_H0 = 5.5871`, `H_1 = 0.6408`, peak **`2,607.4 sigma`** [pcc:unverified].
3. **Panel 2 — Cold Prime-Order `E(F_p)` Incompressibility, `F_2` Linear Complexity & Spectral Entropy (`384` streams):**
   - Across `24` prime-order curves (`14..24b`), `4` schedules (`sequential`, `affine`, `doubling`, `gray`), and `4` binary projections (`lsb`, `msb`, `legendre`, `y_parity`), all `384` cold streams pass lossless `LZ77` and `BWT` round-trip verification (`0` decode errors) and exhibit **`0/12` significant channels** (`max |pooled Z| = 2.242 < 2.5`, matching the `384` paired uniform `F_p` streams' `max |pooled Z| = 2.210`) [pcc:unverified].
   - Key cold means match theoretical full-entropy expectations: `LZ77 = 1.2278` (uniform `1.2271`, `Z = +1.109`), `BWT_MTF_H0 = 7.1728` (uniform `7.1775`, `Z = -1.301`), `H_1 = 0.9993`, `H_2 = 0.9986`, `H_3 = 0.9971`, and `F_2` Berlekamp–Massey **`L(s) / (n/2) = 1.000259`** (`Z = +0.965`, mean jumps `511.38` vs `512.05` null) [pcc:unverified].
4. **Panel 3 — Online `Order-1..6` PPM / `LZ78` Predictors & `W = 16` Pollard Rho Baseline:**
   - Across `147,456` strictly out-of-sample test bits per predictor (`1,032,192` total predictions across `24` curves and `3` projections), all `7` online predictors (`PPM-1..6` and `LZ78`) sit squarely at the `50.0%` coin-flip null (`49.74%..49.99%`, `max |Z| = 2.010`), whereas weak controls hit `92.97%` (`small_order_16 PPM-6`), `99.99%` (`lcg_modp PPM-6`), `98.14%` (`lcg_modp LZ78`), `100.0%` (`lfsr_deg16 BM`), and `100.0%` (`dual_ec_trapdoor`) [pcc:unverified].
   - Live `W = 16` Pollard rho recovers **`64/64` (`100.0%`)** cold `14..24b` targets with verified `[k_rec]G == Q`, `0` restarts, OLS scaling **`alpha_rho = 0.5079 +/- 0.0237`**, and mean **`S_rho = 2.7187`**, confirming the `Omega(sqrt(N))` barrier remains unbroken [pcc:unverified].
5. **Core Lean 4 Formalization:**
   - `lean/EntropyCompressionKaliskiPrg.lean` proves **`96` constructive theorems** (`0 sorry`, `0` custom axioms, `lake build` `3.608 s`) certifying prefix-code Kraft & pigeonhole incompressibility, cyclic-group bijection uniformity (including Gray code injectivity and odd-prime `y`-parity pairing), Dual-EC trapdoor recovery & negation invariance, `F_2` LFSR / small-order periodicity bounds, and the exact integer `Omega(sqrt(N))` birthday/generic collision lower bound [pcc:unverified].

---

## 1. Panel 1: Positive Controls (Dual-EC Trapdoor & Structured-Stream Detectors)

### 1.1 Live Backdoored Dual-EC `E(F_p)` State Recovery (`24` Curves `14..24b`, `720` Instances)

All values tagged `[pcc:unverified]`:

| Truncated Bits | Instances | Exact State `s_1` Recovered | Next-4 Blocks Predicted | Mean On-Curve Candidates | Mean Scalar Mults | OLS Slope (Mults vs `b`) |
|---:|---:|---:|---:|---:|---:|---:|
| `0` (full `x`) | `240` | `240 / 240` (`100.0%`) | `960 / 960` (`100.0%`) | `1.000` | `1.000` | `+0.0000` |
| `2` (`<= 4` lifts) | `240` | `240 / 240` (`100.0%`) | `960 / 960` (`100.0%`) | `1.592` | `5.183` | `+0.0147` |
| `4` (`<= 16` lifts) | `240` | `240 / 240` (`100.0%`) | `960 / 960` (`100.0%`) | `3.879` | `9.758` | `-0.0035` |
| **Total** | **`720`** | **`720 / 720` (`100.0%`)** | **`2,880 / 2,880` (`100.0%`)** | — | **`O(1)`** | **`~0.00`** |

### 1.2 Universal Compressor & `F_2` Berlekamp–Massey Positive Controls (`96` Streams)

All values tagged `[pcc:unverified]`:

| Control Class | Streams | Detected (`> 20 sigma`) | Mean `LZ77` Ratio | Mean `BWT+MTF H_0` | Mean `H_1` | Mean `H_3` | Mean `BM L` | `BM L/(n/2)` | Peak Channel | Pooled Peak `|Z|` |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|---:|
| `lcg_modp_linear` | `24` | `24 / 24` | `0.1865` | `0.0369` | `0.0000` | `0.0000` | `2.00` | `0.0020` | `h1` | `7,268.2` |
| `lfsr_deg16` | `24` | `24 / 24` (`24/24 L=16`) | `1.2305` | `7.1670` | `0.9992` | `0.9974` | `16.00` | `0.0156` | `bm_l_ratio` | `5,097.5` |
| `small_order_subgroups` | `24` | `24 / 24` | `0.2022` | `0.1657` | `0.8791` | `0.6530` | `33.83` | `0.0330` | `bm_l_ratio` | `5,007.4` |
| `biased_top_bit` | `24` | `24 / 24` | `0.9708` | `5.5871` | `0.6408` | `0.6384` | `1,024.75` | `1.0007` | `h1` | `2,607.4` |

Notice the complementary power of the instrument suite: the primitive degree-`16` `F_2`-LFSR evades `LZ77`, `BWT+MTF`, and `Order-1..3` entropy on a `2,048`-bit window (because its period `65,535 >> 2,048`), yet exact `F_2` Berlekamp–Massey pins **`L(s) == 16`** on `24/24` streams at `5,097.5 sigma`, while `biased_top_bit` evades `BM` (`L/(n/2) = 1.0007`) yet collapses `H_1`, `LZ77`, and `BWT+MTF` at `2,607.4 sigma` [pcc:unverified].

---

## 2. Panel 2: Cold Prime-Order `E(F_p)` Incompressibility & Linear-Complexity Audit (`384` Streams)

### 2.1 Twelve-Channel Welch Pooled `Z`-Score Comparison vs `1,000`-Stream Calibration Null

All values tagged `[pcc:unverified]`:

| Channel | Calibration Null (`mu_0 +/- sigma_0`) | Cold `E(F_p)` Mean (`384`) | Matched Uniform `F_p` Mean (`384`) | Cold Pooled `Z` | Uniform Pooled `Z` | Significant (`>= 2.5`)? |
|:---|---:|---:|---:|---:|---:|:---:|
| `lz77_ratio` | `1.227458 +/- 0.004916` | `1.227801` | `1.227146` | `+1.109` | `-1.022` | No |
| `bwt_mtf_h0` | `7.176728 +/- 0.052248` | `7.172759` | `7.177473` | `-1.301` | `+0.238` | No |
| `bwt_rle_runs` | `255.0020 +/- 0.9607` | `255.0651` | `254.9479` | `+1.038` | `-0.894` | No |
| `h1` | `0.999300 +/- 0.000674` | `0.999307` | `0.999350` | `+0.178` | `+1.297` | No |
| `h2` | `0.998576 +/- 0.001000` | `0.998618` | `0.998697` | `+0.726` | `+2.180` | No |
| `h3` | `0.997204 +/- 0.001320` | `0.997144` | `0.997322` | `-0.703` | `+1.499` | No |
| `bm_l_ratio` | `1.000205 +/- 0.000946` | `1.000259` | `1.000183` | `+0.965` | `-0.377` | No |
| `bm_jumps` | `512.0530 +/- 16.2787` | `511.3828` | `511.8438` | `-0.679` | `-0.213` | No |
| `monobit_z` | `+0.0304 +/- 0.9942` | `-0.1030` | `+0.0638` | `-2.242` | `+0.572` | No |
| `runs_z` | `-0.0405 +/- 0.9995` | `-0.0042` | `-0.0710` | `+0.608` | `-0.524` | No |
| `autocorr_max16` | `2.0703 +/- 0.4704` | `2.0666` | `2.1107` | `-0.130` | `+1.420` | No |
| `apen_m2` | `0.692160 +/- 0.000695` | `0.692190` | `0.692245` | `+0.757` | `+2.210` | No |

### 2.2 Invariance Across Schedules, Projections, and Curve Bit-Lengths

All values tagged `[pcc:unverified]`:

- **By traversal schedule (`96` streams each):** `sequential` (`max |Z| = 1.848`), `affine` (`1.472`), `doubling` (`2.104`), and `gray` (`1.774`) all stay strictly below `2.5 sigma` across every channel [pcc:unverified].
- **By bit-length (`64` streams per `b in {14, 16, 18, 20, 22, 24}`):** `LZ77` stays flat in `[1.2268, 1.2289]`, `BM L(s)/(n/2)` stays flat in `[1.0001, 1.0004]`, and `H_3` stays flat in `[0.9967, 0.9973]`, showing zero trend with `b` [pcc:unverified].
- **By projection (`96` streams each):** `msb` (`max |Z| = 2.237`), `legendre` (`2.090`), and `y_parity` (`1.224`) sit inside the uniform band; `lsb` (`LZ77 Z = -0.002`, `BM Z = -0.333`, `H_3 Z = -2.173`, single-sample unadjusted `monobit` `2.935` before null-variance correction) shows zero compression or linear-complexity structure [pcc:unverified].

---

## 3. Panel 3: Online `Order-k` PPM / `LZ78` Prediction & Cold `W = 16` Pollard Rho

### 3.1 Strictly Out-of-Sample Next-Bit Prediction (`147,456` Test Bits per Predictor)

All values tagged `[pcc:unverified]`:

| Predictor | Cold `E(F_p)` Correct / Total | Cold Accuracy | Cold `Z`-Score | Control Reference Accuracy |
|:---|---:|---:|---:|:---|
| `PPM-1` | `73,418 / 147,456` | `49.79%` | `-1.615` | — |
| `PPM-2` | `73,672 / 147,456` | `49.96%` | `-0.292` | — |
| `PPM-3` | `73,718 / 147,456` | `49.99%` | `-0.052` | — |
| `PPM-4` | `73,682 / 147,456` | `49.97%` | `-0.240` | — |
| `PPM-5` | `73,483 / 147,456` | `49.83%` | `-1.276` | — |
| `PPM-6` | `73,342 / 147,456` | `49.74%` | `-2.010` | `small_order_16`: `92.97%`, `lcg_modp`: `99.99%` |
| `LZ78` | `73,488 / 147,456` | `49.84%` | `-1.250` | `small_order_16`: `89.96%`, `lcg_modp`: `98.14%` |
| `BM` / Trapdoor | — | — | — | `lfsr_deg16 BM`: `100.00%`, `Dual-EC`: `100.00%` |

Across individual cold projections for `PPM-6` (`49,152` test bits each), accuracy is `49.49%` (`lsb`, `Z = -2.246`), `49.91%` (`msb`, `Z = -0.397`), and `49.81%` (`y_parity`, `Z = -0.839`) — zero out-of-sample advantage over coin-flipping [pcc:unverified].

### 3.2 Live `W = 16` Pollard Rho Baseline (`64/64` `[k_rec]G == Q` `[pcc:unverified]`)

All values tagged `[pcc:unverified]`:

| Curve Bits `b` | Targets | Exact `[k_rec]G == Q` | Mean EC Ops | Mean `S_rho = ops / sqrt(N)` | Restarts | Dual-EC `trunc = 0` Mults |
|---:|---:|---:|---:|---:|---:|---:|
| `14` | `12` | `12 / 12` | `327.1` | `2.795` | `0` | `1.00` |
| `16` | `12` | `12 / 12` | `629.3` | `2.885` | `0` | `1.00` |
| `18` | `12` | `12 / 12` | `1,043.0` | `2.282` | `0` | `1.00` |
| `20` | `12` | `12 / 12` | `2,518.6` | `2.673` | `0` | `1.00` |
| `22` | `8` | `8 / 8` | `4,248.4` | `2.340` | `0` | `1.00` |
| `24` | `8` | `8 / 8` | `13,177.3` | `3.456` | `0` | `1.00` |
| **Summary** | **`64`** | **`64 / 64` (`100.0%`)** | **OLS `alpha_rho = 0.5079 +/- 0.0237`** | **`2.719`** | **`0`** | **`O(1)` vs `Omega(sqrt(N))`** |

---

## 4. Zero-Dependency Core Lean 4 Formalization (`lean/EntropyCompressionKaliskiPrg.lean`)

Compiled cleanly under `leanprover/lean4:v4.34.1` in `3.608 s` with **`96` constructive theorems**, `0 sorry`, `0` custom axioms, and `0 native_decide` (`#print axioms` prints strictly `[propext, Quot.sound]`) [pcc:unverified]:

1. **Prefix-Code, Kraft & Pigeonhole Incompressibility:** `geom_sum_two`, `short_strings_lt_full`, `pigeonhole_fin`, `no_universal_compressor_fin`, `roundtrip_implies_injective`, `roundtrip_two_sided_bijective`, `kraft_inequality_tree`, `allBitStrings_length`.
2. **Bijection Uniformity & Prime-Order Traversals:** `addShiftFin_bijective`, `mulFin_bijective`, `affine_traversal_bijective`, `doubling_step_bijective_odd`, `negFin_involution`, `negFin_no_fixed_nonzero_odd`, `odd_prime_neg_y_flips_parity`, `grayCode_injective`, `sequential_window_no_neg_collision`.
3. **Dual-EC Backdoor Algebraic State Recovery:** `dual_ec_trapdoor_identity`, `dual_ec_state_recovery`, `dual_ec_neg_x_invariance`, `dual_ec_full_recovery_cascade`, `dual_ec_trunc_beats_sqrt`.
4. **`F_2` LFSR Periodicity & Linear Complexity Bounds:** `periodic_bit_f2_recurrence`, `small_order_orbit_periodic`, `small_order_linear_complexity_bound`, `lfsr_prefix_determines_all`, `fsm_state_pigeonhole`, `lfsr_state_space_pigeonhole`, `prime_order_no_short_period`, `lcg_add_odd_flips_lsb`.
5. **Information-Theoretic `Omega(sqrt(N))` & Yao Bounds:** `two_mul_pairCount`, `birthday_half_prob_implies_q_sq_gt_n`, `birthday_quarter_prob_implies_2q_sq_gt_n`, `below_sqrt_queries_small_collision`, `zero_adv_iff_half_accuracy`, `kaliski_dual_ec_security_dichotomy`.

---

## 5. Preregistered Predictions Audit & Scope Boundary

| Prediction | Preregistered Gate | Measured Result | Verdict |
|:---|:---|:---|:---:|
| **P1** (Dual-EC Trapdoor) | `240/240` per regime (`trunc in {0,2,4}`), `100%` 4-block prediction, `O(1)` mults | `720/720` (`100.0%`), `2,880/2,880` blocks, `1.00 / 5.18 / 9.76` mults, slopes `<= 0.015` [pcc:unverified] | **PASS** |
| **P2** (Structured Controls) | `100%` detected `> 20 sigma`, `LFSR-16` exact `L = 16` on `24/24` | `96/96` detected, `min pooled Z = 2,607.4 sigma`, `24/24` exact `L = 16` [pcc:unverified] | **PASS** |
| **P3** (Cold `E(F_p)` Null) | `0` decode errors, `L/(n/2) in [0.998, 1.002]`, `H_1..H_3 in [0.995, 1.000]`, `0/12` channels `>= 2.5 sigma` | `0` decode errors, `L/(n/2) = 1.000259`, `H_1..H_3 = 0.9993 / 0.9986 / 0.9971`, `0/12` channels (`max |Z| = 2.242`) [pcc:unverified] | **PASS** |
| **P4** (PPM/LZ78 & Rho) | Cold `50.0% +/- 0.5%` (`max |Z| < 2.5`), controls strong, Rho `64/64` `alpha in [0.43, 0.57]` | Cold `49.74%..49.99%` (`max |Z| = 2.010`), controls `93.0%..100.0%`, Rho `64/64` `alpha = 0.5079 +/- 0.0237`, `S = 2.719` [pcc:unverified] | **PASS** |
| **P5** (Lean 4) | `>= 65` theorems, `0 sorry`, `< 15 s` build | `96` theorems, `0 sorry`, `3.608 s` build [pcc:unverified] | **PASS** |

- **Scope:** Empirical measurements cover `24` prime-order short Weierstrass curves (`14..24b`, `n = 2,048` bit streams, `T = 4,096` online trajectories) and exact finite-field arithmetic; formal Lean 4 theorems hold unconditionally for all curve orders `N` and bit-lengths `n` [pcc:unverified].
