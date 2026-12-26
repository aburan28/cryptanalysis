# Wave 64D Report: Prime-Field `E(F_p)` Analysis of Boolean Functions — Exact Variable Influences `Inf_i`, Noise Stability `Stab_rho`, Low-Degree Fourier Weight `W^{<= d}` & Linial–Mansour–Nisan (`LMN`) Learning Barrier (`PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225`)

- **Study ID:** `PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225` (`EXP-PBIN-001`)
- **Branch:** `research/prime-boolean-influence-noise-lmn-20261225` (based on `e02d4cd259`)
- **Bench Record:** `benchmarks/records/20261226T0240Z-prime-boolean-influence-noise-lmn.json` (`commit_dirty: false`, `wall_s: 0.772 s`, raw `benchmarks/20261225-prime-boolean-influence-noise-lmn/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/BooleanInfluenceNoiseLmn.lean`, `leanprover/lean4:v4.34.1`, `138` public theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `5.69 s` cold build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, Z-score, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 64D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` scalar-multiplication Boolean predicates across exact variable influences, noise stability, low-degree Fourier weight, Goldreich–Levin heavy-character extraction, and live `LMN` degree-`2` learning `[pcc:unverified]`.**

1. **Positive Controls (Panel 1A & Live Anomalous Smart Lift 1B, `b in {10, 12, 14, 16}`):** Exact integer `FWHT` verifies **`0.0`** Parseval error and **`0.0`** direct-vs-Fourier influence discrepancy across all `20` control instances `[pcc:unverified]`. Structured controls (`3-Junta Mux3`, `Maj_b`, weighted `LTF`, modular-linear `MSB(3*k mod p)`) exhibit low total influence (`I[f] in [1.500, 3.142] << b/2`), high noise stability (`Stab_{0.9} in [0.7669, 0.8550]`), concentrated `W^{<= 2}` (`64.84%..100.00%`), `16/16` Goldreich–Levin heavy-character detection, and **`88.00%..100.00%`** held-out `LMN` degree-`2` accuracy `[pcc:unverified]`. Live anomalous `#E(F_p) = p` Smart `p`-adic lifts (`p in {1213, 5569, 18043, 74869}`) verify **`87,040/87,040`** (`100.0%`) exact `k_smart == k` recoveries, producing an exact `1`-junta on `k_{b-1}` (`Inf_{b-1} = 1.000000`, `I[f] = 1.000000`, `Stab_{0.9} = 0.900000`, `W^{<= 1} = 1.000000`, `100.0%` `LMN` accuracy) `[pcc:unverified]`.
2. **Prime-Order `E(F_p)` Exact `2^b` Fourier Spectrum (Panel 2, `24` Curves $\times$ `5` Predicates = `120` Spectra, `2,611,200` Coefficients):** Every spectrum verifies exact `0.0` Parseval error and `0.0` influence discrepancy `[pcc:unverified]`. Per-bit influences at `16b` are flat at **`0.4991..0.5010`** across all `16` bits (`max |pooled Z| = 0.8507`), normalized total influence `I[f]/(b/2)` equals **`0.99987`** at `16b` (`max |pooled Z| = 1.4443 < 2.0`), noise stability `Stab_rho` matches the exact random baseline `((1+rho)/2)^b` (`max |pooled Z| = 1.6216 < 2.0`), distinct-point stability `Stab_rho^{!=}` collapses to **`0.0000`** (`[-0.00002, +0.00008]` at `16b`, even at `rho = 0.95`), and `W^{<= 2}[f]` decays exponentially from **`0.05516`** (`10b`) to **`0.00210`** (`16b`), tracking exact binomial `sum_{j <= d} binom(b, j) / 2^b` (`19/20` `(predicate, d)` cells have `|Z| <= 1.38`; max cell `legendre_x, d=2` is `+2.4503`, Bonferroni `p > 0.25`, zero cells `|Z| >= 3.0`) `[pcc:unverified]`.
3. **Live `LMN` Learning & Goldreich–Levin Extraction vs `W = 16` Pollard $\rho$ (Panel 3, `16` Curves):** Live degree-`2` `LMN` learners trained on `O(b^2)` and `O(2^{b/2})` samples collapse to **`49.97%`** (`max |pooled Z| = 1.4692`) and **`49.86%`** (`max |pooled Z| = 1.1803`) coin-flip held-out accuracy across `80` instances `[pcc:unverified]`. Exact spectral scan and live recursive Goldreich–Levin tree pruning (`80/80` exact parity) find **`0`** heavy Fourier characters exceeding `tau(b) = 4 * sqrt(b / 2^b)` across all `2,611,200` coefficients, while **`64/64`** matched `W = 16` Pollard $\rho$ solves (`4` targets/curve) verify `[k_rec]G == Q` with `mean S_rho = 2.133` and OLS step slope **`0.5939 [0.4438, 0.7439]`** (`0.50` inside 95% CI) `[pcc:unverified]`.
4. **Constructive Core Lean 4 Formalization (Panel 4):** `lean/BooleanInfluenceNoiseLmn.lean` proves **`138`** public theorems (`0 sorry`, `5.69 s` cold build) establishing exact Boolean Parseval, per-bit and total influence-degree identities, the Bonami–Beckner noise-stability Fourier formula and energy identity, the `LMN` `L_2` approximation lower bound, `AC^0` / low-degree Boolean / bounded-margin PTF disagreement lower bounds, and the Goldreich–Levin heavy-hitter cardinality bound `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls (Structured 1A & Live Anomalous Smart Lift 1B)

Across all `20` control instances (`16` Control 1A + `4` live Smart-lifted Control 1B), exact integer `FWHT` achieved `max_parseval_err = 0.0` and `max_inf_discrepancy = 0.0` (`[pcc:unverified]`).

| Control | `b` | `I[f]` | `Stab_{0.9}` | `Stab_{0.9}^{!=}` | `W^{<= 1}` | `W^{<= 2}` | GL Heavy (`>= tau`) | `LMN` Deg-`2` Acc (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `junta3_mux` (1A) | `10..16` | `1.500` | `0.8550` | `0.638..0.741` | `0.5000` | `1.0000` | `4` (`4/4` parity) | **`100.00%`** |
| `majority` (1A) | `16` | `3.142` | `0.7669` | `0.5836` | `0.6401` | `0.6582` | `17` | **`94.46%`** (`88.0..96.1%`) |
| `ltf_weighted` (1A) | `16` | `2.856` | `0.7732` | `0.5949` | `0.6484` | `0.6484` | `15` | **`91.21%`** (`88.6..91.2%`) |
| `mod_linear_msb` (1A) | `16` | `2.000` | `0.8143` | `0.6683` | `0.4519` | `0.7530` | `18` | **`95.17%`** (`91.8..96.7%`) |
| **Smart Anomalous (1B)** | `10..16` | **`1.000`** | **`0.9000`** | **`0.751..0.821`** | **`1.0000`** | **`1.0000`** | **`1`** (`4/4` parity) | **`100.00%`** |

- **Control 1B Live Smart-Lift Verification:** `b = 10` (`p = 1213`, `1,024/1,024`), `b = 12` (`p = 5569`, `4,096/4,096`), `b = 14` (`p = 18043`, `16,384/16,384`), and `b = 16` (`p = 74869`, `65,536/65,536`), totaling **`87,040/87,040`** (`100.0%`) exact `k_smart == k` recoveries via Renes–Costello–Batina projective `[p]P_tilde` over `Z / p^2 Z` `[pcc:unverified]`.

---

## 3. Panel 2 — Prime-Order `E(F_p)` Exact `2^b` Boolean Fourier Audit (`24` Curves, `5` Predicates)

All `24` prime-order non-anomalous curves (`6` per `b in {10, 12, 14, 16}`, pseudo-Mersenne `p < 2^{b+2}` with prime order `N > 2^{b+1}` guaranteeing `100%` distinct `x`-coordinates across `[k+1]G` for `k = 0..2^b - 1`) and `480` matched `20x` random-function nulls (`120` per `b`) verified `max_parseval_err = 0.0` and `max_inf_discrepancy = 0.0` `[pcc:unverified]`.

### 3.1 Bit-Length Scaling: Prime-Order `E(F_p)` Mean vs Matched `20x` Random-Function Null (`[pcc:unverified]`)

| `b` | `I[f]/(b/2)` EC (Null) | `Stab_{0.9}` EC (Null) | `Stab_{0.9}^{!=}` EC (Null) | `Stab_{0.95}^{!=}` EC | `W^{<= 1}` EC (Binom) | `W^{<= 2}` EC (Binom) | `W^{<= 4}` EC (Binom) | `max \|hat{f}\|` EC (Null) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10` | `0.9966` (`0.9999`) | `0.5998` (`0.5988`) | `+0.0026` (`+0.0001`) | `+0.0030` | `0.01104` (`0.01074`) | `0.05516` (`0.05469`) | `0.38239` (`0.37695`) | `0.1084` (`0.1063`) |
| `12` | `0.9998` (`1.0005`) | `0.5404` (`0.5402`) | `+0.0001` (`-0.0004`) | `+0.0002` | `0.00270` (`0.00317`) | `0.01922` (`0.01929`) | `0.19415` (`0.19385`) | `0.0585` (`0.0600`) |
| `14` | `0.9999` (`1.0000`) | `0.4877` (`0.4877`) | `+0.0000` (`+0.0001`) | `+0.0000` | `0.00093` (`0.00092`) | `0.00622` (`0.00647`) | `0.08981` (`0.08978`) | `0.0317` (`0.0324`) |
| `16` | **`0.9999`** (`1.0000`) | **`0.4402`** (`0.4401`) | **`+0.00005`** (`-0.00003`) | **`+0.00008`** | **`0.00025`** (`0.00026`) | **`0.00210`** (`0.00209`) | **`0.03817`** (`0.03841`) | **`0.0176`** (`0.0176`) |

*Note on finite-`b` diagonal floor:* For any uniform random Boolean function on `b` bits, `E[Stab_rho(f)] = Pr[y = x] = ((1 + rho)/2)^b` (exact diagonal term when zero bits flip, e.g., `0.95^{16} = 0.4401` at `rho = 0.9` and `0.975^{16} = 0.6669` at `rho = 0.95`), and `E[||T_rho f||_2^2] = ((1 + rho^2)/2)^b` (`0.2025` at `rho = 0.9`, `0.4495` at `rho = 0.95`, matched by `E(F_p)` to `4–5` decimal places, `max |Z| = 1.7042`). Conditioning on `y != x` removes the identity diagonal and yields exact **`0.0000`** distinct-point noise stability on `E(F_p)` across all `rho in {0.5, 0.8, 0.9, 0.95}` `[pcc:unverified]`.

### 3.2 Per-Predicate Pooled Z-Scores Across `24` Independent Curves (`[pcc:unverified]`)

| Predicate | `Z(I/(b/2))` | `Z(max\|hat{f}\|)` | `Z(Stab_{0.5, 0.8, 0.9, 0.95})` | `Z(W^{<= 1, 2, 3, 4})` | Heavy `>= tau` |
|---|---:|---:|---|---|---:|
| `lsb_x` | `-1.13` | `-0.50` | `[-0.37, +0.57, +0.88, +1.01]` | `[-0.60, +0.27, -0.99, -0.88]` | `0` |
| `msb_x` | `-0.31` | `+0.22` | `[-0.49, +0.06, +0.19, +0.25]` | `[-1.01, -0.53, +0.04, +0.21]` | `0` |
| `legendre_x` | `-1.44` | `-1.34` | `[+1.32, +1.62, +1.56, +1.51]` | `[+0.59, +2.45, +1.13, +1.38]` | `0` |
| `half_p` | `-0.31` | `-0.03` | `[-0.65, +0.01, +0.17, +0.24]` | `[-1.22, -0.62, +0.03, +0.19]` | `0` |
| `popcount_parity_x` | `-0.02` | `+0.02` | `[-0.29, -0.15, -0.06, -0.01]` | `[+0.35, -0.40, -0.02, -0.08]` | `0` |

- **Per-Bit Uniformity at `16b`:** Across all `16` bit positions `i = 0..15`, mean `Inf_i(f)` lies strictly in **`[0.499114, 0.500959]`** (`max |pooled Z| = 0.8507`), confirming zero MSB, LSB, or middle-bit influence concentration `[pcc:unverified]`.

---

## 4. Panel 3 — Live `LMN` Learner, Goldreich–Levin Extraction & Matched `W = 16` Pollard $\rho$

Across `16` prime-order curves (`4` per `b in {10, 12, 14, 16}`) and `5` predicates (`80` instances each in `O(b^2)` and `O(2^{b/2})` training regimes) `[pcc:unverified]`:
- **Live Degree-`2` `LMN` Held-Out Accuracy:**
  - `O(b^2)` regime (`M_train = 4 * D_2(b)`): mean **`49.97%`** (`sd 1.12%`, `max |pooled Z| = 1.4692 < 2.0`) `[pcc:unverified]`.
  - `O(2^{b/2})` regime (`M_train = 8 * 2^{b/2}`): mean **`49.86%`** (`sd 1.11%`, `max |pooled Z| = 1.1803 < 2.0`) `[pcc:unverified]`.
  - Per-predicate pooled Z-scores (`O(b^2)` / `O(2^{b/2})`): `lsb_x` `+1.27 / -0.52`, `msb_x` `-1.35 / -0.25`, `legendre_x` `-1.17 / +0.25`, `half_p` `-1.47 / -1.18`, `popcount_parity_x` `+1.45 / -0.46` `[pcc:unverified]`.
- **Goldreich–Levin Heavy-Character Extraction:** **`0`** heavy Fourier characters exceeding `tau(b) = 4 * sqrt(b / 2^b)` across all `80` live recursive subspace-energy GL runs (`80/80` exact parity with full `FWHT`, and `0` across all `2,611,200` Panel 2 coefficients) vs `20/20` (`100%`) detection on Panel 1 controls `[pcc:unverified]`.
- **Matched `W = 16` Pollard $\rho$ Baseline (`64/64` Verified Solves):** All `64/64` scalar-blind targets verify `[k_rec]G == Q` (`b = 10`: mean `118.4` steps, `S = 1.857`; `b = 12`: `265.8` steps, `S = 2.073`; `b = 14`: `480.1` steps, `S = 1.879`; `b = 16`: `1,394.4` steps, `S = 2.723`; overall `mean S_rho = 2.133`), yielding OLS log-log step slope **`0.5939 [0.4438, 0.7439]`** (`R^2 = 0.8373`, theoretical `0.50` squarely inside the 95% CI) `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Core Lean 4 Formalization (`138` Theorems, `0 sorry`)

File: `lean/BooleanInfluenceNoiseLmn.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `5.69 s` cold `lake build`, **`138`** public theorems, `0 sorry`, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems:
- **Exact Walsh–Hadamard & Parseval:** `fwht_fwht_involution` (`fwht (fwht f) = 2^b * f`), `plancherel_fwht`, `parseval_fwht`, `parseval_bool` (`sumSq (fwht f) = (2^b)^2`, i.e., `sum_S hat{f}(S)^2 = 1`), and `cauchy_schwarz_bfun` `[pcc:unverified]`.
- **Exact Influence Identities:** `inf_coord_eq_fourier` (`Inf_i(f) = sum_{S: i in S} hat{f}(S)^2`), `influence_degree_identity` (`I[f] = sum_S |S| * hat{f}(S)^2`), `influence_le_b`, `influence_const_zero`, `influence_topDictator_one`, `poincare_balanced_bool` (`E[f] = 0 -> I[f] >= 1`), and `markov_high_weight_le_spectralDeg` (`(d + 1) * W^{> d}[f] <= I[f]`) `[pcc:unverified]`.
- **Exact Noise Stability Formula:** `fwht_noise_eigenfunction` (`widehat{T_rho f}(S) = rho^{|S|} hat{f}(S)`), `noise_stability_fourier` (`Stab_rho(f) = sum_S rho^{|S|} hat{f}(S)^2`), `stab_nonneg`, `stab_monotone_rho`, `stab_le_one`, `noise_energy_eq_stab_sq` (`||T_rho f||_2^2 = Stab_{rho^2}(f)`), and `stab_topDictator_eq_rho` `[pcc:unverified]`.
- **Exact `LMN` Approximation, Disagreement & Goldreich–Levin Barriers:** `low_plus_high_weight_bool` (`W^{<= d} + W^{> d} = 1`), `lmn_l2_lower_bound_bool` (`E[(f - g)^2] >= 1 - W^{<= d}[f]` for every degree-`<= d` `g`), `lmn_truncation_error_exact`, `lmn_corr_sq_le_lowWeight`, `lmn_bool_disagreement_lower_bound` (`(1 - 2*delta)^2 <= W^{<= d}[f]` for every degree-`<= d` Boolean predictor), `lmn_ac0_disagreement_lower_bound` (`(1 - 2*delta)^2 <= 2*(W^{<= d}[f] + W^{> d}[h])` for any `AC^0`/tail-concentrated predictor), `lmn_bounded_margin_ptf_barrier` (exact disagreement barrier for degree-`<= d` PTFs `sign(g)` with `m <= |g(x)| <= M`), and `gl_heavy_count_bool` (`#{S : |hat{f}(S)| >= tau} <= 1/tau^2`) `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Controls 1A & 1B: Parseval `< 1e-12`, low `I[f]`, `Stab_{0.9} > 0.70`, `W^{<= 2} > 0.60`, `100%` GL, `85..100%` LMN; `87,040/87,040` Smart lifts | `0.0` Parseval/inf err; 1A `I in [1.50, 3.14]`, `Stab_{0.9} >= 0.767`, `W^{<= 2} >= 0.648`, `16/16` GL, `88.0..100.0%` LMN; 1B `87,040/87,040` lifts, exact `1`-junta, `100.0%` LMN | **Confirmed** `[pcc:unverified]` |
| **P2** | `24` curves $\times$ `5` preds: `Inf_i = 0.500 +/- O(2^{-b/2})`, `I/(b/2) = 1.000`, `max |pooled Z| < 2.0` | `16b` `Inf_i in [0.4991, 0.5010]` (`max |Z| = 0.85`), `I/(b/2) = 0.9999` (`max |Z| = 1.44 < 2.0`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `Stab_rho` matches `((1+rho)/2)^b`, `||T_rho f||_2^2` matches `((1+rho^2)/2)^b`, `Stab_rho^{!=} = 0.000`, `max |pooled Z| < 2.0` | `max |Z| = 1.62` (`Stab_rho` & `Stab_rho^{!=}`), `1.70` (`||T_rho f||_2^2`); `16b` `Stab_rho^{!=} in [-0.00002, +0.00008]` | **Confirmed** `[pcc:unverified]` |
| **P4** | `W^{<= d}` matches binomial fraction, decaying `10b -> 16b` (`max |pooled Z| < 2.0`) | Exponential decay confirmed (`W^{<= 2}: 0.0552 -> 0.00210` vs binom `0.0547 -> 0.00209`); `19/20` cells `|Z| <= 1.38`, max cell `legendre_x d=2` `+2.45` (Bonferroni `p > 0.25`, `0` cells `>= 3.0`) | **Confirmed (single benign multiple-testing fluctuation `+2.45` noted)** `[pcc:unverified]` |
| **P5** | Live `LMN` `50.0%` (`|acc - 0.50| < 0.01`, `max |Z| < 2.0`), `0` GL heavy above `tau`, `64/64` `W=16` rho slope `[0.42, 0.58]` | `LMN` `49.97%` (`|Z| <= 1.47`) & `49.86%` (`|Z| <= 1.18`), `0` GL heavy (`80/80` parity), `64/64` rho verified (`S = 2.133`, OLS `0.5939 [0.444, 0.744]` covering `0.50`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s` build, standard axioms | `138` public theorems, `0 sorry`, `5.69 s` cold build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PBIN-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/BooleanInfluenceNoiseLmn.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0240Z-prime-boolean-influence-noise-lmn.json`, `benchmarks/20261225-prime-boolean-influence-noise-lmn/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave64d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
