# Wave 87A Report: Quadratic Sieve `q`-Periodic Polynomial Log-Sieving vs Prime-Field `E(F_p)` Non-Sievability & Smooth-`x` Kernel Decoupling (`PRIME-QUADRATIC-SIEVE-PERIODICITY-VS-EC-20261225`)

- **Study ID:** `PRIME-QUADRATIC-SIEVE-PERIODICITY-VS-EC-20261225` (`EXP-PQSV-001`)
- **Branch:** `research/prime-quadratic-sieve-periodicity-vs-ec-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1048Z-prime-quadratic-sieve-periodicity-vs-ec.json` (`commit_dirty: false`, `wall_s: 0.202 s`, raw `benchmarks/20261225-prime-quadratic-sieve-periodicity-vs-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/QuadraticSievePeriodicityVsEc.lean`, `leanprover/lean4:v4.34.1`, `134` public theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.033 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 87A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed double structural obstruction on cold prime-order `E(F_p)` backed by two live Quadratic Sieve (`QS`) positive controls and a `134`-theorem Lean 4 formalization `[pcc:unverified]`.**

1. **Positive Control A — Live `QS` Factoring (`24..48b`):** Our zero-dependency Rust Quadratic Sieve (`Q(x) = (x + ceil(sqrt(M)))^2 - M`, Tonelli–Shanks roots + Hensel prime-power lifting, additive `q`-stride log-sieving, bit-packed `F_2` Gaussian elimination) factors **`24/24` (`100.0%`)** balanced synthetic semiprimes (`24..48b`) with OLS `ops` scaling slope **`0.1963 [0.1588, 0.2338]`** ($R^2 = 0.8429$, decisively sub-`0.30 << 0.50`) versus **`0.5005 [0.4964, 0.5046]`** ($R^2 = 0.9996$) for odd trial division, beating trial division by **`69.62x`** in ops (`max 83.29x`) and **`13.83x`** in wall time at `48b`, with **`590,064/590,064` (`100.0%`, `0` misses)** exact `q`-stride divisibility persistence `[pcc:unverified]`.
2. **Positive Control B — `q`-Stride Sieve Acceleration (`44b` `Q(x)`):** Across all **`16`** `(L, B)` cells (`L in {1024, 4096, 16384, 65536}`, `B in {64, 128, 256, 512}`), `q`-stride log-sieving matches per-candidate trial division with **`100.0%`** exact smooth-set equality (`16/16` cells) while reducing arithmetic ops by **`5.58x..29.88x`** (`B = 512` mean **`27.03x`**, wall speedup **`9.72x`** at `L = 65536, B = 512`) `[pcc:unverified]`.
3. **Core Cold `E(F_p)` Double Obstruction (`28` Prime-Order Curves `12..18b`):**
   - **Zero `q`-Periodicity (`Panel 3A`):** Across **`280`** `(curve, q)` pairs (`q in {3, 5, 7, 11, 13, 17, 19, 23, 29, 31}`, `495,710` stride evaluations), `P(q | x([k+q]G) | q | x([k]G))` matches uniform random `1/q` with hit-weighted pooled ratio **`1.0039`** (`pooled Z = +0.44`, per-`q` `max |Z| = 2.31 < 2.5`), separating from `QS` (`1.0000`) by **`505.5 sigma`** `[pcc:unverified]`.
   - **Zero Stride Autocorrelation (`Panel 3B`):** Across lags `d = 1..32`, smooth-`x` indicators yield `max |r_d| = 0.0087`, `AUC in [0.4962, 0.5044]`, `MI_bc <= 0.000193` bits, and small-`x` indicators (`x < p/4`) yield `max |r_d| = 0.0110`, `AUC in [0.4950, 0.5055]`, `MI_bc <= 0.000072` bits `[pcc:unverified]`.
   - **Smooth-`x` `F_2` Kernel Non-Transfer (`Panel 3C`):** Harvesting `|B| + 10` exact `B`-smooth `x([k_i]G)` points per curve (`712/712` verified exact integer factorizations) produces **`294/294` (`100.0%`)** exact perfect-square integer products $\prod_{i \in S} x([k_i]G) = Y^2$ from `F_2` left-kernel vectors, yet **`0/28` (`0.0%`)** curves yield an elliptic-curve group relation (matching `1/N` random chance vs `100.0%` in `QS`) `[pcc:unverified]`.
4. **End-to-End Live Benchmarks (`Panel 4`):** On all `28` cold prime-order `E(F_p)` curves (`12..18b`), `cold_ec_pollard_rho_w16_neg` verifies **`112/112`** solves (`28 x 4` seeds) at `ops30` OLS slope **`0.4599 [0.4037, 0.5162]`** (walk steps slope **`0.5324 [0.4663, 0.5986]`**) with `576 B` (`O(1)`) RAM, beating `ec_s3_unsievable_harvest_ic` (`28/28` verified, `831` exact `S_3 = 0` checks, `ops30` OLS **`0.8271 [0.7584, 0.8957]`**) on **`28/28`** curves (**`38.80x`** faster in `ops30` and **`57.3x`** faster in wall time at `18b`), while `ec_qs_smooth_x_f2_probe` recovers **`0/28`** cold targets `[pcc:unverified]`.
5. **Machine-Checked Mechanism (`Panel 5`):** `lean/QuadraticSievePeriodicityVsEc.lean` certifies **`134`** constructive theorems (`0 sorry`, `1.033 s` build) proving Polynomial Sieve `q`-Periodicity, `QS` Congruence-of-Squares Splitting, Mod-`p` Wrap-Around `q`-Periodicity Destruction, and Elliptic Smooth-`x` Kernel Decoupling `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Live Quadratic Sieve Factoring (`24..48b`)

Each rung contains `4` deterministic balanced semiprimes (`p_1 / sqrt(M) in [0.74, 0.96]`). All `24/24` semiprimes verified `p_1 * p_2 == M` with **`590,064/590,064` (`0` misses)** exact `q`-stride divisibility persistence `[pcc:unverified]`.

| Rung | Mean `qs_ops` | Mean `td_ops` | Mean Ops Speedup (`TD/QS`) | Max Ops Speedup | Mean `qs_ms` | Mean `td_ms` | Mean Wall Speedup `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `24b` | `2,692` | `1,449` | `0.55x` | `0.65x` | `0.034` | `0.002` | `0.06x` |
| `28b` | `7,202` | `5,795` | `0.83x` | `1.06x` | `0.068` | `0.007` | `0.11x` |
| `32b` | `24,487` | `27,964` | `2.05x` | `3.00x` | `0.202` | `0.036` | `0.30x` |
| `36b` | `26,020` | `101,006` | `4.68x` | `6.98x` | `0.202` | `0.149` | `0.93x` |
| `42b` | `36,907` | `718,060` | `21.96x` | `33.65x` | `0.238` | `1.052` | `4.80x` |
| `48b` | `94,774` | `6,444,788` | **`69.62x`** | **`83.29x`** | **`0.694`** | `9.400` | **`13.83x`** |

- **OLS Log-Log Scaling (`n = 24`, `24..48b`):** `qs_polynomial_sieve_control` slope **`0.1963 [0.1588, 0.2338]`** ($R^2 = 0.8429$) vs `odd_trial_division` slope **`0.5005 [0.4964, 0.5046]`** ($R^2 = 0.9996$), confirming live sub-$\sqrt{M}$ $L_M[1/2]$ scaling `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: `q`-Stride Sieve Acceleration on `44b` `Q(x)`

Measured on balanced `44b` semiprime `M = 15,446,743,500,053` across `16` `(L, B)` cells (`5` timing repeats per cell). Every single cell (`16/16`) achieved exact smooth-set equality (`recall = 1.0000`) `[pcc:unverified]`.

| Bound `B` (`|FB|`) | `L = 1024` Op Red (Wall) | `L = 4096` Op Red (Wall) | `L = 16384` Op Red (Wall) | `L = 65536` Op Red (Wall) | `L = 65536` Smooths (`Recall`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| `B = 64` (`6`) | `5.59x` (`1.64x`) | `5.58x` (`1.70x`) | `5.58x` (`1.73x`) | `5.58x` (`1.75x`) | `0` (`100.0%`) |
| `B = 128` (`14`) | `10.31x` (`3.08x`) | `10.23x` (`3.17x`) | `10.28x` (`3.13x`) | `10.29x` (`3.17x`) | `2` (`100.0%`) |
| `B = 256` (`24`) | `15.77x` (`4.67x`) | `15.59x` (`4.87x`) | `15.70x` (`5.18x`) | `15.74x` (`4.87x`) | `9` (`100.0%`) |
| `B = 512` (`54`) | `23.40x` (`8.56x`) | `26.31x` (`9.17x`) | `28.53x` (`9.50x`) | **`29.88x`** (`9.72x`) | `110` (`100.0%`) |

---

## 4. Panel 3 — Core Cold `E(F_p)` Non-Sievability & Smooth-`x` Kernel Decoupling (`28` Curves `12..18b`)

### 4.1 Panel 3A: Zero `q`-Periodicity of `q | x([k]G)` (`280` Pairs, `495,710` Stride Evaluations)
Keeping `k + max(q, lag) < N/2` avoids trivial `x([N-k]G) = x([k]G)` mirror pairs. Pooled across all `28` curves, hit-weighted persistence ratio is **`1.0039`** (`pooled Z = +0.44`, `505.5 sigma` below `QS`'s `1.0000`) `[pcc:unverified]`.

| Stride `q` | Total Hits | Persisted | Observed `P` | Uniform `1/q` | Ratio `obs/(1/q)` | Standardized `Z` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `3` | `16,329` | `5,362` | `0.3284` | `0.3333` | `0.9851` | `-1.34` |
| `5` | `9,768` | `1,968` | `0.2015` | `0.2000` | `1.0074` | `+0.36` |
| `7` | `7,203` | `1,066` | `0.1480` | `0.1429` | `1.0360` | `+1.25` |
| `11` | `4,466` | `421` | `0.0943` | `0.0909` | `1.0369` | `+0.78` |
| `13` | `3,884` | `310` | `0.0798` | `0.0769` | `1.0376` | `+0.68` |
| `17` | `2,925` | `176` | `0.0602` | `0.0588` | `1.0229` | `+0.31` |
| `19` | `2,597` | `143` | `0.0551` | `0.0526` | `1.0462` | `+0.56` |
| `23` | `2,145` | `113` | `0.0527` | `0.0435` | `1.2117` | `+2.09` |
| `29` | `1,723` | `54` | `0.0313` | `0.0345` | `0.9089` | `-0.71` |
| `31` | `1,548` | `66` | `0.0426` | `0.0323` | `1.3217` | `+2.31` |

### 4.2 Panel 3B: Zero Lag-`1..32` Stride Autocorrelation, AUC & Bias-Corrected MI
- **Smooth-`x` indicator (`28`-curve within-curve weighted):** `max |r_d| = 0.0087 < 0.03`, `AUC in [0.4962, 0.5044]`, `max MI_bc = 0.000193 <= 0.0002` bits `[pcc:unverified]`.
- **Small-`x` indicator (`x < p/4`, pooled):** `max |r_d| = 0.0110 < 0.03`, `AUC in [0.4950, 0.5055]`, `max MI_bc = 0.000072 <= 0.0002` bits (vs `QS` smooth-indicator lag control `max |r_d| = 0.0528`) `[pcc:unverified]`.

### 4.3 Panel 3C: Smooth-`x` `F_2` Kernel Non-Transfer (`28` Curves)
Across all `28` curves (`|B| in {12, 16, 20}`), we harvested `712` smooth-`x` points (`712/712` verified exact integer factorizations) and extracted `294` independent `F_2` left-kernel vectors (`>= 10` per curve). All **`294/294` (`100.0%`)** satisfied exact even exponent sums ($\prod_{i \in S} x([k_i]G) = Y^2 \in \mathbb{Z}$), yet **`0/28` (`0.0%`)** curves yielded an elliptic-curve group relation under either unsigned or canonical-sign sums (matching `1/N` random chance vs `24/24 = 100.0%` in `QS`) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold `E(F_p)` Curves `12..18b`)

| Rung | `<-1>`-Rho `ops30` (Steps) | `<-1>`-Rho Wall (`ms`) | Unsievable `S_3` IC `ops30` (`|F|`) | `S_3` IC Wall (`ms`) | Ratio `S_3 / Rho` (`ops30`) | `QS` `F_2` Probe Recoveries `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,529` (`71.2`) | `0.011` | `42,098` (`10.5`) | `0.099` | `12.70x` | `0/4` |
| `13b` | `4,449` (`97.4`) | `0.013` | `47,524` (`12.0`) | `0.103` | `10.68x` | `0/4` |
| `14b` | `8,127` (`198.9`) | `0.023` | `91,022` (`16.0`) | `0.186` | `11.23x` | `0/4` |
| `15b` | `8,244` (`202.5`) | `0.024` | `200,822` (`20.0`) | `0.825` | `25.50x` | `0/4` |
| `16b` | `13,706` (`352.4`) | `0.039` | `361,503` (`25.5`) | `1.457` | `26.85x` | `0/4` |
| `17b` | `14,888` (`390.4`) | `0.042` | `523,260` (`29.8`) | `1.962` | `35.70x` | `0/4` |
| `18b` | **`24,312`** (`660.3`) | **`0.068`** | `935,628` (`37.0`) | `3.897` | **`38.80x`** | `0/4` |

- **OLS Scaling (`12..18b`, `n = 28`):** `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `576 B` RAM) scales at `ops30` slope **`0.4599 [0.4037, 0.5162]`** ($R^2 = 0.9158$; pure walk steps **`0.5324 [0.4663, 0.5986]`**), winning **`28/28`** curves over `ec_s3_unsievable_harvest_ic` (`28/28` verified, `831` exact `S_3 = 0` checks, `ops30` slope **`0.8271 [0.7584, 0.8957]`**, $R^2 = 0.9593$), while `ec_qs_smooth_x_f2_probe` recovers **`0/28`** cold targets `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`134` Theorems, `0 sorry`)

File: `lean/QuadraticSievePeriodicityVsEc.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `1.033 s` clean build, **`134`** public theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`.

Key machine-checked results:
1. **Polynomial Sieve `q`-Periodicity:** `quad_sieve_q_periodic`, `quad_sieve_q_periodic_iff`, `qsPoly_q_periodic`, `qsPoly_prime_power_periodic`, `polyEval_q_periodic` (general degree-`d` integer polynomials), and `qs_two_root_stride_le_trial` `[pcc:unverified]`.
2. **`QS` Congruence-of-Squares Splitting & `F_2` Kernel Soundness:** `qs_congruence_of_squares_dvd`, `qs_nontrivial_gcd_splits` (`1 < gcd(X - Y, M) < M`), `qs_splitting_witnesses_composite`, `expListProd_even_is_square`, and `qs_f2_kernel_yields_congruence_of_squares` `[pcc:unverified]`.
3. **Mod-`p` Wrap-Around `q`-Periodicity Destruction:** `mod_p_wrap_destroys_q_periodicity` (`Nat.Coprime p q -> a + b >= p -> ((a + b) % p) % q != ((a % q) + (b % q)) % q`), `mod_p_wrap_breaks_exact_q_stride`, `mod_p_sub_wrap_destroys_q_periodicity`, `mod_p_neg_destroys_q_divisibility`, and `mod_p_k_wrap_distinct_residues` `[pcc:unverified]`.
4. **Elliptic Smooth-`x` Kernel Decoupling & Complexity Barrier:** `ec_neg_preserves_x`, `ec_smooth_x_kernel_decoupling_counterexample` (explicit prime-order curve $E(\mathbb{F}_{17}): y^2 = x^3 + 3x + 5$, $\#E = 23$, $P_1 = (4, 8), P_2 = (9, 8)$ with $x(P_1)\cdot x(P_2) = 36 = 6^2$ yet $P_1 + P_2 = (4, 9) \ne \mathcal{O}$ and $P_1 - P_2 = (2, 6) \ne \mathcal{O}$, zero axioms!), `ec_three_point_smooth_x_kernel_decoupling`, `ec_x_not_multiplicative_homomorphism`, `unsievable_s3_m2_ge_N`, and `pollard_rho_beats_unsievable_s3_m2` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` QS factors; slope `< 0.30` vs `[0.47, 0.53]`; `48b` win `50x..2,000x+`; `100%` `q`-stride persistence | `24/24` exact; QS `0.1963` vs TD `0.5005`; `48b` mean `69.62x` (`max 83.29x`) ops, `13.83x` wall; `590,064/590,064` (`0` misses) | **Confirmed** `[pcc:unverified]` |
| **P2** | `16/16` cells `100.0%` recall; `5x..30x+` op reduction (`B=512` `>= 10x`) | `16/16` exact set match (`1.0000` recall); `5.58x..29.88x` (`B=512` mean `27.03x`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `280` pairs match `1/q` (`max pooled |Z| < 2.5`, `> 100 sigma` below QS); lag `1..32` `|r| < 0.03`, `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` | Weighted ratio `1.0039` (`Z=+0.44`), `max pooled |Z|=2.31`, `505.5 sigma` sep; smooth `|r|<=0.0087`, `AUC [0.4962, 0.5044]`, `MI_bc<=0.000193`; small `|r|<=0.0110`, `AUC [0.4950, 0.5055]`, `MI_bc<=0.000072` | **Confirmed** `[pcc:unverified]` |
| **P4** | `>= 280` exact perfect-square `F_2` smooth-`x` kernels across `28` curves, `0/28` EC group relations | `294/294` exact integer squares, `0/28` (`0.0%`) EC group relations | **Confirmed** `[pcc:unverified]` |
| **P5** | `<-1>`-Rho `112/112` (`OLS ~0.50`, `< 2 KiB` RAM) beats unsievable `S_3` IC (`28/28`, `OLS ~0.80`) on `28/28`; `F_2` probe `0/28` | Rho `112/112`, `0.4599 [0.404, 0.516]` (steps `0.5324`), `576 B` RAM, beats `S_3` IC (`28/28`, `0.8271`) on `28/28` (`38.80x` at `18b`); `F_2` probe `0/28` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` | `134` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.033 s` build | **Confirmed** `[pcc:unverified]` |
