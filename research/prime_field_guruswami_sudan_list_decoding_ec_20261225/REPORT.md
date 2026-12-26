# Wave 90B Report — Sudan & Guruswami–Sudan List Decoding Beyond Half Minimum Distance vs Prime-Field `E(F_p)` Johnson-Radius Collapse & Elliptic AG-Code Wall

Study `PRIME-GURUSWAMI-SUDAN-LIST-DECODING-JOHNSON-EC-WALL-20261225` (`EXP-PGRS-001`). Frozen protocol: `PROTOCOL.md`; predictions: `PREDICTIONS.md`; immutable seed manifest: `SEEDS.json`; clean-tree benchmark record: `benchmarks/records/20261226T1143Z-prime-guruswami-sudan-list-decoding-ec.json` (`commit_dirty: false`, `wall_s = 1.813 s`, bit-identical replay `true`). Public synthetic prime-order `E(F_p)` toy curves (`8..18b`) and synthetic `F_p` polynomial instances only; zero private keys or external targets. Every empirical count, ratio, exponent, and finding below carries `[pcc:unverified]`.

## Executive Verdict

Exact zero-dependency **Sudan (`1997`, `m = 1`)** and **Guruswami–Sudan (`1999`, `m = 2`)** bivariate list decoding genuinely shatters the Berlekamp–Welch unique-decoding barrier `(n - k) / 2` on low-rate `F_p` Reed–Solomon codes and `65.6%`-corrupted additive/quadratic oracles, yet encounters an **exact, provable two-layer algebraic wall** on prime-order elliptic curves `E(F_p)` — yielding **`0/280`** generalizing cold list recoveries and leaving `O(sqrt(N))` `W = 16` negation-map Pollard rho undefeated across all cold EC arms `[pcc:unverified]`:

1. **Panel 1 — Positive Control A (Beyond-Unique RS List Decoding Confirmed `[pcc:unverified]`):**
   - Across `48` low-rate Reed–Solomon instances (`12..18b`, `n in {24, 32, 40}`, `k in {2, 3, 4}`):
     - **Unique regime (`t = floor((n - k)/2) - 1`):** Berlekamp–Welch, Sudan (`m = 1`), and Guruswami–Sudan (`m = 2`) all achieve **`48/48` (`100.0%`)** exact `1`-element list recovery (`|L| = 1`) `[pcc:unverified]`.
     - **Beyond-unique Sudan (`m = 1`) regime (`59.4%..75.0%` corruption):** Sudan (`m = 1`) and GS (`m = 2`) both achieve **`48/48` (`100.0%`)** exact planted recovery, while Berlekamp–Welch fails **`0/48` (`0.0%`)** `[pcc:unverified]`.
     - **Beyond-unique Guruswami–Sudan (`m = 2`) regime (`62.5%..78.1%` corruption, strictly past Sudan `m = 1` on `32/48` instances):** exact Hasse-derivative interpolation + Roth–Ruckenstein factorization recovers **`48/48` (`100.0%`)** planted polynomials with `|L| = 1` (`max |L| = 1 <= 4`) and field-op OLS scaling slope **`0.0008`** (95% CI `[-0.0926, 0.0951] << 0.15 << 0.50`), while Berlekamp–Welch fails **`0/48` (`0.0%`)** `[pcc:unverified]`.

2. **Panel 2 — Positive Control B (Noisy `F_p^+` & Quadratic Oracle Recovery at `65.6%` Corruption Confirmed `[pcc:unverified]`):**
   - Across `24` primes (`12..18b`, `n = 32` queries, `t = 21` arbitrary corruptions = `65.625%`, only `11` valid evaluations), live GS (`m = 2`) achieves **`24/24` (`100.0%`)** exact secret recovery on `F_p^+` additive DLP (`k = 2`, OLS **`0.0016`**, CI `[-0.0003, 0.0037]`) and **`24/24` (`100.0%`)** exact recovery on quadratic secret maps (`k = 3`, OLS **`0.0019`**, CI `[-0.0000, 0.0040]`), whereas Berlekamp–Welch recovers **`0/24` (`0.0%`)** on both `[pcc:unverified]`.

3. **Panel 3 — Core Cold `E(F_p)` Johnson-Radius Collapse & Beyond-Johnson AG Wall Confirmed `[pcc:unverified]`:**
   - **3A (Rate-`1` Collapse on `P_{DLP}(x)`):** Across `R = k / n in {0.10, 0.25, 0.50, 0.75, 0.90, 0.99}`, asymptotic Johnson error fraction `1 - sqrt(R)` collapses monotonically `0.684 -> 0.500 -> 0.293 -> 0.134 -> 0.051 -> 0.005`. On **`16/16` (`100.0%`)** exhaustive prime-order `E(F_p)` curves (`8..10b`, `M = (N - 1)/2 in [65, 498]`), exact Newton Lagrange interpolation achieves `deg(P_{DLP}) = M - 1 >= M - 2` (`100%` eval-verified), collapsing exact Johnson error tolerance `floor(M - sqrt(M * k))` identically to **`0`** (`16/16` curves have zero list-decoding tolerance) `[pcc:unverified]`.
   - **3B (Live Cold `E(F_p)` Sudan/GS Probe):** Across `28` cold prime-order curves (`12..18b`) x `10` trials (`280` runs, `k in {2, 3, 4}`), exact Sudan (`m = 1`) and GS (`m = 2`) return **`0/280` (`0.0%`)** generalizing low-degree list members (`0` raw `y - f(x)` roots across all `840` GS `m = 2` solves). Held-out evaluation (`56,000` cold points) confirms chance accuracy **`0.000464`** (`~ 1/p`), MSB **`AUC = 0.5019`** (inside `[0.493, 0.507]`), and Miller–Madow **`MI_bc = 0.000024` bits** (`<= 0.0002` bits) `[pcc:unverified]`.
   - **3C (Elliptic AG-Code `w`-Split Beyond-Johnson Wall):** Across **`28/28`** cold curves (`12..18b`) and `w in {2, 3}`, planted `w`-split relations exhibit `28/28` exact Abel–Jacobi rank drop at `m_pole = w + 1` (`rank = w`) and `28/28` full column rank at `m_pole = w + 2` (`rank = w + 1`, breaking orthogonality when raising `m_pole`). At `m_pole = w + 1`, the asymptotic `m -> infinity` Johnson radius `n_code - sqrt(n_code * (n_code - (w + 1)))` remains strictly below `w + 1` (`1.503..1.535 < 3` for `w = 2`; `2.005..2.065 < 4` for `w = 3`) — **`0/28`** curves enter the Johnson regime `[pcc:unverified]`.

4. **Panel 4 — End-to-End Head-to-Head Benchmark (`W = 16` Pollard Rho Undefeated `[pcc:unverified]`):**
   - `cold_ec_pollard_rho_w16_neg` achieves **`112/112` (`100.0%`)** exact `[k]G == Q` verified solves (`0` censored) across `28` cold curves x `4` seeds with `mean S = ops / sqrt(N) = 1.670` and OLS scaling slope **`0.4701`** (CI `[0.3871, 0.5493]`, `O(1)` RAM), winning every cold EC arm against `cold_ec_gs_list_decode_probe` (`0/28` recovered) `[pcc:unverified]`.

---

## Visual Summary `[pcc:unverified]`

![Wave 90B 4-panel summary](REPORT.svg)

---

## Panel 1 — Beyond-Unique Sudan (`m = 1`) & Guruswami–Sudan (`m = 2`) RS Controls (`48` Instances) `[pcc:unverified]`

| Geometry `(n, k)` | Unique `t_BW` | Sudan `t_S` | GS `m=2` `t_GS2` | Corrupt % | Unique (`|L|=1`) | Sudan `m=1` | GS `m=2` | BW Past `(n-k)/2` | Mean GS2 Ops | Mean BW Ops `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(24, 2)` | 11 | 17 | 18 | 75.0% | 8/8 | 8/8 | **8/8** | **0/8** | 212,848 | 7,872 |
| `(32, 2)` | 15 | 24 | 25 | 78.1% | 8/8 | 8/8 | **8/8** | **0/8** | 507,879 | 18,049 |
| `(32, 3)` | 14 | 21 | 22 | 68.8% | 8/8 | 8/8 | **8/8** | **0/8** | 447,018 | 16,960 |
| `(32, 4)` | 14 | 19 | 20 | 62.5% | 8/8 | 8/8 | **8/8** | **0/8** | 436,922 | 18,081 |
| `(40, 3)` | 18 | 28 | 29 | 72.5% | 8/8 | 8/8 | **8/8** | **0/8** | 820,453 | 32,875 |
| `(40, 4)` | 18 | 25 | 27 | 67.5% | 8/8 | 8/8 | **8/8** | **0/8** | 873,095 | 34,598 |
| **Total (`48`)** | — | — | — | **62.5–78.1%** | **48/48 (100%)** | **48/48 (100%)** | **48/48 (100%)** | **0/48 (0%)** | **OLS 0.0008** | — |

On `32/48` instances (`(32, 3), (32, 4), (40, 3), (40, 4)`), the tested GS `m = 2` error count `t_GS2` strictly exceeds Sudan `m = 1`'s maximum radius `t_S` as well as Berlekamp–Welch's `t_BW`, demonstrating live multiplicity-`2` Hasse-derivative gain in polynomial time `[pcc:unverified]`.

---

## Panel 2 — Noisy `F_p^+` Additive DLP & Quadratic Oracle Recovery at `65.6%` Corruption (`24` Primes) `[pcc:unverified]`

| Prime Bits | Primes | Queries `n` | Corrupt `t` | Valid `tau` | `F_p^+` (`k=2`) GS2 | `F_p^+` BW | `F_p^+` Mean Ops | Quad (`k=3`) GS2 | Quad BW | Quad Mean Ops `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 6 | 32 | 21 (65.6%) | 11 | **6/6** | 0/6 | 486,752 | **6/6** | 0/6 | 445,682 |
| 14b | 6 | 32 | 21 (65.6%) | 11 | **6/6** | 0/6 | 487,900 | **6/6** | 0/6 | 445,135 |
| 16b | 6 | 32 | 21 (65.6%) | 11 | **6/6** | 0/6 | 489,780 | **6/6** | 0/6 | 447,068 |
| 18b | 6 | 32 | 21 (65.6%) | 11 | **6/6** | 0/6 | 489,760 | **6/6** | 0/6 | 449,034 |
| **Total / OLS** | **24** | 32 | 21 | 11 | **24/24 (100%)** | **0/24** | **OLS 0.0016** | **24/24 (100%)** | **0/24** | **OLS 0.0019** |

Because field operations scale as `O(N_mon^3 + L^2 log p)`, increasing `p` across `64x` (`12b -> 18b`) shifts mean field ops by less than `0.8%` (`OLS = 0.0016` and `0.0019 << 0.12 << 0.50`) `[pcc:unverified]`.

---

## Panel 3 — Cold Prime-Field `E(F_p)` Johnson-Radius Collapse & Beyond-Johnson AG Wall `[pcc:unverified]`

### 3A. Rate-`1` Johnson Collapse & `16` Exhaustive Prime-Order `E(F_p)` `P_{DLP}(x)` Curves (`8..10b`) `[pcc:unverified]`

| Rate `R = k / n` | Unique Fraction `(1 - R)/2` | Johnson Fraction `1 - sqrt(R)` | Integer Tolerance (`n = 100`) `[pcc:unverified]` |
|---:|---:|---:|---:|
| `0.10` | `0.450` | **`0.684`** (`0.683772`) | `68` |
| `0.25` | `0.375` | **`0.500`** (`0.500000`) | `49` |
| `0.50` | `0.250` | **`0.293`** (`0.292893`) | `29` |
| `0.75` | `0.125` | **`0.134`** (`0.133975`) | `13` |
| `0.90` | `0.050` | **`0.051`** (`0.051317`) | `5` |
| `0.99` | `0.005` | **`0.005`** (`0.005013`) | **`0`** |

On all **`16/16`** exhaustive prime-order `E(F_p)` curves (`5` at `8b`, `6` at `9b`, `5` at `10b`; `M = (N - 1)/2 in {65..498}`), exact Newton Lagrange interpolation over canonical `(x([k]G), k mod p)` pairs yields **`deg(P_{DLP}) = M - 1`** (`100%` eval-verified on all `M` points), giving `k_eff = M` and exact Johnson tolerance `floor(M - sqrt(M * k_eff)) == 0` (`16/16`) `[pcc:unverified]`.

### 3B & 3C. Cold `E(F_p)` GS Probe (`280` Runs) & Elliptic AG `w`-Split Beyond-Johnson Audit (`28` Curves) `[pcc:unverified]`

| Curve Bits | Curves | Mean `N` | GS2 Raw Roots | GS2 Generalizing Hits | AG `w=2` Rank `(m=3 / m=4)` | AG `w=2` `J_GS` (`< 3`) | AG `w=3` Rank `(m=4 / m=5)` | AG `w=3` `J_GS` (`< 4`) | In Johnson Regime `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---|---:|---|---:|---:|
| 12b | 7 | 3,013 | 0 | **0/70** | 7/7 (`2 / 3`) | `1.5213` | 7/7 (`3 / 4`) | `2.0383` | **0/7** |
| 14b | 7 | 11,845 | 0 | **0/70** | 7/7 (`2 / 3`) | `1.5106` | 7/7 (`3 / 4`) | `2.0190` | **0/7** |
| 16b | 7 | 48,373 | 0 | **0/70** | 7/7 (`2 / 3`) | `1.5053` | 7/7 (`3 / 4`) | `2.0094` | **0/7** |
| 18b | 7 | 202,269 | 0 | **0/70** | 7/7 (`2 / 3`) | `1.5025` | 7/7 (`3 / 4`) | `2.0045` | **0/7** |
| **Total** | **28** | — | **0** | **0/280 (0%)** | **28/28 exact** | **`< 3` (all)** | **28/28 exact** | **`< 4` (all)** | **0/28 (0%)** |

Pooled held-out metrics across `56,000` cold test points (`2,000`/curve): exact hit rate **`0.000464`** (`~ 1/p`), MSB **`AUC = 0.501894`** (inside `[0.493, 0.507]`), and Miller–Madow **`MI_bc = 0.000024` bits** (`<= 0.0002` bits) `[pcc:unverified]`.

---

## Panel 4 — End-to-End Benchmark Comparison (`5` Head-to-Head Arms) `[pcc:unverified]`

| Arm | Regime / Domain | Verified / Total | Censored | Scaling OLS Slope (95% CI) | Memory | Verdict `[pcc:unverified]` |
|---|---|---:|---:|---|---|---|
| `gs_m2_beyond_unique_rs_control` | Low-rate `RS[n, k]` (`62.5..78.1%` noise) | **48/48 (100%)** | 0 | **`0.0008`** (`[-0.0926, 0.0951]`) | `O(n^2)` | Shatters `(n-k)/2` `[pcc:unverified]` |
| `bw_unique_control_past_radius` | Same `48` RS instances past `(n-k)/2` | **0/48 (0%)** | 0 | — | `O(n^2)` | Fails past `(n-k)/2` `[pcc:unverified]` |
| `noisy_fp_add_gs_control` | `F_p^+` additive DLP (`65.6%` noise) | **24/24 (100%)** | 0 | **`0.0016`** (`[-0.0003, 0.0037]`) | `O(n^2)` | Poly-time recovery `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` | `28` cold `E(F_p)` x `4` seeds (`12..18b`) | **112/112 (100%)** | 0 | **`0.4701`** (`[0.3871, 0.5493]`) | **`O(1)`** | **Wins all cold EC** `[pcc:unverified]` |
| `cold_ec_gs_list_decode_probe` | `28` cold `E(F_p)` (`280` Sudan/GS runs) | **0/28 (0%)** | 0 | — | `O(n^2)` | Blocked by Johnson wall `[pcc:unverified]` |

---

## Preregistered Prediction Ledger (`P1..P7`) `[pcc:unverified]`

- **P1 (Unique-regime `100%` `|L|=1` parity):** Confirmed (`48/48` BW, Sudan `m=1`, GS `m=2`) `[pcc:unverified]`.
- **P2 (Beyond-unique GS `m=2` `100%` vs BW `0%`):** Confirmed (`48/48` GS `m=2`, `max |L| = 1`, `OLS = 0.0008 < 0.15`; `0/48` BW) `[pcc:unverified]`.
- **P3 (Noisy `F_p^+` & quadratic `65.6%` corruption):** Confirmed (`24/24` on both, `0/24` BW, `OLS = 0.0016` and `0.0019 < 0.12`) `[pcc:unverified]`.
- **P4 (Rate-`1` collapse & `16/16` exhaustive `E(F_p)` `J = 0`):** Confirmed (`16/16` `deg(P_{DLP}) = M - 1 >= M - 2`, `floor(M - sqrt(M*k)) = 0`) `[pcc:unverified]`.
- **P5 (`0/280` cold `E(F_p)` GS hits & null out-of-sample stats):** Confirmed (`0/280` hits, `0` raw roots, `AUC = 0.5019`, `MI_bc = 0.000024` bits) `[pcc:unverified]`.
- **P6 (Elliptic AG `w`-split beyond-Johnson wall `w in {2, 3}`):** Confirmed (`28/28` exact rank drop at `w+1`, `28/28` full rank at `w+2`, `0/28` in Johnson regime) `[pcc:unverified]`.
- **P7 (`W = 16` Pollard rho wins all cold EC arms):** Confirmed (`112/112` verified, `0` censored, `OLS = 0.4701`, `mean S = 1.670`, `O(1)` RAM vs `0/28` cold GS) `[pcc:unverified]`.

---

## Panel 5 — Core Lean 4 Formalization & Otto Verification `[pcc:unverified]`

- File: `lean/GuruswamiSudanJohnsonEcWall.lean` (zero external dependencies, `leanprover/lean4:v4.34.1`, **`126` public constructive theorems**, **`0 sorry`**, build time **`2.335 s`**, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`.
- Key machine-checked theorems:
  - **Interpolation & Dimension:** `wdeg_compose_degree_bound`, `constraintCount_two_mul`, `interpolation_nullity_pos`, `free_column_exists`, and exact existence certificates for all `6` geometries (`gs_exists_n24_k2_m1` .. `gs_exists_n40_k4_m2`) `[pcc:unverified]`.
  - **Vanishing, Factor-Divisibility & List-Size Bound:** `IDomain.peval_ruffini_remainder`, `IDomain.peval_factor_of_root`, `gs_univariate_vanishing_criterion`, `gs_tau_min_suffices`, `gs_factor_divisibility` (`(y - f(x)) ∣ Q(x, y)`), and `gs_list_size_bound` (`|L| <= deg_y(Q) <= D / (k - 1)`) `[pcc:unverified]`.
  - **Johnson Beats Unique Radius:** `am_gm_gap_identity` (`(n + k)^2 = 4 n k + (n - k)^2`), `johnson_beats_unique_sq` (`4 n k < (n + k)^2`), `johnson_sqrt_lt_midpoint`, `johnson_strictly_beats_unique_when_gap_large`, and `p1_gs2_beats_bw_*` / `p1_gs2_beats_sudan_*` `[pcc:unverified]`.
  - **Rate-`1` Johnson-Radius Collapse on `E(F_p)` `P_{DLP}`:** `rate_one_pred_sq_lt_prod` (`(n - 1)^2 < n (n - 1)`), `rate_one_nat_sqrt_eq` (`Nat.sqrt (n (n - 1)) = n - 1`), `rate_one_agreement_must_be_full`, `rate_one_johnson_tolerance_zero` (`johnsonTolerance n (n - 1) = 0`), and `ec_prime_order_pdlp_zero_tolerance` (`0` error tolerance for all prime orders `N >= 5` with `deg(P_{DLP}) >= M - 2`) `[pcc:unverified]`.
  - **Elliptic AG-Code `w`-Split Beyond-Johnson Wall:** `ag_split_beyond_johnson_sq`, `ag_w_split_strictly_beyond_johnson`, `ag_johnson_lt_half_plus_half`, `ag_w2_tolerance_le_one` (`J_GS < 2 < 3` for all `n >= 5`), `ag_w3_tolerance_le_two` (`J_GS < 5/2 < 4` for all `n >= 7`), and `fp_add_vs_ec_johnson_dichotomy` `[pcc:unverified]`.
- Otto V0-certificate audit: `otto --lab research/prime_field_guruswami_sudan_list_decoding_ec_20261225 audit --reverify` exited `0` (`verdict_id = sha256:f32b6977474349145c128a06ae99394c913fb22b79ece84afcc13455fd16b64f`, ledger head `sha256:309d9d3003ada2d6b9c652ecf17e538be5aa062b067a0acb4939bd6da27bbb7a`, all `21/21` checks accepted) `[pcc:unverified]`.
