# Report: Wave 105D — Prime-Field `E(F_p)` Continuous Optimization, Convex `L_1`/LP/SDP Relaxation, Gradient Descent, & Local-Minima Proliferation Wall

- **Study ID:** `PRIME-CONVEX-LP-SDP-GRADIENT-DESCENT-RELAXATION-EC-WALL-20261225`
- **Experiment ID:** `EXP-PCON-001`
- **Branch:** `research/prime-convex-lp-sdp-gradient-relaxation-ec-20261225`
- **Benchmark Record:** `benchmarks/records/20261226T1645Z-prime-convex-lp-sdp-gradient-relaxation-ec.json` (`commit: f79874eafc`, `commit_dirty: false`, `wall_s: 0.337 s`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-convex-lp-sdp-gradient-relaxation-ec/results.json` (`sha256: d7b72ea806018557c006aa4a09b79653cf43b442e9057beb0a8391f53c460e37`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg` / `REPORT.pdf`
- **Verdict:** **NEGATIVE CONTINUOUS-OPTIMIZATION / CONVEX-RELAXATION WALL CONFIRMED** — Non-monotone modular Weierstrass wrapping destroys unimodality and convexity on cold prime-order `E(F_p)`, proliferating `~ N / 3` strict `1D` local minima and `~ N / (b + 1)` strict `b`-bit hypercube local minima with white-noise zero landscape autocorrelation (`0/28` cold curves solved across all `6` continuous/local optimizers vs `112/112` verified solves for `W = 16` negation Pollard rho, certified by `237` Core Lean 4 theorems) [pcc:unverified].

![Wave 105D Visual Summary](REPORT.svg)

---

## 1. Executive Summary & Preregistered Prediction Audit

Every preregistered prediction (`P1.1`–`P5.1`) frozen in `PREDICTIONS.md` (Commit 1, `fa74d0e27a`) was satisfied on the clean-tree `benchrec` run (`0.337 s` wall time) [pcc:unverified]:

| Panel | Observable | Preregistered Target | Measured Result | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **1A (Control A)** | Convex `1D` bisection (`24` scales, `12..24b`) | `24/24`, `OLS in [0.04, 0.14]`, `1` min, `rho_1 > 0.99` [pcc:unverified] | **`24/24` (`100.0%`)**, `OLS = 0.0828`, `1` unique min, `min rho_1 = 0.999998` [pcc:unverified] | **PASS** |
| **1B (Control A)** | `L_1`-ISTA on `[0, 1]^{32}` (`wt=4`, `m=20`) | `24/24` exact sparse binary recovery [pcc:unverified] | **`24/24` (`100.0%`)**, `max cont err = 0.0972`, `residual_l2 = 0.0` [pcc:unverified] | **PASS** |
| **2 (Control B)** | Unwrapped binary CD (`24` scales, `12..24b`) | `24/24`, `<= b` flips, `0` traps, `OLS in [0.04, 0.14]` [pcc:unverified] | **`24/24` (`100.0%`)**, `max flips/b = 0.714`, **`0` traps**, `OLS = 0.0838` [pcc:unverified] | **PASS** |
| **3A (`1D` Wall)** | `16` small `E(F_p)` (`p in [101, 509]`) strict `1D` mins | `mean/N in [0.30, 0.36]`, `OLS ~ 1.00`, `R^2 > 0.99` [pcc:unverified] | **`mean/N = 0.3232`**, **`OLS = 1.0389`**, **`R^2 = 0.9929`** (vs `1` on convex) [pcc:unverified] | **PASS** |
| **3A (Hypercube)** | `b`-bit Hamming strict local minima | `mean * (b_eff+1)/N in [0.85, 1.15]` [pcc:unverified] | **`0.9875`** (`ratio to exact WN = 0.9836`, `mean |Z| = 0.46`) [pcc:unverified] | **PASS** |
| **3A (Autocorr)** | Lag-`1` & Hamming-`1` autocorrelation | `mean |rho_1| < 0.12`, `mean |rho_ham1| < 0.08` [pcc:unverified] | **`0.0578`** & **`0.0277`** (vs convex `min rho_1 = 0.9971`) [pcc:unverified] | **PASS** |
| **3B (Solvers)** | Cold `1D` HC, Ham-CD, SA, Bisect, ISTA, Bin-CD | `0/28` cold curves solved at equal rho budget [pcc:unverified] | **`0/28` curves** for all `6` solvers (`0/112` SA, Bisect, ISTA, Bin-CD) [pcc:unverified] | **PASS** |
| **3B (Leakage)** | `28,000` cold gradient probes (`28` curves) | `AUC in [0.48, 0.52]`, `MI_bc < 0.01`, `max |Z| < 3.5` [pcc:unverified] | **`AUC_1d = 0.4990`**, **`AUC_ham = 0.4995`**, `MI_bc <= 0.00048` bits, **`max |Z| = 2.53`** [pcc:unverified] | **PASS** |
| **4 (Incumbent)** | `W = 16` negation Pollard rho (`12..18b`, `112` tgts) | `112/112` verified, `OLS in [0.42, 0.58]`, `O(1)` RAM [pcc:unverified] | **`112/112` (`100.0%`, `28/28` curves)**, **`OLS = 0.4977`**, `O(1)` RAM [pcc:unverified] | **PASS** |
| **5 (Lean 4)** | Core Lean 4 `v4.34.1` formalization | `>= 150` thms, `0 sorry`, `[propext, Quot.sound]` [pcc:unverified] | **`237` public theorems**, `0 sorry`, `[propext, Quot.sound]` only (`4.48 s`) [pcc:unverified] | **PASS** |

---

## 2. Positive Controls: Panels 1A, 1B, and 2

### 2.1 Panel 1A — Convex `1D` Gradient-Sign Bisection (`L(k) = (a*k - y)^2`)
Across all `24` scales spanning `12..24` bits (`N in [2048, 2^{24})`), the smooth quadratic objective `L(k) = (a*k - y)^2` has **exactly `1` unique strict local minimum** (`max_local_min_count = 1`) and lag-`1` autocorrelation `min rho_1 = 0.999998` [pcc:unverified]. Using only the local discrete gradient sign `L(mid + 1) - L(mid)`, exact bisection recovers **`24/24` (`100.0%`)** targets in a mean of `34.67` evaluations (`OLS` slope of `log2(evals)` vs `log2(N)` `= 0.0828`, `R^2 = 0.9797`, far below the `0.50` birthday slope) [pcc:unverified].

### 2.2 Panel 1B — Projected `L_1`-ISTA Sparse Binary Recovery on `[0, 1]^{32}`
Across `24` independent planted compressed-sensing instances (`n = 32`, Hamming weight `wt = 4`, `m = 20` linear Rademacher measurements `y = A*k^*`), continuous `[0, 1]^{32}` box-projected `L_1`-ISTA with 4-stage continuation recovers **`24/24` (`100.0%`)** exact binary vectors `k_hat == k^*` with worst-case pre-rounding continuous error `max_cont_err = 0.0972 < 0.50` and exact `0.0` integer measurement residual [pcc:unverified].

### 2.3 Panel 2 — Unwrapped Binary-Expansion Coordinate Descent
Across `24` scales (`12..24` bits), feasible top-down coordinate descent on unwrapped `L(k) = (sum_{j=0}^{b-1} k_j 2^j - target)^2` recovers **`24/24` (`100.0%`)** exact targets with **`0` spurious traps**, strictly monotone `L(k)` decrease at every bit flip, `max(flips / b) = 0.7143 <= 1.0`, `OLS_probes = 0.0838`, and `OLS_flips = 0.0967 << 0.50` [pcc:unverified].

---

## 3. Panel 3A — Exhaustive Cold `E(F_p)` Landscape-Roughness & Local-Minima Proliferation Wall

Across `16` prime-order curves `E(F_p)` (`p in [101, 509]`), we exhaustively evaluated the wrapped coordinate distance `L_Q(k) = min(|x([k]G) - x(Q)|, p - |x([k]G) - x(Q)|)` over ALL `k in {1, ..., N - 1}` (averaged over `8` targets per curve) and compared against `16` matched random permutations of the identical multiset of `L_Q` values and the matched cyclic unimodal control `min(|k - k^*|, N - |k - k^*|)^2` [pcc:unverified]:

| `p` | `N` | `b` (`b_eff`) | `1D` Min | `1D / N` | `Z_1d` | `Ham` Min | `Ham*(b_eff+1)/N` | `Ham/WN` | `rho_1` | `rho_ham1` | Convex `1D` Min (`rho_1`) |
| ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `101` | `109` | `7` (`6.39`) | `37` | `0.3394` | `+0.88` | `14` | `0.924` | `0.925` | `-0.0502` | `-0.0195` | `1` (`0.9973`) |
| `113` | `101` | `7` (`6.24`) | `30` | `0.2970` | `-0.97` | `13` | `0.896` | `0.894` | `+0.0696` | `+0.0609` | `1` (`0.9971`) |
| `131` | `113` | `7` (`6.50`) | `34` | `0.3009` | `-0.73` | `14` | `0.929` | `0.930` | `+0.0164` | `-0.0380` | `1` (`0.9976`) |
| `151` | `157` | `8` (`6.87`) | `52` | `0.3312` | `+0.48` | `23` | `1.128` | `1.123` | `-0.0477` | `-0.0892` | `1` (`0.9988`) |
| `173` | `163` | `8` (`6.91`) | `47` | `0.2868` | `-2.35` | `21` | `1.020` | `1.013` | `+0.0946` | `+0.0046` | `1` (`0.9989`) |
| `197` | `191` | `8` (`7.25`) | `63` | `0.3312` | `+0.40` | `24` | `1.021` | `1.022` | `-0.1671` | `-0.0534` | `1` (`0.9992`) |
| `223` | `229` | `8` (`7.54`) | `76` | `0.3319` | `-0.16` | `25` | `0.923` | `0.922` | `+0.0329` | `+0.0549` | `1` (`0.9994`) |
| `251` | `239` | `8` (`7.67`) | `79` | `0.3305` | `+0.13` | `29` | `1.052` | `1.053` | `+0.0425` | `-0.0064` | `1` (`0.9995`) |
| `277` | `257` | `9` (`7.94`) | `83` | `0.3210` | `-0.58` | `29` | `1.022` | `0.998` | `-0.0868` | `-0.0432` | `1` (`0.9995`) |
| `307` | `331` | `9` (`7.94`) | `106` | `0.3187` | `-0.68` | `38` | `1.026` | `1.019` | `+0.0738` | `+0.0204` | `1` (`0.9997`) |
| `337` | `347` | `9` (`8.01`) | `122` | `0.3509` | `+1.23` | `42` | `1.080` | `1.075` | `-0.0954` | `-0.0157` | `1` (`0.9998`) |
| `367` | `373` | `9` (`8.17`) | `124` | `0.3324` | `+0.18` | `39` | `0.968` | `0.966` | `+0.0270` | `-0.0134` | `1` (`0.9998`) |
| `397` | `401` | `9` (`8.29`) | `133` | `0.3323` | `+0.24` | `41` | `0.947` | `0.942` | `-0.0592` | `+0.0046` | `1` (`0.9998`) |
| `431` | `419` | `9` (`8.35`) | `137` | `0.3264` | `-0.12` | `46` | `1.019` | `1.014` | `+0.0147` | `-0.0086` | `1` (`0.9998`) |
| `467` | `433` | `9` (`8.42`) | `140` | `0.3222` | `-1.06` | `42` | `0.908` | `0.906` | `+0.0174` | `+0.0054` | `1` (`0.9998`) |
| `509` | `503` | `9` (`8.87`) | `160` | `0.3176` | `-1.15` | `48` | `0.937` | `0.938` | `+0.0290` | `-0.0048` | `1` (`0.9999`) |

*All table metrics `[pcc:unverified]`.*

**Key Findings (Panel 3A):**
- **`1D` proliferation matches exact `1/3` white-noise permutation theory:** `mean(local_min_1d / N) = 0.3232` (with `mean |Z| = 0.71` vs matched random permutations; slight sub-`0.3333` offset is the exact `O(1/p)` tie rate from `x([k]G) = x([N-k]G)` and modular distance collisions). Log-log OLS of `local_min_1d` vs `N` gives **`slope = 1.0389`, `R^2 = 0.9929`** [pcc:unverified].
- **`b`-bit hypercube proliferation matches exact `1 / (b + 1)` white-noise theory:** `mean(local_min_ham * (b_eff + 1) / N) = 0.9875`, `mean(local_min_ham * (b + 1) / N) = 1.0735`, and `mean(local_min_ham / sum_k 1/(deg(k)+1)) = 0.9836` (`mean |Z| = 0.46` vs matched random permutations) [pcc:unverified].
- **Total autocorrelation collapse:** `mean |rho_1| = 0.0578` (`mean |Z| = 0.93`) and `mean |rho_ham1| = 0.0277` (`mean |Z| = 0.71`), statistically indistinguishable from IID white noise and separated completely from the smooth convex control (`min rho_1 = 0.9971`, `1` unique minimum) [pcc:unverified].

---

## 4. Panels 3B & 4 — Cold `E(F_p)` Optimizers, Discrete-Gradient Leakage Wall, & Head-to-Head vs `W = 16` Pollard Rho

Across `28` cold prime-order `E(F_p)` curves (`12..18` bits, `4` curves per bit size, `4` targets per curve = `112` targets), we ran matched `W = 16` negation Pollard rho (`O(1)` RAM, `14` adding + `2` doubling buckets breaking abelian 4-cycles under negation) and gave every local optimizer an identical group-op budget per target [pcc:unverified]:

| Bit Size | Curves | Targets | `W=16` Neg. Rho Solves (Mean Ops) | `1D` HC Solves (Traps/Tgt) | `Ham`-CD Solves (Traps/Tgt) | Sim. Anneal Solves | `1D` Grad AUC (`MI_bc`) | `Ham` Grad AUC (`MI_bc`) |
| :---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `12b` | `4` | `16` | `16/16` (`69.2`) | `1/16` (`0.9`) | `2/16` (`2.1`) | `0/16` | `0.4892` (`0.00020`) | `0.5028` (`0.00037`) |
| `13b` | `4` | `16` | `16/16` (`156.5`) | `2/16` (`2.2`) | `1/16` (`4.6`) | `0/16` | `0.5020` (`0.00141`) | `0.5046` (`0.00028`) |
| `14b` | `4` | `16` | `16/16` (`187.3`) | `1/16` (`2.5`) | `2/16` (`5.1`) | `0/16` | `0.4928` (`0.00059`) | `0.5047` (`0.00046`) |
| `15b` | `4` | `16` | `16/16` (`293.9`) | `0/16` (`3.9`) | `0/16` (`7.4`) | `0/16` | `0.5089` (`0.00000`) | `0.4953` (`0.00001`) |
| `16b` | `4` | `16` | `16/16` (`302.3`) | `0/16` (`3.4`) | `0/16` (`8.2`) | `0/16` | `0.5189` (`0.00052`) | `0.4923` (`0.00047`) |
| `17b` | `4` | `16` | `16/16` (`596.5`) | `0/16` (`6.7`) | `0/16` (`14.4`) | `0/16` | `0.4960` (`0.00015`) | `0.4948` (`0.00046`) |
| `18b` | `4` | `16` | `16/16` (`531.7`) | `0/16` (`5.8`) | `0/16` (`11.8`) | `0/16` | `0.4848` (`0.00046`) | `0.5020` (`0.00005`) |
| **Total** | **`28`** | **`112`** | **`112/112` (`OLS 0.4977`)** | **`0/28` curves (`4/112` tgts)** | **`0/28` curves (`5/112` tgts)** | **`0/28` curves (`0/112` tgts)** | **`0.4990` (`0.00048`)** | **`0.4995` (`0.00030`)** |

*All table metrics `[pcc:unverified]`. Cold `1D` bisection, cold `[0, 1]^b` `L_1`-ISTA, and cold unwrapped binary CD all scored `0/28` curves (`0/112` targets) [pcc:unverified].*

**Key Findings (Panels 3B & 4):**
- **`W = 16` negation Pollard rho** achieves **`112/112` (`100.0%`)** exact `[k_rec]G == Q` verified solves across all `28/28` cold curves (`12..18b`) with `OLS = 0.4977` (`R^2 = 0.8527`) in `O(1)` RAM [pcc:unverified].
- **Complete continuous/local optimizer collapse:** Under equal op budget, multi-start `1D` hill-climbing (`k +- 2^j`), `b`-bit Hamming coordinate descent (`k ^ 2^j`), Metropolis simulated annealing, bisection, `L_1`-ISTA, and binary coordinate descent all solve **`0/28` cold curves** (and once `b >= 15`, `0/64` targets across all 6 methods; the `4..5` target hits at `12..14b` match pure random-draw probability `~ 2 * B_rho / N` with zero basin of attraction) [pcc:unverified].
- **Zero discrete-gradient leakage (`28,000` cold probes):** Across `1,000` probes per curve, `L_Q(k + 1) - L_Q(k)` gives `mean AUC = 0.4990` (`MI_bc = 0.00048` bits), `L_Q(k ^ 2^j) - L_Q(k)` gives `mean AUC = 0.4995` (`MI_bc = 0.00030` bits), and the worst-case `|Z|` across all `84` curve-level AUC and distance-correlation statistics is **`2.53 < 3.5`** [pcc:unverified].

---

## 5. Panel 5 — Core Lean 4 Formalization (`lean/ConvexLpSdpGradientRelaxationEcWall.lean`)

- **Toolchain:** `leanprover/lean4:v4.34.1` (zero Mathlib, zero external dependencies).
- **Build & Hygiene:** Clean `lake build` in **`4.48 s`**, **`237` unique public constructive theorems** (`>= 150` target), **`0 sorry`**, **`0` custom axioms**, **`0 native_decide`**, exhaustively audited across all `237` theorems to depend ONLY on **`[propext, Quot.sound]`** (not even `Classical.choice`) [pcc:unverified].
- **Core Certified Theorems:**
  1. `unimodal_at_most_one_local_min` & `quadObj_unique_local_min`: Every strictly unimodal function (including `(a*k - a*k^*)^2`) has at most `1` strict `1D` local minimum, and exact gradient-sign bisection (`unimodal_bisection_step_preserves`, `bisection_log2_terminates`) converges in `O(log N)`.
  2. `two_of_six_orderings_local_min` & `two_of_six_ratio_exact`: Out of all `6` strict `S_3` orderings of `(a, b, c)`, **exactly `2`** (`2/6 = 1/3`) place `b` strictly smallest, yielding `traps1D N = N / 3`.
  3. `hypercube_center_min_fraction`: For any `d`-regular neighborhood of size `d + 1`, `(d + 1) * d! = (d + 1)!` — exact fraction `1 / (d + 1)` of permutations place the center smallest, yielding `trapsHam N b = N / (b + 1)`.
  4. `unwrapped_greedy_recovers_target` & `mod_mul_multiple_local_min_disproves_unimodality`: Exact zero-trap recovery for unwrapped binary coordinate descent in `<= b` flips versus constructive disproof of unimodality under modular wrap-around.
  5. `clampBox_nonexpansive`, `softThresh_nonexpansive`, `blind_restarts_cover_bound`, `traps1D_dominates_sqrt`, & `trapsHam_dominates_sqrt`: Exact `Omega(M)` basin-blindness restart wall proving both `N / 3` and `N / (b + 1)` exponentially dominate Pollard rho `sqrt(N)`.
  6. **Concrete `secp256k1` & NIST/Curve25519 Certifications:**
     - `secp256k1_1d_traps_gt_2_254`: `N_secp256k1 / 3 > 2^{254}` (**`+126` bits worse** than `2^{128}` Pollard rho: `secp256k1_1d_gap_gt_126_bits`) [pcc:unverified].
     - `secp256k1_ham_traps_gt_2_247`: `N_secp256k1 / 257 > 2^{247}` (**`+119` bits worse** than `2^{128}` Pollard rho: `secp256k1_ham_gap_gt_119_bits`) [pcc:unverified].
     - Concrete trap-count and rho-gap lower bounds also certified for NIST P-224 (`> 2^{216}`), P-256 (`> 2^{247}`), P-384 (`> 2^{375}`), P-521 (`> 2^{511}`), and Curve25519 (`> 2^{244}`) [pcc:unverified].

---

## 6. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
(cd research/prime_field_convex_lp_sdp_gradient_relaxation_ec_20261225/native && cargo clippy --all-targets -- -D warnings && timeout 15 cargo test --release)
(cd research/prime_field_convex_lp_sdp_gradient_relaxation_ec_20261225/lean && timeout 120 lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_convex_lp_sdp_gradient_relaxation_ec_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_convex_lp_sdp_gradient_relaxation_ec_20261225/REPORT.md
```
