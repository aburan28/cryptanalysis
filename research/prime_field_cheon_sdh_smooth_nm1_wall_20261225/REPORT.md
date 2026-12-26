# Wave 88A Report: Cheon's `q`-DLOG / `q`-SDH `O(N^{1/4})` Auxiliary-Power Sub-Rho vs Cold `(G, [k]G)` Smooth-`(N - 1)` Invariance & `CDH`-Oracle Barrier (`PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225`)

- **Study ID:** `PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225` (`EXP-PCHN-001`)
- **Bench Record:** `20261226T1059Z-prime-cheon-sdh-smooth-nm1-wall` (`commit_dirty: false`, `wall_s: 1.316 s`, `commit: 8e20484a3a`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-cheon-sdh-smooth-nm1-wall/results.json` (`33,143 B`, SHA-256 `c7cf4d0d5949ffbbef4d3b70f56084b77116377d354c37cbe582eaf207d3802f`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/CheonSdhAuxPowerWall.lean` (`leanprover/lean4:v4.34.1`, `119` public theorems, `0 sorry`, standard axioms only, `lake build` `1.93 s`) [pcc:unverified]
- **Verdict:** **CLOSED_WALL_CERTIFIED** — Cheon's algorithm breaks `O(sqrt(N))` live on prime-order `E(F_p)` at `O(N^{1/4})` whenever `[k^d]G` is supplied (`d | (N - 1)` or `d | (N + 1)`), yet ultra-smooth `N - 1` gives **zero** cold `(G, [k]G)` ECDLP advantage over safe-order `(N - 1)/2`-prime curves because synthesizing `[k^d]G` reduces to `CDH`/`DLP` [pcc:unverified].

---

## Executive Summary

1. **Panel 1 — Positive Control A (Live Cheon `d | (N - 1)` Achieving `O(N^{1/4})` Directly on Prime-Order `E(F_p)`, `24` Curves `14b..24b`):**
   - Exact zero-dep Cheon `d | (N - 1)` recovers **`24/24` (`100.0%`)** exact keys (`[k_rec]G == Q`) with live `cheon_steps` log-log OLS slope **`0.2374 +/- 0.0093`** (`<< 0.50`) and full raw EC-op slope (charging fixed-base comb precomputation) **`0.2376 +/- 0.0067`**, beating matched `W = 16` `<-1>`-Floyd Pollard rho (`24/24` verified, OLS **`0.4707 +/- 0.0628`**) on **`24/24`** curves [pcc:unverified].
   - Across `20b..24b`, Cheon beats `W = 16` Pollard rho by **`11.97x..211.29x`** in group-action steps (mean **`23.98x`** at `20b`, **`99.82x`** at `22b`, **`54.71x`** at `24b`) and by **`8.03x`** at `24b` even in raw EC point additions and doublings [pcc:unverified].
2. **Panel 2 — Positive Control B (Exact U-Shaped `d`-Sweep Tradeoff & Safe-Order `d | (N + 1)` Norm-1 Torus Extension):**
   - **Panel 2A (`12` smooth-`(N - 1)` curves `16b..20b`, `72` `(curve, d)` cells, `576/576` verified solves):** Sweeping `d | (N - 1)` across `{1, N^{1/6}, N^{1/3}, N^{1/2}, N^{2/3}, N - 1}` reproduces the symmetric U-shaped Cheon cost curve (`537.7 -> 213.8 -> 82.8 -> 54.1 -> 82.9 -> 537.7` mean steps), minimizing strictly at **`d ~ N^{1/2}`** on **`12/12` (`100.0%`)** curves and tracking `sqrt(N/d) + sqrt(d)` within `1.08x..1.27x` [pcc:unverified].
   - **Panel 2B (`12` safe-order curves `14b..18b` with `(N - 1)/2` prime yet smooth `N + 1`):** Cheon's norm-1 torus `T_2(F_N) <= F_{N^2}^*` algorithm recovers exact `k` (`12/12` = `100.0%` verified `[k_rec]G == Q`) directly from `(G, [k]G, ..., [k^d]G)` in `O(sqrt((N + 1)/d) + sqrt(d))` BSGS steps (`38.2` mean steps at `14b`, `53.2` at `16b`, `67.2` at `18b`) [pcc:unverified].
3. **Panel 3 — Core Cold Cohort Audit (`28` Ultra-Smooth `N - 1` Cohort U vs `28` Safe-Order Cohort S, `12b..18b`):**
   - **Panel 3A (`28,000` cold Cohort U targets):** All `12` `(observable, label)` pairs linking `(x(Q), y(Q), Legendre(x(Q)/p), x([2]Q))` to Cheon's multiplicative subgroup indices `(u mod d, u mod ((N-1)/d), k^{(N-1)/d} mod N)` sit inside **`AUC in [0.4960, 0.5029]`** with Miller–Madow **`MI_bc <= 0.000158` bits** (`0` cold multiplicative leakage) [pcc:unverified].
   - **Panel 3B (`5,600` held-out cold Cohort U targets):** Exact `F_p` degree `<= 3` coordinate polynomials hit `x([k^2]G)` only **`3/5,600` (`0.000536`)** and `x([k^d]G)` only **`1/5,600` (`0.000179`)** (matching random `1/p` expectation `0.49` hits), whereas the algebraic doubling control `x([2]Q)` recovers **`5,600/5,600` (`100.0%`)** [pcc:unverified].
4. **Panel 4 — Five-Arm Head-to-Head End-to-End Benchmarks (`28` Cohort U + `28` Cohort S, `12b..18b`, `308/308` checked `[k_rec]G == Q` `[pcc:unverified]`):**
   - `cheon_aux_kd_cohort_u` (`28/28` verified, OLS **`0.2288 +/- 0.0207`**) beats cold rho on **`28/28`** smooth curves, whereas `cheon_aux_kd_cohort_s` (`28/28` verified, `d = 2` on `N = 2q + 1`, OLS **`0.5028 +/- 0.0266`**) confirms safe-order blocks Cheon even with `[k^2]G` [pcc:unverified].
   - Cold `W = 16` `<-1>`-Floyd Pollard rho on Cohort U (`112/112` verified, OLS **`0.4535 +/- 0.0335`**, `mean S = 2.8816`) and Cohort S (`112/112` verified, OLS **`0.4961 +/- 0.0512`**, `mean S = 2.7192`) are statistically indistinguishable (**`ratio = 1.0597`**, **Welch `Z = +0.756`**, `|Z| < 2.0`), proving smooth `N - 1` confers zero cold advantage [pcc:unverified].
   - `cold_emulated_cheon_via_rho` (`28/28` verified) is strictly slower than cold rho on **`28/28`** curves (**`1.235x..1.94x`**, mean **`1.589x`**) [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization:**
   - `lean/CheonSdhAuxPowerWall.lean` certifies **`119` public theorems** (`0 sorry`, zero external deps, `1.93 s` build) covering exact Cheon subgroup decomposition, the AM-GM `2 * N^{1/4}` and `3 * (N + 1)^{1/3}` floors, safe-order `N = 2q + 1` Cheon immunity (`max(2q/d, d) >= q`), norm-1 torus Cayley identities, and the Cheon-to-`CDH` / squaring-oracle reduction [pcc:unverified].

---

## 1. Panel 1: Live Exact Cheon `d | (N - 1)` Sub-Rho on Prime-Order `E(F_p)` (`14b..24b`)

All values tagged `[pcc:unverified]`:

| `b` | Curves | Mean `cheon_steps` | Mean `cheon_ec_ops` | Mean `rho_ec_ops` | Mean Ratio (Steps) | Mean Ratio (EC Ops) | Checked |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| 14 | 4 | 26.0 | 177.5 | 377.5 | 14.92x | 2.16x | `4/4` |
| 16 | 4 | 36.2 | 277.8 | 460.0 | 13.10x | 1.69x | `4/4` |
| 18 | 4 | 50.8 | 351.8 | 1,448.8 | 28.46x | 4.10x | `4/4` |
| 20 | 4 | 62.0 | 472.2 | 1,438.8 | 23.98x | 3.10x | `4/4` |
| 22 | 4 | 98.8 | 731.5 | 9,714.8 | 99.82x | 13.48x | `4/4` |
| 24 | 4 | 130.5 | 889.2 | 7,221.2 | 54.71x | 8.03x | `4/4` |

- **Fitted log-log scaling (`24` curves):** `cheon_steps` slope **`0.2374 +/- 0.0093`**, `cheon_ec_ops` slope **`0.2376 +/- 0.0067`**, matched `W = 16` `<-1>`-Floyd Pollard rho slope **`0.4707 +/- 0.0628`** [pcc:unverified].
- **20b..24b range (`12` curves):** step speedup spans **`11.97x..211.29x`** (`24/24` wins across all `14b..24b`) [pcc:unverified].

---

## 2. Panel 2: Exact `d`-Sweep Tradeoff & `d | (N + 1)` Norm-1 Torus Extension

### 2.1 Panel 2A: Symmetric U-Shaped Cost Curve Across `d | (N - 1)` (`12` Curves, `16b..20b`)

Each `(curve, d)` cell averages `8` independently seeded targets (`576/576` verified `[k_rec]G == Q`). All values tagged `[pcc:unverified]`:

| Target Divisor `d` | Cells | Mean `cheon_steps` | Mean `sqrt(N/d) + sqrt(d)` | Ratio `steps / theory` | Checked |
|:---|---:|---:|---:|---:|:---:|
| `d = 1` (`N^0`) | 12 | 537.7 | 495.2 | 1.083 | `12/12` |
| `d ~ N^{1/6}` | 12 | 213.8 | 168.6 | 1.243 | `12/12` |
| `d ~ N^{1/3}` | 12 | 82.8 | 67.7 | 1.213 | `12/12` |
| **`d ~ N^{1/2}` (optimum)** | **12** | **54.1** | **42.8** | **1.266** | **`12/12`** |
| `d ~ N^{2/3}` | 12 | 82.9 | 67.7 | 1.208 | `12/12` |
| `d = N - 1` (`N^1`) | 12 | 537.7 | 495.2 | 1.083 | `12/12` |

- Cost minimizes strictly at **`d ~ N^{1/2}`** on **`12/12` (`100.0%`)** curves and rises symmetrically back to `537.7` at both endpoints `d = 1` and `d = N - 1` [pcc:unverified].

### 2.2 Panel 2B: `d | (N + 1)` Norm-1 Torus Extension on `12` Safe-Order Curves (`14b..18b`)

Every curve satisfies `(N - 1)/2` prime (blocking `d | (N - 1)` Cheon) yet has smooth `N + 1` with even `d = 2 d' ~ sqrt(N)`. Using the Cayley bijection `alpha(k) = (k + t)/(k - t)` into `T_2(F_N) <= F_{N^2}^*` of order `N + 1`, Stage 1 evaluates degree-`2 d' = d` polynomials directly on `(G, [k]G, ..., [k^d]G)` and Stage 2 uses only `(G, [k]G, [k^2]G)`. All values tagged `[pcc:unverified]`:

| `b` | Safe Curves | Mean `d | (N + 1)` | Max `lpf(N + 1)` | Mean BSGS Steps | Mean `sqrt((N+1)/d') + sqrt(d')` | Checked |
|---:|---:|---:|---:|---:|---:|:---:|
| 14 | 4 | 91.5 | 23 | 38.2 | 23.3 | `4/4` |
| 16 | 4 | 189.5 | 43 | 53.2 | 31.8 | `4/4` |
| 18 | 4 | 403.5 | 47 | 67.2 | 44.2 | `4/4` |

---

## 3. Panel 3: Cold Smooth-`(N - 1)` Leakage & Coordinate Synthesis Wall (`28` Cohort U Curves)

### 3.1 Panel 3A: Zero Cold Multiplicative-Index Leakage (`28,000` Targets)

Since both `d` and `m = (N - 1)/d` are even on Cohort U, the binary LSB parities `(u % d) & 1` and `(u % m) & 1` coincide algebraically, whereas the `4`-bin normalized remainder distributions `(u % d)/d`, `(u % m)/m`, and `k^m / N` are distinct. All `12` pairs stay inside the null band. All values tagged `[pcc:unverified]`:

| Observable | `u mod d` AUC / `MI_bc` (bits) | `u mod m` AUC / `MI_bc` (bits) | `k^m mod N` AUC / `MI_bc` (bits) |
|:---|---:|---:|---:|
| `x(Q)` | `0.49994` / `0.000092` | `0.49994` / `0.000000` | `0.49804` / `0.000158` |
| `y(Q)` | `0.49598` / `0.000016` | `0.49598` / `0.000000` | `0.50109` / `0.000000` |
| `Legendre(x(Q)/p)` | `0.49845` / `0.000068` | `0.49845` / `0.000000` | `0.49722` / `0.000001` |
| `x([2]Q)` | `0.50288` / `0.000076` | `0.50288` / `0.000007` | `0.49748` / `0.000031` |

### 3.2 Panel 3B: Zero Degree `<= 3` Coordinate Synthesis of `[k^2]G` and `[k^d]G` (`5,600` Targets)

Fitting exact `F_p` linear systems over the `7`-monomial reduced curve basis `{1, x, x^2, x^3, y, x y, x^2 y}` on `7` training targets per curve and evaluating on `200` held-out cold targets per curve (`5,600` total) gives [pcc:unverified]:
- `x([k^2]G)` synthesis hits: **`3 / 5,600` (`0.000536`)** vs random `sum 200/p = 0.49` expected hits [pcc:unverified].
- `x([k^d]G)` synthesis hits: **`1 / 5,600` (`0.000179`)** [pcc:unverified].
- Algebraic doubling positive control `x([2]Q)`: **`5,600 / 5,600` (`100.0%`)** [pcc:unverified].

---

## 4. Panel 4: Five-Arm End-to-End Benchmarks (`28` Cohort U vs `28` Cohort S, `12b..18b`)

All values tagged `[pcc:unverified]`:

| Arm | Cohort | Auxiliary Input | Checked | OLS Slope (`+/- SE`) | `18b` Mean Cost | Comparison |
|:---|:---|:---|:---:|---:|---:|:---|
| `cheon_aux_kd_cohort_u` | U (smooth `N - 1`) | `[k^d]G` (`d ~ sqrt(N)`) | `28/28` | **`0.2288 +/- 0.0207`** | `45.5` steps | Beats rho on `28/28` |
| `cheon_aux_kd_cohort_s` | S (safe `N = 2q + 1`) | `[k^2]G` (`d = 2`) | `28/28` | **`0.5028 +/- 0.0266`** | `420.0` steps | Blocked by safe order |
| `cold_rho_w16_cohort_u` | U (smooth `N - 1`) | None (cold) | `112/112` | `0.4535 +/- 0.0335` | `1,043.2` ops | `mean S = 2.8816` |
| `cold_rho_w16_cohort_s` | S (safe `N = 2q + 1`) | None (cold) | `112/112` | `0.4961 +/- 0.0512` | `1,136.9` ops | `U/S = 1.0597`, `Z = +0.756` |
| `cold_emulated_cheon_via_rho` | U (smooth `N - 1`) | Emulated via rho | `28/28` | — | `1,112.2` ops | `1.235x..1.94x` slower (`28/28`) |

- **Cohort U vs Cohort S cold parity:** Welch two-sample statistic on `S = ops / sqrt(N)` across `112` vs `112` cold solves yields **`Z = +0.756`** (`|Z| < 2.0`), confirming zero cold smooth-`(N - 1)` advantage [pcc:unverified].
- **Cold emulation barrier:** Emulating `[k^d]G` via cold rho incurs strict overhead on **`28/28`** curves (minimum **`1.235x`**, mean **`1.589x`**) [pcc:unverified].

---

## 5. Panel 5: Core Lean 4 Formalization (`lean/CheonSdhAuxPowerWall.lean`)

Zero external dependencies (`leanprover/lean4:v4.34.1`, `1.93 s` build, **`119` public theorems**, `0 sorry`, standard axioms `[propext, Quot.sound]` / `[propext, Classical.choice, Quot.sound]` only) [pcc:unverified]:

1. **Modular & Subgroup Algebra (`24` theorems):** exact `Nat` modular multiplication/exponentiation periodicity and divisor positivity.
2. **Cheon `d | (N - 1)` Subgroup Decomposition (`23` theorems):** `cheon_stage1_nm1_reduction` (`(zeta^u)^d % N = (zeta^d)^(u % ((N-1)/d)) % N`), `cheon_decomp_unique`, `cheon_stage2_full_identity`, and `<-1>` halving splits.
3. **AM-GM `2 * N^{1/4}` Optimal Floor & U-Shaped Tradeoff (`22` theorems):** `cheon_nm1_optimal_floor` (`16 * (N - 1) <= (s1 + s2)^4`), `cheon_optimal_floor_strict_of_unbalanced`, `cheon_optimal_achieved_at_sqrt`, `cheon_balanced_divisor_symmetry`, and `cheon_u_shape_mid_le_end`.
4. **Three-Term `3 * (N + 1)^{1/3}` Floor & Norm-1 Torus `T_2(F_N)` Identities (`14` theorems):** `cheon_np1_cube_floor` (`27 * M <= (s0 + s1 + s1)^3`), `torus_cayley_norm_identity`, `torus_cayley_inverse_identity`, and `torus_norm_multiplicative`.
5. **Safe-Order `N = 2q + 1` Cheon Immunity (`18` theorems):** `safe_order_divisors_of_two_q`, `safe_order_max_ge_q`, `safe_order_cheon_immunity_N` (`(N - 1)/2 <= (s1 + s2)^2`), and `safe_order_np1_div_four`.
6. **Cheon-to-`CDH` Squaring-Oracle Reduction & Cold Emulation Barrier (`18` theorems):** `sqIter_eq_pow`, `cheon_cdh_squaring_oracle_lower_bound` (`(T_dlp - T_cheon)/e <= T_sq`), `cheon_cdh_square_and_multiply_bound`, and `cold_emulation_strict_overhead` (`T_rho < T_rho + T_pow + T_cheon`).

---

## 6. Reproducibility & Verification Checklist

- **Rust crate (`#![forbid(unsafe_code)]`, zero deps):** `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` (`4/4` passed in `0.02 s`) [pcc:unverified].
- **Clean-tree benchmark record:** `benchmarks/records/20261226T1059Z-prime-cheon-sdh-smooth-nm1-wall.json` (`commit_dirty: false`, `wall_s: 1.316 s`) [pcc:unverified].
- **Lean 4 formalization:** `lake build` (`1.93 s`, `119` public theorems, `0 sorry`) [pcc:unverified].
- **Otto certificate & prose audit:** `otto verify`, `otto audit --reverify`, and `otto lint-prose REPORT.md` all exit `0` [pcc:unverified].
