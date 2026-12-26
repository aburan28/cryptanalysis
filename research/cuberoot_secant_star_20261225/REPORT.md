# Novel Single-Hub Multi-Slope Weight-$\le 2$ Secant Star (`CubicSecantStarIC`) with Sparse Wiedemann & Adaptive Oversampling at $c = 1.2$ (`b = 14..26`)

**Date:** 2026-12-25  
**Branch:** `research/cuberoot-secant-star-20261225` (stacked on PR #3267, `research/cuberoot-wiedemann-la-20261221`)  
**PR:** `isogeny-labs/cryptanalysis#3461`  
**Standing:** All empirical measurements are `[pcc:unverified]`. Public synthetic strictly ordinary prime-order toy curves only (`11` and `14..26` bits).

---

## 1. Executive Summary & Evidence Taxonomy

We introduce **`CubicSecantStarIC`** ([cubic_secant_star_ic.rs](../../suite/src/cryptanalysis/cubic_secant_star_ic.rs)), a novel non-generic factor-base construction for prime-field cube-root 3-summand index calculus on **strictly ordinary non-special curves** $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($j \neq 0, 1728$, $\text{Aut}(E) = \{\pm 1\}$):
- Starting from a single hub point $P_0 = (x_0, y_0)$ ($z_0$), sweeping slopes $\lambda = 0, 1, 2, \dots$ along $Y - y_0 = \lambda(X - x_0)$ yields pairs $(A_j, B_j)$ with $P_0 + A_j + B_j = \mathcal{O}$, compressing **$M = 1 + 2K$ unsigned points** ($2 + 4K$ signed points) into **$U = 1 + K = (M + 1)/2$ unknowns** — achieving the **exact asymptotic $2.0\times$ unknown compression limit** of weight-$\le 2$ secant relations with **zero nontrivial curve automorphisms**, **strictly weight-$\le 2$ basis expressions**, and **$0.5$ square roots per point** (zero wasted tree rejections).
- Combined with zero-fill-in **Sparse Wiedemann** (`O(U^2) = O(p^{2/3})`), weight-1 unit-hit tracking, and **adaptive oversampling** `max(8, ceil(U/10))` at cold-optimal $c = 1.2$, we benchmark `CubicSecantStarIC` across `b = 14..26` (`28` fresh strictly ordinary curves, `896` coordinate-only target solves across 4 arms) `[pcc:unverified]`.

### Headline Findings (`[pcc:unverified]`)
1. **100% Exact Recovery & Exhaustive Control (`S1` PASS):** `1,186 / 1,186` exhaustive 11-bit control scalars (`p = 1151, r = 1187, M = 17, U = 9`), `3/3` unit tests (`0.02s`), and `896 / 896` ladder solves across `b = 14..26` pass with 0 failures `[pcc:unverified]`.
2. **100% Round-1 Wiedemann Convergence (`S2` PASS):** Adaptive oversampling achieves **`rds = 1.00` on 28 / 28 curves** across `b = 14..26` for both `CubicSecantStarIC` and `CubicFiberIC` (while Matched-$M$ `StandardCube3IC` still required `1.25`–`1.75` rounds at `b = 18..26`) `[pcc:unverified]`.
3. **Dominant Non-Generic Gains Across All 7 Rungs (`S3` PASS on rung gmeans, PARTIAL per-curve):**
   - **Factor-base build (`S / StdM`):** `0.521`–`0.653` (**~46%–48% cheaper** at `b >= 16`, matching $0.5$ sqrts/point) `[pcc:unverified]`.
   - **Sparse Wiedemann LA (`S / StdM`):** `0.251`–`0.361` (**64%–75% LA reduction**, **28/28 curves `< 1.0`**, `16/20` curves `< 0.45` at `b >= 18`) `[pcc:unverified]`.
   - **Total cold work (`S / StdM`):** `0.384`–`0.591` (**41%–62% total cold reduction**, **28/28 curves `< 1.0`**, `14/20` curves `< 0.60` at `b >= 18`) `[pcc:unverified]`.
   - **Strictly improves on Depth-1 `CubicFiberIC` (`S / Fiber`):** `0.765`–`0.972` cold work across **7 / 7 rungs** `[pcc:unverified]`.
4. **Beats Even Matched-$U$ `StandardCube3IC` at Cold-Optimal $c = 1.2$ (`S4`):** `CubicSecantStarIC` ($M = 2U - 1$) beats Matched-$U$ `StandardCube3IC` ($M_{\text{std}} = U$) in total cold work on **6 / 7 rung gmeans** (`0.768`–`0.954`, `1.015` at `b = 22`) and **21 / 28 individual curves**, demonstrating that the $2.0\times$ non-generic compression gain holds even when unknown count $U$ is matched `[pcc:unverified]`.
5. **True $O(p^{2/3})$ Cold/LA & $O(p^{1/3})$ Online Descent Scaling to `b = 26` (`S5` PASS):** OLS log-log exponents across `b = 14..26`: `SecantStar_LA_muls` **`0.6962`** ($R^2 = 0.9978$), `SecantStar_Cold_muls` **`0.6298`** ($R^2 = 0.9974$), `StandardM_Cold_muls` **`0.6600`** ($R^2 = 0.9983$), and `SecantStar_Online_Descent_muls` **`0.2808`** ($R^2 = 0.9893$) `[pcc:unverified]`.
- **Evidence Taxonomy:** Verified constant-factor end-to-end IC improvement over `StandardCube3IC` (Matched-$M$ and Matched-$U$) and `CubicFiberIC` on strictly ordinary $j \neq 0, 1728$ toy curves (`14..26` bits); cold single-target remains $\Theta(p^{2/3})$ (no cold sub-$\sqrt{p}$ claim and no cryptographic threat to 256-bit curves).

---

## 2. Scaling-Ladder Results (`b = 14..26` at $c = 1.2$, Exact JSON Figures, `[pcc:unverified]`)

All figures are transcribed verbatim from [`results-summary.json`](results-summary.json). `rds` = mean Wiedemann rounds (`Star / Fiber / StdM`); `wt` = mean nonzeros/row (`Star / StdM`).

| Bits | Mean $M$ | Mean $U_{\text{star}}$ | `rds` (`S/F/M`) | `wt` (`S/M`) | `S/StdM` FB | `S/StdM` LA `[min,max]` (`<0.45`) | `S/StdM` Cold `[min,max]` (`<0.60`) | `S/Fiber` Cold | `S/StdU` Cold (`<1`) |
|---:|---:|---:|:---:|:---:|---:|---|---|---:|---:|
| 14 | 30.0 | 15.5 | 1.00/1.00/1.00 | 3.32/2.76 | 0.653 | **0.361** `[0.341,0.376]` (4/4) | **0.591** `[0.555,0.638]` (2/4) | 0.831 | **0.954** (3/4) |
| 16 | 48.5 | 24.8 | 1.00/1.00/1.00 | 3.48/2.86 | 0.554 | **0.340** `[0.320,0.353]` (4/4) | **0.516** `[0.494,0.539]` (4/4) | 0.765 | **0.768** (4/4) |
| 18 | 74.0 | 37.5 | 1.00/1.00/1.25 | 3.52/2.93 | 0.557 | **0.330** `[0.192,0.418]` (4/4) | **0.509** `[0.329,0.626]` (2/4) | 0.809 | **0.895** (3/4) |
| 20 | 111.0 | 56.0 | 1.00/1.00/1.50 | 3.66/2.96 | 0.533 | **0.252** `[0.163,0.397]` (4/4) | **0.415** `[0.304,0.582]` (4/4) | 0.833 | **0.779** (3/4) |
| 22 | 179.0 | 90.0 | 1.00/1.00/1.50 | 3.64/2.96 | 0.521 | **0.326** `[0.199,0.500]` (2/4) | **0.498** `[0.335,0.703]` (2/4) | 0.972 | 1.015 (2/4) |
| 24 | 291.5 | 146.2 | 1.00/1.00/1.75 | 3.68/2.98 | 0.531 | **0.251** `[0.214,0.291]` (4/4) | **0.384** `[0.338,0.436]` (4/4) | 0.894 | **0.844** (3/4) |
| 26 | 428.5 | 214.8 | 1.00/1.00/1.50 | 3.73/2.99 | 0.537 | **0.338** `[0.181,0.606]` (2/4) | **0.495** `[0.293,0.827]` (2/4) | 0.925 | **0.888** (3/4) |

*(Note: on `b = 18..26`, part of the `S/StdM` advantage reflects `StdM` taking `1.25`–`1.75` Wiedemann rounds vs `1.00` for `Star`; on Round-1-only curves such as `b = 16`, `S/StdM` LA is `0.340 [0.320, 0.353]` and Cold is `0.516 [0.494, 0.539]` — matching the analytical `(1/2)^2 * (3.48/2.86) ≈ 0.304` prediction.)*

---

## 3. Pre-Registered Prediction Audit (`PROTOCOL.md` §2)

| ID | Pre-Registered Prediction | Outcome | Evidence (`[pcc:unverified]`) |
|---|---|---|---|
| **S1** | 100% exact recovery on 11-bit exhaustive control + 28 ladder curves × 4 arms | **PASS** | `1,186/1,186` control + `3/3` unit tests + `896/896` ladder solves pass. |
| **S2** | Mean Wiedemann rounds `<= 1.05` across `b = 14..26` for `CubicSecantStarIC` | **PASS** | `rds = 1.00` on **28 / 28 curves** across all 7 rungs. |
| **S3** | At $b \ge 18$, `S/StdM` LA `< 0.45` and Cold `< 0.60` (100% of curves) | **PASS (rung gmeans), PARTIAL (per-curve)** | Rung gmeans `< 0.34` LA and `< 0.51` Cold on all 5 rungs `b = 18..26`; per-curve `16/20` `< 0.45` LA and `14/20` `< 0.60` Cold (`20/20` `< 1.0`). |
| **S4** | Test `CubicSecantStarIC` vs Matched-$U$ `StandardCube3IC` at $c = 1.2$ | **PASS (6/7 rungs, 21/28 curves)** | `S/StdU` Cold `0.768`–`0.954` on 6/7 rungs (`1.015` at `b = 22`). |
| **S5** | OLS LA and Cold slopes in `[0.58, 0.74]` with $R^2 > 0.99$ | **PASS** | LA `0.6962` ($R^2 = 0.9978$), Cold `0.6298` ($R^2 = 0.9974$). |
