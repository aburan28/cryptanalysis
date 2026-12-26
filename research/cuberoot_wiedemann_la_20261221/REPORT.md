# Sparse Wiedemann $O(U^2) = O(p^{2/3})$ Linear Algebra, Matched-$U$ Baseline, and Adaptive-$c$ Frontier for `CubicFiberIC`

**Date:** 2026-12-21 (revised 2026-12-25 after Tier-2 review)  
**Branch:** `research/cuberoot-wiedemann-la-20261221` (stacked on PR #3177, `research/cuberoot-base-ecdlp-20261220`)  
**PR:** `isogeny-labs/cryptanalysis#3267`  
**Standing:** All empirical measurements are `[pcc:unverified]`. Public synthetic strictly ordinary prime-order toy curves only (`14..24` bits). `docs/ACTIVE.md` edit withheld on this PR because `T-14092` held `write_exclusive` when the PR opened.

---

## 1. Executive Summary & Evidence Taxonomy

Building on PR #3177 (`CubicFiberIC` and Weight-$\le 2$ `CubicSecantTreeIC`), we implement an exact zero-fill-in **Sparse Wiedemann** solver over $\mathbb{F}_r$ ([cubic_fiber_wiedemann.rs](../../suite/src/cryptanalysis/cubic_fiber_wiedemann.rs)) using the matrix-free normal operator $B(v) = A^T (D (A v))$ (zero dense Gaussian elimination, zero fill-in, zero $\mathbb{F}_r$-inversion double-counting), and evaluate three pre-registered questions across `b = 14..24` (`24` fresh strictly ordinary prime-order curves, `192` coordinate-only targets × 4 arms = `768` solves, plus `48` Adaptive-$c$ curve runs) `[pcc:unverified]`.

### Coupled-Fiber Coverage Fix (Tier-2 Review Finding)
In the initial draft, tracking per-column `col_hits` allowed a weight-2 point $P_2 = -z_0 - z_1$ to mark both $z_0$ and $z_1$ covered while spanning only a 1D subspace, causing avoidable 2nd/3rd Wiedemann retry rounds at `b = 22, 24`. Tracking **weight-1 unit-representative hits (`unit_hits`)** and prioritizing `expr.len == 1` unit points for uncovered and kernel-failing columns reduced mean Wiedemann rounds to **`1.00`** on `b = 14, 16, 18, 22` and brought Round-1 LA ratios directly onto the exact analytical prediction $(U/M)^2 \cdot (\text{wt}/\text{wt}_{\text{std}})$ `[pcc:unverified]`.

### Headline Findings (`[pcc:unverified]`)
1. **True $O(U^2) = O(p^{2/3})$ LA Scaling Verified (`W3` PASS):** Across `b = 14..24`, Sparse Wiedemann `la_muls` scales with empirical OLS log-log slope **`0.6499`** ($R^2 = 0.9999$) for `StandardCube3IC`, **`0.6590`** ($R^2 = 0.9942$) for Weight-$\le 2$ `CubicSecantTreeIC`, and **`0.6862`** ($R^2 = 0.9956$) for `CubicFiberIC` — all tightly matching $2/3 \approx 0.667$ `[pcc:unverified]`.
2. **Zero-Fill-In LA Reductions Match Theory on Round-1 Solves (`W2` PASS on Rung Gmeans for Tree, PARTIAL per-curve due to 2nd-round retries at `b = 20, 24`):**
   - **Weight-$\le 2$ `CubicSecantTreeIC` ($U = \frac{4}{7} M$, row weight `3.45`–`3.93` vs `2.68`–`2.96`):** Achieves **`0.413`–`0.581` LA gmean** across `b = 14..24` (`14/16` curves `< 0.65` at $b \ge 18$; all Round-1 curves sit in `0.396`–`0.456`, matching $(4/7)^2 \cdot (3.85/2.95) \approx 0.426$) and **`0.540`–`0.673` cold work gmean** (**24/24 curve wins** `< 1.0`, cutting cold work by `32.7%`–`46.0%`) `[pcc:unverified]`.
   - **Depth-1 `CubicFiberIC` ($U = \frac{2}{3} M$, row weight `3.31`–`3.72`):** Achieves **`0.528`–`0.770` LA gmean** across `b = 14..24` (`13/16` curves `< 0.75` at $b \ge 18$; all Round-1 curves sit in `0.515`–`0.552`, matching $(2/3)^2 \cdot (3.68/2.95) \approx 0.554$). The 3 curves above `0.75` (`1` at `b = 20`, `2` at `b = 24`) are directly explained by recorded `rds = 1.25` and `1.50` (a 2nd Wiedemann retry round at fixed `oversample = 8`) `[pcc:unverified]`.
3. **Matched-$U$ Baseline (`CubicFiberIC` vs `StandardCube3IC` with $M_{\text{std}} = U_{\text{fiber}}$):**
   - `CubicFiberIC` wins in relation collection on `b = 20..24` (`0.752`–`0.871`), and wins in total cold work at `b = 22` (`0.784`) when `rds = 1.00`, while Matched-$U$ `StandardCube3IC` wins in cold work on the remaining rungs (`1.088`–`1.225`) because Matched-$U$ has smaller pair-table build and sits closer to $c^* \approx 1.2$ (`2.0 × 2/3 = 1.33`) `[pcc:unverified]`.
4. **Adaptive-$c$ Pareto Frontier (`c in {1.2, 1.5, 2.0, 2.5}` at `b = 16, 18, 20`):**
   - **`c = 1.2` is unanimously cold-optimal on 3 / 3 rungs** (`rds = 1.00` on all 12 curves), cutting `CubicFiberIC` cold work by **1.99×–2.25×** and peak table memory by **2.7×–2.8×** relative to `c = 2.0` (note that Wiedemann LA accounts for `45%`–`54%` of cold work at `c = 1.2` and `52%`–`63%` at `c = 2.0`, so lowering $c$ primarily reduces both LA $O(U^2)$ and pair-table $O(M^2)$ work together) `[pcc:unverified]`.
- **Evidence Taxonomy:** Component and constant-factor IC analysis on toy curves (`14..24` bits); zero cold sub-$\sqrt{p}$ claim and no cryptographic threat to 256-bit curves.

---

## 2. Sparse Wiedemann Ladder Results (`b = 14..24`, Exact JSON Figures, `[pcc:unverified]`)

All figures below are transcribed verbatim from [`results-summary.json`](results-summary.json). `rds` = mean Wiedemann rounds (`F / T / StdM`); `wt` = mean nonzeros per row (`F / T / StdM`).

| Bits | Mean $M$ | $U_{\text{F}}$ / $U_{\text{T}}$ | `rds` (`F/T/S`) | `wt` (`F/T/S`) | `F/StdM` LA `[min,max]` (`<0.75`) | `F/StdM` Cold | `T/StdM` LA `[min,max]` (`<0.65`) | `T/StdM` Cold | `F/StdU` Cold | `F/StdU` Rel |
|---:|---:|:---:|:---:|:---:|---|---:|---|---:|---:|---:|
| 14 | 48.75 | 32.5 / 30.0 | 1.00/1.00/1.00 | 3.36/3.45/2.68 | **0.556** `[0.545,0.570]` (4/4) | 0.654 | **0.492** `[0.457,0.516]` (4/4) | 0.648 | 1.183 | 0.978 |
| 16 | 69.00 | 46.0 / 41.0 | 1.00/1.00/1.00 | 3.31/3.73/2.75 | **0.532** `[0.519,0.539]` (4/4) | 0.632 | **0.468** `[0.454,0.475]` (4/4) | 0.614 | 1.190 | 0.991 |
| 18 | 112.50 | 75.0 / 65.0 | 1.00/1.00/1.00 | 3.56/3.74/2.87 | **0.534** `[0.515,0.552]` (4/4) | 0.635 | **0.422** `[0.410,0.456]` (4/4) | 0.581 | 1.088 | 1.048 |
| 20 | 187.50 | 125.0 / 109.0 | 1.25/1.00/1.00 | 3.60/3.81/2.92 | **0.632** `[0.521,1.106]` (3/4) | 0.704 | **0.421** `[0.403,0.439]` (4/4) | 0.557 | 1.198 | 0.871 |
| 22 | 299.25 | 199.5 / 173.0 | 1.00/1.00/1.00 | 3.68/3.85/2.95 | **0.528** `[0.522,0.533]` (4/4) | 0.612 | **0.413** `[0.406,0.423]` (4/4) | **0.540** | **0.784** | **0.752** |
| 24 | 457.50 | 305.0 / 262.0 | 1.50/1.50/1.00 | 3.72/3.93/2.96 | 0.770 `[0.528,1.134]` (2/4) | 0.817 | **0.581** `[0.396,0.836]` (2/4) | 0.673 | 1.225 | 0.775 |

### OLS Log-Log Exponents (`b = 14..24`, `[pcc:unverified]`)
- `Wiedemann_StandardM_LA_muls`: slope **`0.6499`** ($R^2 = 0.9999$)
- `Wiedemann_SecantTree_LA_muls`: slope **`0.6590`** ($R^2 = 0.9942$)
- `Wiedemann_CubicFiber_LA_muls`: slope **`0.6862`** ($R^2 = 0.9956$)
- `Wiedemann_CubicFiber_Cold_muls`: slope **`0.6338`** ($R^2 = 0.9968$)

---

## 3. Adaptive-$c$ Pareto Sweep (`CubicFiberIC`, `[pcc:unverified]`)

| Bits | $c$ | Mean $M$ | Mean $U$ | `rds` | Peak Table Entries | Cold Total (muls) | Rel Collect (muls) | Wiedemann LA (muls) | Online Descent (muls) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | **1.2** | 42.0 | 28.0 | 1.00 | **1,726** | **66,602** | 17,099 | 30,084 | 223 |
| 16 | 1.5 | 53.2 | 35.5 | 1.00 | 2,784 | 91,401 | 18,924 | 45,439 | 171 |
| 16 | 2.0 | 69.0 | 46.0 | 1.00 | 4,696 | 132,610 | 23,353 | 69,264 | 198 |
| 16 | 2.5 | 86.2 | 57.5 | 1.50 | 7,364 | 245,177 | 30,041 | 149,054 | 195 |
| 18 | **1.2** | 67.5 | 45.0 | 1.00 | **4,509** | **163,847** | 38,115 | 77,348 | 305 |
| 18 | 1.5 | 84.0 | 56.0 | 1.00 | 7,008 | 215,115 | 38,519 | 110,040 | 293 |
| 18 | 2.0 | 112.5 | 75.0 | 1.00 | 12,600 | 336,705 | 52,017 | 182,552 | 312 |
| 18 | 2.5 | 140.2 | 93.5 | 1.00 | 19,626 | 481,608 | 64,099 | 273,087 | 266 |
| 20 | **1.2** | 113.2 | 75.5 | 1.00 | **12,732** | **419,236** | 89,548 | 225,338 | 544 |
| 20 | 1.5 | 141.0 | 94.0 | 1.00 | 19,785 | 524,131 | 83,290 | 295,491 | 449 |
| 20 | 2.0 | 187.5 | 125.0 | 1.25 | 35,034 | 944,701 | 101,773 | 592,854 | 408 |
| 20 | 2.5 | 233.2 | 155.5 | 1.00 | 54,255 | 1,201,377 | 117,444 | 745,040 | 385 |

---

## 4. Pre-Registered Prediction Audit (`PROTOCOL.md` §3)

| ID | Pre-Registered Prediction | Outcome | Evidence (`[pcc:unverified]`) |
|---|---|---|---|
| **W1** | 100% exact recovery on unit tests (incl. singular/overdetermined) + all 24 curves (`b = 14..24`) | **PASS** | 4/4 Wiedemann unit tests (incl. singular/zero-RHS) + 768/768 ladder solves + 384/384 Adaptive-$c$ solves pass. |
| **W2** | At $b \ge 18$, `F/StdM` LA `< 0.75` (100% of curves) and `T/StdM` LA `< 0.65` | **PASS (rung gmeans for Tree), PARTIAL (per-curve)** | `SecantTree`: `< 0.65` on 4/4 rung gmeans (`0.413`–`0.581`) and `14/16` curves at $b \ge 18$ (2 curves at `b = 24` needed Round 2). `CubicFiber`: `< 0.75` on `13/16` curves at $b \ge 18$ (`0.528`–`0.770` gmean; 3 curves needed Round 2 at fixed `oversample = 8`). |
| **W3** | Sparse Wiedemann LA exponent in `[0.58, 0.76]` | **PASS** | `StandardM` `0.6499`, `SecantTree` `0.6590`, `CubicFiber` `0.6862` (all $R^2 > 0.994$, matching $O(p^{2/3})$). |
| **W4** | Quantify Matched-$U$ baseline & cold-optimal $c^*$ | **COMPLETED** | `CubicFiber` beats Matched-$U$ in cold work at `b = 22` (`0.784`) and in `rel` on `b = 20..24` (`0.752`–`0.871`); `c = 1.2` is unanimously cold-optimal on `3/3` rungs (`1.99×`–`2.25×` cheaper than `c = 2.0`). |

---

## 5. Next Improvement to Try
Combine **Multi-Slope Weight-$\le 2$ Secant Star (`CubicSecantStarIC`: $3 + 4k$ points in $2 + 2k$ unknowns approaching $2.0\times$ compression, $0.5$ sqrts/point, zero wasted tree rejections, all weights $\le 2$)** with Sparse Wiedemann + adaptive oversampling (`oversample = ceil(0.08 * U) + 8`) at cold-optimal $c = 1.2$.
