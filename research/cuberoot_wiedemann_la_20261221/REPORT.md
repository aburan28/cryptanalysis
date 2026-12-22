# Sparse Wiedemann $O(U^2) = O(p^{2/3})$ Linear Algebra, Matched-$U$ Baseline, and Adaptive-$c$ Frontier for `CubicFiberIC`

**Date:** 2026-12-21  
**Branch:** `research/cuberoot-wiedemann-la-20261221` (stacked on PR #3177, `research/cuberoot-base-ecdlp-20261220`)  
**PR:** `isogeny-labs/cryptanalysis#3267`  
**Standing:** All empirical measurements are `[pcc:unverified]`. Public synthetic strictly ordinary prime-order toy curves only (`14..24` bits). `docs/ACTIVE.md` edit withheld because `conductor check --scope path:docs/ACTIVE.md` reports `block_conflict` (`T-14092` holds `write_exclusive`).

---

## 1. Executive Summary & Evidence Taxonomy

Building on PR #3177 (`CubicFiberIC` and Weight-$\le 2$ `CubicSecantTreeIC`), we implement an exact zero-fill-in **Sparse Wiedemann** solver over $\mathbb{F}_r$ ([cubic_fiber_wiedemann.rs](../../suite/src/cryptanalysis/cubic_fiber_wiedemann.rs)) using the matrix-free normal operator $B(v) = A^T (D (A v))$ (zero dense Gaussian elimination, zero fill-in), and evaluate three pre-registered questions across `b = 14..24` (`24` fresh strictly ordinary prime-order curves, `192` coordinate-only targets × 4 arms = `768` solves, plus `48` Adaptive-$c$ curve runs) `[pcc:unverified]`:

### Headline Findings (`[pcc:unverified]`)
1. **True $O(U^2) = O(p^{2/3})$ LA Scaling Verified (`W3` PASS):** Across `b = 14..24` ($1024\times$ dynamic range), Sparse Wiedemann `la_muls` scales with empirical OLS log-log slope **`0.6498`** ($R^2 = 0.9999$) for `StandardCube3IC`, **`0.6807`** ($R^2 = 0.9976$) for Weight-$\le 2$ `CubicSecantTreeIC`, and **`0.7496`** ($R^2 = 0.9804$) for `CubicFiberIC` — matching the theoretical $2/3 \approx 0.667$ exponent `[pcc:unverified]`.
2. **Weight-$\le 2$ `CubicSecantTreeIC` Dominates Zero-Fill-In Sparse Wiedemann (`W2` PASS for Tree, FAIL for Depth-1 Fiber at `b = 22, 24`):**
   - Against Matched-$M$ `StandardCube3IC`, Weight-$\le 2$ `CubicSecantTreeIC` ($U = \frac{4}{7} M$) achieves **`0.445`–`0.624` LA ratio** (**23 / 24 curve wins**, 4/4 on `b = 14..22`, 3/4 on `b = 24`) and **`0.596`–`0.722` cold work ratio** (**23 / 24 wins**, 27.8%–40.4% cold reduction) `[pcc:unverified]`.
   - Depth-1 `CubicFiberIC` ($U = \frac{2}{3} M$) wins on `b = 16` (`0.558` LA, `0.648` cold, 4/4) and averages `< 0.80` LA on `b = 18, 20`, **but regresses on `b = 22, 24`** (`1.450`, `1.435` LA; `0/4` wins) because at fixed `oversample = 8`, its lower column incidence degree (2 points per unknown vs 3 points for tree roots `z0, z1`) triggers a 2nd/3rd Wiedemann kernel-retry round `[pcc:unverified]`.
3. **Matched-$U$ Baseline (`CubicFiberIC` vs `StandardCube3IC` with $M_{\text{std}} = U_{\text{fiber}}$):**
   - `CubicFiberIC` wins on **12 / 12 curves at `b = 20..24`** in relation collection (`0.865`, `0.803`, `0.798`) due to its $1.5\times$ larger point base ($3.375\times$ higher 3-summand hit density) `[pcc:unverified]`.
   - However, Matched-$U$ `StandardCube3IC` wins on **22 / 24 curves in total cold work** (`F / StdU = 1.220`–`2.010`), because $M_{\text{std}} = U$ has $(2/3)^2 = 4/9$ smaller pair-table build and sits closer to the true cold-optimal multiplier $c^* \approx 1.2$ (`2.0 × 2/3 = 1.33`) `[pcc:unverified]`.
4. **Adaptive-$c$ Pareto Frontier (`c in {1.2, 1.5, 2.0, 2.5}` at `b = 16, 18, 20`):**
   - **`c = 1.2` is unanimously cold-optimal on 3 / 3 rungs**, cutting `CubicFiberIC` cold work by **1.80×–2.80×** and peak pair-table memory by **2.7×–2.8×** relative to `c = 2.0`, while keeping online descent in `223`–`544` muls `[pcc:unverified]`.
- **Evidence Taxonomy:** Component and constant-factor IC analysis on toy curves (`14..24` bits); zero cold sub-$\sqrt{p}$ claim and no cryptographic threat to 256-bit curves.

---

## 2. Sparse Wiedemann Ladder Results (`b = 14..24`, `[pcc:unverified]`)

All runs executed deterministically from frozen [`SEEDS.json`](SEEDS.json) via `suite/examples/cubic_fiber_wiedemann_bench.rs`; raw summary in [`results-summary.json`](results-summary.json).

| Bits | Mean $M$ | $U_{\text{F}}$ / $U_{\text{T}}$ | `F/StdM` LA (w/4) | `F/StdM` Cold (w/4) | `T/StdM` LA (w/4) | `T/StdM` Cold (w/4) | `F/StdU` Cold (w/4) | `F/StdU` Rel (w/4) |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 14 | 47.2 | 31.5 / 28.0 | 0.989 (1/4) | 0.973 (1/4) | **0.508** (4/4) | **0.657** (4/4) | 1.760 (0/4) | 1.054 (1/4) |
| 16 | 74.2 | 49.5 / 44.0 | **0.558** (4/4) | **0.648** (4/4) | **0.490** (4/4) | **0.628** (4/4) | 1.220 (0/4) | 0.992 (3/4) |
| 18 | 117.0 | 78.0 / 68.0 | 0.798 (2/4) | 0.836 (2/4) | **0.445** (4/4) | **0.596** (4/4) | 1.431 (1/4) | 1.083 (1/4) |
| 20 | 189.0 | 126.0 / 110.0 | 0.797 (2/4) | 0.829 (2/4) | **0.544** (4/4) | **0.658** (4/4) | 1.409 (1/4) | **0.865** (4/4) |
| 22 | 300.0 | 200.0 / 172.0 | 1.450 (0/4) | 1.349 (0/4) | **0.534** (4/4) | **0.641** (4/4) | 1.726 (0/4) | **0.803** (4/4) |
| 24 | 465.0 | 310.0 / 267.0 | 1.435 (0/4) | 1.340 (0/4) | **0.624** (3/4) | **0.722** (3/4) | 2.010 (0/4) | **0.798** (4/4) |

### OLS Log-Log Exponents (`b = 14..24`, `[pcc:unverified]`)
- `Wiedemann_StandardM_LA_muls`: slope **`0.6498`** ($R^2 = 0.9999$)
- `Wiedemann_SecantTree_LA_muls`: slope **`0.6807`** ($R^2 = 0.9976$)
- `Wiedemann_CubicFiber_LA_muls`: slope **`0.7496`** ($R^2 = 0.9804$)
- `Wiedemann_CubicFiber_Cold_muls`: slope **`0.6906`** ($R^2 = 0.9863$)

---

## 3. Adaptive-$c$ Pareto Sweep (`CubicFiberIC`, `[pcc:unverified]`)

| Bits | $c$ | Mean $M$ | Mean $U$ | Peak Table Entries | Cold Total (muls) | Rel Collect (muls) | Wiedemann LA (muls) | Online Descent (muls) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | **1.2** | 42.0 | 28.0 | **1,726** | **67,459** | 17,063 | 30,961 | 223 |
| 16 | 1.5 | 53.2 | 35.5 | 2,784 | 136,317 | 20,044 | 81,728 | 171 |
| 16 | 2.0 | 69.0 | 46.0 | 4,696 | 136,091 | 23,363 | 72,738 | 198 |
| 16 | 2.5 | 86.2 | 57.5 | 7,364 | 248,023 | 29,788 | 152,680 | 195 |
| 18 | **1.2** | 67.5 | 45.0 | **4,509** | **158,075** | 35,301 | 74,400 | 305 |
| 18 | 1.5 | 84.0 | 56.0 | 7,008 | 246,958 | 38,739 | 135,931 | 293 |
| 18 | 2.0 | 112.5 | 75.0 | 12,600 | 443,211 | 53,715 | 272,895 | 312 |
| 18 | 2.5 | 140.2 | 93.5 | 19,626 | 637,769 | 65,583 | 409,543 | 266 |
| 20 | **1.2** | 113.2 | 75.5 | **12,732** | **618,259** | 86,834 | 394,621 | 544 |
| 20 | 1.5 | 141.0 | 94.0 | 19,785 | 1,001,450 | 90,160 | 703,759 | 449 |
| 20 | 2.0 | 187.5 | 125.0 | 35,034 | 1,111,627 | 101,072 | 747,441 | 408 |
| 20 | 2.5 | 233.2 | 155.5 | 54,255 | 2,021,896 | 122,798 | 1,487,701 | 385 |

---

## 4. Pre-Registered Prediction Audit (`PROTOCOL.md` §3)

| ID | Pre-Registered Prediction | Outcome | Evidence (`[pcc:unverified]`) |
|---|---|---|---|
| **W1** | 100% exact recovery on unit tests + all 24 curves (`b = 14..24`) and targets | **PASS** | 3/3 Wiedemann unit tests + 768/768 ladder solves + 384/384 Adaptive-$c$ solves pass with 0 failures. |
| **W2** | At $b \ge 18$, `F/StdM` LA `< 0.75` (100% of curves) and `T/StdM` LA `< 0.65` | **PASS (`SecantTree`), FAIL (`CubicFiber`)** | `CubicSecantTreeIC` hits `0.445`–`0.624` (`< 0.65` on 4/4 rungs, 15/16 curves at $b \ge 18$); `CubicFiberIC` fails at `b = 22, 24` (`1.450`, `1.435`) due to kernel-retry rounds at fixed `oversample = 8`. |
| **W3** | Sparse Wiedemann LA exponent in `[0.58, 0.76]` | **PASS** | `StandardM` `0.6498`, `SecantTree` `0.6807`, `CubicFiber` `0.7496` (all inside `[0.58, 0.76]`, matching $O(p^{2/3})$). |
| **W4** | Quantify Matched-$U$ baseline & cold-optimal $c^*$ | **COMPLETED** | Matched-$U$ `StandardCube3IC` beats `c = 2.0` `CubicFiberIC` in cold work (`1.22×`–`2.01×`) because $c = 1.2$ is unanimously cold-optimal (1.80×–2.80× cheaper than $c = 2.0$). |

---

## 5. Next Improvement to Try
Combine **Weight-$\le 2$ `CubicSecantTreeIC` + Sparse Wiedemann** at the newly discovered cold-optimal **$c = 1.2$** with adaptive oversampling (`oversample = ceil(0.08 * U) + 8`, eliminating kernel retries) and benchmark against Matched-$U$ `StandardCube3IC` at $c = 1.2$ up to `b = 26`.
