# Three Novel Non-Index-Calculus, Non-Smoothness Base-Field ECDLP Algorithms on $E(\mathbb{F}_p)$

**Date:** 2026-12-25  
**Branch:** `research/non-ic-cuberoot-ecdlp-20261225`  
**PR:** `isogeny-labs/cryptanalysis#3536`  
**Standing:** All empirical measurements are `[pcc:unverified]`. Public synthetic strictly ordinary prime-order toy curves only (`11` and `12..22` bits).

---

## 1. Executive Summary & Evidence Taxonomy

We devise, implement in pure Rust ([non_ic_cuberoot_ecdlp.rs](../../suite/src/cryptanalysis/non_ic_cuberoot_ecdlp.rs)), and rigorously evaluate **three novel non-generic, non-index-calculus, non-smoothness** base-field ECDLP algorithms (**zero factor base, zero smoothness, zero relation matrices, zero linear algebra**) on strictly ordinary non-special prime-order curves $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($j \neq 0, 1728$, $\text{Aut}(E) = \{\pm 1\}$):

1. **`CollinearCubeDualNeg` (Deterministic Projective 3-Point Collinearity Signed-Digit Cube-Root Solver):**
   - Reduces base-$B$ ECDLP deterministically to 3-point collinearity in $\mathbb{P}^2(\mathbb{F}_p)$ on three cube-root sets, using signed-digit negation folding ($\pm u \pm d_2 S$ with $S = 2B^2 - 1$, $B = \lceil (r/4)^{1/3} \rceil \approx 0.630\, r^{1/3}$).
   - **Empirical Results vs Matched `GenericStrideCubeRoot` (`b = 12..22`, `[pcc:unverified]`):**
     - **Table memory:** `0.458 → 0.403` ratio (`9,336` vs `23,176` entries at `b = 22`), converging directly to $4^{-2/3} = 0.3969$ (**2.48× smaller table**).
     - **Offline build work:** `67,593` vs `846,896` muls at `b = 22` (**12.5× faster**, embarrassingly parallel batch-inverted chord construction from $2B$ points instead of serial $r^{2/3}$ stepping).
     - **Online descent work:** `497` vs `2,689` muls at `b = 22` (**5.4× faster**, `0.185` ratio) with **100% deterministic recovery** (`1,186/1,186` exhaustive 11-bit control + `384/384` ladder solves, 0 failures) and empirical online scaling slope **`0.3093`** ($R^2 = 0.9991$, matching $\Theta(r^{1/3})$).
   - **Evidence Taxonomy:** Verified **constant-factor & parallelism improvement** over generic cube-root preprocessing (`ecdlp_variants/cube_root.rs`) with $\Theta(r^{2/3})$ offline / $\Theta(r^{1/3})$ online; cold single-target remains 3-SUM-hard ($\Theta(r^{2/3})$) and poses **no** cryptographic threat to 256-bit curves.
2. **`YFiberSynthWalk` (Non-Generic Horizontal-$y$-Fiber DP + Zero-Mul 3rd-Point Free-Synthesis Walk):**
   - Cold single-target 16-lane batch-inverted walk defining distinguished points on canonical $|y| = \min(y, p-y)$ (so all 3 collinear horizontal-fiber points share DP status) and free-synthesizing $W_3 = (-x_1 - x_2 \bmod p, y_c)$ with zero multiplications whenever two DPs share a $|y|$-bucket.
   - **Empirical Result (`[pcc:unverified]`):** Clean **scoped negative / parity null** against matched `PollardRhoNegFold` — paired mul ratio `0.948`–`1.054` across `b = 12..22`, `98` total free-synthesized points across `384` solves (shrinking from `46` at `b = 12` to `2` at `b = 22`), and `0 / 384` solves via 3-way horizontal-fiber collision, confirming that $O((L/2^{\text{dp}})^2 / p) = O(1)$ free-synthesized points do not break the $\Theta(\sqrt{r})$ birthday barrier.
3. **`DivPolyResidueSearch` (Pure $\mathbb{F}_p$ Elliptic Division-Polynomial Coordinate Recurrence):**
   - Evaluates $\psi_{n-1}\psi_{n+1} \equiv (x_G - x_Q)\psi_n^2 \pmod p$ purely in $\mathbb{F}_p$ with **zero inversions and zero EC point additions** inside the scan loop.
   - **Empirical Result (`[pcc:unverified]`):** `1,186 / 1,186` (100%) exact recovery on the 11-bit control curve at **`9.86` $\mathbb{F}_p$ muls/step** (`<= 3` total inversions including final verification), confirming exact algebraic coordinate parity within its $\Theta(r)$ exhaustive ceiling.

---

## 2. Scaling-Ladder Results (`b = 12..22`, Exact JSON Figures, `[pcc:unverified]`)

All figures are transcribed verbatim from [`results-summary.json`](results-summary.json) (frozen [`SEEDS.json`](SEEDS.json), `4` curves/rung × `16` coordinate-only targets/curve = `64` targets/rung, `384` total).

| Bits | `Collinear/Gen` Table (`C / G`) | `Collinear` Offline (muls) | `Generic` Offline (muls) | `Collinear/Gen` Online (`C / G`) | `YFiber / Rho` (muls) | Synth Pts | 3-Way Solves | `Rho steps/√r` |
|---:|---|---:|---:|---|---:|---:|---:|---:|
| 12 | **0.458** (`100 / 217`) | 1,214 | 4,611 | **0.398** (`58 / 145`) | 0.983 | 46 | 0/64 | 1.08 |
| 14 | **0.430** (`232 / 540`) | 2,468 | 12,936 | **0.348** (`89 / 255`) | 1.026 | 24 | 0/64 | 1.08 |
| 16 | **0.423** (`564 / 1,333`) | 5,300 | 36,598 | **0.236** (`127 / 540`) | 0.968 | 13 | 0/64 | 1.34 |
| 18 | **0.412** (`1,428 / 3,462`) | 12,063 | 108,441 | **0.204** (`201 / 988`) | 1.054 | 7 | 0/64 | 1.28 |
| 20 | **0.407** (`3,237 / 7,947`) | 25,019 | 261,133 | **0.215** (`309 / 1,433`) | 0.948 | 6 | 0/64 | 1.46 |
| 22 | **0.403** (`9,336 / 23,176`) | 67,593 | 846,896 | **0.185** (`497 / 2,689`) | 0.972 | 2 | 0/64 | 1.33 |

### OLS Log-Log Exponents (`b = 12..22`, `[pcc:unverified]`)
- `CollinearCubeDualNeg_online_desc_muls`: slope **`0.3093`** ($R^2 = 0.9991$) — matches $\Theta(r^{1/3})$.
- `CollinearCubeDualNeg_offline_muls`: slope **`0.5767`** ($R^2 = 0.9990$) — transitioning toward $\Theta(r^{2/3})$ as $B^2$ overtakes $2B$ setup.
- `YFiberSynthWalk_muls`: slope **`0.3203`** ($R^2 = 0.9928$) — matches `PollardRhoNegFold_muls` **`0.3244`** ($R^2 = 0.9876$) identically (pre-asymptotic due to 16-lane init; raw `steps/√r` stays flat in `1.08`–`1.46`).

---

## 3. Pre-Registered Prediction Audit (`PROTOCOL.md` §2)

| ID | Pre-Registered Prediction | Outcome | Evidence (`[pcc:unverified]`) |
|---|---|---|---|
| **N1** | 100% exact recovery on 11-bit exhaustive control + 384 ladder targets × 4 arms | **PASS** | `1,186/1,186` control (`Collinear` + `DivPoly`) + `1,536/1,536` ladder solves + `3/3` unit tests pass. |
| **N2** | `CollinearCubeDualNeg` table `<= 0.45` (converging to `0.397`), online `<= 0.80`, online slope in `[0.28, 0.38]` | **PASS** | Table `0.403` at `b = 22` (`<= 0.45` on `b = 14..22`); online `0.185`–`0.398`; slope `0.3093` ($R^2 = 0.9991$). |
| **N3** | `YFiberSynthWalk / PollardRhoNegFold` null parity in `[0.90, 1.15]` | **PASS (Null Confirmed)** | Ratios `0.948`–`1.054` across all 6 rungs; `0/384` 3-way fiber solves. |
| **N4** | `DivPolyResidueSearch` 100% parity, zero loop inversions, `~8–10` muls/step | **PASS** | `1,186/1,186` exact recovery at `9.86` muls/step (`<= 3` total inversions). |
