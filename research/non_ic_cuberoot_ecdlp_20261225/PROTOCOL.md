# Pre-Registered Protocol: Three Novel Non-Index-Calculus, Non-Smoothness Base-Field ECDLP Algorithms on $E(\mathbb{F}_p)$

**Date:** 2026-12-25  
**Branch:** `research/non-ic-cuberoot-ecdlp-20261225`  
**PR:** `isogeny-labs/cryptanalysis#3536` (draft)  
**Standing:** Pre-registered protocol frozen before implementation runs (`[pcc:unverified]`). Public synthetic strictly ordinary prime-order toy curves only (`11` and `12..22` bits).

---

## 1. Strict Non-Index-Calculus Scope

Every algorithm in this study uses **ZERO factor base, ZERO smoothness, ZERO relation matrices, and ZERO linear algebra**. All targets are arbitrary coordinate-only points $Q = (x_Q, y_Q)$ on strictly ordinary non-special prime-order curves $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($p > 3$, $j \neq 0, 1728$, $\text{Aut}(E) = \{\pm 1\}$, non-anomalous, non-supersingular, MOV $> 20$).

### The Three Novel Non-Generic, Non-Index-Calculus Algorithms
1. **`CollinearCubeDual` & Signed-Digit `CollinearCubeDualNeg` (Deterministic Projective 3-Point Collinearity Cube-Root Solver):**
   - Reduces base-$B$ ECDLP $d = d_0 + d_1 B + d_2 B^2$ deterministically to **3-Point Collinearity in $\mathbb{P}^2(\mathbb{F}_p)$** on three cube-root sets ($\mathcal{A}, \mathcal{B}, \mathcal{C}_Q$ of size $B$).
   - **Signed-digit negation-folded variant (`CollinearCubeDualNeg`):** Exploits both $\pm u$ and $\pm d_2 S$ (where $S = 2 B^2 - 1$, $B = \lceil (r / 4)^{1/3} \rceil \approx 0.630\, r^{1/3}$), covering the entire group $\mathbb{Z}/r\mathbb{Z}$ with:
     - **Offline table:** $B^2 \approx 0.397\, r^{2/3}$ entries (**2.52× smaller** than generic stride cube-root $r^{2/3}$), built embarrassingly in parallel via batch Montgomery inversion from just $2 B$ base points.
     - **Online descent:** Guaranteed deterministic recovery in $\le B \approx 0.630\, r^{1/3}$ steps (**1.59× fewer** than generic $r^{1/3}$), sharing 1 batch-inverted `inv_dx` for both $Q \pm [d_2 S]G$ branches, **0% failure rate**, **zero LA**, **zero factor base**.
   - **Exact cold-cost obstruction:** Finding a collinear triple in $\mathcal{A} \times \mathcal{B} \times \mathcal{C}_Q$ cold is an instance of 3-Point Collinearity in $\mathbb{P}^2(\mathbb{F}_p)$ (3-SUM-hard, $\Theta(B^2) = \Theta(r^{2/3})$ cold).
2. **`YFiberSynthWalk` (Non-Generic Horizontal-$y$-Fiber DP + Zero-Mul 3rd-Point Free-Synthesis Walk):**
   - Cold single-target walk (same 16-lane batch-inverted Teske walk as calibrated `PollardRhoNegFold`) that defines distinguished points on canonical $|y| = \min(y, p-y)$ so all 3 collinear horizontal-fiber points share DP status.
   - Whenever two walk DPs $W_1 = (x_1, y_c), W_2 = (x_2, y_c)$ ($x_1 \neq x_2$) share a $|y|$-bucket, immediately **free-synthesizes** the 3rd collinear point $W_3 = (-x_1 - x_2 \bmod p, y_c)$ with **zero field multiplications, zero inversions, and zero group additions**, checking for an instant 3-way collinear collision $W_1 + W_2 + W_3 = \mathcal{O}$ and inserting $W_3$ into the $x$-table.
3. **`DivPolyResidueSearch` (Pure $\mathbb{F}_p$ Elliptic Division-Polynomial Coordinate Recurrence):**
   - Evaluates $x([n]G) == x_Q$ purely in $\mathbb{F}_p$ via the division-polynomial recurrence $\psi_n(G)$ and the inversion-free projective identity $\psi_{n-1}\psi_{n+1} \equiv (x_G - x_Q)\psi_n^2 \pmod p$ (**zero EC point additions, zero inversions** inside the scan loop).

### Baselines
- **`GenericStrideCubeRoot`:** Standard generic cube-root stride table ($S = \lceil r^{2/3} \rceil$ offline, $s = \lceil r^{1/3} \rceil$ online, matching `ecdlp_variants/cube_root.rs` in our counted `OpLedger`).
- **`PollardRhoNegFold`:** Calibrated 16-lane batch-inverted negation-folded Teske Pollard $\rho$ (`steps / sqrt(r) ≈ 1.0–1.5`).

---

## 2. Pre-Registered Predictions & Falsifiers

- **N1 (Exhaustive Correctness):** 100% exact recovery on the 11-bit exhaustive control curve (`1,186/1,186` nonzero scalars) for `CollinearCubeDualNeg` and `DivPolyResidueSearch`, plus 100% exact recovery across all 24 ladder curves (`b = 12..22`, 4 curves/rung, 16 arbitrary targets/curve = 384 targets × 4 arms) `[pcc:unverified]`.
- **N2 (`CollinearCubeDualNeg` vs `GenericStrideCubeRoot`):** `CollinearCubeDualNeg` cuts offline table memory by `~2.52×` (`<= 0.45` ratio) and online mul-equivalents by `>= 1.25×` (`<= 0.80` ratio) while maintaining 100% deterministic $\Theta(r^{1/3})$ online scaling (slope in `[0.28, 0.38]`) `[pcc:unverified]`.
- **N3 (`YFiberSynthWalk` vs `PollardRhoNegFold` — Honest Falsifiable Test):** Measures exact free-synthesized points, 3-way horizontal-fiber solves, and paired mul ratio `YFiberSynthWalk / PollardRhoNegFold` across `b = 12..22`. Pre-registered expectation: because $O(L^2 / p) = O(1)$ free-synthesized points occur before the $O(\sqrt{p})$ birthday threshold, `YFiberSynthWalk` will be a **null / parity result** (`ratio in [0.90, 1.15]`), confirming honestly that horizontal-fiber synthesis does not break $\Theta(\sqrt{p})$ `[pcc:unverified]`.
- **N4 (`DivPolyResidueSearch` Per-Step Algebraic Cost):** Verifies 100% exact parity with $x([n]G)$ using zero inversions/point additions, measuring its exact $\mathbb{F}_p$ mul cost per scalar (`~8 muls/step`) and confirming its $\Theta(r)$ exhaustive scan ceiling against Pollard $\rho$ `[pcc:unverified]`.
