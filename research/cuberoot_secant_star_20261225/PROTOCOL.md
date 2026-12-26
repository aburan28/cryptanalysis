# Pre-Registered Protocol: Single-Hub Multi-Slope Weight-$\le 2$ Secant Star (`CubicSecantStarIC`) with Sparse Wiedemann & Adaptive Oversampling at $c = 1.2$ (`b = 14..26`)

**Date:** 2026-12-25  
**Branch:** `research/cuberoot-secant-star-20261225` (stacked on PR #3267)  
**PR:** `isogeny-labs/cryptanalysis#3461` (draft)  
**Standing:** Pre-registered protocol frozen before implementation runs (`[pcc:unverified]`). Public synthetic strictly ordinary prime-order toy curves only (`11` and `14..26` bits).

---

## 1. Novel Algebraic Construction (`CubicSecantStarIC`)

On any strictly ordinary short Weierstrass curve $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($p > 3$, $j \neq 0, 1728$, $\text{Aut}(E) = \{\pm 1\}$):
1. Pick a single hub point $P_0 = (x_0, y_0) \in E(\mathbb{F}_p)$ with unknown $z_0 = \log P_0$.
2. Scan slopes $\lambda = 0, 1, 2, \dots$: the secant line $Y - y_0 = \lambda(X - x_0)$ cuts $E$ in $P_0$ and two companions $(A_\lambda, B_\lambda)$ whose abscissae solve
   $$x^2 + (x_0 - \lambda^2) x + (x_0^2 + \lambda^2 x_0 - 2\lambda y_0 + a) = 0 \pmod p,$$
   with $y_i = y_0 + \lambda(x_i - x_0)$ and $P_0 + A_\lambda + B_\lambda = \mathcal{O}$ identically.
3. Whenever $\Delta_\lambda \neq 0$ is a QR mod $p$ and both abscissae are distinct and unused, admit $A_\lambda \mapsto z_j$ (weight 1) and $B_\lambda \mapsto -z_0 - z_j$ (**weight 2**).

### Structural Properties
- **Asymptotic $2.0\times$ unknown compression:** $M = 1 + 2K$ unsigned points ($2 + 4K$ signed points) in $U = 1 + K = (M + 1)/2$ unknowns, requiring zero nontrivial curve automorphisms.
- **Weight-$\le 2$ everywhere:** Every point has basis weight $\le 2$ (zero weight-3 fill-in).
- **$0.5$ square roots per point:** Each accepted slope produces 2 curve points from 1 quadratic-discriminant square root with zero wasted tree rejections (`fb_build` $\approx 2\times$ cheaper than `StandardCube3IC`).
- **Adaptive oversampling:** Setting `oversample = (U / 10).max(8)` eliminates the Round-2 Wiedemann retries observed at `b = 20, 24` in PR #3267.

---

## 2. Pre-Registered Predictions (`b = 14..26` at cold-optimal $c = 1.2$)

- **S1 (Correctness & Exhaustive Control):** 100% exact recovery on the 11-bit exhaustive control curve (`1,186/1,186` nonzero scalars) and all 28 ladder curves (`b = 14, 16, 18, 20, 22, 24, 26`, 4 curves/rung) × 4 arms (`CubicSecantStarIC`, `CubicFiberIC`, Matched-$M$ `StandardCube3IC`, Matched-$U$ `StandardCube3IC`) `[pcc:unverified]`.
- **S2 (Round-1 Convergence via Adaptive Oversampling):** Mean Wiedemann rounds `<= 1.05` across all 7 rungs `b = 14..26` for `CubicSecantStarIC` `[pcc:unverified]`.
- **S3 (Dominant LA & Cold Reduction vs Matched-$M$ `StandardCube3IC` at $c = 1.2$):** `CubicSecantStarIC / StdM` achieves LA gmean `< 0.45` (theoretical $(1/2)^2 \cdot (4/3) \approx 0.333$) and Cold gmean `< 0.60` on **100% of curves at $b \ge 18$** (`20/20` curves), strictly improving on `CubicFiberIC` (`U = 2/3 M`) `[pcc:unverified]`.
- **S4 (Matched-$U$ Comparison at Cold-Optimal $c = 1.2$):** Test whether `CubicSecantStarIC` ($M = 2U - 1$) beats **Matched-$U$ `StandardCube3IC`** ($M_{\text{std}} = U$) in total cold work at $c = 1.2$ (where `StandardCube3IC` has $c_{\text{eff}} = 0.6$, incurring $8\times$ lower 3-summand hit rate in `rel_collect`!) `[pcc:unverified]`.
- **S5 (True $O(p^{2/3})$ Scaling to `b = 26`):** Empirical OLS log-log slope of `CubicSecantStarIC` LA and Cold work across `b = 14..26` lies in `[0.58, 0.74]` with $R^2 > 0.99$ `[pcc:unverified]`.
