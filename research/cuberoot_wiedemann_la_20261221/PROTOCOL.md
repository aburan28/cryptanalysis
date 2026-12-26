# Pre-Registered Protocol: Sparse Wiedemann $O(U^2) = O(p^{2/3})$ Linear Algebra, Matched-$U$ Baseline, and Adaptive-$c$ Frontier for `CubicFiberIC`

**Date:** 2026-12-21  
**Branch:** `research/cuberoot-wiedemann-la-20261221` (stacked on `research/cuberoot-base-ecdlp-20261220`, PR #3177)  
**Standing:** Pre-registered protocol frozen before any implementation or benchmark run (`[pcc:unverified]`). Public synthetic strictly ordinary prime-order toy curves only (`14..24` bits). `docs/ACTIVE.md` edit withheld because `conductor check --scope path:docs/ACTIVE.md` reports `block_conflict` (`T-14092` holds `write_exclusive`).

---

## 1. Research Questions

PR #3177 established that `CubicFiberIC` (Depth-1 Horizontal Cubic Fiber, $U = \frac{2}{3} M$) and Weight-$\le 2$ `CubicSecantTreeIC` ($U = \frac{4}{7} M$) win on 24/24 curves in cold work and relation collection against Matched-$M$ `StandardCube3IC` ($U = M$), **but** failed `P2` on linear algebra (`12/24` curve wins, high curve-to-curve variance `[0.414, 1.739]`) because incremental dense echelon elimination ($O(U^3)$) suffers fill-in on weight-2 compressed rows.

This follow-up study answers three concrete questions:
1. **Sparse Wiedemann Zero-Fill-In LA (`O(U^2) = O(p^{2/3})`):** Replacing incremental dense echelon with exact **Sparse Wiedemann** (Berlekamp–Massey over $\mathbb{F}_r$ on $B = D_1 A D_2$ with deterministic random diagonal preconditioners, solving $A x = b$ via $x = -c_0^{-1} \sum_{i=1}^{d} c_i B^{i-1} b$ in $O(\text{nnz} \cdot U)$ counted $\mathbb{F}_r$ multiplications, zero fill-in): does it eliminate the LA variance and achieve deterministic, consistent LA reductions for `CubicFiberIC` and `CubicSecantTreeIC` across `b = 14..24`?
2. **Matched-$U$ (Equal-Unknown) Baseline:** How does `CubicFiberIC` ($M = 1.5 U$ points, $U$ unknowns) compare against **Matched-$U$ `StandardCube3IC`** ($M_{\text{std}} = U$ points, $U$ unknowns — which has $(2/3)^2 = 4/9$ smaller pair-table memory/build, but $(3/2)^3 = 3.375\times$ lower 3-summand hit rate)?
3. **Adaptive-$c$ Pareto Frontier:** Across $c \in \{1.2, 1.5, 2.0, 2.5\}$ at $b \in \{16, 18, 20\}$, what is the empirical cold-optimal $c^*$ vs online-optimal $c$ and peak table memory?

---

## 2. Exact Semantics & Complete Cost Boundary

- **Curve Guard:** Same strictly ordinary non-special prime-order curve guard (`verify_ordinary_non_special`: $p > 3$ prime, $j \neq 0, 1728$, prime order $r$, non-anomalous, non-supersingular, MOV $> 20$).
- **Sparse Wiedemann Exactness:** Every solved unknown vector $z \in \mathbb{F}_r^U$ is checked on-curve via $[z_j]G == P_{\text{col\_rep}[j]}$ (charged in `la_cert_muls`), and every coordinate-only target $Q = (x_Q, y_Q)$ is checked via $[\hat{d}]G == Q$ (`eval_point`) `[pcc:unverified]`.
- **Complete `la_muls` Accounting:** Every $\mathbb{F}_r$ multiplication in sparse matvecs ($A v$, $D_1 v$, $D_2 v$), inner products, Berlekamp–Massey discrepancy/update loops, polynomial evaluation, and $\mathbb{F}_r$ inversions is counted deterministically in `la_muls` / `la_invs`.
- **Relation Collection for Square Sparse System:** Collect exactly $U$ linearly independent sparse rows (or $U + 4$ rows, projecting onto a $U \times U$ square subsystem $A_{\text{sq}} = P^T A$ via sparse random projection or taking the first $U$ independent rows — we test exact $U \times U$ square sparse collection using fast incremental pivot tracking OR $A^T D A$ normal equations of size $U \times U$ with $U + 6$ sparse rows so NO dense Gaussian elimination is ever executed!).
  - **Key design choice (100% zero-dense-elimination):** Collect $R = U + 8$ sparse relations (with column-targeted scanning so every unknown column appears at least once — zero dense echelon!). Form the symmetric-like square operator $M(v) = A^T (D (A v))$ (each application costs only $2 \cdot \text{nnz}(A) + R$ $\mathbb{F}_r$ muls, **zero matrix construction, zero fill-in!!**), and solve $A^T D A z = A^T D b$ using exact Berlekamp–Massey / Wiedemann over $\mathbb{F}_r$!

---

## 3. Pre-Registered Predictions & Falsifiers

- **W1 (Correctness):** 100% exact recovery on unit tests (random sparse systems, singular/overdetermined systems, $b = 14$ 4-arm agreement) and on all 24 ladder curves (`b = 14, 16, 18, 20, 22, 24`, 4 curves/rung) + all coordinate-only targets `[pcc:unverified]`.
- **W2 (Zero-Fill-In LA Reduction vs `StandardCube3IC` Matched-$M$):** Under Sparse Wiedemann ($A^T D A$), `CubicFiberIC / StandardCube3IC` LA op ratio is `< 0.75` on **100% of curves at $b \ge 18$** (eliminating the `12/24` dense-echelon regression), and Weight-$\le 2$ `CubicSecantTreeIC / StandardCube3IC` LA op ratio is `< 0.65` at $b \ge 18$ `[pcc:unverified]`.
- **W3 (True $O(U^2) = O(p^{2/3})$ LA Scaling):** Empirical OLS log-log slope of Sparse Wiedemann `la_muls` vs $r$ across `b = 14..24` lies in `[0.58, 0.76]` (matching $2/3 \approx 0.667$, strictly below dense echelon's $O(U^3) = O(p)$) `[pcc:unverified]`.
- **W4 (Matched-$U$ & Adaptive-$c$ Frontier):** Quantify `CubicFiberIC` vs Matched-$U$ `StandardCube3IC` ($M_{\text{std}} = U_{\text{fiber}}$) on total cold work, pair-table memory, and relation collection; identify the empirical cold-optimal $c^*$ across `{1.2, 1.5, 2.0, 2.5}` `[pcc:unverified]`.
