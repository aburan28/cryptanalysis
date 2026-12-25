# Pre-Registered Protocol: Non-Generic Horizontal-Cubic-Fiber & Secant-Tree Cube-Root Index Calculus on Prime-Field Elliptic Curves (`CubicFiberIC`)

**Date:** 2026-12-20  
**Branch:** `research/cuberoot-base-ecdlp-20261220`  
**PR:** `isogeny-labs/cryptanalysis#3177` (draft)  
**Standing:** Pre-registered protocol frozen before any implementation run or benchmark measurement (`[pcc:unverified]`). Public synthetic strictly ordinary prime-order toy curves only.

---

## 1. Research Question & Novelty

Can a **non-generic** algebraic structure that exists on **every** strictly ordinary prime-field elliptic curve $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($j \neq 0, 1728$, $\text{Aut}(E) = \{\pm 1\}$) — namely **Horizontal Cubic Fibers** ($Y = y_0$ cutting $E$ in three points $\{P_0, P_1, P_2\}$ with $P_0 + P_1 + P_2 = \mathcal{O}$ via the quadratic $x^2 + x_0 x + (x_0^2 + a) = 0$) and their **Depth-2 Secant-Tree** extension ($7$ points in $4$ unknowns) — compress the unknown space of a **cube-root ($M = \Theta(p^{1/3})$) 3-summand index calculus** solver without requiring nontrivial automorphisms ($\mu_4, \mu_6$), and what are its exact cold single-target ($N = 1$) and amortized multi-target ($N \gg p^{1/6}$) costs against matched standard 3-summand IC and matched negation-folded Pollard $\rho$?

### Why this is non-generic and novel
- **Non-generic:** Given $P_0 = (x_0, y_0) \in E(\mathbb{F}_p)$, computing its two horizontal fiber companions $P_1 = (x_1, y_0)$ and $P_2 = (x_2, y_0)$ via $x_{1,2} = \frac{-x_0 \pm \sqrt{-3x_0^2 - 4a}}{2} \pmod p$ uses the explicit cubic Weierstrass equation over $\mathbb{F}_p$. It is impossible in a generic black-box group.
- **Universal on strictly ordinary curves:** Unlike `prime_orbit_index_calculus.rs` (which gains $3\times$ compression only on $j = 0$ curves via $\mu_6$ and $2\times$ only on $j = 1728$ curves via $\mu_4$), Horizontal Cubic Fibers exist for $\approx 50\%$ of points on **every** curve $E/\mathbb{F}_p$, giving $3/2 = 1.5\times$ unknown compression (Depth-1) and $7/4 = 1.75\times$ unknown compression (Depth-2) even when $\text{Aut}(E) = \{\pm 1\}$.
- **Cube-root ($p^{1/3}$) in nature:** For 3-summand decomposition $R = \varepsilon_1 P_a + \varepsilon_2 P_b + \varepsilon_3 P_c$, the unique exponent balancing pair-table construction ($M^2$), relation collection ($U \cdot p / M^2 \sim p / M$), and sparse linear algebra ($U^2$) is $M = \Theta(p^{1/3})$, yielding $\Theta(p^{1/3})$ factor-base size, $\Theta(p^{1/3})$ online target descent per coordinate-only target $Q$, and $\Theta(p^{2/3})$ offline setup.

---

## 2. Relation Semantics & Curve Eligibility

1. **Curve Guard (`verify_ordinary_non_special`):** Every curve $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ must satisfy:
   - $p > 3$ prime;
   - $\Delta = -16(4a^3 + 27b^2) \not\equiv 0 \pmod p$;
   - $j(E) \not\equiv 0, 1728 \pmod p$ (i.e. $a \not\equiv 0$ and $b \not\equiv 0 \pmod p$);
   - Prime group order $r = \#E(\mathbb{F}_p)$ (cofactor $h = 1$), certified by exact point counting / Hasse-interval verification + deterministic primality test;
   - Non-anomalous ($r \neq p$) and non-supersingular ($t = p + 1 - r \not\equiv 0 \pmod p$);
   - MOV embedding degree $k_{\text{emb}} > 20$ (i.e. $p^k \not\equiv 1 \pmod r$ for $1 \le k \le 20$).
2. **Relation Semantics:**
   - Full-point signed 3-summand relations $[u_t]G = \varepsilon_a P_a + \varepsilon_b P_b + \varepsilon_c P_c$ ($\varepsilon_a, \varepsilon_b, \varepsilon_c \in \{\pm 1\}$), checked on-curve in $E(\mathbb{F}_p)$ before admission `[pcc:unverified]`.
   - Mapped canonically into the $U$-column unknown space over $\mathbb{F}_r$:
     - `CubicFiberIC` (Depth-1): $K$ disjoint fibers, $M = 3K$ points, $U = 2K$ unknowns; $P_{k,2} \mapsto -(P_{k,0} + P_{k,1})$.
     - `CubicSecantTreeIC` (Depth-2): $K$ disjoint 7-point trees (horizontal root fiber + two $\lambda = 1$ secant children), $M = 7K$ points, $U = 4K$ unknowns; each dependent point expands linearly into at most 3 unknowns.
     - `StandardCube3IC` (Baseline): $M$ disjoint points, $U = M$ unknowns.
   - Zero/self-cancelling rows (such as an internal fiber identity $P_{k,0} + P_{k,1} + P_{k,2} = \mathcal{O}$) are detected and discarded.
   - Every solved unknown $z_j \in \mathbb{F}_r$ is independently certified on-curve via $[z_j]G == P_j$ before any target query.
3. **Coordinate-Only Target Interface (`eval_point`):**
   - Online descent accepts `(E, G, x(Q), y(Q))` with zero access to the secret scalar $d$.
   - Every recovered scalar $\hat{d}$ is verified on-curve via $[\hat{d}]G == Q$.

---

## 3. Complete Cost Boundary

Every field addition, subtraction, multiplication, squaring, inversion (including all internal exponentiation/extended-GCD muls), Legendre symbol, Tonelli-Shanks square root, batch inversion, hash insertion, hash probe, and $\mathbb{F}_r$ linear-algebra operation is counted deterministically in `OpLedger` across all 5 phases:
1. `fb_build`: Factor-base construction (including rejected $x$-candidates, Legendre tests, curve lifts, fiber square roots, duplicate rejections).
2. `pair_table`: Canonical pair-sum table construction (batch Montgomery inversions, slope/chord arithmetic, hash inserts, peak table entries).
3. `rel_collect`: Relation collection (probe generation, batch inversions, pair-table lookups, on-curve sign verification, rejected/dependent rows).
4. `linear_algebra`: Exact $\mathbb{F}_r$ Gaussian elimination (pivoting, inversions, row eliminations) + column certification.
5. `online_descent`: Per-target coordinate-only descent + final verification $[d]G == Q$.

Headline scalar work metric: exact counted field multiplications (`mul_total = f_mul + f_sqr`, where every `inv`, `sqrt`, and `legendre` executes and charges its own real `f_mul` and `f_sqr` inside the counted field arithmetic — zero hidden work, zero double-counting) plus separate reporting of `la_ops` ($\mathbb{F}_r$ muls/invs), `hash_probes`, `peak_table_entries`, and wall-clock microseconds.

Cold single-target cost: `cold_total = fb_build + pair_table + rel_collect + linear_algebra + online_descent`.  
Amortized $N$-target cost per target: `amortized(N) = offline_total / N + mean_online_descent`.

---

## 4. Arms, Instances, and Paired A/B Design

- **Arm A (`CubicFiberIC`):** Depth-1 Horizontal-Cubic-Fiber 3-summand cube-root IC ($M = 3K \approx 2 p^{1/3}$, $U = 2K$).
- **Arm B (`CubicSecantTreeIC`):** Depth-2 Secant-Tree Cubic-Fiber 3-summand cube-root IC ($M = 7K \approx 2 p^{1/3}$, $U = 4K$).
- **Arm C (`StandardCube3IC`):** Matched non-fiber 3-summand cube-root IC ($M$ matched to Arm A, $U = M$).
- **Arm D (`PollardRhoNegFold`):** Matched same-arithmetic negation-folded distinguished-point Pollard $\rho$ (generic $\Theta(p^{1/2})$ baseline).

### Datasets (frozen in `SEEDS.json`)
1. **Exhaustive Control Curve:** 1 strictly ordinary prime-order curve ($b = 11$ bits), testing `eval_point(E, G, x(Q), y(Q))` across **all** $d \in \{1, \dots, r-1\}$.
2. **Exceptional-Branch Unit Suite:** Explicit tests for $\Delta_H = 0$ tangent fiber, $3x_0^2 + a = 0$ self-tangent fiber, $y_0 = 0$ 2-torsion rejection, duplicate abscissa rejection, hash bucket collision handling, internal-fiber zero-row rejection, 1-summand hit ($Q = \pm P_c$), 2-summand hit ($Q = P_a \pm P_b$), and wrong-sign rejection.
3. **Scaling Ladder:** 6 bit-size rungs $b \in \{12, 14, 16, 18, 20, 22\}$, 4 fresh strictly ordinary prime-order curves per rung (24 curves), 16 arbitrary coordinate-only out-of-base targets per curve (384 targets), paired identically across all 4 arms.

---

## 5. Pre-Registered Predictions, Falsifiers, and Evidence Taxonomy

- **P1 (Correctness):** 100% exact recovery on the exhaustive control curve and all 384 ladder targets across all 4 arms; all exceptional-branch tests pass.
- **P2 (Non-Generic Compression Gain vs `StandardCube3IC`):** At $b \ge 16$, `CubicFiberIC / StandardCube3IC` paired geometric-mean ratio is `< 0.60` on `linear_algebra` ops, `< 0.80` on `rel_collect` ops, and `< 0.95` on total cold `mul_total` (while keeping `online_descent` matched). Falsifier: if total cold ratio $\ge 1.0$ on $\ge 50\%$ of curves at $b \ge 18$, compression is offset by fiber-build or fill-in overhead.
- **P3 (Depth-2 vs Depth-1 Tradeoff):** `CubicSecantTreeIC` further lowers `linear_algebra` ops relative to `CubicFiberIC`, and we measure whether its higher root-finding rejection rate helps or hurts total cold cost.
- **P4 (Cube-Root Online Exponent & Honest Cold Gap to Pollard $\rho$):**
  - Empirical online scaling exponent $\hat{\beta}_{\text{online}} \in [0.25, 0.42]$ (consistent with $1/3$).
  - Empirical cold scaling exponent $\hat{\beta}_{\text{cold}} \in [0.58, 0.78]$ (consistent with $2/3$, strictly above Pollard $\rho$'s $1/2$).
  - Multi-target crossover $N^*(p)$ scales as $\Theta(p^{1/6})$ and is finite whenever online cost is below matched Pollard $\rho$ `[pcc:unverified]`.
- **Evidence Taxonomy:** Any gain of `CubicFiberIC` over `StandardCube3IC` is classified strictly as a **constant-factor non-generic IC improvement** (and **amortized multi-target cube-root online descent**); cold $N = 1$ does **not** beat Pollard $\rho$ asymptotically and makes **no** security claim against 256-bit curves.
