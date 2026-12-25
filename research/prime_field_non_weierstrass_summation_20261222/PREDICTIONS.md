# PREDICTIONS — NON-WEIERSTRASS-SUMMATION-MODELS-20261222

- **ID:** `NON-WEIERSTRASS-SUMMATION-MODELS-20261222`
- **Status:** Frozen (Commit 1). Do not edit after Commit 1.

## Pre-Registered Predictions

- **P1 (Exact 6-projection $S_3$ multidegree, monomial, Newton polytope & `SA-19` budget census):**
  - Every even degree-2 coordinate projection achieves exact multidegree `(2, 2, 2)` and 2D Newton area `4.0` (`2!A = 8`), never `< (2, 2, 2)`:
    - Short Weierstrass $x$ (generic $a_W, b_W \neq 0$): multidegree `(2, 2, 2)`, total degree `4`, `13` monomials (`10` at $b_W = 0$), normalized 3D Newton volume $3!V = 28$ (`16` at $b_W = 0$), degree sequence `[2, 3, 4]`, budget $w = 9$ (reach $1/9 \approx 0.1111$).
    - Montgomery $x$: multidegree `(2, 2, 2)`, total degree `4`, `11` monomials, normalized 3D Newton volume $3!V = 16$, degree sequence `[2, 3, 4]`, budget $w = 9$ (reach $1/9 \approx 0.1111$).
    - Twisted Edwards $y$: multidegree `(2, 2, 2)`, total degree `6`, `9` monomials, normalized 3D Newton volume $3!V = 48$, degree sequence `[2, 2, 4]`, budget $w = 8$ (reach $1/8 = 0.1250$).
  - Odd degree-2 and higher-degree projections inflate multidegree and budget sharply:
    - Jacobi Quartic $u$ (odd $\deg 2$): multidegree `(4, 4, 4)`, total degree `12`, `11` monomials, $3!V = 128$, degree sequence `[4, 6, 8]`, budget $w = 18$ (reach $1/18 \approx 0.0556$).
    - Jacobi Quartic $v$ (even $\deg 4$): multidegree `(8, 8, 8)`, total degree `24`, `141` monomials, $3!V = 2304$, degree sequence `[10, 10, 10, 12, 12, 12, 14, 14, 16]`, budget $w = 110$ (reach $1/110 \approx 0.0091$).
    - Hesse Cubic $u = X/Z$ (3-torsion $\deg 3$): multidegree `(9, 9, 9)`, total degree `18`, `88` monomials, $3!V = 2916$, degree sequence `[8, 9, 10, 11, 12, 13, 14, 15, 16, 18]`, budget $w = 126$ (reach $1/126 \approx 0.0079$).
  - Confidence: `0.99`.

- **P2 (Exact birational isomorphism invariance across `E_Ed <-> E_Mont <-> E_W`):**
  - `100%` round-trip bijection, group-law homomorphism agreement, and `[x]G == Q` discrete-log equivalence across all four prime-subgroup `4 | #E(F_p)` curves (`16, 18, 20, 22` bits) on Stream A and Stream A'.
  - Confidence: `0.99`.

- **P3 (Small-root LLL reach $\beta^*$: Edwards `1/8` beats Weierstrass/Montgomery `1/9`, yet every model stays strictly `< 1/2`):**
  - In the bivariate 4D `SA-19` form lattice on the 62-bit small-coefficient birational triple, Twisted Edwards $y$ achieves empirical 50%-crossing reach $\beta^* \in [0.120, 0.130]$ (matching $1/8 = 0.1250$), strictly exceeding Weierstrass $x$ and Montgomery $x$ with $\beta^* \in [0.108, 0.118]$ (matching $1/9 \approx 0.1111$) by $\Delta \beta^* \approx +0.011..0.015$.
  - In univariate Howgrave-Graham shift lattices (`m = 2, t_shift = 1, dim = 5`), Weierstrass $x$, Montgomery $x$, and Twisted Edwards $y$ share the identical quadratic cliff ($\ge 95\%$ recovery at $\beta \le 0.35$, sharp drop above $\beta_{\max} = 0.40$, `< 40%` recovery and `0%` Howgrave-Graham norm pass at $\beta = 0.50$), while Jacobi Quartic $u$ ($d_f = 4$) collapses already by $\beta = 0.25$. **No model reaches $\beta^* \ge 0.50$.**
  - Confidence: `0.99`.

- **P4 (Cold blind ECDLP across `16, 18, 20, 22` bits & falsifier outcome):**
  - `edwards_m5_ic`, `montgomery_m5_ic`, and `weierstrass_m5_ic` solve `100%` of blind instances on the identical birationally mapped pure-IC factor base ($|\mathcal{B}| + |\mathcal{T}_2| < 0.45 \sqrt{r}$) and differ by at most a bounded constant factor ($\le 2.5\times$ in cold `ops30`), confirming presentation invariance up to a small coordinate constant.
  - `edwards_coppersmith_s3` incurs orders-of-magnitude higher cold `ops30` and wall `ns/solve` than direct native `edwards_m5_ic` due to per-pair $3 \times 3$ LLL overhead.
  - All four algebraic/lattice arms lose to `cyclefree_pollard_rho` at `20` and `22` bits by $> 10\times$ in both cold `ops30` and cold wall `ns/solve` across both Stream A and Stream A'. Thus `FALSIFIER-NON-WEIERSTRASS-SUB-RHO` is **REFUTED**.
  - Confidence: `0.99`.
