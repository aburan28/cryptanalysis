# Protocol: LANGE-WINTERHOF-INTERP-BOUND-20261223

## 1. Objective & Lead Scope (`LEAD-EXO-lange-winterhof-interpolation` & `LEAD-EXO-low-degree-algebraic-query-bound`)

Execute a preregistered, three-panel empirical and core Lean 4 formal study resolving two linked prime-field ECDLP exotic leads:

1. **`LEAD-EXO-lange-winterhof-interpolation`** (`open_blocked`, `best_measured: null`): Record and formally prove the exact Lange–Winterhof polynomial-interpolation degree lower bounds for the elliptic-curve discrete logarithm (ECDL: T. Lange & A. Winterhof, *"Polynomial Interpolation of the Elliptic Curve and XTR Discrete Logarithm"*, COCOON 2002, LNCS 2387, pp. 137–143) and elliptic-curve Diffie–Hellman map (ECDH: T. Lange & A. Winterhof, *"Interpolation of the Elliptic Curve Diffie-Hellman Mapping"*, AAECC 2003, LNCS 2643, pp. 51–60, doi `10.1007/3-540-44828-4_7`), and audit exact minimum interpolating degrees `d_min(S)` and monomial sparsities `t_min(S)` across full and partial subsets of ordinary prime-order elliptic curves $E/\mathbb{F}_p$ ($N = \#E(\mathbb{F}_p)$ prime, $j(E) \notin \{0, 1728\}$).
2. **`LEAD-EXO-low-degree-algebraic-query-bound`** (`open_next_step`): Directly execute the lead's `next_action` — test empirically for any degree-$D$ coordinate statistic ($D \in \{1, 2, 3, 4, 6, 8\}$) with bias exceeding the Bombieri–Weil floor $D / \sqrt{N}$ up to $2^{20}\text{--}2^{22}$ (excluding trivial $P \leftrightarrow -P$ negation symmetry) across both single-point coordinates $(x([k]P), y([k]P))$ and adaptive linear-combination 4-tuples $((a_i + b_i k)P)_{i=1}^4$, complemented by formal Lean 4 query-composition bounds.

All empirical claims remain strictly `toy`, `heuristic`, `model-bound`, and `novelty-unverified`, scoped exclusively to the implemented curves, degrees, and solvers (`10b..22b`), with zero ECDLP breakthrough claims.

## 2. Three-Panel Experimental Design

### Panel 1 — Exact Lange–Winterhof Subset-Interpolation Degree & Sparsity Audit (`10b..16b`, `48` Curves)
- **Corpus:** `4` bit-rungs $b \in \{10, 12, 14, 16\} \times 12$ certified ordinary prime-order short-Weierstrass curves $E/\mathbb{F}_p$ (`6` Stream A + `6` Stream A' via domain-separated `SplitMix64`) = **`48` curves** (`>= 40`). On each curve, $N = \#E(\mathbb{F}_p)$ is prime ($N \ne p$, $j(E) \notin \{0, 1728\}$), giving $M = (N - 1)/2$ distinct $x$-coordinates for $k \in \{1, \dots, M\}$.
- **Subset Omission Ladder:** Randomly permute the $M$ domain pairs with a frozen curve-keyed seed and take nested subsets $S$ of size $|S| = M - s$ for `6` omission counts $s \in \{0, 1, 2, 4, 8, \lfloor M/10 \rfloor\}$ (`48 × 6 = 288` curve-subset cells).
- **Maps Interpolated Exactly over $\mathbb{F}_p$ (Exact Minimum Degree `d_min(S)` & Exact Monomial Sparsity `t_min(S)`):**
  1. **`ecdl_univariate_x`:** $x([k]P) \mapsto k \pmod p$ on the sign-chosen half $k \in \{1, \dots, M\}$ ($|S| = M - s$).
  2. **`ecdl_bivariate_g0_g1`:** Full-point bivariate map $(x([k]P), y([k]P)) \mapsto k \pmod p$ on symmetric subsets $\pm S \subseteq E(\mathbb{F}_p)^\#$ ($2|S|$ affine points), reduced uniquely modulo $y^2 - (x^3 + ax + b)$ to $g_0(x) + y \cdot g_1(x)$; records both $(\deg g_0, t(g_0))$ (theoretically constant $N/2 \bmod p$, $\deg g_0 = 0$) and $(\deg g_1, t(g_1))$ for $g_1(x_k) = (2k - N)/(2 y_k) \bmod p$.
  3. **`ecdh_square_x`:** ECDH square map $x([k]P) \mapsto x([k^2]P)$ on $S$ (well-defined independent of sign since $x([-k]P) = x([k]P)$ and $x([(-k)^2]P) = x([k^2]P)$).
  4. **`planted_lowdeg_posctrl` (Positive Control):** Degree-`4` polynomial $f_{\mathrm{plant}}(x) = c_0 + c_1 x + c_2 x^2 + c_3 x^3 + c_4 x^4$ ($c_4 \ne 0 \bmod p$) evaluated on the identical nodes $S$; must recover exact `d_min(S) == 4` and `t_min(S) <= 5` on **`288 / 288` (`100.0%`)** cells.
  5. **`rand_perm_null` (Structure-Free Negative Control):** Uniform random permutation of $\{1, \dots, M\}$ on the identical $x$-nodes $S$.
- **Lange–Winterhof Barrier Checks:** Every real ECDL/ECDH cell is checked against the duplication-shift lower bound `d_min(S) >= floor((M - 2s - 1) / 4)` (and full-ceiling ratio `d_min(S) / (|S| - 1)` and sparsity fraction `t_min(S) / |S|` compared against `rand_perm_null`).

### Panel 2 — Adaptive Degree-`D` Coordinate-Test Bias Audit (`16b..22b`, `D in {1, 2, 3, 4, 6, 8}`)
- **Corpus:** `22` certified ordinary prime-order curves across `4` rungs: `6` curves each at `16b, 18b, 20b` (`3` Stream A + `3` Stream A') and `4` curves at `22b` (`2` Stream A + `2` Stream A'), audited **exhaustively** over the full group (zero Monte Carlo sampling noise!).
- **Degrees & Non-Trivial Coordinate-Test Families (`22 × 6 × 7 = 924` Exhaustive Ordinary Tests):** For each $D \in \{1, 2, 3, 4, 6, 8\}$, draw non-degenerate deterministic degree-$D$ polynomials $F_D(x, y)$ (single point) and $G_D(x_1, y_1, \dots, x_4, y_4)$ (adaptive 4-tuple $R_i(k) = (a_i + b_i k)P$ with distinct $a_i \not\equiv 0 \pmod N$ and $b_i \in \{1, 2, 3, 5\}$), excluding trivial $P \leftrightarrow -P$ negation cancellation by evaluating:
  1. `single_leg_half`: $\left|\frac{1}{M}\sum_{k=1}^{M} \left(\frac{F_D(x_k, y_k)}{p}\right)\right|$ (sign-fixed half $k \in \{1..M\}$);
  2. `single_leg_lsb`: $\left|\frac{1}{M}\sum_{k=1}^{M} (-1)^k \left(\frac{F_D(x_k, y_k)}{p}\right)\right|$;
  3. `single_thresh_lsb`: $\left|\frac{1}{M}\sum_{k=1}^{M} (-1)^k (2 \cdot \mathbf{1}[F_D(x_k, y_k) < p/2] - 1)\right|$;
  4. `single_leg_qrk`: $\left|\frac{1}{M}\sum_{k=1}^{M} \left(\frac{k}{N}\right) \left(\frac{F_D(x_k, y_k)}{p}\right)\right|$;
  5. `tuple4_leg_mean`: $\left|\frac{1}{|I|}\sum_{k \in I} \left(\frac{G_D(R_1(k)..R_4(k))}{p}\right)\right|$ over $I = \{k \in [1, N-1] : \forall i,\, R_i(k) \ne \mathcal{O}\}$;
  6. `tuple4_leg_lsb`: $\left|\frac{1}{|I|}\sum_{k \in I} (-1)^k \left(\frac{G_D(R_1(k)..R_4(k))}{p}\right)\right|$;
  7. `tuple4_thresh_lsb`: $\left|\frac{1}{|I|}\sum_{k \in I} (-1)^k (2 \cdot \mathbf{1}[G_D(R_1(k)..R_4(k)) < p/2] - 1)\right|$.
- **Weil Envelope & Planted Algebraic-Bias Positive Controls:**
  - Compare every ordinary bias against the Bonferroni-adjusted Weil envelope $C_{\mathrm{Bonf}} \cdot D / \sqrt{N}$ with $C_{\mathrm{Bonf}} = 5.0$ (covering `924` tests at family-wise $\alpha < 6 \times 10^{-4}$), recording both $\rho_{\mathrm{Weil}} = \mathrm{bias} / (D / \sqrt{N})$ and $z = \mathrm{bias} \cdot \sqrt{n_{\mathrm{eff}}}$.
  - **`posctrl_cofactor2_legendre` (`4` curves, `16b..22b`):** Real short-Weierstrass curves $E_2 / \mathbb{F}_p$ of order $2 N_0$ with rational 2-torsion point $(e_1, 0)$ and full-order generator $P_2 \notin 2 E_2(\mathbb{F}_p)$, testing the genuine 2-descent Kummer coordinate predicate $\left(\frac{(x([k]P_2) - e_1) \cdot h(x)^2}{p}\right)$ against $(-1)^k$ (`D in {1, 3}`).
  - **`posctrl_planted_poly_mask` (`4` rungs × `6` degrees = `24` cells):** Planted degree-$D$ quadratic-residue mask ($H_{D/2}(x, y)^2$ for even $D \in \{2, 4, 6, 8\}$; cofactor-2 $(x - e_1) H_{(D-1)/2}(x)^2$ for odd $D \in \{1, 3\}$); require **`24 / 24` (`100.0%`)** cells to exceed both $z > 10.0$ and $\rho_{\mathrm{Weil}} > 5.0$.

### Panel 3 — Cold Interpolation/Algebraic-Query ECDLP Cost vs `W = 16` Pollard Rho (`12b..18b`, `32` Instances)
- **Corpus:** `4` bit-rungs $b \in \{12, 14, 16, 18\} \times 8$ certified ordinary prime-order instances (`4` Stream A + `4` Stream A') = **`32` instances**, `100%` uncensored.
- **Arms & Exact Cost Accounting (`ops30 = mul + sqr + 30 * inv`, sensitivity `ops10 = mul + sqr + 10 * inv`, and cold wall `ms`):**
  1. `ecdl_bivariate_interp_solver`: Cold full Lagrange/barycentric interpolation of $g_0(x) + y g_1(x)$ on all $M = (N-1)/2$ affine pairs of $E(\mathbb{F}_p)$, target evaluation at $Q = (x_Q, y_Q)$, and external verification `[k_rec]P == Q`.
  2. `ecdh_square_interp_solver`: Cold full Lagrange/barycentric interpolation of $f_{\mathrm{ECDH}}: x([k]P) \mapsto x([k^2]P)$ on all $M$ pairs, target evaluation at $x(Q)$, and external verification `f_ecdh(x(Q)) == x([k*]Q)`.
  3. `bsgs_plain`: Cold Montgomery-batched Baby-Step Giant-Step ($m = \lceil \sqrt{N} \rceil$) with `[k_rec]P == Q` verification.
  4. `cyclefree_pollard_rho_w16`: Cold `W = 16` Montgomery-batched negation-canonicalized cycle-free Pollard $\rho$ (`16`-branch adding walk, deterministic cycle-escape perturbation) with `[k_rec]P == Q` verification.
  5. `cyclefree_pollard_rho_aa`: Disjoint-seed A/A calibration control for `cyclefree_pollard_rho_w16`.

## 3. Core Zero-Dependency Lean 4 Formalization (`lean/LangeWinterhofInterpBound.lean`)

Proved in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only):
1. Polynomial evaluation, degree, synthetic division by $(X - r)$, remainder theorem, and exact **root-counting theorem** (`roots_card_le_deg`) over any abstract field `K`.
2. **Master Rational-Shift Cleared-Polynomial Degree Bound** (`deg(clearedShift P Q f c b) <= max(deg P, deg Q + 1) * deg f`) and **Lange–Winterhof Duplication-Shift Lower Bound** (`deg P_2 <= 4, deg Q_2 <= 3 => 4 * deg f >= M - 2s - 1`).
3. **Additive-Shift (`P -> P + G`) Degree Bound** (`deg P_G <= 2, deg Q_G <= 1 => 2 * deg f >= M - 2s - 2`, plus `deg Q_G <= 2` variant) and **Telescoping Non-Vanishing Theorem** over `ZMod p` when `gcd(N, p) = 1` (`p` does not divide `N`).
4. **Bivariate `(x, y)` Normal-Form Reduction** modulo $y^2 - (x^3 + ax + b)$ to $g_0(x) + y g_1(x)$ (evaluation invariance, uniqueness on non-2-torsion pairs, symmetric ECDL constant-even-part $g_0 = N/2$, and norm degree bound extending Lange–Winterhof to bivariate interpolants).
5. **ECDH Square-Map Degree Lower Bound** (`16 * deg f >= |Z|`) and **Adaptive Tuple Degree-`D` Query Bound** (composition degree `<= O(D * r^2)` along an `r`-tuple trace and `T = Omega(sqrt(N) / D)` query lower bound, plus `Omega(N^2)` / `Omega(N)` vs `O(sqrt(N))` Pollard-$\rho$ dominance).

## 4. Frozen Decision & Falsification Rules

- **Instrument Validity Gate (Invalidation if violated):**
  1. `288 / 288` (`100.0%`) exact `d_min == 4` and `t_min <= 5` recovery on Panel 1 `planted_lowdeg_posctrl`;
  2. `24 / 24` (`100.0%`) detection (`z > 10.0` and `rho_Weil > 5.0`) on Panel 2 `posctrl_planted_poly_mask` & `posctrl_cofactor2_legendre`;
  3. `100.0%` (`32 / 32` per arm, `0` wrong answers) external `[k_rec]P == Q` verification on Panel 3 `ecdl_bivariate_interp_solver`, `bsgs_plain`, `cyclefree_pollard_rho_w16`, and `cyclefree_pollard_rho_aa`, plus `32 / 32` `f_ecdh(x(Q)) == x([k*]Q)` on `ecdh_square_interp_solver`;
  4. `cyclefree_pollard_rho_w16 / cyclefree_pollard_rho_aa` pooled median `ops30` ratio 95% bootstrap CI containing `1.00`;
  5. `>= 24` Lean 4 theorems with `0 sorry` and standard axioms only.
- **Closure vs Reopen Rule:**
  - **`LANGE-WINTERHOF-AND-LOWDEG-QUERY-BARRIERS-CONFIRMED`** (closes `LEAD-EXO-lange-winterhof-interpolation` as `closed_known` / theorem-backed obstruction and advances `LEAD-EXO-low-degree-algebraic-query-bound` with empirical `2^20..2^22` + adaptive-tuple closure, toy scope): Triggered iff (a) `100%` (`288/288`) of Panel 1 ECDL univariate, bivariate $g_1$, and ECDH subsets satisfy `d_min(S) >= floor((M - 2s - 1)/4)` with median `d_min / (|S| - 1) >= 0.99` and zero sparse escape (`t_min / |S| >= 0.95`), (b) `0 / 924` Panel 2 ordinary prime-order statistics exceed the Bonferroni-adjusted Weil envelope `5.0 * D / sqrt(N)`, and (c) Panel 3 interpolation solvers scale with OLS exponent lower 95% CI `alpha_lo > 1.75` (`Omega(N^2)`) vs `rho_w16` `alpha in [0.42, 0.58]`, strictly losing to `rho_w16` at every rung `12b..18b`.
  - **`LOW-DEGREE-OR-BIAS-ESCAPE-REOPEN`:** Triggered if any ordinary prime-order curve breaks the Lange–Winterhof degree bound, exhibits sparse interpolation (`t_min < |S|/2`), produces a replicated Panel 2 statistic above `5.0 * D / sqrt(N)`, or achieves sub-rho interpolation cost.

## 5. 3-Commit Governance Discipline

Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and top `docs/ACTIVE.md` bullet (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` receive zero edits thereafter); Commit 2 lands `#![forbid(unsafe_code)]` zero-dep Rust (`native/`) + zero-dep core Lean 4 (`lean/`, `>= 24` theorems, `0 sorry`); Commit 3 lands `results/measurements.json`, closed `tools/benchrec.py` record (`< 40 s`), `otto audit --reverify` (exit `0`), `REPORT.{md,svg,pdf}` (`< 64 KiB` each), `[pcc:unverified]` prose tags with zero `PCC-*` IDs, deletion of `native/target/` and `lean/.lake/`, and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
