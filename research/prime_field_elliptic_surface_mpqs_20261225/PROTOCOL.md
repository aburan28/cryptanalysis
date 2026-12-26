# Pre-Registered Protocol: High-Rank Elliptic-Surface Specializations & Elliptic-MPQS Parametric Sieve Audit (`PRIME-ELLIPTIC-SURFACE-MPQS-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-SURFACE-MPQS-20261225` (`EXP-PESM-001`)
- **Wave:** 53A (Prime-Field ECDLP Research Campaign)
- **Frozen Seed Manifest:** [SEEDS.json](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/SEEDS.json) (never modified after Commit 1)
- **Pre-Registered Predictions:** [PREDICTIONS.md](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/PREDICTIONS.md)

All empirical hypotheses, counts, thresholds, and anticipated ranges below are pre-registered and tagged `[pcc:unverified]`. Zero `PCC-*` claims will be minted.

---

## 1. Research Objective

We test two classic number-theoretic relation-harvesting mechanisms directly on prime-order prime-field elliptic curves $E(\mathbb{F}_p)$ (`12..18b`) with calibrated positive controls and a zero-dependency Lean 4 formalization `[pcc:unverified]`:

1. **Panel 1 — High-Rank Elliptic Surface $E(\mathbb{Q}(t)) \to E_{t_0}(\mathbb{F}_p)$ Specialization Audit (`32` Prime-Order Curves, `12..18b`):**
   Does specializing an explicit high-rank elliptic surface with known low-degree rational sections $P_1(t), \dots, P_4(t) \in E_t(\mathbb{Q}(t))$ yield any discrete-log kernel collapse, elevated 3-point relation density, or broad arbitrary-curve coverage on prime-order $E_{t_0}(\mathbb{F}_p)$ `[pcc:unverified]`?
2. **Panel 2 — Integer MPQS $L(1/2)$ Positive Control vs Parametric Elliptic Polynomial Sieve (`12..18b`):**
   In contrast to integer MPQS where $Q(t) = (s+t)^2 - N$ achieves exact $\ell$-periodicity, $\sqrt{N}$ norm compression, `> 20x–100x` $B$-smoothness enrichment, and live factorizations, does sieving parametric polynomial families $x = g(t)$ ($\deg g \in \{1, 2, 3\}$) or quadratic curve cuts $y = a x^2 + b x + c$ on prime-order $E(\mathbb{F}_p)$ induce any 2-point/3-point decomposition enrichment, any $\ell$-periodic progression structure ($\ell \in \{3, 5, 7, 11, 13\}$), or any E2E speedup over $W = 16$ cycle-free Pollard $\rho$ `[pcc:unverified]`?
3. **Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/EllipticSurfaceMpqsAudit.lean`):**
   Formalize (`>= 35` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) the exact algebraic divergence between integer MPQS and prime-field $E(\mathbb{F}_p)$ specializations `[pcc:unverified]`.

---

## 2. Panel 1 Design: Mestre Degree-8 Elliptic Surface (`32` Prime-Order Specializations, `12..18b`)

### 2.1 Explicit Elliptic Surface Construction
We use Mestre's exact degree-8 square-root decomposition over $\mathbb{Q}(t)$ with fixed distinct roots $a_1, \dots, a_7 = (0, 1, 2, 3, 4, 6, 9)$ and moving root $a_8 = t$:
$$P_t(x) = \prod_{i=1}^8 (x - a_i) = Q_t(x)^2 - R_t(x), \qquad \deg_x Q_t = 4 \text{ (monic)}, \quad \deg_x R_t \le 3.$$
Writing $R_t(x) = r_3(t) x^3 + r_2(t) x^2 + r_1(t) x + r_0(t)$, the integral short-Weierstrass transform $X = 9 r_3 x + 3 r_2$, $Y = 27 r_3 y$ produces the explicit surface
$$E_t : Y^2 = X^3 + A(t) X + B(t)$$
with
$$A(t) = 81 r_1 r_3 - 27 r_2^2, \qquad B(t) = 729 r_0 r_3^2 - 243 r_1 r_2 r_3 + 54 r_2^3,$$
and `8` explicit rational sections $P_i(t) = (9 r_3(t) a_i + 3 r_2(t), \, 27 r_3(t) Q_t(a_i))$ for $i = 1, \dots, 8$, satisfying $\sum_{i=1}^8 P_i(t) = \mathcal{O}$ identically (from $\operatorname{div}(y - Q_t(x)) = \sum_{i=1}^8 P_i - 8 \mathcal{O}$) while the `4` primary sections $(P_1, P_2, P_3, P_4)$ (and moving 4-tuple $(P_1, P_2, P_3, P_8)$) are $\mathbb{Z}$-linearly independent over $\mathbb{Q}(t)$ (`rank >= 4`) `[pcc:unverified]`.

### 2.2 Curve Selection & Exact Measurements
Using `splitmix64-v1` streams from [SEEDS.json](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/SEEDS.json), we sample `32` primes across `12..18b` (`5` each at `12..15b`, `4` each at `16..18b`) and find the first specialization $t_0 \ge 10$ with $r_3(t_0) \not\equiv 0$, $\Delta(t_0) \not\equiv 0$, `8` distinct affine sections, and **prime** group order $N = \#E_{t_0}(\mathbb{F}_p)$ `[pcc:unverified]`.

On every specialization:
1. **On-Curve & Divisor-Sum Identity:** Verify $Y_i^2 \equiv X_i^3 + A X_i + B \pmod p$ for all `4` primary sections (and all `8` Mestre sections) and verify $\sum_{i=1}^8 P_i(t_0) = \mathcal{O}$ (`100.0%` exact `[pcc:unverified]`).
2. **Specialization Kernel Blindness (`4D` LLL + Exact SVP):**
   - Compute exact discrete logs $d_i = \log_{P_1(t_0)} P_i(t_0) \bmod N$ via BSGS (checked via $[d_i]P_1 = P_i$ `[pcc:unverified]`).
   - Form the 4D specialization kernel lattice $\Lambda_{\text{sp}} = \{ c \in \mathbb{Z}^4 : c_1 + c_2 d_2 + c_3 d_3 + c_4 d_4 \equiv 0 \pmod N \}$ ($\det(\Lambda_{\text{sp}}) = N$).
   - Compute both LLL-reduced shortest vector norm $\|v_{\text{LLL}}\|_2$ and exact 4D SVP norm $\lambda_1(\Lambda_{\text{sp}})$, normalized by Minkowski scale $N^{1/4}$, for both $(P_1, P_2, P_3, P_4)$ and $(P_1, P_2, P_3, P_8)$.
   - Compare against `64` random 4-point null lattices $(1, r_2, r_3, r_4) \bmod N$ per curve via standardized $Z$-score `[pcc:unverified]`.
   - **Positive Control (8D Kernel Detector):** Run the exact same LLL kernel finder on all `8` sections $(1, d_2, \dots, d_8) \bmod N$ and verify it recovers the constant-norm symbolic relation $(1,1,1,1,1,1,1,1)$ ($\|v\|_2 = \sqrt{8} \approx 2.8284$) on `32/32` (`100.0%`) curves `[pcc:unverified]`.
3. **Section-Combination Factor Base Yield (`B = 48`):**
   - Build `section_comb` from `48` distinct strictly-positive integer combinations $\sum_{i=1}^4 c_i P_i(t_0)$ ($c \in \mathbb{Z}_{\ge 1}^4$, guaranteeing zero tautological $\mathbb{Z}^4$ zero-sums in $F_a + F_b + F_c = \mathcal{O}$), `interval_x` (smallest-$x$ points), and `8` replicates of `random_pt`.
   - Compare unordered 3-point target-shifted decomposition yields $F_a + F_b + F_c = Q_m$ (`16` random targets per curve) and nontrivial homogeneous 3-point relation yields $F_a + F_b + F_c = \mathcal{O}$ via exact pooled and per-curve $Z$-scores `[pcc:unverified]`.
4. **Arbitrary-Curve $j$-Invariant & Isomorphism-Class Sparsity:**
   - Exhaustively scan $t_0 \in [0, p-1]$ and bounded low-height $t_0 \in [0, \min(p-1, 255)]$ on all `32` primes, measuring exact $j$-invariant coverage $|J_{\text{Mestre}}(p)| / p$ and exact $\mathbb{F}_p$-isomorphism-class coverage $|\mathcal{I}_{\text{Mestre}}(p)| / (2p)$ (distinguishing quadratic twists `[pcc:unverified]`).

---

## 3. Panel 2 Design: Integer MPQS Positive Control vs Parametric Elliptic Sieve

### 3.1 Panel 2A — Live Integer MPQS `L(1/2)` Positive Control (`20` Semiprimes, `24..40b`)
Across `5` bit-lengths (`24, 28, 32, 36, 40` bits, `4` balanced semiprimes $N = p_1 p_2$ each = `20` semiprimes):
1. **Exact $\ell$-Periodicity Audit:** Verify $Q(t + k \ell) \equiv Q(t) \pmod \ell$ and exact root-progression sieve parity vs trial division across all factor-base primes $\ell \le B_{\text{fact}}$ with $(N/\ell) = +1$ (`100.0%` exact `[pcc:unverified]`). Measure DFT amplitude $D_\ell$ and $\chi^2$ $Z_\ell$ on $I_{\ell \mid Q}(t)$ and $I_{\text{smooth}}(t)$ over $t \in [0, 2047]$ for $\ell \in \{3, 5, 7, 11, 13\}$ as the live positive control for the periodicity detector.
2. **$\sqrt{N}$ Norm Compression & $B$-Smoothness Enrichment:** Using $Q_k(t) = (s_k + t)^2 - k N$ ($s_k = \lceil \sqrt{k N} \rceil$, $k = 1..20$, $|t| \le M_{\text{smooth}}$) with Dickman-tight bounds $B_{\text{smooth}} \in \{13, 19, 29, 41, 53\}$, compare exact $B_{\text{smooth}}$-smoothness rate against `100,000` uniform random integers in $[1, N-1]$ per semiprime, verifying exact norm compression $|Q(t)| / N \ll 1$ and `> 20x–100x` smoothness enrichment on `32..40b` `[pcc:unverified]`.
3. **End-to-End Live Factoring:** Collect $B_{\text{fact}}$-smooth relations from $Q_k(t)$, perform exact $\mathbb{F}_2$ Gaussian elimination on exponent vectors, and verify nontrivial factors $1 < d < N, d \mid N$ on `100.0%` of synthetic `24..36b` (and `40b`) semiprimes `[pcc:unverified]`.

### 3.2 Panel 2B — Parametric Elliptic Polynomial Sieve (`32` Prime-Order `E(F_p)` Curves, `12..18b`)
On `32` dedicated generic prime-order curves $y^2 = x^3 + A x + B$ (`12..18b`, same schedule as Panel 1), construct $x$-interval factor bases $F_2$ of size $B_2 = \max(12, \lfloor 0.35 \sqrt{N} \rfloor)$ and $F_3$ of size $B_3 = \max(8, \lfloor 0.65 N^{1/3} \rfloor)$ (placing both 2-point and 3-point decomposition rates in the high-power `~20%–35%` band across every bit-length `[pcc:unverified]`). Over $t \in [1..2048]$, sieve:
- `poly_deg1`: $x = x_0 + c_1 t \pmod p$,
- `poly_deg2`: $x = (s_0 + t)^2 + c_0 \pmod p$,
- `poly_deg3`: $x = t^3 + c_2 t^2 + c_1 t + c_0 \pmod p$,
- `curve_cut_deg2`: quadratic cuts $y = a_0 x^2 + t x + c_0$ intersected with $E(\mathbb{F}_p)$ via exact Cantor-Zassenhaus root-finding over $\mathbb{F}_p$,
- `random_target_null`: `4` replicates of `2048` uniform random points $Q_t = [k_t]P$.

Measure exact 2-point ($R \in S_2$) and 3-point ($R \in S_3$) decomposition yields (`|Z|` vs `random_target_null`), full 4-point `curve_cut_deg2` factor-base splits, and exact $\ell$-periodicity DFT amplitude $D_\ell$ & residue-class $\chi^2$ $Z_\ell$ across $\ell \in \{3, 5, 7, 11, 13\}$ `[pcc:unverified]`.

### 3.3 Panel 2C — Matched E2E Solves (`128` Instances across `32` Curves, `12..18b`)
On `4` random scalar-blind targets $Q = [x]P$ per curve (`128` solves per method), run and 100%-verify `[x_rec]P == Q` for:
1. `pollard_rho_w16`: $W = 16$ cycle-free additive-walk Pollard $\rho$ ($O(1)$ memory),
2. `sieve_2pt_mitm`: $B = \lceil N^{1/4} \rceil$ 2-point factor-base table + sieve ($O(N^{1/2})$ memory),
3. `sieve_3pt_ic_style`: $B = \lceil 0.65 N^{1/3} \rceil$ 3-point factor-base decomposition solver ($\Theta(N^{2/3})$ table + sieve).

Record exact EC group operations, `S = ops / sqrt(N)`, wall time, OLS log-log exponents $\beta$ with `95%` confidence intervals, and extrapolated `ops30` (`2^(alpha + 30 * beta)`) `[pcc:unverified]`.

---

## 4. Panel 3 Design: Core Lean 4 Formalization (`lean/EllipticSurfaceMpqsAudit.lean`)

Zero external dependencies, `leanprover/lean4:v4.34.1`, `lake build < 5 s`, `0 sorry`, `0 axiom`, `0 native_decide`, `>= 35` constructive/algebraic theorems covering:
1. Integer MPQS polynomial $\ell$-periodicity, root-progression divisibility, $\sqrt{N}$ norm-compression bound, and congruence-of-squares nontrivial factoring;
2. Exact Mestre degree-8 square-root identity and integral short-Weierstrass transformation for rational sections;
3. Specialization homomorphism $\operatorname{sp} : \mathbb{Z}^4 \to \mathbb{Z}/N\mathbb{Z}$, kernel subgroup closure, exact index $N$, Minkowski/pigeonhole shortest-vector bound, and tautology separation ($\ker_{\mathbb{Q}(t)} = \{0\}$);
4. Prime-field unit-invertibility obstruction ($\gcd(\ell, p) = 1 \implies$ no nontrivial divisibility filter in $\mathbb{F}_p$) and $\Omega(\sqrt{N})$ birthday barrier `[pcc:unverified]`.

---

## 5. Quality, Audit & Invalidation Gates

- **Invalidation triggers:** Any Mestre section failing on-curve identity; 8-section LLL positive control failing to find norm-$\sqrt{8}$ relation on any curve; MPQS periodicity mismatch $> 0$; any synthetic `24..36b` semiprime failing nontrivial factorization; any E2E ECDLP solve failing `[x_rec]P == Q`; any `sorry` or non-standard axiom in Lean 4 `[pcc:unverified]`.
- **Reproducibility:** Clean-tree `tools/benchrec.py` (`commit_dirty: false`, wall time `< 45 s`), pinned `otto audit --reverify` (exit `0`), `otto lint-prose`, `REPORT.{md,svg,pdf}` (`< 64 KiB` each), and `tools/prepush_research_gate.py --base 90d8b167a9` (`STATUS: OK`).
