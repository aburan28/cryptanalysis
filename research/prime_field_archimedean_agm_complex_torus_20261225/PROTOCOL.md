# Protocol: Prime-Field `E(F_p)` Archimedean Real/Complex Torus Lifting `E(R) -> R / omega_1 Z` via Gauss AGM & Carlson `R_F` Elliptic Logarithms vs Mod-`p` Slope-Wraparound Destruction (`PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225`)

- **Study ID:** `PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225`
- **Expspec ID:** `EXP-PAAC-001`
- **Branch:** `research/prime-archimedean-agm-complex-torus-20261225`
- **Base Commit:** `0fe0442a10`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, pure `f64` Gauss AGM + Carlson symmetric elliptic integral `R_F` + exact `BigInt`/`BigRat` for `E(Q)`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only).

## 1. Research Questions

Over $\mathbb{R}$ and $\mathbb{C}$, every elliptic curve $E: y^2 = x^3 + A x + B$ admits an **$O(1)$ analytic discrete logarithm** via the Weierstrass elliptic integral
$$z(P) = \int_{x(P)}^{\infty} \frac{dx}{2 \sqrt{x^3 + A x + B}} \pmod{\omega_1},$$
computable to `< 1e-15` precision in `~8` quadratic iterations via Gauss's Arithmetic–Geometric Mean (`AGM`) and Carlson's symmetric elliptic integral `R_F(x, y, z)`. We test rigorously whether lifting prime-order finite-field elliptic curves $E(\mathbb{F}_p)$ to $E_{\mathbb{R}} / \mathbb{R}$ and evaluating real/complex-torus AGM elliptic logarithms $u(P) = z_{\mathbb{R}}(P) / \omega_1 \in [0, 1)$ preserves ANY additive homomorphism, circular harmonic / discrete-log correlation, or small-arc smoothness on $E(\mathbb{F}_p)$:

- **Q1 (Positive Controls — `E(R)` Homomorphism, `E(Q)` `O(1)` Recovery, & Integral-to-Rational Mod-`p` Decoupling):** Does our zero-dependency Gauss AGM + Carlson `R_F` engine verify (1A) `100.0%` exact additive homomorphism (`< 1e-11`) across `>= 4,800` real point pairs on `12` curves (both $\Delta < 0$ and $\Delta > 0$), (1B) `60/60 = 100.0%` exact `O(1)` scalar recovery on rank-1 rational curves `37a1`, `43a1`, `53a1` ($m = 1 \dots 20$), and (1C) exact `0.000` mod-$p$ lift error for every integral multiple $d([m]P_0) = 1$ on `37a1` followed by an instantaneous $O(1)$ noise jump the exact moment $d([m]P_0) > 1$ `[pcc:unverified]`?
- **Q2 (Prime-Order `E(F_p)` Archimedean Torus Lift Audit Across `3` Lift Schemes):** Across `24` prime-order curves $E(\mathbb{F}_p)$ (`12..20b`, `24,576` points `P = [k]G` and `24,576` point pairs per scheme) under `3` real-lift schemes (`centered [-p/2, p/2]`, `positive [0, p-1]`, `normalized A/p, B/p`), does lifting to $E_{\mathbb{R}}$ destroy the additive homomorphism (`0.00%` preservation, uniform circle defect `|Z| < 2.0`) and eliminate all circular correlation, mutual information `MI(u([k]G), k)`, and `512`-pt FWHT spectral peaks against `200`-perm nulls (`max |pooled Z| < 2.0`) `[pcc:unverified]`?
- **Q3 (Archimedean Small-Arc Factor Base `u(P) < tau` `m = 2` Relation Yield & Cold ECDLP Solve vs Matched `W = 16` Pollard $\rho$):** Across `16` prime-order curves (`12..18b`), does defining a factor base by small Archimedean elliptic-logarithm arc $B_{\text{agm}} = \{ P \in E(\mathbb{F}_p) : u(P) < \tau \}$ ($|B_{\text{agm}}| = \lceil\sqrt{N}\rceil$) yield ANY `m = 2` relation-rate boost over matched-size random factor bases (`65,536` target trials, `|pooled Z| < 2.0`), and across `64/64` verified cold solves, does `B_agm` `m = 2` index calculus preserve $\Omega(\sqrt{N})$ scaling while losing strictly to matched `W = 16` Pollard $\rho$ in both `ops30` and wall time `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formal Verification):** Can we prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only) the torus additive homomorphism `O(1)` recovery soundness, Archimedean vs mod-$p$ discontinuity and rational denominator-inversion jump theorem, chord-slope wraparound destruction theorem, and small-arc factor-base birthday / $\Omega(\sqrt{N})$ preservation `[pcc:unverified]`?

## 2. Panel 1: Positive Controls — `E(R)` Homomorphism, `E(Q)` `O(1)` Recovery & `37a1` Decoupling

### 2.1 Zero-Dependency Gauss AGM & Carlson `R_F` Engine
For any non-singular real short-Weierstrass curve $E_{\mathbb{R}}: y^2 = x^3 + A x + B$:
- Compute the exact real and complex roots $(e_1, e_2, e_3)$ of $x^3 + A x + B = 0$ via Cardano / trigonometric Vieta closed form followed by Halley/Newton polish to `< 1e-15`.
- **Real period $\omega_1$ via Gauss AGM:**
  - If $\Delta > 0$ ($3$ distinct real roots $e_1 > e_2 > e_3$): $\omega_1 = \pi / \operatorname{AGM}(\sqrt{e_1 - e_3}, \sqrt{e_1 - e_2})$, imaginary period $\tau_2 = \pi / \operatorname{AGM}(\sqrt{e_1 - e_3}, \sqrt{e_2 - e_3})$.
  - If $\Delta < 0$ ($1$ real root $e_1$, complex pair $\alpha \pm i \beta$, $r = \sqrt{3 e_1^2 + A}$): $\omega_1 = \pi / \operatorname{AGM}(\sqrt{r}, \sqrt{(2r + 3e_1)/4})$, and $\tau_2 = \frac{1}{2}\omega_1(E^{(-1)})$ via the quadratic twist $y^2 = x^3 + A x - B$.
- **Carlson symmetric elliptic integral `R_F(X, Y, Z)`:** Implemented via the exact Carlson duplication algorithm with 7th-order symmetric-polynomial series completion (order $4^{-n}$ convergence to `< 1e-15` in `~8` iterations), verified against Gauss AGM $\omega_1$ (`|2 R_F(0, e_1-e_2, e_1-e_3) - omega_1| < 1e-14`).
- **Real/Complex Torus Elliptic Logarithm `z(P)`:**
  - On $E(\mathbb{R})^0$ ($x \ge e_{\max}$): $z_{\mathbb{R}}(P) = R_F(x - e_1, x - e_2, x - e_3)$ if $y \ge 0$, else $\omega_1 - R_F(x - e_1, x - e_2, x - e_3)$.
  - On the compact egg component $E(\mathbb{R})^1$ ($e_3 \le x \le e_2$, $\Delta > 0$): exact translation $P' = P + (e_3, 0) \in E(\mathbb{R})^0$ yields exact $\operatorname{Re}(z_{\mathbb{C}}(P)) = z_{\mathbb{R}}(P') \in [0, \omega_1)$, making $P \mapsto \operatorname{Re}(z_{\mathbb{C}}(P)) \pmod{\omega_1}$ an exact homomorphism on ALL of $E(\mathbb{R})$.
  - For off-real lifts $f(x_{\mathbb{R}}) < 0$ (in Panel 2 Centered lift): exact complex-torus character $\Phi(P) = (u_1(P) + u_2(P)) \bmod 1$ in the lattice basis $(\omega_1, \omega_2)$, coinciding identically with $z_{\mathbb{R}}(P)/\omega_1$ on $E(\mathbb{R})^0$ and remaining a smooth exact homomorphism on all of $E(\mathbb{C})$.

### 2.2 Sub-Controls
- **Control 1A (`12` curves, `400` pairs/curve = `4,800` pairs):** `6` curves with $\Delta < 0$ and `6` curves with $\Delta > 0$ (sampling both identity and egg components). Verify `4,800 / 4,800 = 100.0%` satisfy `circle_dist(z(P + Q), z(P) + z(Q), omega_1) < 1e-11`.
- **Control 1B (`37a1`, `43a1`, `53a1`, `m = 1..20` = `60` targets):** Exact arbitrary-precision `BigInt`/`BigRat` arithmetic on short Weierstrass models (`37a1`: $Y^2 = X^3 - 16 X + 16, P_0 = (0, 4)$; `43a1`: $Y^2 = X^3 - 432 X + 15120, P_0 = (12, 108)$; `53a1`: $Y^2 = X^3 + 5 X + 22, P_0 = (-1, 4)$). Compute $\theta_m = z([m]P_0)/\omega_1 \in [0, 1)$, verify `60/60` satisfy `circle_dist(theta_m, (m * theta_1) mod 1) < 1e-11`, and recover exact $m$ in $O(1)$ via modular circle match (`60/60 = 100.0%`).
- **Control 1C (`37a1` reduced mod `16` primes, `m = 1..20` = `320` evaluations):** Reduce exact $[m]P_0 \in E(\mathbb{Q})$ modulo each of `16` primes $p \in [1009, 65521]$ of good reduction and centered-lift back to $E_{\mathbb{R}}$. Verify exact `0.000` error (`< 1e-12`) for every integral point ($d([m]P_0) = 1$, i.e. $m \in \{1..6\}$) and instantaneous $O(1)$ jump for every fractional point ($d([m]P_0) > 1$, starting at $m = 7, d = 3$).

## 3. Panel 2: Prime-Order `E(F_p)` Archimedean Torus Lift Audit (`24` Curves `12..20b`, `3` Schemes)

- **Corpus:** `24` deterministically generated prime-order curves $E(\mathbb{F}_p)$ spanning `12..20b` (`N = #E(F_p)` strictly prime, $N \ne p$, $j \notin \{0, 1728\}$), with `1,024` consecutive multiples `P_k = [k]G` (`24,576` total points) and `1,024` random point pairs `(P_i, Q_i)` (`24,576` total pairs) per curve.
- **3 Lift Schemes:** `centered` (`[-p/2, p/2]`), `positive` (`[0, p-1]`), `normalized` (`A/p, B/p`, `x/p`).
- **Panel 2A (Homomorphism Destruction):** For every curve and scheme, evaluate $\Delta_{\mathbb{R}}(P, Q) = (u(P+Q) - u(P) - u(Q)) \bmod 1$:
  - Exact homomorphism preservation rate (`circle_dist < 1e-6` and `< 1e-11`, expected `~0.00%` vs `100.0%` in Control 1A).
  - Jammalamadaka–Sarma circular correlation `r_circ(u(P+Q), u(P)+u(Q))` vs `200`-perm null (`Z_hom_corr`, pooled across `24` curves).
  - Rayleigh circular uniformity `R = |mean e^{2 pi i Delta_rank}|` and `16`-bin chi-squared uniformity on the rank-uniformized circle defect (plus `200`-perm null `Z_rayleigh_raw` on raw `Delta_R`).
- **Panel 2B (Discrete-Log & Spectral Correlation Audit):** Across all `24` curves $\times$ `3` schemes:
  - Circular correlation `r_circ(2*pi*u([k]G), 2*pi*k/N)` vs `200`-perm null (`Z_circ`).
  - Quantile-binned mutual information `MI(u([k]G), k)` (`8 x 8` bins, bits) vs `200`-perm null (`Z_mi`).
  - `512`-pt FWHT peak of standardized `u([k]G)` (`k = 1..512`, excluding DC) vs `200`-perm null (`Z_fwht`).
  - Pool `Z`-scores via Stouffer's method across the `24` curves (`max |pooled Z| < 2.0` across all `9` metric-scheme combinations).

## 4. Panel 3: Small-Arc Factor Base `u(P) < tau` `m = 2` Relation Yield & Cold Solves vs Matched `W = 16` Pollard $\rho$

- **Corpus:** `16` prime-order curves $E(\mathbb{F}_p)$ spanning `12..18b`.
- **Panel 3A (`m = 2` Relation Yield, `4,096` targets/curve = `65,536` trials):** Define $B_{\text{agm}}$ as the $B = \lceil \sqrt{N} \rceil$ distinct-abscissa points with smallest `u(P) < tau` (under `normalized` lift) and a matched-size random factor base $B_{\text{rand}}$ ($|B_{\text{rand}}| = B$). Measure exact `m = 2` decomposition yield (`R = +/- P_1 +/- P_2`, `P_1, P_2 in B`) across `4,096` random targets/curve and compute exact two-proportion `Z` per curve and Stouffer pooled `Z` (`|pooled Z| < 2.0`).
- **Panel 3B (`64/64` Verified Cold Solves, `4` targets/curve):** On identical `(E, G, Q)` targets, run cold-start `agm_arc_m2_ic` (generates `4 * B` known-log points, evaluates Carlson `R_F` `u(P)`, retains smallest-`u` `B` points for `B_agm`, then runs `m = 2` relation search `Q + [t]G = +/- P_i +/- P_j`) vs matched `W = 16` cycle-free Pollard $\rho$ (`pollard_rho_w16`). Record exact `fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ms`, `peak_bytes`, `100%` `[k_rec]G == Q` verification, and OLS log-log scaling slopes with `95%` CIs.

## 5. Panel 4: Constructive Lean 4 (`v4.34.1`) Formalization

- File: `lean/ArchimedeanAgmTorus.lean` (`leanprover/lean4:v4.34.1`, zero dependencies, `lake build < 15 s`, `>= 55` theorems, `0 sorry`, standard axioms only).
- Formalizes and proves constructively:
  1. Torus additive homomorphism & exact `O(1)` scalar recovery soundness,
  2. Archimedean vs non-Archimedean discontinuity & exact rational denominator-inversion jump theorem (`|d^2 r - u| >= p` whenever `d > 1, d^2 ∤ u`),
  3. Exact chord-slope wraparound destruction theorem (`F_p` chord slope equals real slope iff `(x2 - x1) | (y2 - y1)` in `Z`; otherwise discrepancy `>= p / |x2 - x1|`, breaking real secant collinearity),
  4. Small-arc factor-base `m = 2` pair-coverage birthday bound & `Omega(sqrt(N))` preservation.

## 6. Invalidating & Censoring Conditions
- Any Control 1A error `>= 1e-11`, any Control 1B recovery failure (`!= 60/60`), or any Control 1C integral point error `>= 1e-11` invalidates Panel 1.
- Any curve failing primality or `[N]G == O` invalidates Panels 2–3.
- Any Panel 3B solve failing `[k_rec]G == Q` (`!= 64/64` for either solver) invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
