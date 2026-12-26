# Protocol: Complex-Analytic Weierstrass $\wp$-Function Uniformization, Carlson $R_F$ / Gauss AGM Elliptic Logarithm, and the $p$-adic Formal-Log Orthogonality Wall on Prime-Order $E(\mathbb{F}_p)$ (`PRIME-COMPLEX-ANALYTIC-WEIERSTRASS-P-FUNCTION-ELLIPTIC-LOG-WALL-20261225`)

- **Study ID:** `PRIME-COMPLEX-ANALYTIC-WEIERSTRASS-P-FUNCTION-ELLIPTIC-LOG-WALL-20261225`
- **Expspec ID:** `EXP-PWPF-001`
- **Branch:** `research/prime-weierstrass-p-function-elliptic-log-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, slope, correlation, MI, AUC, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Motivation & Research Questions

Over $\mathbb{C}$ (and its real identity component $E^0(\mathbb{R})$), every elliptic curve $E(\mathbb{C}) \cong \mathbb{C}/\Lambda$ is analytically uniformized by the Weierstrass $(\wp(z), \wp'(z))$ functions. Its inverse — the **elliptic logarithm**
$$z(P) = \operatorname{sgn}(y)\int_{x(P)}^{\infty} \frac{dt}{2\sqrt{(t - e_1)(t - e_2)(t - e_3)}} = \operatorname{sgn}(y)\, R_F(x - e_1,\, x - e_2,\, x - e_3) \pmod{\omega_1},$$
with real period $\omega_1 = \pi / \operatorname{AGM}(\sqrt{e_1 - e_3}, \sqrt{e_1 - e_2})$, is computable in **`O(1)` iterations** (`< 12` iterations to `< 1e-13` via Gauss's quadratic-convergence `AGM` and Carlson's quartic-convergence symmetric elliptic integral $R_F$) and **solves ECDLP on $E(\mathbb{R})$ in `O(1)` time** (`[pcc:unverified]`).

This campaign methodically tests and formally separates **why** that `O(1)` analytic inverse collapses completely on cold prime-order $E(\mathbb{F}_p)$ curves, and **why** its unique non-Archimedean finite-field analogue — the $p$-adic formal elliptic logarithm $\log_{\hat{E}}(t)$ on $E_1(\mathbb{Z}/p^2\mathbb{Z}) \cong \mathbb{Z}/p\mathbb{Z}$ — solves ECDLP in `O(log p)` **strictly if and only if** $\#E(\mathbb{F}_p) = p$ (anomalous) and vanishes identically whenever $\gcd(N, p) = 1$:

- **Q1 (Positive Control A — Live `O(1)` `E(R)` Elliptic Logarithm):** On `24` real elliptic curves $y^2 = (x - e_1)(x - e_2)(x - e_3)$ ($e_1 > e_2 > e_3$, $e_1 + e_2 + e_3 = 0$), do Gauss's `AGM` and Carlson's `R_F` verify exact period identity (`24/24`), exact addition homomorphism `z(P_1+P_2) == z(P_1)+z(P_2) mod omega_1` (`2,400/2,400`, `max_err < 1e-10`), `O(1)` direct-quotient `E(R)` ECDLP across `12..24b` (`96/96`, OLS `~ 0.00`), and `100%` generic wraparound modular identity + 2D lattice recovery (`[pcc:unverified]`)?
- **Q2 (Positive Control B — Live `O(log p)` `p`-adic Formal Elliptic Logarithm on Anomalous `E(F_p)`):** On `16` anomalous prime curves (`#E(F_p) = p`, `12..20b`), does lifting $E, G, Q$ to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ via complete projective arithmetic and computing $\log_{\hat{E}}(-X/Y)/p \bmod p$ on $[p]\tilde{G}, [p]\tilde{Q}$ solve `64/64` (`100.0%`) instances with OLS slope `<< 0.50`, beating matched `W = 16` negation Pollard $\rho$ by `> 10x..100x` at `20b` (`[pcc:unverified]`)?
- **Q3 (Cold `E(F_p)` Archimedean `R`-Lift Wall & Non-Anomalous `p`-adic Kernel Orthogonality Wall):** Across `28` cold prime-order `E(F_p)` curves (`12..18b`, $N \ne p$, $\gcd(N, p) = 1$, `28,000` targets = `1,000` per curve), do BOTH (3A) naive $\mathbb{R}$-lift Carlson `R_F` / Archimedean proxies and (3B) $\mathbb{Z}/p^2\mathbb{Z}$ formal-log lifts $[N]\tilde{Q} \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ plus degree-$15$ truncated $\mathbb{F}_p$ formal series $\log_{\hat{E}}^{(15)}(-x/y)$ collapse to `0/28` curves (`0/112` solves), `MI_bc ~ 0.000` bits, `AUC ~ 0.50`, `mean |r| ~ 0`, `100.0%` lift-fiber one-time-pad invariance, and `> 99.9%` truncated-series homomorphism failure (`[pcc:unverified]`)?
- **Q4 (E2E Head-to-Head Benchmark & Core Lean 4 Formalization):** Does `W = 16` negation Pollard $\rho$ verify `112/112` cold solves (`OLS ~ 0.50`, `O(1)` RAM) while both analytic/formal-log solvers fail `0/112`, AND can non-orderability of every $\mathbb{F}_p$, $\operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/p\mathbb{Z}) = \{0\}$ for $\gcd(N, p) = 1$, $\mathbb{Z}/p^2\mathbb{Z}$ lift-fiber one-time-pad invariance, `AGM` quadratic-gap & Carlson `R_F` symmetric identities over ordered rings, the formal-series pole at $n = p$, and concrete `secp256k1` non-anomalous / `2^{128}` certification be proved in `>= 140` zero-`sorry` Core Lean 4 (`v4.34.1`) theorems (`[pcc:unverified]`)?

## 2. Panel 1: Positive Control A — Live `O(1)` `E(R)` Elliptic Logarithm (`AGM` + Carlson `R_F`)

- **Corpus (`24` real curves, `panel1_real_curve_gen`):** Distinct triples $e_1 > e_2 > e_3$ with $e_1 + e_2 + e_3 = 0$, $A = e_1 e_2 + e_2 e_3 + e_3 e_1$, $B = -e_1 e_2 e_3$, covering bit-length schedule `12..24b` (`panel1_real_bit_schedule`).
- **Algorithms (pure zero-dep `#![forbid(unsafe_code)]` Rust `f64`):**
  1. Gauss `AGM(a, b)`: iterate $(a, b) \leftarrow ((a+b)/2, \sqrt{ab})$ until $|a - b| \le 10^{-14} a$; exact real period $\omega_1 = \pi / \operatorname{AGM}(\sqrt{e_1 - e_3}, \sqrt{e_1 - e_2})$.
  2. Carlson `R_F(x, y, z)`: quartic duplication algorithm with 7th-order Taylor tail, verifying convergence in `< 12` iterations to `< 1e-13` and exact period consistency $|2 R_F(0, e_1 - e_2, e_1 - e_3) - \omega_1| < 10^{-13}$ on `24/24` curves (`[pcc:unverified]`).
- **Checks:**
  1. **Homomorphism (`2,400` pairs):** `100` random pairs $(P_1, P_2) \in E^0(\mathbb{R})^2$ per curve (`2,400` total); verify $|(z(P_1 + P_2) - z(P_1) - z(P_2)) \bmod \omega_1| < 10^{-10}$ on `2,400/2,400` (`100.0%`) (`[pcc:unverified]`).
  2. **Direct `O(1)` No-Wraparound `E(R)` ECDLP (`96` instances, `12..24b`):** `4` targets per curve across `k` spanning `[2^11, 2^24]`; generate base point $G \in E^0(\mathbb{R})$ near $\infty$ with $0 < k_{\max} z(G) < 0.45 \omega_1$ and exact target $Q = [k]G$ (using high-precision double-double ground-truth scalar multiplication, passing only `f64` $(x(Q), y(Q))$ to the `f64` solver); recover $k_{\text{rec}} = \operatorname{round}(z(Q)/z(G))$ in `O(1)` (`< 12` iterations, OLS slope `~ 0.00`) (`[pcc:unverified]`).
  3. **Generic Wraparound Identity & 2D Lattice Recovery (`96` instances):** `4` generic $O(1)$-coordinate base points $G_{\text{wrap}} \in E^0(\mathbb{R})$ per curve with $k \in [2^{11}, 2^{20}]$; verify `96/96` exact $z(Q_{\text{wrap}}) \equiv k z(G_{\text{wrap}}) \pmod{\omega_1}$ (`max_err < 1e-10`) and `96/96` exact recovery via 2D Gauss-Lagrange lattice reduction on $(z(G_{\text{wrap}}), \omega_1)$ (`[pcc:unverified]`).

## 3. Panel 2: Positive Control B — Live `O(log p)` `p`-adic Formal Elliptic Logarithm on Anomalous `E(F_p)`

- **Corpus (`16` anomalous curves, `panel2_anomalous_curve_gen`):** Prime-order curves with $\#E(\mathbb{F}_p) = p$ across `12..20b` (`2` each at `12, 13, 14, 15, 16, 17, 18, 20b`), constructed deterministically via CM discriminants $D \in \{-7, -11, -19, -43\}$ ($4p = 1 + |D| v^2$, selecting curve or quadratic twist with exact trace $t = 1$ verified by order check `[p]G == O` and Hasse BSGS) (`[pcc:unverified]`).
- **Smart's `p`-adic Lift Solver (`64` instances = `4` per curve):**
  - Lift $E$ to $\tilde{E}/\mathbb{Z}/p^2\mathbb{Z}$ (avoiding canonical lift by checking $[p]\tilde{G} \not\equiv \mathcal{O} \pmod{p^2}$) and lift $G, Q$ via 1 Hensel step.
  - Compute $[p]\tilde{G}, [p]\tilde{Q} \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ using complete Renes–Costello–Batina projective addition over $\mathbb{Z}/p^2\mathbb{Z}$ (zero non-unit inversions!).
  - Evaluate $\psi(\tilde{P}) = ((-X/Y) \bmod p^2) / p \in \mathbb{F}_p$, recover $k_{\text{rec}} = \psi([p]\tilde{Q}) \psi([p]\tilde{G})^{-1} \bmod p$, and verify `[k_rec]G == Q` on `64/64` (`100.0%`) targets (`[pcc:unverified]`).
  - Benchmark head-to-head against matched `W = 16` negation Pollard $\rho$ (`64/64` verified) on the exact same `16` anomalous curves (`[pcc:unverified]`).

## 4. Panel 3: Cold Prime-Order `E(F_p)` Dual Obstruction Audit (`28` Curves, `12..18b`, `28,000` Targets)

Corpus: `28` cold ordinary prime-order curves (`4` each at `12, 13, 14, 15, 16, 17, 18b`, `#E(F_p) = N` prime, $N \ne p$, $\gcd(N, p) = 1$, `panel3_cold_curve_gen`).

### 4.1 Panel 3A — Naive $\mathbb{R}$-Lift Carlson `R_F` / Archimedean Wraparound Wall
- Across `28,000` cold targets (`1,000` per curve, `panel3a_rlift_targets`), lift $(A, B)$ and $(x(Q), y(Q)) \in [0, p)^2$ to $\mathbb{R}$, compute exact real period $\omega_1$ via `AGM` and normalized signed Carlson `R_F` elliptic integral $z_{\mathbb{R}}(Q)$ plus Archimedean angle $\theta_{\mathbb{R}}(Q) = \operatorname{atan2}(y(Q) - p/2, x(Q) - p/2)/(2\pi)$.
- Measure: naive recovery count out of `112` (`0/112`, `0/28` curves), Pearson $|r(z_{\mathbb{R}}(Q), k z_{\mathbb{R}}(G) \bmod \omega_1)|$ and $|r(z_{\mathbb{R}}(Q), k/N)|$, high-bit ROC `AUC`, Miller–Madow bias-corrected `MI_bc` (`8 x 8` quantile bins), and `28,000`-pair addition homomorphism failure rate (`panel3a_rlift_hom_pairs`) (`[pcc:unverified]`).

### 4.2 Panel 3B — Non-Anomalous Formal Elliptic Logarithm & $\mathbb{Z}/p^2\mathbb{Z}$ Kernel Orthogonality Wall
- On the same `28` cold curves (`28,000` targets, `panel3b_padic_targets`):
  1. Lift $E, G, Q$ to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ and compute $[N]\tilde{G}, [N]\tilde{Q}$ in complete projective $\mathbb{Z}/p^2\mathbb{Z}$ arithmetic; verify `28,000/28,000` land in $E_1(\mathbb{Z}/p^2\mathbb{Z})$ ($v_p(-X/Y) \ge 1$).
  2. Measure formal-log ratio $r_{\text{padic}}(Q) = \psi([N]\tilde{Q}) \psi([N]\tilde{G})^{-1} \bmod p$: verify `0/112` solves (`0/28` curves), `MI_bc ~ 0.000` bits, `AUC ~ 0.50`, `mean |r| ~ 0`.
  3. **Fiber One-Time-Pad Verification (`28,000` shifts, `panel3b_fiber_shifts`):** Add a deterministic nonzero kernel element $U \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ to $\tilde{Q}$ and verify `28,000/28,000` (`100.0%`) leave $Q \bmod p$ unchanged while shifting $\psi([N](\tilde{Q}+U)) \equiv \psi([N]\tilde{Q}) + N \psi(U) \pmod p$ (`[pcc:unverified]`).
  4. **Truncated $\mathbb{F}_p$ Formal Elliptic Logarithm Series (`28,000` pairs, `panel3b_formal_series_pairs`):** Compute exact formal group coefficients $w(t) \in \mathbb{F}_p[[t]]/(t^{16})$, $\omega(t) = (1 - 2 A t w(t) - 3 B w(t)^2)^{-1} dt$, and $\log_{\hat{E}}^{(15)}(t) = \sum_{n=1}^{15} \frac{c_{n-1}}{n} t^n \in \mathbb{F}_p[t]$; verify exact formal-group homomorphism in unit tests and `> 99.9%` homomorphism failures on `28,000` affine pairs $(P_1, P_2) \in E(\mathbb{F}_p)^2$ (`[pcc:unverified]`).

## 5. Panel 4: E2E Head-to-Head Benchmarks

Across all `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` targets per curve = `112` instances, `panel4_cold_rho_targets`), benchmark:
1. `W = 16` negation Pollard $\rho$ (Teske `16`-adding walk with negation map `y <-> p - y` and Brent cycle detection): verify `112/112` exact `[k_rec]G == Q`, OLS slope `~ 0.50`, `O(1)` RAM.
2. `O(1)` `E(R)` `AGM`/Carlson elliptic log: `96/96` on `E(R)` control, `0/112` on cold `E(F_p)`.
3. `O(log p)` `p`-adic Smart formal-log: `64/64` on anomalous `#E = p` control, `0/112` on cold `E(F_p)` (`[pcc:unverified]`).

## 6. Panel 5: Core Lean 4 Formalization

File: `lean/WeierstrassPFunctionEllipticLogWall.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `>= 140` public constructive theorems, `0 sorry`, zero custom axioms / `native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s` (`[pcc:unverified]`). Proves:
1. Non-orderability of every finite field / modular ring $\mathbb{Z}/p\mathbb{Z}$ ($p \ge 2$);
2. Exact homomorphism vanishing $\gcd(N, p) = 1 \implies \operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/p\mathbb{Z}) = \{0\}$ vs anomalous isomorphism $N = p$;
3. Exact $\mathbb{Z}/p^2\mathbb{Z}$ lift-fiber one-time-pad invariance and $[N]$ annihilation of the $E(\mathbb{F}_p)$ component;
4. Exact Gauss `AGM` monotonicity & quadratic-gap identities plus Carlson `R_F` $S_3$-symmetry and Weierstrass 3-root discriminant positivity over ordered rings;
5. Formal power series pole at $n = p$ (`p` non-invertible in $\mathbb{F}_p$) and $v_p(t) = 0$ non-convergence;
6. Concrete `secp256k1` non-anomalous certification ($\gcd(N, P) = 1$, $\operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/P\mathbb{Z}) = \{0\}$, `2^{128}` Pollard $\rho$ barrier) (`[pcc:unverified]`).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 `E(R)` period error `>= 1e-13`, addition error `>= 1e-10`, or `< 96/96` exact recovery invalidates Positive Control A.
- Any Panel 2 anomalous Smart formal-log failure (`< 64/64`) or `< 10x` speedup over Pollard $\rho$ at `20b` invalidates Positive Control B.
- Any unverified Pollard $\rho$ solve (`[k_rec]G != Q`) in Panel 2 or Panel 4 invalidates E2E benchmarks.
- Any `sorry`, custom axiom, `native_decide`, or `lake build` failure invalidates Panel 5.
