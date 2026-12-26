# Protocol: Legendre `1`-Parameter Deformation Family, Hasse–Igusa Picard–Fuchs ODE, & Cross-Curve Moduli Decoupling Audit on Cold Prime-Field $E(\mathbb{F}_p)$ (`PRIME-PICARD-FUCHS-IGUSA-MODULI-DEFORMATION-20261225`)

- **Study ID:** `PRIME-PICARD-FUCHS-IGUSA-MODULI-DEFORMATION-20261225`
- **Expspec ID:** `EXP-PFIM-001`
- **Branch:** `research/prime-picard-fuchs-igusa-moduli-20261225`
- **Directory:** `research/prime_field_picard_fuchs_igusa_moduli_20261225`
- **Seed Manifest:** `SEEDS.json` (frozen in Commit 1; immutable across all runs)
- **Hygiene:** Every quantitative threshold, empirical count, ratio, exponent, and finding is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Research Question

Does the algebraic structure of the Legendre $1$-parameter elliptic moduli family
$$E_\lambda : y^2 = x(x - 1)(x - \lambda), \qquad \lambda \in \mathbb{F}_p \setminus \{0, 1\},$$
— specifically its exact Hasse–Igusa supersingular polynomial $H_p(\lambda) = \sum_{k=0}^{(p-1)/2} \binom{(p-1)/2}{k}^2 \lambda^k \pmod p$, the exact Picard–Fuchs hypergeometric ODE
$$\lambda(1-\lambda) H_p''(\lambda) + (1 - 2\lambda) H_p'(\lambda) - 4^{-1} H_p(\lambda) \equiv 0 \pmod p,$$
the Deuring–Igusa Frobenius trace congruence $H_p(\lambda) \equiv (-1)^{(p-1)/2} a_p(E_\lambda) \pmod p$, and proximity along the $\lambda$-line or $j$-line to weak moduli fibers (supersingular roots $H_p(\lambda_{\mathrm{ss}}) = 0$ vulnerable to $k = 2$ MOV, and $B$-smooth-order neighbors $E_{\lambda + \delta}$ vulnerable to Pohlig–Hellman) — leak **any** sub-$\rho$ advantage or scalar information into cold prime-order ECDLP on either the cleared Legendre prime-order subgroup $G = [4]E_\lambda(\mathbb{F}_p)$ ($|G| = r$ prime) or generic cofactor-$1$ prime-order Short Weierstrass curves $E_{A, B}(\mathbb{F}_p)$ (`[pcc:unverified]`)?

## 2. Experimental Design (4 Panels)

All computations are implemented in a zero-dependency Rust crate (`native/`, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release < 2 s`) using only deterministic seeds from `SEEDS.json`, paired with a zero-dependency Core Lean 4 (`v4.34.1`) formalization (`lean/`, `>= 80` theorems, `0 sorry`, `< 15 s` build `[pcc:unverified]`).

### Panel 1 — Live Positive Control A: Exact Hasse–Igusa Polynomial, Picard–Fuchs ODE, Deuring–Igusa Congruence, & Igusa Simple-Roots Theorem (`40` odd primes `p in [11, 509]`)
For each of `40` odd primes $p \in [11, 509]$ pinned in `SEEDS.json` (`[pcc:unverified]`):
1. Construct $H_p(\lambda) = \sum_{k=0}^{(p-1)/2} \binom{(p-1)/2}{k}^2 \lambda^k \in \mathbb{F}_p[\lambda]$ exactly.
2. Verify polynomial-level exact annihilation under the Picard–Fuchs hypergeometric operator:
   $$\lambda(1 - \lambda) H_p''(\lambda) + (1 - 2\lambda) H_p'(\lambda) - 4^{-1} H_p(\lambda) \equiv 0 \pmod p$$
   for every degree coefficient (`100.0%` exact identity `[pcc:unverified]`).
3. Verify Igusa's simple-roots theorem via exact polynomial Euclidean GCD in $\mathbb{F}_p[\lambda]$: $\gcd(H_p(\lambda), H_p'(\lambda)) = 1$ (`0` repeated roots across all `40` primes `[pcc:unverified]`).
4. Exhaustively count $\#E_\lambda(\mathbb{F}_p) = p + 1 - a_p(E_\lambda)$ over **all** $\lambda \in \mathbb{F}_p \setminus \{0, 1\}$, verifying:
   - `100.0%` exact Deuring–Igusa Frobenius trace congruence $H_p(\lambda) \equiv (-1)^{(p-1)/2} a_p(E_\lambda) \pmod p$ (`[pcc:unverified]`),
   - `100.0%` exact supersingular root correspondence $H_p(\lambda) \equiv 0 \pmod p \iff a_p(E_\lambda) = 0$ (`[pcc:unverified]`).

### Panel 2 — Live Positive Control B: Easy-Moduli Neighbors (`H_p(lambda_ss) = 0` Live `k = 2` MOV & Smooth-Order `E_{lambda + delta}` Pohlig–Hellman, `12b..20b`)
Across `5` bit-lengths $b \in \{12, 14, 16, 18, 20\}$ (`4` primes per bit-length = `20` primes total, `2` targets per curve = `40` solves per weak-neighbor arm `[pcc:unverified]`):
1. **Arm B1 — Supersingular `H_p(lambda_ss) == 0` Live `k = 2` MOV ($\mathbb{Z}[i]$ Index Calculus):**
   - Select primes $p \equiv 3 \pmod 4$ of bit-length $b$ with $p + 1 = 4 r$ ($r$ prime) so $E_{-1} : y^2 = x(x-1)(x+1)$ satisfies $H_p(-1) \equiv 0 \pmod p$ (checked explicitly via $H_p$) and $|G| = r$ prime on $G = [4]E_{-1}(\mathbb{F}_p)$ (`[pcc:unverified]`).
   - Compute the exact Miller Tate pairing $e_T(G, \phi(G)) = \zeta \in \mu_r \subset \mathbb{F}_{p^2}^*$ and $e_T(Q, \phi(G)) = \zeta^k$ using the distortion map $\phi(x, y) = (-x, i y)$.
   - Solve the $\mu_r$ discrete log via live 2D Gauss-reduced $\mathbb{Z}[i]$ index calculus (split Gaussian prime factor base $q \equiv 1 \pmod 4$, $q \le B$, exact linear algebra over $\mathbb{F}_r$), verifying `[k_rec]G == Q` on `100.0%` of targets and measuring OLS log-log exponent $\alpha_{\mathrm{MOV}} < 0.35$ (`[pcc:unverified]`).
2. **Arm B2 — Smooth-Order Neighbor `E_{lambda + delta}` Live Pohlig–Hellman (`delta <= 32`):**
   - For each prime, start from a cold Legendre curve $E_{\lambda_0}$ ($|G_0| = r_0$ prime) and locate a $B$-smooth-order neighbor $E_{\lambda_0 + \delta}$ with $1 \le \delta \le 32$ and $\operatorname{lpf}(\#E_{\lambda_0 + \delta}) \le 101$ (`[pcc:unverified]`).
   - Solve live ECDLP on the maximal cyclic subgroup of $E_{\lambda_0 + \delta}(\mathbb{F}_p)$ via exact prime-power Pohlig–Hellman + BSGS + CRT, verifying `[k_rec]G == Q` on `100.0%` of targets, OLS exponent $\alpha_{\mathrm{PH}} < 0.25$, and `>= 10x..500x` speedup over matched cold `W = 16` `<-1>`-Pollard $\rho$ (`[pcc:unverified]`).

### Panel 3 — Core Cold Prime-Field `E(F_p)` Audit: Cross-Curve Moduli Deformation Decoupling, Tate Orthogonality, & E2E ECDLP Benchmarks (`32` Cold Curves per Family, `12b..18b`)
Across `b in {12, 14, 16, 18}` (`8` curves per bit-length = `32` cold Legendre curves $E_{\lambda_0}$ with cleared prime-order subgroup $G_0 = [4]E_{\lambda_0}(\mathbb{F}_p)$ of prime order $r_0$, AND `32` generic cofactor-`1` prime-order Short Weierstrass curves $E_{A, B}$ of prime order $N_0$ `[pcc:unverified]`):
1. **Cross-Curve Coprimality & Tate Zero-Homomorphism Audit (`1,024` Legendre pairs + `1,024` Short Weierstrass pairs):**
   - Scan `32` non-singular neighbors $E_{\lambda_0 + \delta}$ ($\delta \ge 1$) and `32` non-singular neighbors $E_{A, B + \delta}$ ($\delta \ge 1$), verifying $t(E_0) \ne t(E_\delta)$ and $\gcd(r_0, \#E_\delta) = 1$ (implying $\operatorname{Hom}(G_0, E_\delta(\mathbb{F}_p)) = \{0\}$ by Lagrange + Tate's Isogeny Theorem), plus verifying `100.0%` coprimality against all weak/smooth/supersingular neighbors (`[pcc:unverified]`).
2. **Cross-Curve $\lambda$-Interpolation & Moduli-Leakage Audit (`16,384` Legendre + `16,384` SW = `32,768` Cold Targets):**
   - Across `512` cold targets $Q = [k]G_0$ per curve (`16,384` per family), evaluate `5` moduli-deformation channels:
     - `hp_derivative_channel`: algebraic combination of $x(Q)$ with $H_p(\lambda_0)$ and $H_p'(\lambda_0)$,
     - `j_neighbor_trace_channel`: combination of $x(Q)$ with $j(E_{\lambda_0})$ and neighbor Frobenius traces $a_p(E_{\lambda_0 \pm 1})$,
     - `lambda_lagrange_extrap`: degree-3 $\mathbb{F}_p$-Lagrange extrapolation of $x([k]G_{\lambda_0 + \delta})$ from `4` neighboring curves (including smooth-order neighbors) evaluated at $\lambda_0$ (paired with a live low-degree algebraic-section positive control recovering `100.0%`, `AUC = 1.0000` `[pcc:unverified]`),
     - `ss_distance_channel`: $\lambda$-distance to nearest supersingular root of $H_p$ and $|H_p(\lambda_0)|_p / p$ vs scalar bits and Pollard-$\rho$ hardness,
     - `sw_b_lagrange_extrap`: cross-curve $B$-Lagrange extrapolation on `32` cofactor-`1` Short Weierstrass curves (`16,384` targets).
   - Measure ROC-AUC, Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}}$ (bits), and standardized $Z$-score; verify `AUC in [0.49, 0.51]`, `MI_bc = 0.0000` bits (`< 0.0005`), and `max |Z| < 2.0` (`[pcc:unverified]`).
3. **End-to-End Live ECDLP Benchmarks (`12b..18b`, `100.0%` `[k_rec]G == Q` `[pcc:unverified]`):**
   - Compare four live solvers on matched bit-lengths `12b, 14b, 16b, 18b` (`4` curves per bit-length × `2` targets = `32` solves per arm, `128` total E2E solves, plus `20b` extension for MOV/PH/cold-rho `[pcc:unverified]`):
     - Supersingular $H_p = 0$ live `k = 2` MOV ($\alpha < 0.35$),
     - Smooth-order neighbor $E_{\lambda + \delta}$ live Pohlig–Hellman ($\alpha < 0.25$),
     - Cold prime-order $E(\mathbb{F}_p)$ matched `W = 16` cycle-free `<-1>`-Pollard $\rho$ ($\alpha \approx 0.50$, $O(1)$ RAM, both Legendre cleared-$4$ and SW cofactor-$1$),
     - Moduli-filtered $m = 2$ Semaev $S_3$ index calculus on cold prime-order $E(\mathbb{F}_p)$ ($\alpha \ge 0.65$, verified $S_3(x_i, x_j, x_R) = 0 \pmod p$ on every relation and `[k_rec]G == Q` via exact $\mathbb{F}_r$ Gaussian elimination, losing `100.0%` to cold `<-1>`-rho `[pcc:unverified]`).

### Panel 4 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization (`>= 80` Theorems, `0 sorry`)
Formalize in `lean/PicardFuchsIgusaModuli.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build `[pcc:unverified]`):
1. Constructive odd-prime reflection identity `2 * (m - k) == -(2 * k + 1) mod (2 * m + 1)` and exact binomial recurrence `4 * (k + 1)^2 * c_{k + 1} == (2 * k + 1)^2 * c_k mod p` for $c_k = \binom{m}{k}^2$.
2. Exact coefficient-by-coefficient Picard–Fuchs ODE theorem: every polynomial satisfying the hypergeometric recurrence satisfies $4\lambda(1-\lambda) H''(\lambda) + 4(1 - 2\lambda) H'(\lambda) - H(\lambda) \equiv 0 \pmod p$ identically at every degree $k$, specialized to $H_p(\lambda)$, plus Igusa's double-root elimination step and $H_p(-1) = 0$ for $p \equiv 3 \pmod 4$.
3. Exact cross-curve coprimality and Tate zero-homomorphism theorem: $\gcd(r, M) = 1 \implies \forall \phi \in \operatorname{Hom}(\mathbb{Z}/r\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}),\ \forall x,\ \phi(x) = 0$, proving zero moduli-deformation transport from weak neighbors onto cold prime-order $E(\mathbb{F}_p)$, plus cofactor-$4$ clearing and curve-invariant zero-leakage identities.

## 3. Falsification & Invalidation Criteria

- **Invalidation:** Any failure of the exact Picard–Fuchs ODE identity, Deuring–Igusa trace congruence, Igusa simple-roots theorem, or any live solver failing `[k_rec]G == Q` verification invalidates the run.
- **Falsifier (Sub-Rho Moduli Leakage):** The scoped negative conclusion would be falsified if any cold prime-order moduli-deformation channel achieved `|AUC - 0.5| > 0.02`, `MI_bc > 0.01` bits, or `|Z| >= 3.5` across `16,384` targets, OR if moduli-filtered $m = 2$ $S_3$ IC beat matched `W = 16` `<-1>`-Pollard $\rho$ on cold prime-order $E(\mathbb{F}_p)$ (`[pcc:unverified]`).
