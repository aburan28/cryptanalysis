# Protocol — PRIME-CAUCHY-PADE-RATIONAL-INTERPOLATION-EC-WALL-20261225 (`EXP-PPAD-001`)

**Wave:** 97B
**Study ID:** `PRIME-CAUCHY-PADE-RATIONAL-INTERPOLATION-EC-WALL-20261225`
**Experiment ID:** `EXP-PPAD-001`
**Branch:** `research/prime-cauchy-pade-rational-interp-ec-20261225`
**Date:** 2026-12-25

## 1. Research Question

Low-degree rational functions $f(x) = P(x) / Q(x)$ over a prime field $\mathbb{F}_p$ have maximal polynomial degree $\sim p - 2$ when expanded as dense polynomials modulo $x^p - x$ (defeating both dense Lagrange interpolation and Ben-Or–Tiwari sparse polynomial interpolation), yet are recovered **exactly** in $O((\deg P + \deg Q)^2)$ field operations from only $\deg P + \deg Q + 2$ evaluation pairs via **Cauchy–Padé Extended-Euclidean (`EEA`) Rational Function Reconstruction** [pcc:unverified].

We ask:
1. Can Cauchy–Padé `EEA` rational interpolation recover the prime-order elliptic-curve discrete logarithm map $\mathrm{DLP}_G : x([k]G) \mapsto k \pmod N$ (for $1 \le k \le M = (N-1)/2$) or the computational Diffie–Hellman squaring map $\mathrm{SQDH} : x([k]G) \mapsto x([k^2 \bmod N]G)$ as a low-degree rational function $P(x)/Q(x)$ on cold prime-order $E(\mathbb{F}_p)$? [pcc:unverified]
2. Or does $\mathrm{DLP}_G$ saturate the maximal rational-degree ceiling $\deg(P) + \deg(Q) \ge M - 2$ ($\mathrm{rdeg} \ge \lfloor M/2 \rfloor - 1$) across all EEA convergents while genuine $E(\mathbb{F}_p)$ Lattès endomorphism maps $L_2(x) = x([2]P)$ (degree $(4,3)$) and $L_3(x) = x([3]P)$ (degree $(9,8)$) reconstruct at $100\%$ from $10$ and $20$ black-box pairs respectively? [pcc:unverified]

## 2. Exact Mathematical Pipeline

### 2.1 Cauchy–Padé Extended-Euclidean (`EEA`) Rational Reconstruction
Given $n$ distinct evaluation nodes $(x_0, y_0), \dots, (x_{n-1}, y_{n-1}) \in \mathbb{F}_p^2$ and target degree bound $(d_{\mathrm{num}}, d_{\mathrm{den}})$ with $d_{\mathrm{num}} + d_{\mathrm{den}} + 2 \le n$:
1. Construct the exact vanishing modulus $M(x) = \prod_{i=0}^{n-1} (x - x_i) \in \mathbb{F}_p[x]$ ($\deg M = n$).
2. Construct the exact Newton interpolating polynomial $H(x) \in \mathbb{F}_p[x]$ ($\deg H < n$) such that $H(x_i) = y_i$ for all $0 \le i < n$.
3. Run the Extended Euclidean Algorithm on $(r_0, t_0) = (M, 0)$ and $(r_1, t_1) = (H, 1)$:
   $$r_{j+1} = r_{j-1} - q_j r_j, \qquad t_{j+1} = t_{j-1} - q_j t_j,$$
   maintaining $s_j M + t_j H = r_j$ and $\deg(r_{j-1}) + \deg(t_j) = n$ at every step $j \ge 1$.
4. Stop at the first step $k$ with $\deg(r_k) \le d_{\mathrm{num}}$. Normalize $t_k$ to be monic, yielding $(P_{\mathrm{rec}}, Q_{\mathrm{rec}}) = (r_k / \mathrm{lc}(t_k), t_k / \mathrm{lc}(t_k))$.
5. **Completeness guarantee (proved in Lean 4):** Any coprime rational function $P/Q$ with $Q(x_i) \neq 0$, $P(x_i)/Q(x_i) = y_i$ for all $i$, and $\deg(P) + \deg(Q) < n$ appears up to a nonzero scalar as an exact EEA convergent $(r_j, t_j)$ with $\gcd(r_j, t_j) = 1$ and $\gcd(t_j, M) = 1$.

## 3. Five-Panel Experimental Design

### Panel 1 — Positive Control A: Live Cauchy–Padé `EEA` Random Rational Reconstruction
- **Domain:** $24$ primes across bit lengths $b \in \{12, 14, 16, 18, 20\}$ ($[5, 5, 5, 5, 4]$ primes per bit length), rational degrees $d \in \{2, 4, 6, 8\}$ ($96$ total instances) [pcc:unverified].
- **Protocol:** Sample coprime $(P, Q)$ with $\deg P = \deg Q = d$, $Q$ monic, evaluate on $n = 2d + 2$ training nodes and $100$ disjoint held-out nodes ($9,600$ held-out checks total), reconstruct via exact `EEA`, and record exact coefficient equality, held-out accuracy, and `fmul` scaling OLS slope in $\log_2(p)$ [pcc:unverified].
- **Polynomial-degree contrast:** Confirm explicitly that the dense polynomial expansion of $P(x)/Q(x)$ modulo $x^p - x$ has degree $\sim p - 2$ on small-prime spot checks and strictly exceeds $d$ on all $96$ instances [pcc:unverified].

### Panel 2 — Positive Control B: Live Black-Box Lattès $L_2(x)$ & $L_3(x)$ Reconstruction
- **Domain:** $24$ prime-order short-Weierstrass curves $E: y^2 = x^3 + Ax + B$ over $\mathbb{F}_p$ across $b \in \{12, 14, 16, 18\}$ ($6$ curves per bit length) [pcc:unverified].
- **Protocol:** Feed **only** black-box coordinate evaluations $(x(P_i), x([2]P_i))$ ($10$ pairs, threshold $d_{\mathrm{num}}=4$) and $(x(P_i), x([3]P_i))$ ($20$ pairs, threshold $d_{\mathrm{num}}=9$) into the Cauchy–Padé `EEA` solver.
- **Verification:** Confirm $24/24$ exact symbolic recovery of $L_2(x) = \phi_2(x)/\psi_2(x)^2$ (degree $(4,3)$), $24/24$ exact symbolic recovery of $L_3(x) = \phi_3(x)/\psi_3(x)^2$ (degree $(9,8)$), and $4,800/4,800$ ($100.0\%$) exact held-out predictions on fresh $E(\mathbb{F}_p)$ points in $O(1)$ (`OLS ~ 0.00`) [pcc:unverified].

### Panel 3 — Core Prime-Field Cold $E(\mathbb{F}_p)$ Minimal Rational-Degree & Generalization Wall
- **Panel 3A (Exhaustive Minimal Rational Degree $\mathrm{rdeg}(\mathrm{DLP}_G)$):**
  - $16$ prime-order curves across $p \in [151, 509]$ ($5$ in $[151, 250]$, $5$ in $[251, 380]$, $6$ in $[381, 509]$) [pcc:unverified].
  - Over the full $x$-domain $M = (N-1)/2$ ($\mathrm{DLP}_G(x([k]G)) = k$ for $1 \le k \le M$), run exact full-trace `EEA` on $(M(x), H(x))$, inspecting **every** valid convergent $(r_j, t_j)$ with $\gcd(r_j, t_j) = 1$ and $t_j(x_k) \neq 0$ for all $1 \le k \le M$.
  - Record exact $d_{\min} = \min_j \max(\deg r_j, \deg t_j)$ and $\mathrm{sum}_{\min} = \min_j (\deg r_j + \deg t_j)$, plus a matched random-bijection null control and $L_2(x)$ on the same $M$ nodes [pcc:unverified].
- **Panel 3B (Cold Generalization Audit on $\mathrm{DLP}_G$ and $\mathrm{SQDH}$):**
  - $28$ cold prime-order curves across $b \in \{12, 13, 14, 15, 16, 17, 18\}$ ($4$ curves per bit length) [pcc:unverified].
  - Fit Cauchy–Padé $(d, d)$ rational approximants to $\mathrm{DLP}_G$ for $d \in \{4, 8, 16, 24\}$ ($112$ fits) and to $\mathrm{SQDH}: x([k]G) \mapsto x([k^2 \bmod N]G)$ for $d \in \{4, 8, 16\}$ ($84$ fits).
  - Evaluate each fit on $1,000$ fresh held-out targets per curve ($28,000$ distinct held-out targets total), recording exact match accuracy, LSB `AUC`, and Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}}$ (bits) [pcc:unverified].

### Panel 4 — Live Head-to-Head E2E Benchmarks
Compare $5$ live arms across the $28$ cold curves ($12..18\text{b}$, $4$ target challenges per curve $= 112$ challenges per cold arm) plus the Panel 1 & Panel 2 controls:
1. `cauchy_pade_random_rational_o1` ($96/96$, `OLS ~ 0.00`) [pcc:unverified]
2. `cauchy_pade_lattes_l2_l3_o1` ($48/48$, $4,800/4,800$ held-out, `OLS ~ 0.00`) [pcc:unverified]
3. `cold_ec_pollard_rho_w16_neg` ($112/112$ verified `[k_rec]G == Q`, $W=16$ negation-map Pollard rho, `OLS ~ 0.50`, $O(1)$ RAM) [pcc:unverified]
4. `cold_ec_cauchy_pade_dlp_probe` ($d=24$, $50$ training pairs, $0/28$ curves / $0/112$ targets solved; plus exact full-domain `EEA` cost floor $\Theta(M^2)$ with `OLS ~ 2.00`) [pcc:unverified]
5. `cold_ec_cauchy_pade_sqdh_probe` ($d=16$, $34$ training pairs, $0/28$ curves / $0/112$ targets solved) [pcc:unverified]

### Panel 5 — Zero-Dependency Core Lean 4 Formalization
- File: `lean/CauchyPadeRationalInterpEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`) [pcc:unverified].
- Formalizes: polynomial root-count bound over a field, Cauchy–Padé rational uniqueness theorem, EEA Bézout / determinant / exact degree-drop sum invariants, EEA completeness theorem for all valid low-degree rational functions, Lattès $L_2$/$L_3$ degree bounds vs maximal rational-degree counting ceiling, and the $\Omega(N^2)$ vs $\Omega(\sqrt{N})$ wall including explicit `secp256k1` ($2^{256}$) lower bounds [pcc:unverified].

## 4. Integrity & Reproducibility Gates
- Zero external crates in Rust (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` clean, `timeout 15 cargo test --release < 2 s`).
- All PRNG streams pinned in immutable `SEEDS.json` (`splitmix64-v1`).
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`), pinned `otto` certificate checker + `otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, and `tools/prepush_research_gate.py --base origin/main` `STATUS: OK`.
