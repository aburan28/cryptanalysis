# Study Protocol: `PRIME-ELLIPTIC-DIVISIBILITY-NETS-STANGE-WARD-EC-WALL-20261225` (`EXP-PEDS-001`)

**Wave:** 92B (`research/prime-elliptic-divisibility-nets-ward-20261225`)
**Question:** Ward–Shipsey–Stange Elliptic Divisibility Sequences (`EDS`: $W_{m+n} W_{m-n} = W_{m+1} W_{m-1} W_n^2 - W_{n+1} W_{n-1} W_m^2$ for normalized $W_1 = 1$) and 2D Stange Elliptic Nets encode scalar multiplication $[k]G$ purely as a Somos-4 bilinear recurrence with $O(\log k)$ Shipsey double-and-add evaluation, exact rank of apparition $r = N$ ($W_k \equiv 0 \pmod p \iff N \mid k$), and exact $O(\log N)$ Stange Tate-pairing computation on pairing-friendly curves. Does the bilinear `EDS` / Stange elliptic-net recurrence, `EDS` periodicity mod $p$, or $\mathbb{Z}$-lift primitive-divisor structure expose ANY sub-$\rho$ ($< O(\sqrt{N})$) shortcut for inverting $Q = [k]G$ on cold prime-order $E(\mathbb{F}_p)$?

All expected numbers, thresholds, ratios, and exponents in this pre-registered protocol are `[pcc:unverified]`.

---

## 1. Exact Mathematical Formulation

### 1.1 Normalized Elliptic Divisibility Sequence (`EDS`) on $E: y^2 = x^3 + Ax + B$
For a prime-order curve $E(\mathbb{F}_p)$ ($p > 3$) with generator $G = (x_1, y_1)$ of prime order $N \ge 5$, define the normalized division-polynomial sequence $W_n = \psi_n(G) \in \mathbb{F}_p$:
- $W_0 = 0$, $W_1 = 1$, $W_2 = 2 y_1$,
- $W_3 = 3 x_1^4 + 6 A x_1^2 + 12 B x_1 - A^2$,
- $W_4 = 4 y_1 (x_1^6 + 5 A x_1^4 + 20 B x_1^3 - 5 A^2 x_1^2 - 4 A B x_1 - 8 B^2 - A^3)$,
- Antisymmetry: $W_{-n} = -W_n$.

For all $m \ge n \ge 1$, the **Ward–Somos-4 bilinear recurrence** holds identically:
$$W_{m+n} W_{m-n} = W_{m+1} W_{m-1} W_n^2 - W_{n+1} W_{n-1} W_m^2 \pmod p.$$
Whenever $[k]G \neq \mathcal{O}$ (equivalently $W_k \not\equiv 0 \pmod p$), the exact affine coordinates are:
$$x([k]G) = x_1 - \frac{W_{k-1} W_{k+1}}{W_k^2} \pmod p, \qquad y([k]G) = \frac{W_{2k}}{2 W_k^4} \pmod p.$$

### 1.2 Shipsey's $O(\log k)$ Double-and-Add `EDS` Algorithm
Maintain the centered 8-term block $V(k) = (W_{k-3}, W_{k-2}, W_{k-1}, W_k, W_{k+1}, W_{k+2}, W_{k+3}, W_{k+4})$ initialized at $k = 1$ with $W_5 = W_4 W_2^3 - W_3^3$ and precomputed $W_2^{-1} \bmod p$:
- Odd indices: $W_{2m+1} = W_{m+2} W_m^3 - W_{m-1} W_{m+1}^3$,
- Even indices: $W_{2m} = W_m (W_{m+2} W_{m-1}^2 - W_{m-2} W_{m+1}^2) W_2^{-1}$.
Each bit of $k$ advances $V(k) \mapsto V(2k)$ or $V(2k+1)$ in $O(1)$ field multiplications and zero loop divisions, evaluating $V(k)$ (and $W_N = 0$) in exact $O(\log k)$ arithmetic.

### 1.3 Exact 2D Stange Elliptic Net & Reduced Tate Pairing
For $P = (x_P, y_P)$ of order $N$ and $Q = (x_Q, y_Q)$ with $x_P \neq x_Q$, the normalized 2D Stange elliptic net $\Omega(m, n)$ satisfies $\Omega(0,0) = 0$, $\Omega(1,0) = \Omega(0,1) = \Omega(1,1) = 1$, $\Omega(m, 0) = \psi_m(P)$, $\Omega(1, -1) = x_Q - x_P$, $\Omega(2, 1) = 2x_P + x_Q - \left(\frac{y_Q - y_P}{x_Q - x_P}\right)^2$, and the 3-term net identity for all $p, q, r \in \mathbb{Z}^2$:
$$\Omega(p+q)\Omega(p-q)\Omega(r)^2 + \Omega(q+r)\Omega(q-r)\Omega(p)^2 + \Omega(r+p)\Omega(r-p)\Omega(q)^2 = 0.$$
Tracking the 8-term first row $A(m) = (\Omega(m-3, 0), \dots, \Omega(m+4, 0))$ and 4-term second row $B(m) = (\Omega(m-1, 1), \Omega(m, 1), \Omega(m+1, 1), \Omega(m+2, 1))$ computes $\Omega(N+1, 0)$ and $\Omega(N+1, 1)$ in $O(\log N)$ operations using only precomputed $\Omega(2, 0)^{-1}$ and $\Omega(1, -1)^{-1}$ (zero divisions in the loop). The reduced Tate pairing over $\mathbb{F}_{p^k}$ is:
$$e_N(P, Q) = \left(\frac{\Omega(N+1, 1)}{\Omega(N+1, 0)}\right)^{(p^k - 1)/N}.$$

### 1.4 Unifying Obstruction Identity on Cold Prime-Order $E(\mathbb{F}_p)$
1. **Rank of apparition & Ayad–Ward quasi-periodicity:** For prime $N$, $W_j \not\equiv 0 \pmod p$ for all $1 \le j < N$, $W_N \equiv 0 \pmod p$, and $W_{n+N} \equiv a b^n W_n \pmod p$ with $b = W_{N+2}/(W_{N+1} W_2)$ and $a = W_{N+1}/b$. Despite the quadratic Somos-4 recurrence, the $\mathbb{F}_p$ Berlekamp–Massey linear complexity over length $2N$ saturates $\ge N/2$ (no low-degree linear recurrence).
2. **Gauge invariance & coordinate-only underdetermination:** For any $c \in \mathbb{F}_p^*$, $W'_n = c^{n^2 - 1} W_n$ satisfies the exact Ward recurrence and shifts $R_k = W_{k-1}W_{k+1}/W_k^2$ by $c^2$ (strictly invariant for $c = -1$). Given only $(G, Q = [k]G)$, $x(Q) = x_1 - R_k$ fixes only $R_k$, leaving $W_k \in \mathbb{F}_p^*$ and the 8-term Shipsey block $V(k)$ completely underdetermined.
3. **$\mathbb{F}_p$-rational Stange net collapse:** When $Q = [k]G \in E(\mathbb{F}_p)$, the unreduced 2D net ratio satisfies $\Omega(N+1, 1)/\Omega(N+1, 0) = b^k (W_k / W_{k+1})^N \pmod p$. When $\gcd(N, p-1) = 1$ (cold prime-order curve, embedding degree $> 1$), every element of $\mathbb{F}_p^*$ is an $N$-th power, so the reduced $\mathbb{F}_p$ Tate pairing collapses identically to $1$ and the unreduced ratio is completely blinded by the bijection $x \mapsto x^N$ applied to $W_k / W_{k+1}$.

---

## 2. Five-Panel Experimental Design

### Panel 1: Exact Ward `EDS` & Shipsey $O(\log k)$ Double-and-Add Positive Control A
- **Corpus:** `24` prime-order curves `E(F_p)` across bit lengths `[12, 14, 16, 18, 20]` (`[4, 5, 5, 5, 5]` = `24` curves, deterministic `SEEDS.json` streams) `[pcc:unverified]`.
- **Measurements:**
  1. `100.0%` exact Ward recurrence check across `20` random `(m, n)` pairs per curve (`480/480` checks) `[pcc:unverified]`.
  2. `100.0%` exact affine coordinate identity $x([k]G) = x_1 - W_{k-1} W_{k+1} / W_k^2 \pmod p$ and $y([k]G) = W_{2k} / (2 W_k^4) \pmod p$ across `10` indices per curve (`240/240` checks) `[pcc:unverified]`.
  3. `100.0%` exact parity between Shipsey $O(\log k)$ double-and-add (`8`-term block), sequential `EDS` (`k <= 200`), and direct scalar multiplication `[k]G` (`24/24` curves), with forward `OLS` slope $\approx 0.0$ vs linear scan `OLS ~ 1.0` `[pcc:unverified]`.
  4. `100.0%` exact rank of apparition: $W_N \equiv 0 \pmod p$ via Shipsey `V(N)` and $W_j \not\equiv 0 \pmod p$ for sampled/verified non-multiples (`24/24` curves) `[pcc:unverified]`.

### Panel 2: Live `k = 2` Stange Elliptic Net Tate Pairing & Over-$\mathbb{Z}$ `37a1` Quadratic Height Control B
- **Panel 2A (`k = 2` Supersingular Stange Net Control):**
  - **Corpus:** `16` supersingular `k = 2` curves $E: y^2 = x^3 + x$ over $\mathbb{F}_p$ ($p \equiv 3 \pmod 4$, $p = 4 m N - 1$, prime subgroup order $N$ across `[12, 15, 18, 20]` bits $\times$ `4` curves = `16` curves) with distortion map $\phi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$ `[pcc:unverified]`.
  - **Checks:** `100.0%` exact agreement between 2D Stange Elliptic Net $e_N(P, \phi(Q))$ and Miller's algorithm (`16/16`), `100.0%` exact bilinearity $e_N(G, \phi([k]G)) = e_N(G, \phi(G))^k$ (`16/16`), and live sub-$\rho$ ECDLP recovery via Gaussian-integer $T_2(\mathbb{F}_p)$ index calculus (`16/16` verified solves, `OLS < 0.35 << 0.50` vs matched Pollard $\rho$) `[pcc:unverified]`.
- **Panel 2B (Over-$\mathbb{Z}$ Ward `EDS` Quadratic Height Control):**
  - **Curve:** Rational rank-1 elliptic curve `37a1` in short Weierstrass form $Y^2 = X^3 - 16X + 16$ with generator $P = (0, 4)$ `[pcc:unverified]`.
  - **Checks:** Exact arbitrary-precision `BigInt` computation of $W_1, \dots, W_{25} \in \mathbb{Z}$, verification of exact Ward recurrence in $\mathbb{Z}$ and exact gauge relation $W_n = 2^{n^2 - 1} w_n$ (linking to minimal `37a1` Somos-4 sequence), quadratic height fit $\log_2 |W_k| = c k^2 + O(1)$ with $R^2 > 0.995$, and `O(1)` index recovery $\hat{k} = \operatorname{round}(\sqrt{(\log_2|W_k| + 1)/c})$ (`23/23` exact on $k = 3..25$) contrasted with mod-$p$ collapse `[pcc:unverified]`.

### Panel 3: Core Prime-Field Cold $E(\mathbb{F}_p)$ `EDS` / Stange Net Quadruple Wall
- **Panel 3A (Rank-of-Apparition, Quasi-Periodicity & Berlekamp–Massey Wall):**
  - **Corpus:** `16` cold prime-order curves across `[8, 9, 10, 11]` bits (`4` curves each).
  - **Checks:** Exhaustive rank of apparition $r = N$ (`16/16` exact, `0/16` intermediate zeros in $1..N-1$), `100.0%` exact Ayad–Ward quasi-periodicity $W_{n+N} \equiv a b^n W_n \pmod p$ for all $0 \le n < N$, and exact $\mathbb{F}_p$ Berlekamp–Massey linear complexity $L(W_{0..2N-1}) \ge N/2$ with `OLS ~ 1.0` and $R^2 > 0.999$ `[pcc:unverified]`.
- **Panel 3B (Gauge-Scaling & Coordinate-Only Inversion Obstruction):**
  - **Corpus:** `28` cold prime-order curves across `[12, 13, 14, 15, 16, 17, 18]` bits (`4` curves each, $\gcd(N, p-1) = 1$, $N \nmid p+1$).
  - **Checks:** `100.0%` exact gauge invariance $W'_n = c^{n^2-1} W_n$ preserving Ward recurrence and shifting $R_k$ by $c^2$ (`28/28` curves, `100.0%` invariant at $c = -1$), plus empirical audit across `28,000` cold targets confirming that $R_k = x_1 - x([k]G)$ leaves $W_k \in \mathbb{F}_p^*$ statistically unconstrained (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`.
- **Panel 3C (Cold $E(\mathbb{F}_p)$ Stange Net Self-Pairing Triviality & Zero-Leakage Audit):**
  - **Corpus:** Same `28` cold curves (`12b..18b`), `1,000` targets per curve = `28,000` targets.
  - **Checks:** `28,000/28,000` (`100.0%`) exact identity $\Omega(N+1, 1)/\Omega(N+1, 0) \equiv b^k (W_k/W_{k+1})^N \pmod p$, `28,000/28,000` (`100.0%`) collapse of the reduced $\mathbb{F}_p$ Stange pairing to `1`, and zero statistical leakage from both $R_k = x_1 - x([k]G)$ and unreduced $\Omega(N+1, 1)/\Omega(N+1, 0)$ against `MSB(k)`, `LSB(k)`, and `k mod 3` (`AUC in [0.493, 0.507]`, `|Z_AUC| < 2.5`, `MI_bc <= 0.0002` bits) `[pcc:unverified]`.

### Panel 4: End-to-End Live Benchmarks
- Live comparison across `5` solvers:
  1. `stange_net_k2_tate_subrho_control` (`16/16` verified on `k = 2` curves `12b..20b`, strictly sub-$\rho$ `OLS < 0.35`) `[pcc:unverified]`.
  2. `shipsey_eds_forward_ologn_control` (`24/24` verified on prime-order curves `12b..20b`, $O(\log N)$ forward evaluation) `[pcc:unverified]`.
  3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified on `28` cold curves `12b..18b` $\times$ `4` seeds, $O(\sqrt{N})$, $O(1)$ RAM) `[pcc:unverified]`.
  4. `cold_ec_eds_ratio_probe` (`0/28` cold solves on `28` cold curves `12b..18b`) `[pcc:unverified]`.
  5. `cold_ec_stange_fp_net_probe` (`0/28` cold solves on `28` cold curves `12b..18b`, `100.0%` degenerate over $\mathbb{F}_p$) `[pcc:unverified]`.

### Panel 5: Core Lean 4 Formalization (`lean/EllipticDivisibilityNetsWardWall.lean`)
- Zero external dependencies (`leanprover/lean4:v4.34.1`), `>= 120` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms `[propext, Quot.sound]` only, build `< 15 s` `[pcc:unverified]`.

---

## 3. Execution, Runtime, and Verification Gates
- **Zero-dep Rust crate (`native/`):** `#![forbid(unsafe_code)]`, empty `[dependencies]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` `< 2 s`.
- **Clean-tree `benchrec`:** `timeout 30` wrapped execution, total `benchrec` wall time `< 5 s` (strictly `< 20 s`), `commit_dirty: false`.
- **Otto audit & prose lint:** `/home/adamburan/work/otto/bin/otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md` all exit `0`.
- **Artifacts:** `REPORT.{md,svg,pdf}` all `< 64 KiB`, `native/target/` and `lean/.lake/` deleted before final commit, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
