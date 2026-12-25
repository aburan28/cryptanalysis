# Protocol: INVERTIBLE-HINT-MAX-AGREEMENT-20261222

- **Experiment Tag:** `INVERTIBLE-HINT-MAX-AGREEMENT-20261222`
- **Schema ID:** `EXP-INVERTIBLE-HINT-MAX-AGREEMENT-001` (`crypto.experiment/v1`)
- **Date Frozen:** `2026-12-22`
- **Branch:** `research/prime-invertible-hint-subset-20261222`
- **Directory:** `research/prime_field_invertible_hint_subset_20261222/`
- **Target Atlas Lead:** `LEAD-EXO-invertible-hint-subset` (*"The invertible half: dense, cheaply recognizable AND cheaply invertible subsets of `E(F_p)`"*, `RQ-ECDLP-bc7a54`, `H-ECDLP-f6a43a`, resolving unrun census `EV-ECDLP-924941`)

## 1. Scientific Question & Mechanism Under Test

Prior formalization and empirical work (`isogeny-labs/cryptanalysis#3352`, together with Lange–Winterhof COCOON 2002 / AAECC 2003 and Kiltz–Winterhof 2004) establishes that **full** polynomial interpolation of the discrete logarithm $k = \log_G(P)$ across all of $E(\mathbb{F}_p)^*$ requires degree $\Omega(n)$. However, full interpolation is strictly stronger than what an attacker needs to break the generic $\Theta(\sqrt{n})$ barrier:

- **The Invertible-Hint-Subset Mechanism (`LEAD-EXO-invertible-hint-subset`):** Suppose there exists a **dense subset** $D \subset E(\mathbb{F}_p)^*$ of size $|D| \ge n^\alpha$ with $\alpha > 1/2$ that is simultaneously:
  1. **Cheaply recognizable ($\chi$)** in $\operatorname{poly}(\log p)$ operations from affine coordinates $(x(P), y(P))$ (either explicitly via a coordinate window such as $D_\alpha = \{P : x(P) < p^\alpha\}$, or implicitly via **Lemma V** of `H-ECDLP-f6a43a`: any candidate algebraic hint $\hat{k} = \omega(x(P), y(P))$ certifies its own membership via a single check $[\hat{k}]G \stackrel{?}{=} P$), and
  2. **Cheaply invertible ($\omega$)** in $\operatorname{poly}(\log p)$ operations via a low-degree polynomial or implicit low-bidegree algebraic relation $H(x(P), y(P), \log_G(P)) \equiv 0 \pmod p$ (or $\pmod n$) holding for every $P \in D$.
- **Attack Consequence:** Under uniform random self-reduction $R_i = [r_i]G + Q$ ($r_i \xleftarrow{\$} \mathbb{Z}/n\mathbb{Z}$), each probe lands in $D$ independently with probability $|D| / n \ge n^{\alpha - 1}$, hitting $D$ and recovering $\log_G(Q) \equiv \omega(R_i) - r_i \pmod n$ in expected **$n / |D| \le n^{1 - \alpha} < \sqrt{n}$** group steps with $O(1)$ memory and **zero** $P \cdot T = n$ Bernstein–Lange table precomputation.
- **Why Analytic Bounds Left `(1/2, 3/4]` Open (`H-ECDLP-f6a43a`):** Kohel–Shparlinski / Ahmadi–Shparlinski mixed character-sum bounds carry an $O(d \sqrt{p} \log p)$ Weil completion floor, excluding total polylog hints only above $\alpha = 1/2$ up to $\sqrt{p} \log p$ constants and promised-input hints only for $\alpha > 3/4$, while `EV-ECDLP-924941` expired unrun (`O-IMPEDIMENT`) and the 2026-11-10 RANSAC triage could not resolve subset densities below $\sim 15\%$.

This protocol executes a complete, deterministic, multi-threaded Rust + Lean 4 census of maximal algebraic subset agreement on the discrete-log graph
$$\Gamma_E = \bigl\{(x([k]G),\, y([k]G),\, k) : 1 \le k \le n - 1\bigr\} \subset \mathbb{F}_p \times \mathbb{F}_p \times \{1, \dots, n - 1\}$$
against matched generic-group permutation nulls $\Gamma_{\text{perm}}$ and a planted $\alpha = 0.65$ algebraic-hint positive control.

## 2. Frozen Matrix, Prime Ladder & Curve Eligibility

- **Prime Ladder (`5` primes):** $p \in \{101, 257, 509, 1009, 2053\}$.
- **Independent Replication Streams (`2` streams):** `Stream A` and `Stream A'`, seeded from frozen 64-bit SplitMix64 roots in `SEEDS.json`.
- **Curve Eligibility Gates (`10` primary `(p, stream)` curve instances):**
  For each $(p, \text{stream})$, candidates $E_{a,b} : y^2 \equiv x^3 + a x + b \pmod p$ are drawn deterministically with $a, b \in \{1, \dots, p - 1\}$ and accepted iff:
  1. Non-singular: $\Delta \equiv -16(4a^3 + 27b^2) \not\equiv 0 \pmod p$.
  2. Non-special $j$-invariant: $a \not\equiv 0 \pmod p$ and $b \not\equiv 0 \pmod p$, so $j(E_{a,b}) \notin \{0, 1728\} \pmod p$ (quotienting out extra $\mu_4 / \mu_6$ endomorphism orbits).
  3. Prime group order: $n = \#E_{a,b}(\mathbb{F}_p)$ is prime.
  4. Ordinary & non-anomalous: trace $t_E = p + 1 - n$ satisfies $t_E \not\equiv 0 \pmod p$ and $n \neq p$ ($t_E \neq 1$).
  5. Cross-stream isomorphism separation: at each prime $p$, `Stream A'` additionally requires $j(E_{A'}) \not\equiv j(E_A) \pmod p$, guaranteeing two non-isomorphic ordinary prime-order curves per prime.
  - Generator $G \in E(\mathbb{F}_p)^*$: first non-identity point produced by the deterministic stream (prime $n$ guarantees $\langle G \rangle = E(\mathbb{F}_p)$).
- **Matched Generic-Group Permutation Null (`Γ_perm`, `R = 16` draws per `(p, stream)` cell):**
  Per `RQ-ECDLP-bc7a54` and `H-ECDLP-f6a43a` (`NULL-1`), each null draw $\pi_r$ ($r \in \{0, \dots, 15\}$) uniformly permutes the $(n - 1)/2$ negation pairs $\{k, n - k\} \subset \{1, \dots, n - 1\}$ across the $(n - 1)/2$ affine $x$-fibers $\{P, -P\} \subset E(\mathbb{F}_p)^*$ with independent uniform intra-fiber sign flips, preserving $\pi_r(n - k) = n - \pi_r(k)$ and the exact coordinate multiset of $E(\mathbb{F}_p)^*$ while destroying all non-generic algebraic relationship between $(x(P), y(P))$ and $\log_G(P)$. Standardized $z$-scores use $z = (M(\Gamma_E) - \mu_{\text{null}}) / \max(\sigma_{\text{null}}, 0.25)$ over the $R = 16$ matched draws.

## 3. Panel 1 — Exact & Guruswami–Sudan List-Decoding Maximal Subset Agreement

For every $(p, \text{stream})$ cell, we measure on $\Gamma_E$ and on all $R = 16$ matched $\Gamma_{\text{perm}}$ draws (using canonical $\mathbb{F}_p$ residue $k_P = \log_G(P) \bmod p$):

1. **Exact Bivariate Linear Agreement `A(1)` (`d = 1`):**
   $$A(1) = \max_{(c_0, c_1, c_2) \in \mathbb{F}_p^3} \bigl|\{P \in E(\mathbb{F}_p)^* : k_P \equiv c_0 + c_1 x(P) + c_2 y(P) \pmod p\}\bigr|,$$
   computed **100% globally exact** at all `5` primes $p \in \{101, 257, 509, 1009, 2053\}$ via division-free incremental $(c_2, c_1)$ accumulator sweeps, and unit-cross-checked at $c_2 = 0$ against exact $O(n^2)$ anchor-pair collinear Hough slope voting.
2. **Univariate `x`-Only Agreement `A_x(d)` & Guruswami–Sudan List-Decoding (`d in {1, 2, 3, 4}`):**
   $$A_x(d) = \max_{\substack{f \in \mathbb{F}_p[X] \\ \deg f \le d}} \bigl|\{P \in E(\mathbb{F}_p)^* : k_P \equiv f(x(P)) \pmod p\}\bigr|.$$
   - **Exact global maximum census:**
     - `d = 1`: exact $O(n^2)$ anchor-pair collinear Hough slope voting across all `5` primes $p \in \{101..2053\}$.
     - `d = 2`: exact $O(p^2 n)$ quadratic accumulator sweep (unit-cross-checked against exact 3-tuple Lagrange voting) across all `5` primes $p \in \{101..2053\}$.
     - `d = 3`: exact 3-anchor divided-difference 1D slope Hough voting in $O(\binom{n}{4})$ across $p \in \{101, 257, 509, 1009\}$ (`p <= 1009`), plus deterministic `16,384`-anchor-triple 1D slope voting at $p = 2053$.
     - `d = 4`: exact 4-anchor divided-difference 1D slope Hough voting at $p = 101$, plus deterministic `16,384`-anchor-quadruple 1D slope voting across $p \in \{257, 509, 1009, 2053\}$.
   - **Deterministic Sudan / Guruswami–Sudan List-Decoder (`d in {1, 2, 3, 4}` across all `5` primes):**
     $(1, d)$-weighted bivariate Hasse-derivative interpolation $Q(X, Y) = \sum_{j=0}^\ell Q_j(X) Y^j \in \mathbb{F}_p[X, Y] \setminus \{0\}$ ($\deg Q_j \le D - j d$) vanishing to multiplicity $s \in \{1, 2, 3\}$ at all $m = n - 1$ points $(x(P), k_P)$, solved by exact $\mathbb{F}_p$ RREF followed by **Roth–Ruckenstein** recursive $\mathbb{F}_p[X][Y]$ root-finding $(Y - f(X)) \mid Q(X, Y)$. Certifies the **complete list** of degree-$\le d$ polynomials with distinct-$x$ agreement $\ge T_{\text{GS}}(m, d) = \lfloor D / s \rfloor + 1 \approx \sqrt{d m}$.
3. **Implicit Bivariate Algebraic Curve Agreement `A_alg(d_x, d_k)` (`deg_x <= 2, deg_k <= 2`):**
   For $Q(X, K) = \sum_{i=0}^{d_x} \sum_{j=0}^{d_k} q_{i,j} X^i K^j \in \mathbb{F}_p[X, K] \setminus \{0\}$ with $\deg_K Q \ge 1$, counting invertible incidences where $Q(x(P), k_P) \equiv 0 \pmod p$ and the fiber polynomial $Q(x(P), Y) \in \mathbb{F}_p[Y]$ is not identically zero (so $x(P)$ determines $\le d_k$ candidate logs):
   - `A_alg(1, 1)` (bilinear / Möbius rational hint): **100% globally exact** across all `5` primes $p \in \{101..2053\}$.
   - `A_alg(2, 1)`, `A_alg(1, 2)`, and full quadratic `A_alg(2, 2)`: projective nullspace $\mathbb{P}^1(\mathbb{F}_p)$-pencil 1D Hough voting (`4,096` deterministic anchor pencils per family, identically seeded on $\Gamma_E$ and every $\Gamma_{\text{perm}}$ draw; unit-cross-checked against exhaustive 4-anchor enumeration at $p = 101$).

## 4. Planted `alpha = 0.65` Positive Control & Sub-`sqrt(n)` Synthetic DLP Solver

For every $(p, \text{stream})$ cell and each planted degree $d_{\text{plant}} \in \{1, 2, 3\}$ (`30` planted detector cells):

1. **Planted Coordinate-Encoding Bijection (`Γ_plant`):** Select a secret seeded degree-$d_{\text{plant}}$ polynomial $f_{\text{plant}}(X) \in \mathbb{F}_p[X]$. Traversing distinct-$x$ curve points $P \in E(\mathbb{F}_p)^*$ ($y(P) \le (p - 1)/2$) in ascending $x(P)$ order, assign scalar $k = f_{\text{plant}}(x(P)) \bmod p$ (when $1 \le k < n$ and unassigned) to $\phi_{\text{plant}}(k) = P$ until $|D_{\text{plant}}| = \lceil n^{0.65} \rceil$ hint points are planted (with $x_{\max}$ recording the small-$x$ window cutoff), and assign the remaining $(n - 1) - |D_{\text{plant}}|$ scalars by a seeded uniform permutation.
2. **Blind Detector Calibration Gate:** Without access to $f_{\text{plant}}$ or $D_{\text{plant}}$, the Guruswami–Sudan list-decoder run on the full $m = n - 1$ graph $\Gamma_{\text{plant}}$ MUST recover $f_{\text{plant}}(X)$ exactly (`100%`, `30 / 30` cells) with agreement $\ge \lceil n^{0.65} \rceil$.
3. **End-to-End Synthetic DLP Self-Reduction Gate (`32` blind targets/cell at `d_plant = 2`, `320` solves total):** Given a blind target $Q = \phi_{\text{plant}}(k^*)$ in the group $\mathcal{G}_{\text{plant}}$ of prime order $n$, random self-reduction draws $r_i \in \{0, \dots, n - 1\}$, steps $R_i = [r_i]G_{\text{plant}} + Q$ (`1` group operation per trial), checks the coordinate recognizer $x(R_i) \le x_{\max}$ (and $y(R_i) \le (p - 1)/2$), evaluates $\hat{k}_i = f_{\text{plant}}(x(R_i)) \bmod p$, and verifies $[\hat{k}_i]G_{\text{plant}} == R_i$ (`1` scalar multiplication only on window hits), returning $k_{\text{rec}} = (\hat{k}_i - r_i) \bmod n$. Every solve MUST verify $[k_{\text{rec}}]G_{\text{plant}} == Q$ (`320 / 320`), achieve mean group operations strictly $< \sqrt{n}$ across $p \in \{257, 509, 1009, 2053\}$, and exhibit fitted step exponent $d \log(\text{mean\_group\_ops}) / d \log n < 0.45 < 0.50$.

## 5. Panel 2 — Windowed Recognizable Small-`x` Subset Test (`D_alpha`, `alpha in {0.60, 0.75}`)

On $D_\alpha = \{P \in E(\mathbb{F}_p)^* : x(P) < \lceil p^\alpha \rceil\}$ and its involution-quotiented single-branch half-set $D_\alpha^+ = \{P \in D_\alpha : y(P) \le (p - 1)/2\}$ for $\alpha \in \{0.60, 0.75\}$ (`20` cells), compare $\Gamma_E$ vs the $R = 16$ matched $\Gamma_{\text{perm}}$ draws on:

1. **Piecewise Low-Degree Polynomial Agreement:** Exact $A_{D_\alpha}(1)$ ($k_P \equiv c_0 + c_1 x + c_2 y \pmod p$ on $D_\alpha$) and exact $A_{D_\alpha, x}(2)$ ($k_P \equiv c_0 + c_1 x + c_2 x^2 \pmod p$ on $D_\alpha$).
2. **$\mathbb{F}_2$-Linear Bit-Correlation Peak `B_bit(D_alpha^+)`:** Maximum standardized parity bias $\max_{0 \le b < L,\, 0 \le u < 2^L} \bigl|\#\{P \in D_\alpha^+ : \operatorname{popcnt}(u \wedge x(P)) \bmod 2 = \operatorname{bit}_b(\log_G(P))\} - |D_\alpha^+|/2\bigr| / \sqrt{|D_\alpha^+|/4}$, where $L = \lceil \log_2 n \rceil$.
3. **Modular / Fourier Weyl Discrepancy & `mod n` Affine Agreement:** Peak normalized exponential sum $W(D_\alpha^+) = \max_{1 \le h \le \min(64, (n-1)/2)} |D_\alpha^+|^{-1/2} \bigl|\sum_{P \in D_\alpha^+} e^{2\pi i h \log_G(P)/n}\bigr|$ and exact `mod n` affine agreement $A_{D_\alpha, \bmod n}(1) = \max_{(a, b) \in (\mathbb{Z}/n\mathbb{Z})^2} |\{P \in D_\alpha : \log_G(P) \equiv a x(P) + b \pmod n\}|$.

## 6. Explicit Numeric Falsifier & Invalidation Criteria

- **Primary Falsifier (`FALSIFIER-INVERTIBLE-HINT-EXCESS`):** Triggered iff **any** algebraic agreement statistic $M \in \{A(1), A_x(1), A_x(2), A_x(3), A_x(4), A_{\text{alg}}(1,1), A_{\text{alg}}(2,1), A_{\text{alg}}(1,2), A_{\text{alg}}(2,2), A_{D_{0.60}}(1), A_{D_{0.75}}(1), A_{D_{0.60},x}(2), A_{D_{0.75},x}(2)\}$ on $\Gamma_E$ exceeds the matched permutation null $\Gamma_{\text{perm}}$ by **`z > 3.5` (`> 3.5 sigma`)** AND exhibits empirical scaling exponent **$\log M / \log n > 0.50$** (both pointwise $\log M / \log n > 0.50$ at $p = 2053$ and OLS slope $d \log M / d \log n > 0.50$ across $p \in \{257, 509, 1009, 2053\}$), **replicated on both Stream A and Stream A'**, with positive controls passing.
- **Secondary Windowed Bias Falsifier (`FALSIFIER-SMALLX-WINDOW-BIAS`):** Triggered iff any non-polynomial windowed statistic $B \in \{B_{\text{bit}}(D_\alpha^+), W(D_\alpha^+), A_{D_\alpha, \bmod n}(1)\}$ ($\alpha \in \{0.60, 0.75\}$) on $\Gamma_E$ exceeds $\Gamma_{\text{perm}}$ by **`z > 3.5`** at $\ge 2$ primes in $\{257, 509, 1009, 2053\}$, **replicated on both Stream A and Stream A'**.
- **Invalidation Gates (void run / `O-ARTIFACT` if violated):**
  1. Any planted $\alpha = 0.65$ positive-control cell failing exact polynomial recovery (`< 100%` of `30` cells) or any blind synthetic DLP solve failing $[k_{\text{rec}}]G_{\text{plant}} == Q$ (`< 100%` of `320` solves) or failing mean group ops $< \sqrt{n}$ on $p \in \{257..2053\}$.
  2. Total measurement wall time $\ge 90\text{ s}$.
  3. Any `sorry` or non-standard axiom in `lean/InvertibleHintSubset.lean`.
