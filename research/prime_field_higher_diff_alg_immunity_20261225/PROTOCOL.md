# Protocol: Higher-Order Differentials, Courtois–Meier Algebraic Immunity, & k-Error Linear Complexity on Prime-Field E(F_p) (`PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225`)

- **Study ID:** `PRIME-HIGHER-DIFF-ALG-IMMUNITY-20261225`
- **Expspec ID:** `EXP-PHDAI-001`
- **Branch:** `research/prime-higher-diff-alg-immunity-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We test three untouched symmetric/stream-cipher algebraic-cryptanalysis primitives directly on strictly prime-order elliptic-curve trajectories $E(\mathbb{F}_p)$:

- **Q1 (Higher-Order Differentials):** Do exact $d$-th order finite differences $\Delta^d_a x([k]G) \pmod p$ ($d \in \{1, 2, 3, 4, 6, 8, 12\}$) or bitwise-XOR higher-order differentials $\Delta^{d,\oplus}_{a_1,\dots,a_d} \operatorname{bit}_r(x([k]G))$ ($d \in \{1, \dots, 8\}$, $r \in \{\text{LSB}, \text{MSB}\}$) across `32` prime-order $E(\mathbb{F}_p)$ curves (`12..18b`) exhibit any excess vanishing, parity bias, or $\chi^2$ non-uniformity relative to `random_sequence_null`, in contrast to degree-$D$ polynomial positive controls?
- **Q2 (Courtois–Meier Algebraic Immunity & $L(d\mathcal{O})$ Curve-Ring Annihilators):**
  - **(2A)** Do discrete-log bit predicates $f_{\text{LSB}}(x) = \operatorname{dlog}(x) \bmod 2$ and $f_{\text{MSB}}(x) = \mathbf{1}[\operatorname{dlog}(x) > (N-1)/2]$ on the affine $x$-coordinate domain $X_E \subset \mathbb{F}_2^b$ (`b in {8, 10, 11, 12}`) admit any low-degree Boolean annihilator $g \in \mathbb{F}_2[x_0, \dots, x_{b-1}]_{\le d}$ modulo $I(X_E)$ below the `random_boolean_null` algebraic immunity, in contrast to a planted degree-$2$ annihilator positive control?
  - **(2B)** Does the Riemann–Roch function space $L(d\mathcal{O})$ on `12..18b` prime-order $E(\mathbb{F}_p)$ admit any nonzero curve-ring annihilator of a factor-base indicator $1_B(P)$ (`|B| in {16, 32, 64}`) for $d \le |B|$ when $\sum_{P \in B} P \ne \mathcal{O}$, and does a planted zero-sum (principal-divisor) factor base $\sum_{P \in B} P = \mathcal{O}$ drop the exact annihilator degree from $|B|+1$ to $|B|$?
- **Q3 (Berlekamp–Massey & $k$-Error Linear Complexity vs Pollard $\rho$):** Do $s_t = x([t]G) \pmod p$ (over $\mathbb{F}_p$, $T \in \{256, 512, 1024\}$) and $b_t = \operatorname{LSB}(x([t]G))$ (over $\mathbb{F}_2$, $T \in \{256, 512, 1024, 2048\}$) across `21` prime-order curves (`10..16b`) exhibit any linear-complexity or $k$-error linear-complexity collapse ($k \in \{0, 1, 2, 4, 8\}$ perturbations + exact Stamp–Martin $2^m$-period $k$-error algorithm) below Niederreiter's random expectation $L(s)/(T/2) \approx 1.0$, in contrast to (i) degree-$16$ LFSRs and (ii) anomalous `#E(F_p) = p` Smart $p$-adic lift linear sequences ($L = 2$)? How does any linear-recurrence / algebraic window compare against matched $W = 16$ cycle-free Pollard $\rho$?
- **Q4 (Core Lean 4 Formalization):** Can we certify `>= 35` constructive/algebraic theorems in zero-dependency Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) covering discrete finite-difference linearity and degree-$d$ polynomial annihilation, Courtois–Meier pigeonhole $\operatorname{AI}(f) \le \lceil n/2 \rceil$, Riemann–Roch $L(d\mathcal{O})$ annihilator lower/exact bounds, Berlekamp–Massey period/complexity conservation & $k$-error subadditivity, Smart anomalous linear recurrence, and the $\Omega(\sqrt{N})$ birthday barrier?

## 2. Panel 1: Higher-Order Differentials (`32` Prime-Order `E(F_p)` Curves, `12..18b`)

### 2.1 Curve Corpus (`32` Strictly Prime-Order `h = 1` Curves)
Deterministic selection from `SEEDS.json` across $b \in \{12, 13, 14, 15, 16, 17, 18\}$:
- **`generic` (`16` curves):** $E: y^2 = x^3 + A_c x + B_c$ with $j(E) \notin \{0, 1728\}$ and strictly prime order $N = \#E(\mathbb{F}_p)$. Schedule: `[3, 3, 2, 2, 2, 2, 2]` across `12..18b`.
- **`j = 0` (`16` curves):** $E: y^2 = x^3 + B_c$ over $p \equiv 1 \pmod 3$ with strictly prime order $N = \#E(\mathbb{F}_p)$. Schedule: `[3, 3, 2, 2, 2, 2, 2]` across `12..18b`.

### 2.2 Differential Operators & Exact Sample Counts
1. **Field-Additive $\mathbb{F}_p$ Differentials (`28,672` evaluations):**
   For each order $d \in \{1, 2, 3, 4, 6, 8, 12\}$ and `128` deterministic `(k, a)` pairs per curve (filtering out any progression hitting $\mathcal{O}$):
   $$\Delta^d_a x([k]G) = \sum_{j=0}^{d} (-1)^{d-j} \binom{d}{j} x([k + j \cdot a]G) \pmod p.$$
   Cross-checked against iterative difference tables (`0` discrepancies permitted). Measured per `(curve, d)` and pooled per `d`: exact vanishing rate $\Pr[\Delta^d_a = 0]$, `16`-bin uniformity $\chi^2$ ($\text{df} = 15$), and LSB parity bias $|\Pr[\text{LSB}(\Delta^d_a) = 0] - 1/2|$.
2. **Bitwise-XOR $\mathbb{F}_2$ Differentials (`32,768` per bit, `65,536` total):**
   For each order $d \in \{1, 2, 3, 4, 5, 6, 7, 8\}$, bit $r \in \{\text{LSB}, \text{MSB}\}$, and `128` deterministic `(k, a_1, ..., a_d)` tuples per curve (filtering out any subset sum $k + \sum_{i \in S} a_i \equiv 0 \pmod N$):
   $$\Delta^{d,\oplus}_{a_1,\dots,a_d} \operatorname{bit}_r(x([k]G)) = \bigoplus_{S \subseteq \{1,\dots,d\}} \operatorname{bit}_r\!\left(x\!\left(\left[k + \sum_{i \in S} a_i\right]G\right)\right).$$
   Evaluated in exact Gray-code order over $2^d$ subset sums. Measured per `(curve, d, bit)` and pooled per `(d, bit)`: exact zero rate $\Pr[\Delta^{d,\oplus} = 0]$, bias $|\Pr[0] - 1/2|$, and Z-score $2\sqrt{M}|\Pr[0] - 1/2|$.

### 2.3 Panel 1 Controls
- **Negative Control (`random_sequence_null`):** Deterministic uniform pseudo-random map $R: \{1, \dots, N-1\} \to \mathbb{F}_p$ evaluated with the exact same sample counts (`28,672` $\mathbb{F}_p$ and `65,536` $\mathbb{F}_2$).
- **Positive Control (`poly_deg_d_control`):**
  - Over $\mathbb{F}_p$: random degree-$D$ polynomial $P_D(k) \pmod p$ ($D \in \{1, 2, 3, 4, 6, 8, 11\}$, leading coefficient $c_D \not\equiv 0 \pmod p$) verified to have `0.0%` vanishing at order $d = D$ and exact `100.0%` vanishing at order $d = D + 1$ across `32 × 7 × 32 = 7,168` evaluations.
  - Over $\mathbb{F}_2$: degree-$D$ Boolean ANF polynomials ($D \in \{1, \dots, 7\}$) evaluated on carry-free additive cubes verified to vanish `100.0%` identically under $\Delta^{D+1,\oplus}$.

## 3. Panel 2: Courtois–Meier Algebraic Immunity & $L(d\mathcal{O})$ Annihilators

### 3.1 Panel 2A: Exact Boolean Algebraic Immunity (`12` Prime-Order Curves, `b in {8, 10, 11, 12}`)
- **Curves:** `2` generic + `1` `j = 0` strictly prime-order curve at each $b \in \{8, 10, 11, 12\}$ with $p \in [\lfloor 0.80 \cdot 2^b \rfloor, 2^b - 1]$.
- **Domain & Predicates:** $X_E = \{ x(P) : P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\} \} \subset \mathbb{F}_2^b$ of size $|X_E| = (N-1)/2$. Every $x \in X_E$ maps uniquely to the canonical half-curve point $P_x = (x, y_{\text{can}})$ with $y_{\text{can}} = \min(y, p-y)$ and exact scalar $k(x) = \operatorname{dlog}_G(P_x) \in \{1, \dots, N-1\}$. Predicates:
  - $f_{\text{LSB}}(x) = k(x) \bmod 2$,
  - $f_{\text{MSB}}(x) = \mathbf{1}[k(x) > (N-1)/2]$.
- **Exact Domain-Modulo Annihilator Dimension:** For each degree $d \in \{1, \dots, \lceil b/2 \rceil\}$, form the bit-packed `u64` $\mathbb{F}_2$-evaluation matrices $M_d(X_E)$, $M_d(S_1)$ ($S_1 = f^{-1}(1)$), and $M_d(S_0)$ ($S_0 = f^{-1}(0)$) over all $M(b, d) = \sum_{j=0}^d \binom{b}{j}$ squarefree monomials. Exact nontrivial annihilator dimensions modulo $I(X_E)$:
  $$\dim \operatorname{Ann}_d^{X_E}(f) = \operatorname{rank}_{\mathbb{F}_2}(M_d(X_E)) - \operatorname{rank}_{\mathbb{F}_2}(M_d(S_1)), \quad \dim \operatorname{Ann}_d^{X_E}(1 - f) = \operatorname{rank}_{\mathbb{F}_2}(M_d(X_E)) - \operatorname{rank}_{\mathbb{F}_2}(M_d(S_0)).$$
  Exact algebraic immunity: $\operatorname{AI}(f) = \min \{ d \ge 1 : \dim \operatorname{Ann}_d^{X_E}(f) > 0 \text{ or } \dim \operatorname{Ann}_d^{X_E}(1 - f) > 0 \}$.
- **Controls:**
  - **Negative Control (`random_boolean_null`):** `3` independent uniformly random balanced Boolean functions on the exact same domain $X_E$ per curve.
  - **Positive Control (`planted_deg2_annihilator`):** $g(x) = x_0 x_1 \oplus x_2 \oplus 1$ (degree $2$) and $f_{\text{planted}}(x) = \mathbf{1}[g(x) = 0]$ on $X_E$, verified to have `dim Ann_1 = 0`, `dim Ann_2 >= 1`, and exact $\operatorname{AI}(f_{\text{planted}}) = 2$ on `12/12` curves.

### 3.2 Panel 2B: Elliptic Curve-Ring $L(d\mathcal{O})$ Annihilators (`32` Curves, `12..18b`)
- For each of the `32` Panel 1 curves, factor-base sizes $|B| \in \{16, 32, 64\}$, and canonical families `interval_x`, `qr_coset_x`, `random_x` (`288` natural cells):
  - Build the exact $|B| \times d$ Riemann–Roch evaluation matrix of the basis $\{1, x, y, x^2, xy, x^3, \dots\}$ of $L(d\mathcal{O})$ ($\dim L(d\mathcal{O}) = d$) over $\mathbb{F}_p$ for $d \in \{1, \dots, |B|+1\}$ via exact modular Gaussian elimination.
  - Verify exact `nullity = 0` (`0` nonzero annihilators) for every $d \le |B|$ whenever $\sum_{P \in B} P \ne \mathcal{O}$ and exact `nullity = 1` at $d = |B| + 1$ ($\operatorname{AI}_{L(\mathcal{O})}(1_B) = |B| + 1$).
- **Positive Control (`zero_sum_principal_divisor`):** Across `96` (`32 × 3`) cells, replace the final point of $B$ with $-\sum_{i=1}^{|B|-1} P_i$ so $\sum_{P \in B} P = \mathcal{O}$ (principal divisor by Abel–Jacobi), verifying `nullity = 0` for all $d \le |B| - 1$ and exact `nullity = 1` at $d = |B|$ (`AI_{L(O)} = |B|`).

## 4. Panel 3: Berlekamp–Massey Linear Complexity, $k$-Error Profiles, & Pollard $\rho$

- **Curves (`21` prime-order + `7` anomalous):** `2` generic + `1` `j = 0` strictly prime-order curves at each $b \in \{10, 11, 12, 13, 14, 15, 16\}$, PLUS `1` anomalous curve `#E(F_p) = p` at each $b \in \{10, \dots, 16\}$.
- **Sequences & Algorithms:**
  1. Exact $\mathbb{F}_p$ Berlekamp–Massey on $s_t = x([t]G) \pmod p$ for $T \in \{256, 512, 1024\}$ (verifying exact recurrence satisfaction on every index $t \ge L$).
  2. Exact $\mathbb{F}_2$ Berlekamp–Massey on $b_t = \operatorname{LSB}(x([t]G))$ for $T \in \{256, 512, 1024, 2048\}$.
  3. Exact $k$-error perturbation profiles ($k \in \{0, 1, 2, 4, 8\}$, `32` deterministic perturbations targeting discrepancy/random indices per `(curve, T, k)`) over $\mathbb{F}_p$ and $\mathbb{F}_2$, PLUS exact **Stamp–Martin (1993)** $2^m$-period $k$-error linear complexity over $\mathbb{F}_2$ for $k \in \{0, 1, 2, 4, 8, 16, 32\}$.
  4. Stratify metrics by `sub_periodic (T < N)` vs `wrapped (T >= N)` so period-wraparound ($L \le N$) at small $10\text{--}11\text{b}$ curves is cleanly distinguished from genuine sub-periodic complexity.
- **Controls:**
  - **Negative Control (`random_sequence_null`):** `3` independent uniform $\mathbb{F}_p$ and $\mathbb{F}_2$ sequences per `(curve, T)` confirming Niederreiter's $L(s)/(T/2) \approx 1.0000$.
  - **Positive Control 1 (`lfsr_deg16` + `noisy_periodic_k4`):** Degree-$16$ LFSRs over $\mathbb{F}_p$ and $\mathbb{F}_2$ (`L = 16 << T/2`), plus a period-$16$ binary sequence corrupted at `4` bits where Stamp–Martin collapses $L_0^{\text{SM}} \ge T - 16$ to $L_4^{\text{SM}} \le 16$.
  - **Positive Control 2 (`anomalous_smart_lift`):** Actual `#E(F_p) = p` anomalous curves (`10..16b`) mapped via exact Hensel/Smart $\mathbb{Z}/p^2\mathbb{Z}$ canonical lift $\psi([t]G) \equiv t \cdot \psi(G) \pmod p$, verifying exact $L(\psi) = 2 \ll T/2$ and exact $\Delta^2 \psi \equiv 0 \pmod p$ on `7/7` anomalous curves.
- **Matched Pollard $\rho$ Baseline:** Teske $W = 16$-adding walk with Brent cycle detection across all `32` Panel 1 curves (`12..18b`) $\times$ `4` scalar-blind targets = `128` instances, verifying `[x_rec]G == Q` on `128/128` solves.

## 5. Panel 4: Core Lean 4 Formalization

File: `lean/HigherDiffAlgImmunity.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`#print axioms` checked `[pcc:unverified]`). Proves `>= 35` theorems covering discrete finite-difference linearity & degree-$d$ polynomial annihilation, Courtois–Meier pigeonhole $\operatorname{AI}(f) \le \lceil n/2 \rceil$, Riemann–Roch $L(d\mathcal{O})$ annihilator bounds, Berlekamp–Massey period/complexity conservation & $k$-error subadditivity, anomalous linear recurrence, and the $\Omega(\sqrt{N})$ birthday barrier (`[pcc:unverified]`).

## 6. Invalidating & Censoring Conditions
- Any discrepancy between iterative and binomial $\Delta^d_a$ evaluation invalidates Panel 1.
- Any failure of the degree-$D$ polynomial control to vanish `100.0%` at order $D+1$ invalidates Panel 1.
- Any failure of the planted degree-$2$ Boolean control (`AI != 2`) or zero-sum $L(|B|\mathcal{O})$ control (`nullity != 1`) invalidates Panel 2.
- Any Berlekamp–Massey recurrence failure, Stamp–Martin brute-force test failure, LFSR control failure (`L != 16`), or anomalous Smart-lift failure (`L != 2`) invalidates Panel 3.
- Any unverified Pollard $\rho$ solve (`[x_rec]G != Q`) invalidates the baseline pricing.
- Any `sorry`, custom axiom, or build failure invalidates Panel 4.
