# Protocol: Prime-Field `E(F_p)` Analysis of Boolean Functions — Exact Variable Influences `Inf_i`, Noise Stability `Stab_rho`, Low-Degree Fourier Weight `W^{<= d}` & Linial–Mansour–Nisan (`LMN`) Learning Barrier (`PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225`)

- **Study ID:** `PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225`
- **Expspec ID:** `EXP-PBIN-001`
- **Branch:** `research/prime-boolean-influence-noise-lmn-20261225`
- **Base Commit:** `e02d4cd259`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, Z-score, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only), public synthetic prime-order and anomalous curves only.

## 1. Research Questions

In the analysis of Boolean functions $f : \{0, 1\}^b \to \{-1, +1\}$, low total influence $I[f] \ll b/2$ (Friedgut / KKL junta concentration), non-trivial noise stability $\mathrm{Stab}_\rho(f)$ (smoothness under bit-flips), and concentrated low-degree Fourier weight $W^{\le d}[f]$ (Linial–Mansour–Nisan / `AC^0` learnability) enable sub-exponential learning, heavy-character extraction (Goldreich–Levin), and local-search recovery. We compute the **exact full $2^b$-point Boolean Fourier spectrum** $\hat{f}(S)$ via exact integer Fast Walsh–Hadamard Transform (`FWHT`, verified to exact Parseval error $< 10^{-12}$) on prime-order $E(\mathbb{F}_p)$ scalar-multiplication predicates across $b \in \{10, 12, 14, 16\}$:

- **Q1 (Positive Controls — Noise-Stable / Low-Influence / `LMN`-Learnable Functions):** Do our exact `FWHT` analyzer, `LMN` degree-`2` Fourier learner, and Goldreich–Levin heavy-character extractor cleanly separate structured positive controls — (1A) `3-Junta` (`Mux3`), `Majority` (`Maj_b`), weighted Linear Threshold Function (`LTF`), and modular-linear `MSB(3 * k mod p)`, plus (1B) live anomalous `#E(F_p) = p` Smart $p$-adic-lifted `MSB(log_E([k]G) / log_E(G))` — achieving exact Parseval `< 1e-12`, low total influence ($I[f] \ll b/2$), high noise stability ($\mathrm{Stab}_{0.9} > 0.70$), high low-degree weight $W^{\le 2}$ (`60%..100%`), `100%` heavy-character detection, and **`85%..100%`** held-out `LMN` prediction accuracy `[pcc:unverified]`?
- **Q2 (Prime-Order `E(F_p)` Exact `2^b` Boolean Spectrum vs `20x` Matched Random-Function Nulls):** Across `24` strictly prime-order non-anomalous curves $E(\mathbb{F}_p)$ ($6$ per $b \in \{10, 12, 14, 16\}$, $N$ prime $> 2^{b+1}$ so all $2^b$ points $[k+1]G$ have strictly distinct $x$-coordinates) and `5` balanced coordinate predicates (`LSB(x)`, `MSB(x)`, `Legendre(x | p)`, `1_{x < p/2}`, `popcount_parity(x)`), do per-bit influences $\mathrm{Inf}_i(f)$, total influence $I[f]/(b/2)$, noise stability $\mathrm{Stab}_\rho(f)$ (plus noise-operator energy $\|T_\rho f\|_2^2 = \mathrm{Stab}_{\rho^2}(f)$ and distinct-point excess stability $\mathrm{Stab}_\rho^{\neq}(f)$) at $\rho \in \{0.5, 0.8, 0.9, 0.95\}$, low-degree Fourier weight $W^{\le d}[f]$ at $d \in \{1, 2, 3, 4\}$, and $\max_S |\hat{f}(S)|$ all match uniform random Boolean functions (`max |pooled Z| < 2.0`), ruling out KKL/Friedgut concentration, local-search smoothness, and `AC^0`/LMN spectral concentration `[pcc:unverified]`?
- **Q3 (Live `LMN` Degree-`2` Learning & Goldreich–Levin Extraction vs Matched `W = 16` Pollard $\rho$):** Across `16` prime-order curves ($4$ per $b \in \{10, 12, 14, 16\}$) and `5` predicates, do live degree-`2` `LMN` Fourier learners trained on both $O(b^2)$ and $O(2^{b/2})$ samples collapse to pure coin-flip **`50.0%`** held-out accuracy (`|acc - 0.50| < 0.01`, `max |pooled Z| < 2.0`), does Goldreich–Levin heavy-character search find exact **`0`** characters exceeding $\tau(b) = 4 \sqrt{b / 2^b}$, and do **`64/64`** matched $W = 16$ Pollard $\rho$ solves (`4` targets/curve) verify exact $O(2^{b/2})$ recovery `[pcc:unverified]`?
- **Q4 (Constructive Core Lean 4 Formal Verification):** Can we prove the exact Boolean Parseval identity, per-bit and total influence-degree identity $I[f] = \sum_S |S|\hat{f}(S)^2$, exact Bonami–Beckner noise-stability Fourier formula $\mathrm{Stab}_\rho(f) = \sum_S \rho^{|S|}\hat{f}(S)^2$, exact `LMN` low-degree $L_2$ approximation lower bound $\mathbb{E}[(f - g)^2] \ge 1 - W^{\le d}[f]$, `AC^0`/low-degree disagreement lower bound, and Goldreich–Levin heavy-hitter cardinality bound in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`) `[pcc:unverified]`?

## 2. Exact Boolean Fourier Analysis Definitions

For $b \in \{10, 12, 14, 16\}$ and $f : \{0, 1\}^b \to \{-1, +1\}$ indexed by $x = \sum_{i=0}^{b-1} x_i 2^i \in \{0, \dots, 2^b - 1\}$:
- **Exact Integer `FWHT`:** Compute $F(S) = \sum_{x=0}^{2^b - 1} f(x) (-1)^{\mathrm{popcount}(S \ \& \ x)} \in \mathbb{Z}$ using exact `i64` butterflies, then $\hat{f}(S) = F(S) / 2^b$ (exact IEEE-754 power-of-two scaling). Verify exact Parseval $|\sum_S \hat{f}(S)^2 - 1| < 10^{-12}$ (and exact `i128` identity $\sum_S F(S)^2 = 2^{2b}$) on every single transform.
- **Per-Bit & Total Influence:**
  $$\mathrm{Inf}_i(f) = \Pr_x[f(x) \ne f(x \oplus 2^i)] = \sum_{S :\, i \in S} \hat{f}(S)^2, \qquad I[f] = \sum_{i=0}^{b-1} \mathrm{Inf}_i(f) = \sum_S |S|\,\hat{f}(S)^2.$$
  Cross-check direct bit-flip influence against Fourier-derived influence to `< 1e-12` on every function.
- **Noise Stability & Distinct-Point Excess Stability ($\rho \in \{0.5, 0.8, 0.9, 0.95\}$):**
  $$\mathrm{Stab}_\rho(f) = \sum_S \rho^{|S|}\,\hat{f}(S)^2, \qquad \|T_\rho f\|_2^2 = \mathrm{Stab}_{\rho^2}(f) = \sum_S \rho^{2|S|}\,\hat{f}(S)^2.$$
  For a uniform random Boolean function $f$, $\mathbb{E}_f[\mathrm{Stab}_\rho(f)] = ((1+\rho)/2)^b$ (the exact probability that zero bits flip, $y = x$) and $\mathbb{E}_f[\|T_\rho f\|_2^2] = ((1+\rho^2)/2)^b$, while the **distinct-point noise stability**
  $$\mathrm{Stab}_\rho^{\neq}(f) = \mathbb{E}_{x, y \sim_\rho x}[f(x)f(y) \mid y \ne x] = \frac{\mathrm{Stab}_\rho(f) - ((1+\rho)/2)^b}{1 - ((1+\rho)/2)^b}$$
  has exact random-function expectation `0.000000` for every $\rho$ and every $b$. We report all three metrics against both exact analytical expectations and matched `20x` empirical random-function nulls.
- **Low-Degree Fourier Weight ($d \in \{1, 2, 3, 4\}$) & Spectral Max:**
  $$W^{\le d}[f] = \sum_{|S| \le d} \hat{f}(S)^2, \qquad \mu_{\text{rand}}(b, d) = \frac{1}{2^b} \sum_{j=0}^{d} \binom{b}{j}, \qquad M_\infty(f) = \max_S |\hat{f}(S)|.$$

## 3. Experimental Panels

### Panel 1 — Positive Controls (`b in {10, 12, 14, 16}`)
- **Control 1A (4 Structured Boolean Functions per $b$):**
  1. `junta3_mux`: 3-junta multiplexer $f(x) = (-1)^{x_1}$ if $x_0 = 0$ else $(-1)^{x_2}$ (exact $I[f] = 1.500$, $\mathrm{Stab}_{0.9} = 0.855$, $W^{\le 2} = 1.000$).
  2. `majority`: Majority $\mathrm{Maj}_b(x)$ (`+1` if $\mathrm{popcount}(x) > b/2$, `-1` if `< b/2`, tie-broken by $(-1)^{x_0}$ so $\mathbb{E}[f] = 0$; $I[\mathrm{Maj}_b] \approx \sqrt{2b/\pi} \ll b/2$, $\mathrm{Stab}_{0.9} > 0.70$, $W^{\le 2} > 0.60$).
  3. `ltf_weighted`: Balanced Linear Threshold Function $\mathrm{sign}(\sum_{i=0}^{b-1} w_i (-1)^{x_i})$ with deterministic strictly decreasing odd integer weights $w_i$ (`SEEDS.json` `panel1_ltf_weights`).
  4. `mod_linear_msb`: Modular-linear predicate $\mathrm{MSB}_p(3 \cdot k \bmod p) = +1$ if $(3k \bmod p) < p/2$ else $-1$ for a prime $p$ just above $2^b$ ($I[f] \ll b/2$, $\mathrm{Stab}_{0.9} > 0.75$, $W^{\le 2} > 0.65$).
- **Control 1B (Live Anomalous `#E(F_p) = p` Smart-Lifted `MSB(log_E([k]G) / log_E(G))`):**
  - For each $b \in \{10, 12, 14, 16\}$, construct a genuine anomalous elliptic curve $E(\mathbb{F}_p)$ with exact prime order $\#E(\mathbb{F}_p) = p \in (2^b, 2^{b+1})$ (verified by exact point counting) and generator $G$.
  - Lift $E$ to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ with non-trivial $p$-adic elliptic logarithm $\phi_E$. For every $k \in \{0, \dots, 2^b - 1\}$, compute $P_k = [k]G$ via incremental `+G`, apply Hensel lifting + $[p]\tilde{P}_k \pmod{p^2}$ to recover $k_{\text{smart}} = \phi_E(P_k)/\phi_E(G) \bmod p$, verify `100.0%` exact recovery $k_{\text{smart}} == k$ across all `87,040` points, and evaluate $f(k) = (-1)^{\mathrm{bit}_{b-1}(k_{\text{smart}})}$.
  - Verify exact `1`-junta signature: $\mathrm{Inf}_{b-1} = 1.000000$, $I[f] = 1.000000$, $\mathrm{Stab}_{0.9} = 0.900000$, $W^{\le 1} = 1.000000$, and `100.0%` held-out `LMN` accuracy.

### Panel 2 — Prime-Order `E(F_p)` Exact `2^b` Boolean Fourier Audit (`24` Curves, `5` Predicates)
- **Curve Corpus:** `6` strictly prime-order non-anomalous curves per $b \in \{10, 12, 14, 16\}$ (`24` curves total), with prime $p \in [2^{b+2} - 2^{b-3}, 2^{b+2} - 1]$ (within `1.5%` of $2^{b+2}$ so `msb_x` is balanced and $N = \#E(\mathbb{F}_p) > 2^{b+1}$, guaranteeing zero $P / -P$ negation collisions among $P_k = [k+1]G$ for $k = 0, \dots, 2^b - 1$), $j(E) \notin \{0, 1728\}$, non-singular, exact order $N$ prime verified.
- **5 Balanced Coordinate Predicates on $x_k = x([k+1]G) \in \mathbb{F}_p$:**
  1. `lsb_x`: $(-1)^{x_k \ \& \ 1}$,
  2. `msb_x`: $(-1)^{(x_k \gg (b+1)) \ \& \ 1}$ (exact MSB of $(b+2)$-bit $x_k$),
  3. `legendre_x`: Legendre symbol $(x_k \mid p)$ (`+1` if $x_k = 0$),
  4. `half_p`: $+1$ if $x_k < p/2$ else $-1$,
  5. `popcount_parity_x`: $(-1)^{\mathrm{popcount}(x_k)}$.
- **Matched `20x` Random-Function Nulls:** `20` i.i.d. uniform random Boolean functions per curve (`120` per $b$, `480` total) evaluated through the exact same `FWHT` pipeline. Standardize each independent curve's residual $(T_c - \mu_{\text{null}}(b_c))/\sigma_{\text{null}}(b_c)$ and compute pooled Z-scores across independent curves for every metric (2A: per-bit $\mathrm{Inf}_i$ and $I[f]/(b/2)$; 2B: $\mathrm{Stab}_\rho$, $\|T_\rho f\|_2^2$, $\mathrm{Stab}_\rho^{\neq}$; 2C: $W^{\le d}$ and $\max_S |\hat{f}(S)|$).

### Panel 3 — Live `LMN` Learner, Goldreich–Levin Extraction & Matched `W = 16` Pollard $\rho$ (`16` Curves)
- Across the first `4` prime-order curves at each $b \in \{10, 12, 14, 16\}$ (`16` curves $\times$ `5` predicates = `80` instances):
  1. **Live Degree-`2` `LMN` Learner:** Estimate $\tilde{f}(S)$ for all $|S| \le 2$ ($D_2(b) = 1 + b + \binom{b}{2}$) on disjoint random training sets of size $M_{\text{train}} = 4 D_2(b)$ (`O(b^2)`) and $M_{\text{train}} = 8 \cdot 2^{b/2}$ (`O(2^{b/2})`), and evaluate $\mathrm{sign}(\sum_{|S|\le 2} \tilde{f}(S)\chi_S(x))$ on up to `4,096` strictly disjoint held-out scalars.
  2. **Goldreich–Levin Heavy-Character Extraction:** Run both exact spectral threshold scan and live recursive subspace-energy Goldreich–Levin tree-pruning at $\tau(b) = 4 \sqrt{b / 2^b}$ on all controls and all `80` `E(F_p)` instances.
  3. **Matched `W = 16` Pollard $\rho$:** Solve `4` deterministic scalar-blind targets per curve (`64/64` total), verifying `[k_rec]G == Q` on `100%` of solves and measuring exact group steps, `ops30`, `S_rho = steps / sqrt(N)`, and OLS log-log scaling slope.

### Panel 4 — Constructive Core Lean 4 Formalization (`lean/BooleanInfluenceNoiseLmn.lean`)
- Toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 55` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`.
- Proves exact Parseval, Plancherel, FWHT involution, per-bit & total influence-degree identity, exact Bonami–Beckner noise-stability Fourier formula & monotonicity/semigroup/energy identities, exact `LMN` low-degree $L_2$ approximation lower bound, `AC^0` / low-degree Boolean & margin-PTF disagreement lower bounds, and Goldreich–Levin heavy-hitter cardinality bound.

## 4. Invalidating & Censoring Conditions
- Any Parseval error $\ge 10^{-12}$ or direct-vs-Fourier influence discrepancy $\ge 10^{-12}$ invalidates the `FWHT` engine.
- Any anomalous Smart-lift recovery failure ($k_{\text{smart}} \ne k$) invalidates Control 1B.
- Any prime-order curve failing exact order primality, $N > 2^{b+1}$, or any Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panels 2–3.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
