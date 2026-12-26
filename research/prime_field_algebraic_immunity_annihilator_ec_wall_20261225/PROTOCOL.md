# Experimental Protocol: Courtois–Meier Algebraic Immunity & Low-Degree `GF(2)` Annihilator Wall on Prime-Order `E(F_p)` (`EXP-PAIM-001`)

- **Campaign Slug:** `PRIME-ALGEBRAIC-IMMUNITY-ANNIHILATOR-COURTOIS-MEIER-EC-WALL-20261225`
- **Experiment ID:** `EXP-PAIM-001`
- **Wave:** `105A`
- **Branch:** `research/prime-algebraic-immunity-annihilator-ec-20261225`
- **Seed Manifest:** `SEEDS.json` (frozen in Commit 1; immutable thereafter)

## 1. Scientific Motivation & Exact Problem Statement

Even when a cryptographic Boolean predicate $f : \mathbb{F}_2^n \to \mathbb{F}_2$ achieves maximal algebraic normal form (ANF) degree $\deg_{\mathbb{F}_2}(f) \in \{n-1, n\}$ (defeating Dinur–Shamir cube attacks and higher-order differential distinguishers), **Courtois–Meier algebraic attacks** (EUROCRYPT 2003) shatter $f$ in polynomial/sub-exponential time $O(\binom{n}{d}^\omega)$ whenever either $f$ or $1 \oplus f$ admits a nonzero **low-degree annihilator** $g : \mathbb{F}_2^n \to \mathbb{F}_2$ of degree $d \ll n/2$ satisfying:
$$f(x) \cdot g(x) = 0 \quad \forall x \in \mathcal{D} \qquad \text{or} \qquad (1 \oplus f(x)) \cdot g(x) = 0 \quad \forall x \in \mathcal{D}.$$

The **algebraic immunity** of $f$ is
$$\mathrm{AI}(f) = \min \left\{ \deg(g) \;\middle|\; g \neq 0,\; f \cdot g = 0 \text{ or } (1 \oplus f) \cdot g = 0 \right\} \le \left\lceil \frac{n}{2} \right\rceil.$$

This study methodically tests and formally proves whether cold prime-order elliptic curve predicates over $\mathbb{F}_p$:
1. **Cold inverse bit predicate:** $f_{\mathrm{inv}}(x(Q), y(Q) \bmod 2) = \mathrm{LSB}(\mathrm{dlog}_G(Q))$ (and $f_{\mathrm{inv}}^{\mathrm{MSB}}(x(Q), y(Q) \bmod 2) = \mathbf{1}[\mathrm{dlog}_G(Q) \ge N/2]$),
2. **Cold forward bit predicate:** $f_{\mathrm{fwd}}(k) = \mathrm{LSB}(x([k]G))$,

admit **any** low-degree $\mathbb{F}_2$ annihilator ($d = 1, 2, 3, \dots < \lfloor n/2 \rfloor$), or whether they saturate optimal cryptographic algebraic immunity $\mathrm{AI}(f_E) \ge \lfloor n/2 \rfloor$, forcing Courtois–Meier algebraic linearization to pay $\Omega(\binom{n}{\lfloor n/2 \rfloor}^2) = \Omega(4^n / n^2)$ work — catastrophically worse than $O(2^{n/2})$ Pollard $\rho$ `[pcc:unverified]`.

## 2. Core Algorithmic Instrument: Exact Zero-Dep Bit-Packed `GF(2)` Annihilator Solver

Implemented in pure zero-dependency `#![forbid(unsafe_code)]` Rust:
- Given $n_{\mathrm{in}}$-bit input vectors $\{x_i\}_{i=1}^M$, Boolean labels $f(x_i) \in \{0, 1\}$, and degree $d \ge 1$:
  1. Enumerate all $C_d(n_{\mathrm{in}}) = \sum_{j=0}^d \binom{n_{\mathrm{in}}}{j}$ multilinear monomials $m \subseteq \{0, \dots, n_{\mathrm{in}}-1\}$ with $|m| \le d$ in degree-graded lexicographic order.
  2. Partition samples into $S_1 = \{x_i : f(x_i) = 1\}$ and $S_0 = \{x_i : f(x_i) = 0\}$.
  3. Build the exact $|S_1| \times C_d(n_{\mathrm{in}})$ binary evaluation matrix $A_1$ with $A_1[r, c] = \mathbf{1}[(x_r \mathbin{\&} m_c) = m_c]$ and compute its exact reduced row echelon form (RREF) via bit-packed `u64`-word Gaussian elimination over $\mathbb{F}_2$.
  4. Record exact rank $r_1$, exact right-kernel dimension $\dim \ker(A_1) = C_d - r_1$, and when $\dim \ker(A_1) > 0$, explicitly extract basis annihilators $g$ and verify $f(x_i) \cdot g(x_i) = 0$ on `100%` of all inputs `[pcc:unverified]`.
  5. Repeat symmetrically on $S_0$ to compute exact $\dim \ker(A_0)$ for $1 \oplus f$.
  6. Compute exact algebraic degree $\deg_{\mathbb{F}_2}(f)$ on full truth tables via fast $\mathbb{F}_2$ Möbius transform (ANF).

## 3. Five-Panel Experimental Architecture

### Panel 1 — Positive Control A: High-Degree Low-`AI` Boolean Functions (`n in {8, 10, 12}`, `24` functions) `[pcc:unverified]`
- Construct `24` deterministic functions from `SEEDS.json` (`8` per $n \in \{8, 10, 12\}$):
  - `12` affine-shifted monomial products $f(x) = \prod_{i \in S} (x_i \oplus c_i)$ ($|S| = n - 1$): exact ANF degree `n - 1` yet exact `AI = 1` via $g(x) = 1 \oplus x_{i_0} \oplus c_{i_0}$ `[pcc:unverified]`.
  - `12` planted `AI = 2` functions $f(x) = (1 \oplus g_2(x)) \land h(x)$ with full-rank quadratic annihilator $g_2(x) = (x_{p_0} \oplus c_0)(x_{p_1} \oplus c_1) \oplus (x_{p_2} \oplus c_2)(x_{p_3} \oplus c_3)$ and pseudorandom $h(x)$ verified to have $\deg_{\mathbb{F}_2}(f) \ge n - 2$ and $\dim \ker_{d=1} = 0$ `[pcc:unverified]`.
- Verification gate: `24/24` (`100.0%`) exact minimal-degree annihilator recovery, `100%` input verification $f \cdot g = 0$ (or $(1\oplus f)\cdot g = 0$) across all $2^n$ inputs, `AI_found` equal to planted `{1, 2}` with flat OLS slope `0.0000` vs $n$ `[pcc:unverified]`.

### Panel 2 — Positive Control B: Exact $\mathbb{F}_2$-Linear & Quadratic $\mathbb{F}_p$ Map Low-`AI` Collapse (`24` primes, `8..12b`) `[pcc:unverified]`
- Across `24` distinct primes $p$ spanning `8..12b` (`x in 0..p-1`, `n = ceil(log2(p))`):
  1. Linear parity predicate $f_{\mathrm{lin}}(x) = \langle a, x \rangle \bmod 2$ ($a \neq 0$): verify exact `AI = 1` recovered on `24/24` primes in $O(n^3)$ time with `100%` input verification `[pcc:unverified]`.
  2. Full-rank planted degree-`2` predicate $f_{\mathrm{quad}}(x) = (x_{p_0}x_{p_1} \oplus x_{p_2}x_{p_3} \oplus x_{p_4}x_{p_5} \oplus \langle a, x \rangle \oplus c) \bmod 2$: verify $\dim \ker_{d=1} = 0$ and exact `AI = 2` recovered on `24/24` primes with `100%` input verification `[pcc:unverified]`.

### Panel 3A — Exact Exhaustive Algebraic Immunity Saturation on Cold Prime-Order `E(F_p)` (`16` curves, `p in [101, 509]`) `[pcc:unverified]`
- Deterministically generate `16` prime-order short-Weierstrass curves $E(\mathbb{F}_p): y^2 = x^3 + ax + b$ (`5` at `7b`, `5` at `8b`, `6` at `9b`, $p \in [101, 509]$, prime order $N = \#E(\mathbb{F}_p)$) satisfying the purely domain-size overdetermination condition $(N-1)/2 > C_{\le \lfloor n/2 \rfloor - 1}(n_{\mathrm{in}})$ (independent of any predicate label, ensuring the $\mathbb{F}_2$ annihilator matrix has strictly more rows than columns for every $d < \lfloor n/2 \rfloor$) `[pcc:unverified]`.
- For every curve, run exact Courtois–Meier `GF(2)` annihilator kernel computation across $d = 1, 2, \dots, \lfloor n/2 \rfloor$ for BOTH:
  1. Cold inverse predicate $f_{\mathrm{inv}}(x(Q), y(Q)\mathbin{\&}1) = \mathrm{LSB}(k)$ over all $N - 1$ nonzero points $Q = [k]G$,
  2. Cold forward predicate $f_{\mathrm{fwd}}(k) = \mathrm{LSB}(x([k]G))$ over all $k \in \{1, \dots, N-1\}$.
- Check `dim ker == 0` for BOTH $f$ and $1 \oplus f$ at EVERY $d < \lfloor n/2 \rfloor$ (`d = 1, 2` on `7b`; `d = 1, 2, 3` on `8..9b`), confirming optimal cryptographic saturation $\mathrm{AI} \ge \lfloor n/2 \rfloor$ (`0/16` low-`AI` curves) `[pcc:unverified]`.

### Panel 3B — Cold `E(F_p)` `12..18b` Subsampled Degree-`1, 2` Annihilator & Algebraic-Linearization Generalization Wall (`28` curves, `28,000` cold targets) `[pcc:unverified]`
- Across `28` cold prime-order `E(F_p)` curves (`4` curves per bit length `12..18b`), sample `1,000` independent cold targets $Q = [k]G$ per curve (`28,000` total) with $(n+1)$-bit input vector $v(Q) = (x(Q), y(Q)\mathbin{\&}1)$ `[pcc:unverified]`.
- Test BOTH target predicates `LSB(k)` and `MSB(k)`:
  1. Exact `GF(2)` annihilator kernel search at $d \in \{1, 2\}$ on all `1,000` targets for both $f$ and $1 \oplus f$ (`|S_0|, |S_1| \approx 500 \gg C_{\le 2}(19) = 191`).
  2. Held-out degree-`<= 2` algebraic linearization / ridge-correlation predictor (`700` train / `300` test, $\lambda = 1.0$, Cholesky solve on exact degree-`<= 2` monomial features): record exact ROC AUC, binary accuracy Z-score, Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}}$ (bits), and cold solves (`0/28`) `[pcc:unverified]`.

### Panel 4 — E2E Head-to-Head Benchmarks (`28` curves `12..18b`, `112` cold targets) `[pcc:unverified]`
- Run live verified **`W = 16` negation Pollard $\rho$** on `4` cold targets per curve (`112/112` exact verified `[k_rec]G == Q` solves, $O(1)$ memory) `[pcc:unverified]`.
- Benchmark directly against Courtois–Meier algebraic attack at optimal $\mathrm{AI} = \lfloor n/2 \rfloor$:
  - Exact monomial count $D(n) = \sum_{j=0}^{\lfloor n/2 \rfloor} \binom{n}{j}$ (OLS slope vs $2^n$ near `0.90..1.00`),
  - Sparse linear-algebra lower bound $D(n)^2$ (OLS slope near `1.80..2.00`),
  - Dense Gaussian-elimination lower bound $D(n)^3$ (OLS slope near `2.70..3.00`),
  - Plus Panel 1 & Panel 2 live low-`AI` solver recoveries (`24/24 + 24/24`) demonstrating that our exact solver immediately breaks low-`AI` targets when they exist `[pcc:unverified]`.

### Panel 5 — Pure Core Lean 4 Formalization (`lean/AlgebraicImmunityAnnihilatorEcWall.lean`) `[pcc:unverified]`
- Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`), with **`>= 150` public constructive theorems** proving:
  - `GF(2)` Boolean ring algebra and exact annihilator semantics (`f * g = 0`, double-negation symmetry, ideal closure, pullback invariance, complement exclusion);
  - Exact `AI = 1` witness for arbitrary-degree monomial products and exact `AI = 2` planted construction, plus `f_inv(x, b) = b ^^ h(x)` annihilator lifting;
  - Exact binomial identities, central-binomial domination, Wallis-type quadratic bound $4^{2k} \le (4k+1)\binom{2k}{k}^2$, linear bound $4^k \le (2k+1)\binom{2k}{k}$, and Courtois–Meier pigeonhole existence theorem;
  - Exact complexity separation and concrete `secp256k1` certification: $257 \cdot \binom{256}{128} \ge 2^{256}$, $\binom{256}{128} > 2^{251}$, sparse algebraic-attack linear algebra $\ge \binom{256}{128}^2 > 2^{502}$ (`+374` bits worse than $2^{128}$ Pollard $\rho$) `[pcc:unverified]`.

## 4. Reproducibility & Verification Gates

- Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PAIM-001.yaml`, and `experiment.yaml` prior to any Rust/Lean code or measurement.
- Commit 2 adds zero-dep `#![forbid(unsafe_code)]` Rust (`cargo clippy --all-targets -- -D warnings` with `0` warnings, `timeout 15 cargo test --release < 2 s`) and Core Lean 4 (`timeout 120 lake build < 15 s`).
- Commit 3 runs `python3 tools/benchrec.py` on a clean tree (`commit_dirty: false`, `wall_s < 20 s`), generates `REPORT.{md,svg,pdf}` (`< 64 KiB` each), verifies all gates via `otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md`, and `tools/prepush_research_gate.py --base origin/main` `[pcc:unverified]`.
