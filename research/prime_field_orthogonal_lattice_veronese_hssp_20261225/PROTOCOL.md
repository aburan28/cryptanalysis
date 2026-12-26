# Protocol: Prime-Field `E(F_p)` Nguyen–Stern Orthogonal Lattices, Coordinate Subset-Sum LLL Decoupling & Veronese Riemann–Roch Kernel Audit (`PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225`)

- **Study ID:** `PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225`
- **Expspec ID:** `EXP-POLV-001`
- **Branch:** `research/prime-orthogonal-lattice-veronese-hssp-20261225`
- **Base Commit:** `548d30322e`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) with exact arbitrary-precision integer Cohen LLL (Algorithm 2.6.7, zero floating-point Gram–Schmidt approximation) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`, standard axioms only).

## 1. Research Questions

We test rigorously whether polynomial-time lattice reduction (`LLL` on orthogonal lattices $L^\perp(a) \bmod p$, Lagarias–Odlyzko coordinate subset-sum lattices, or degree-$d$ Veronese Riemann–Roch coordinate embeddings $(1, x, y, x^2, x y, x^3) \bmod p$) can extract hidden discrete-logarithm or multi-scalar group relations on prime-order elliptic curves $E(\mathbb{F}_p)$:

- **Q1 (Positive Controls — Live Orthogonal-Lattice HSSP, Kannan HNP & Collinear Riemann–Roch):** Does our exact arbitrary-precision integer Cohen LLL engine recover `100.0%` (`48/48`) of Nguyen–Stern Hidden Subset Sum instances (`a = C x mod M`, `28..36b`, `n in {2, 3, 4}`, `m in {10, 12, 16}`), `100.0%` (`48/48`) of biased-nonce ECDSA Kannan-embedding HNP instances (`24..32b`, `8..12` known MSBs), and `100.0%` (`240/240`) of planted `E(F_p)` collinear triples via the exact $3 \times 3$ Veronese $(1, x, y)$ determinant `[pcc:unverified]`?
- **Q2 (Prime-Order `E(F_p)` Coordinate Orthogonal-Lattice & Subset-Sum Decoupling):** Across `24` prime-order curves $E(\mathbb{F}_p)$ (`16..28b`) and $m \in \{6, 8, 12, 16\}$, when we run exact Cohen LLL on both $L^\perp(x(P_1), \dots, x(P_m)) \bmod p$ and the joint $(x, y)$ orthogonal lattice $L^\perp(x, y) \bmod p$ (`12,096` exact reduced basis vectors, `100.0%` verified orthogonal mod $p$), do the resulting elliptic-curve combinations $R_v = \sum v_i P_i$ and scalar residues $s_v = \sum v_i c_i \bmod N$ exhibit ANY excess group-zero hits, small-$x$ factor-base smoothness (`x(R_v) < p/16`), or scalar non-uniformity ($\chi^2$ / KS) compared to norm-identical random short vectors `v_rand`, and do exact ternary coordinate subset-sum solutions $\sum v_i x(P_i) \equiv x(Q) \pmod p$ ($v_i \in \{-1, 0, 1\}$) transfer to $\sum v_i P_i = \pm Q$ `[pcc:unverified]`?
- **Q3 (Veronese Riemann–Roch Degree-$d$ Embeddings & LLL-Filtered IC vs Matched `W = 16` Pollard $\rho$):** Across `16` prime-order curves (`12..18b`), do degree-`2` ($L(4\mathcal{O})$, dim `4`: $(1, x, y, x^2)$) and degree-`3` ($L(6\mathcal{O})$, dim `6`: $(1, x, y, x^2, x y, x^3)$) Veronese matrices vanish on `100.0%` of planted `4`-point / `6`-point zero-sum tuples and `0.0%` of random non-zero-sum tuples, while Veronese orthogonal-lattice LLL on random $m$-tuples yields zero excess smoothness or shortcut; and on `64/64` matched cold ECDLP targets (`12..18b`), does LLL-filtered small-$x$ index calculus lose strictly in BOTH `ops30` and wall time to BOTH direct small-$x$ IC and `W = 16` Pollard $\rho$ `[pcc:unverified]`?
- **Q4 (Constructive Core Lean 4 Formal Verification):** Can we formalize and constructively prove `>= 55` theorems (`0 sorry`, standard axioms only, zero external dependencies) in `leanprover/lean4:v4.34.1` covering Nguyen–Stern orthogonal-lattice lifting soundness, Riemann–Roch collinear-triple & Veronese kernel equivalence, short-Weierstrass coordinate non-additivity ($L^\perp(x) \not\subseteq L_E$ and $L^\perp(x, y) \not\subseteq L_E$ via algebraic slope identities + concrete prime-order witnesses), and Minkowski volume / counting independence bounds preserving $\Omega(\sqrt{N})$ `[pcc:unverified]`?

## 2. Exact Arbitrary-Precision Integer LLL Engine

All lattice reductions in Panels 1, 2, and 3 use a single zero-dependency, `#![forbid(unsafe_code)]` Rust implementation of **Cohen Algorithm 2.6.7 (Integral LLL)** over exact arbitrary-precision signed integers (`BigInt`):
- Maintains exact integer basis vectors $b_0, \dots, b_{d-1} \in \mathbb{Z}^m$, exact Gram determinants $D_0 = 1, D_1, \dots, D_d \in \mathbb{Z}_{>0}$, and exact Gram–Schmidt numerators $\lambda_{i, j} \in \mathbb{Z}$ ($\mu_{i, j} = \lambda_{i, j} / D_{j+1}$).
- Lovász parameter $\delta = 99/100$: $100 (D_{k+1} D_{k-1} + \lambda_{k, k-1}^2) \ge 99 D_k^2$.
- Zero floating-point arithmetic inside Gram–Schmidt, size reduction, or Lovász swaps; exact divisibility in every integral update step is asserted in debug/test builds, and size-reduction + Lovász invariants are verified on reduced bases in unit tests.
- Exact integer arithmetic operation counter (`lll_ops`) tracks every `BigInt` limb multiply/add/div during reduction for exact comparison in Panel 3.

## 3. Panel 1: Positive Controls

### 3.1 Control 1A — Live Nguyen–Stern Orthogonal-Lattice HSSP Recovery (`48` Instances)
- `48` instances across three regimes (`16` each):
  - `(n=2, m=10)` with prime modulus $M$ in `{28, 30, 32, 34}` bits,
  - `(n=3, m=12)` with prime modulus $M$ in `{30, 32, 34, 36}` bits,
  - `(n=4, m=16)` with prime modulus $M$ in `{32, 34, 35, 36}` bits.
- Sample full-column-rank binary matrix $C \in \{0, 1\}^{m \times n}$ (no two columns identical or complementary/disjoint-reducible ambiguity; verified minimal binary generators) and secret weights $x \in [1, M-1]^n$; compute public sample vector $a = C x \bmod M$ (with $\gcd(a_0, M) = 1$).
- **Blind Recovery (using ONLY `(a, M, n)`):**
  1. Construct exact $m \times m$ basis of $L^\perp(a) = \{v \in \mathbb{Z}^m : v^T a \equiv 0 \pmod M\}$ ($\det = M$).
  2. Run exact Cohen LLL ($\delta = 99/100$) and take the first $(m - n)$ short reduced basis vectors $V \in \mathbb{Z}^{(m-n) \times m}$.
  3. Verify Stage 1 exact integer orthogonality: $V C = 0$ over $\mathbb{Z}$ (not merely mod $M$!).
  4. Compute the exact rational/integer right kernel $K \in \mathbb{Z}^{m \times n}$ of $V$, extract the $n$ minimal nonzero binary vectors $\{c^{(1)}, \dots, c^{(n)}\} \subset \{0, 1\}^m$ in $\text{colspan}_{\mathbb{Q}}(K)$ by evaluating the $2^n - 1 \le 15$ binary pivot combinations, and solve $C_{\text{rec}} x_{\text{rec}} \equiv a \pmod M$ over $\mathbb{F}_M$.
  5. Verify exact recovery of the unordered set of column-weight pairs $\{(c^{(j)}, x_j)\}_{j=1}^n$.

### 3.2 Control 1B — Biased-Nonce ECDSA / Kannan-Embedding LLL HNP (`48` Instances)
- `48` instances across prime $N$ of bit-lengths `{24, 26, 28, 30, 32}` and $\ell \in \{8, 10, 12\}$ known MSBs of nonce $k_i$ ($d_s = 10$ samples per instance).
- For secret key $d \in [1, N-1]$ and biased nonces $0 \le k_i < B = \lfloor N / 2^\ell \rfloor$, generate ECDSA-style linear congruences $t_i d - u_i \equiv k_i \pmod N$, center $k_i' = k_i - \lfloor B/2 \rfloor$, and build the exact $(d_s + 2)$-dimensional integer Kannan lattice with scaling $2^\ell$.
- Run exact Cohen LLL ($\delta = 99/100$), extract $d_{\text{rec}}$ from the short basis vector with last entry $\pm \lfloor N/2 \rfloor$, and verify $d_{\text{rec}} == d$.

### 3.3 Control 1C — Planted `E(F_p)` Collinear-Triple Riemann–Roch Control (`240` Instances)
- Across all `24` Panel 2 prime-order curves (`16..28b`), `10` trials per curve (`240` instances).
- Each trial samples $m = 8$ distinct points on $E(\mathbb{F}_p)$ containing one planted collinear triple $P_a + P_b + P_c = \mathcal{O}$ (`3` distinct points) plus `5` random points (avoiding accidental extra collinear triples or recording all genuine collinear triples).
- Blindly evaluate the exact $3 \times 3$ $\mathbb{F}_p$ Veronese determinant $\det(1, x, y)$ across all $\binom{8}{3} = 56$ triples; verify `100.0%` (`240/240`) detection of the planted triple and `0` false positives (every $\det \equiv 0 \pmod p$ triple satisfies $P_i + P_j + P_k = \mathcal{O}$).

## 4. Panel 2: Prime-Order `E(F_p)` Coordinate Orthogonal-Lattice Decoupling (`24` Curves `16..28b`)

### 4.1 Curve Corpus
- `24` deterministically sampled prime-order short-Weierstrass curves $E: y^2 = x^3 + A x + B \pmod p$ with exact prime order $N = \#E(\mathbb{F}_p)$ (computed via Hasse-interval BSGS + verified $[N]G = \mathcal{O}$ and Miller–Rabin primality, $j(E) \notin \{0, 1728\}$), two curves per bit-length in `[16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 28]`.

### 4.2 Orthogonal-Lattice Decoupling Sweep (`12,096` Reduced Basis Vectors)
- For each of the `24` curves, each dimension $m \in \{6, 8, 12, 16\}$, and `6` independent trials per cell:
  - Sample $m$ points $P_i = [c_i]G$ ($P_m = Q = [k]G$ target, distinct abscissas, non-degenerate $(x_0, y_0; x_1, y_1)$ minor).
  - Run exact Cohen LLL ($\delta = 99/100$) on BOTH:
    1. **$x$-only orthogonal lattice** $L^\perp(x) = \{v \in \mathbb{Z}^m : \sum v_i x(P_i) \equiv 0 \pmod p\}$ ($\det = p$),
    2. **Joint $(x, y)$ orthogonal lattice** $L^\perp(x, y) = \{v \in \mathbb{Z}^m : \sum v_i x(P_i) \equiv 0 \land \sum v_i y(P_i) \equiv 0 \pmod p\}$ ($\det = p^2$).
  - Total reduced basis vectors: `24 * 6 * (6 + 8 + 12 + 16) = 6,048` from $L^\perp(x)$ + `6,048` from $L^\perp(x, y)$ = **`12,096`** orthogonal basis vectors (`>= 10,000`).
  - For EVERY reduced basis vector $v$:
    - Verify exact $\mathbb{F}_p$ orthogonality (`100.0%` required) and measure normalized Euclidean norm $\|v\|_2 / p^{1/m}$ (or $\|v\|_2 / p^{2/m}$).
    - Construct an **exact norm-identical random control vector** $v_{\text{rand}}$ by applying a deterministic random permutation and random $\pm 1$ signs to the coordinates of $v$ (preserving $\|v\|_1, \|v\|_2, \|v\|_\infty$ identically while breaking coordinate orthogonality).
    - Compute $R_v = \sum v_i P_i$ and $s_v = \sum v_i c_i \bmod N$ (verifying $[s_v]G == R_v$ on `100.0%` of vectors), and identically $R_{\text{rand}}, s_{\text{rand}}$ for $v_{\text{rand}}$.
    - Record:
      1. Exact group-zero hit rate ($R_v = \mathcal{O}$ vs $R_{\text{rand}} = \mathcal{O}$),
      2. Small-$x$ factor-base smoothness hit rate ($x(R_v) < \lfloor p / 16 \rfloor$ vs $v_{\text{rand}}$ and vs `1/16` null; two-sample $Z$-score),
      3. Scalar residue $s_v / N \in [0, 1)$ uniformity: `16`-bin Pearson $\chi^2$ ($\text{df} = 15$, Wilson–Hilferty normal $Z$) and one-sample Kolmogorov–Smirnov $D_{\text{KS}}$ ($p$-value).

### 4.3 Lagarias–Odlyzko & Exact Ternary $x$-Coordinate Subset-Sum Transfer Audit
- On all `24` curves (`16..28b`), test BOTH:
  1. **Exact MITM Ternary Subset-Sum Harvest (`m_pool = 16`, `10` targets/curve = `240` targets):** Split $16$ points into two halves of $8$ ($3^8 = 6,561$ ternary combinations per half) and harvest up to `8` genuine exact solutions $v \in \{-1, 0, 1\}^{16}$ satisfying $\sum_{i=1}^{16} v_i x(P_i) \equiv x(Q) \pmod p$ per target. For EVERY harvested hit, verify exact $\mathbb{F}_p$ coordinate sum and test whether $\sum_{i=1}^{16} v_i P_i = \pm Q$ in $E(\mathbb{F}_p)$ (`0.0%` transfer expected).
  2. **LLL Kannan Subset-Sum Lattice (`4` trials/curve = `96` trials, `m = 16`):** Run exact Cohen LLL on the Lagarias–Odlyzko / Kannan $x$-coordinate subset-sum lattice for target $x(Q) \bmod p$; verify every short coordinate solution $\sum v_i x(P_i) \equiv x(Q) \pmod p$ (`v_m = -1`) fails to transfer to $\sum v_i P_i = \pm Q$.

## 5. Panel 3: Veronese Riemann–Roch Embeddings & LLL-Filtered IC vs Matched `W = 16` Pollard $\rho$ (`12..18b`)

### 5.1 Curve Corpus (`16` Prime-Order Curves)
- `16` deterministically sampled prime-order curves across bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 18, 18]`.

### 5.2 Sub-panel 3A — Exact Veronese Riemann–Roch Kernel Characterization (`L(4O)` & `L(6O)`)
- On each of the `16` curves:
  - **Degree-2 `L(4O)` (dim `4`, $\phi_2(P) = (1, x, y, x^2)$):** Evaluate exact $\mathbb{F}_p$ $4 \times 4$ determinant on `20` planted zero-sum `4`-tuples ($\sum_{i=1}^4 P_i = \mathcal{O}$, distinct points; `320` total) vs `20` random non-zero-sum `4`-tuples (`320` total).
  - **Degree-3 `L(6O)` (dim `6`, $\phi_3(P) = (1, x, y, x^2, x y, x^3)$):** Evaluate exact $\mathbb{F}_p$ $6 \times 6$ determinant on `20` planted zero-sum `6`-tuples ($\sum_{i=1}^6 P_i = \mathcal{O}$, distinct points; `320` total) vs `20` random non-zero-sum `6`-tuples (`320` total).

### 5.3 Sub-panel 3B — Veronese Orthogonal-Lattice LLL on Random `m`-Tuples
- On each of the `16` curves, `4` trials each of:
  - Degree-2 Veronese $L^\perp(\Phi_2) \bmod p$ ($r = 4, m = 10, \det = p^4$, `640` reduced basis vectors),
  - Degree-3 Veronese $L^\perp(\Phi_3) \bmod p$ ($r = 6, m = 12, \det = p^6$, `768` reduced basis vectors).
- Verify `100.0%` (`1,408/1,408`) exact $\mathbb{F}_p$ Veronese orthogonality; compare group-zero rate and small-$x$ (`x(R_v) < p/16`) smoothness rate vs norm-identical random short vectors `v_rand`.

### 5.4 Sub-panel 3C — `64/64` Matched Cold ECDLP Benchmark (`W = 16` Pollard $\rho$ vs Direct IC vs LLL-Filtered IC)
- Across all `16` curves $\times$ `4` deterministic scalar-blind targets = **`64` matched targets** (`192` total verified cold ECDLP solves):
  1. **`pollard_rho_w16`:** Teske $W = 16$-adding walk with Brent cycle detection ($O(1)$ memory).
  2. **`direct_ic`:** Direct small-$x$ factor-base ($x(R) < \lfloor p / 4 \rfloor$) collision IC using incremental random combinations $R_t = [a_t]G + [b_t]Q$.
  3. **`lll_filtered_ic`:** Identical small-$x$ factor-base ($x(R) < \lfloor p / 4 \rfloor$) collision IC, but generating every batch of $m = 8$ candidate combinations $R_v = \sum_{i=1}^8 v_i P_i$ from exact Cohen LLL reduction of $L^\perp(x(P_1), \dots, x(P_8)) \bmod p$.
- Every solve MUST verify `[k_rec]G == Q` (`192/192`). Record exact `ops30` (`fmul + 30 * finv + lll_ops`), `ec_ops30` (`fmul + 30 * finv`), `lll_ops`, `wall_ms`, and OLS log-log scaling exponents with `95%` CIs.

## 6. Panel 4: Zero-Dependency Core Lean 4 Formalization (`>= 55` Theorems, `0 sorry`)

- File: `lean/PrimeOrthogonalVeroneseHssp.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `0 sorry`, standard axioms only).
- Formalizes and proves constructively:
  1. Exact dot-product algebra, modular orthogonality lattice closure, and **Nguyen–Stern Orthogonal-Lattice Lifting Soundness** ($a \equiv C x \pmod M \land v^T a \equiv 0 \pmod M \land |v^T (C x)| < M \implies v^T (C x) = 0$ over $\mathbb{Z}$), plus Kannan HNP congruence witness soundness,
  2. Exact $3 \times 3$ determinant algebra and **Riemann–Roch Collinear-Triple Equivalence** ($\det(1, x, y) = 0$ iff collinear over any field),
  3. Degree-2 `L(4O)` and degree-3 `L(6O)` Veronese kernel vanishing and row-kernel vs column-orthogonal lattice decoupling,
  4. **Short-Weierstrass Coordinate Non-Additivity Theorem** (general algebraic slope defect $x(P+Q) - (x(P)+x(Q)) = \lambda^2 - 2(x_1+x_2)$ plus concrete prime-order $E(\mathbb{F}_{11})$ witnesses proving $L^\perp(x) \not\subseteq L_E$, $L^\perp(x, y) \not\subseteq L_E$, $L_E \not\subseteq L^\perp(x)$, and ternary subset-sum non-transfer),
  5. **Minkowski Volume Growth & Counting Independence Bounds** proving higher-degree coordinate embeddings strictly grow $\det^{1/m} = p^{r/m}$ and orthogonal-lattice filtering preserves $\Omega(\sqrt{N})$ complexity on prime-order $E(\mathbb{F}_p)$.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 control recovery rate `< 100.0%` (`< 48/48` HSSP, `< 48/48` HNP, `< 240/240` collinear) invalidates Panel 1.
- Any failure of exact $\mathbb{F}_p$ orthogonality or `[s_v]G == R_v` parity in Panel 2 or Panel 3B invalidates the lattice/EC engine.
- Any Panel 3A planted Veronese determinant $\ne 0$ or any Panel 3C ECDLP solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
