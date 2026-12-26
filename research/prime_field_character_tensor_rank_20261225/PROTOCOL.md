# Protocol: Prime-Field Elliptic Character / Kloosterman Sums & Strassen Trilinear Tensor Rank (`PRIME-CHARACTER-TENSOR-RANK-20261225`)

- **Study ID:** `PRIME-CHARACTER-TENSOR-RANK-20261225`
- **Expspec ID:** `EXP-PCTR-001`
- **Branch:** `research/prime-character-tensor-rank-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We test two distinct analytic-number-theory and bilinear-algebraic mechanisms on synthetic prime-field elliptic curves $E(\mathbb{F}_p)$:

- **Q1 (Analytic Character Cancellation):** Do twisted elliptic Kloosterman / exponential sums $K_E(a, b)$ or discrete-log multiplicative/additive character cross-correlations $C_E(u), D_E(u, a)$ over $12\text{--}18$-bit prime-order subgroups of $E(\mathbb{F}_p)$ exhibit any super-square-root spectral peak above the Weil/Bombieri/Deligne $O(\sqrt{p})$ ceiling or above a matched `random_permutation_null`, in contrast to the multiplicative group $\mathbb{F}_p^*$?
- **Q2 (Trilinear Tensor Rank & Bilinear Pricing):** Does the prime-field $m = 3$ point-addition relation tensor $T_E \in \mathbb{F}_q^{B \times B \times B}$ (both homogeneous $P_i + P_j = P_k$ and scalar-blind target-shifted $P_i + P_j + P_k = Q$) exhibit low matricization flattening rank, vanishing Strassen slice-commutator rank, or Toeplitz/Hankel spectral concentration like a `planted_group_ap` control, or does it match a density-matched `random_sparse_tensor_null` and fail to beat matched $W = 16$ cycle-free Pollard $\rho$?
- **Q3 (Machine-Checked Structural Bounds):** Can we formalize the finite-sum Parseval identity, multiplicative-group positive-control coherence, tensor-rank flattening/slice-rank bounds, group-law slice injectivity, Strassen idempotent commutator factorization, arithmetic-progression Vandermonde rank upper bound $\le 2B - 1$, and birthday-barrier inequalities in zero-dependency Lean 4 (`v4.34.1`, `0 sorry`)?

## 2. Panel 1: Twisted Elliptic Kloosterman & Discrete-Log Character-Sum Cancellation (`12..18b`)

### 2.1 Curve Corpus (48 Curves)
Deterministic selection from `SEEDS.json` across bit-lengths $b \in \{12, 13, 14, 15, 16, 17, 18\}$:
- **`j = 0` (`12` curves):** $E: y^2 = x^3 + B_c$ over primes $p \equiv 1 \pmod 3$ (ordinary CM by $\mathbb{Z}[\zeta_3]$) with strictly prime group order $N = \#E(\mathbb{F}_p)$ (`cofactor h = 1`). Schedule: 2 curves each at `12..16b`, 1 each at `17b, 18b`.
- **`j = 1728` (`12` curves):** $E: y^2 = x^3 + A_c x$ over primes $p \equiv 1 \pmod 4$ (ordinary CM by $\mathbb{Z}[i]$). Because $(0, 0) \in E(\mathbb{F}_p)[2]$ is a mandatory rational 2-torsion point, $\#E(\mathbb{F}_p)$ is strictly even; we select minimal cofactor `h = 2` so $\#E(\mathbb{F}_p) = 2 N$ with $N$ prime (`12..18b`). Kloosterman sums are evaluated over the full affine curve $E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$, while discrete-log correlations are evaluated over the exact prime-order subgroup $\langle P \rangle$ of order $N$. Schedule: 2 curves each at `12..16b`, 1 each at `17b, 18b`.
- **`generic` (`24` curves):** $E: y^2 = x^3 + A_c x + B_c$ with $j(E) \notin \{0, 1728\}$ and strictly prime order $N = \#E(\mathbb{F}_p)$ (`h = 1`). Schedule: 4 curves each at `12..16b`, 2 each at `17b, 18b`.

### 2.2 Exact Sums Evaluated
Let $\chi_2(x) = \left(\frac{x}{p}\right) \in \{-1, 0, +1\}$ be the Legendre symbol over $\mathbb{F}_p$, and $e_m(t) = \exp(2\pi i t / m)$.

1. **Twisted Elliptic Exponential / Kloosterman Sum:**
   $$K_E(a, b) = \sum_{P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}} \chi_2(x(P)) \cdot e_p(a\,x(P) + b\,y(P))$$
   Evaluated exactly via precomputed length-$p$ cosine/sine tables across $16$ deterministic nonzero pairs $(a, b) \in \mathbb{F}_p^2 \setminus \{(0, 0)\}$ per curve (`4` pure $x$-axis $(a, 0)$, `4` pure $y$-axis $(0, b)$, `8` mixed $(a, b)$). Normalized metric: $|K_E(a, b)| / \sqrt{p}$.

2. **Full-Spectrum Discrete-Log Legendre Cross-Correlation:**
   $$C_E(u) = \sum_{k=1}^{N-1} e_N(u k) \cdot \chi_2(x([k]P)), \qquad u \in \{1, \dots, N-1\}.$$
   Computed **exhaustively for every $u \in \{1, \dots, N-1\}$** using exact Bluestein Chirp-Z FFT (radix-2 Cooley-Tukey of length $2^{\lceil \log_2(2N-1) \rceil}$), cross-checked against direct $O(N)$ summation on `8` frequencies per curve (`max_abs_err < 1e-6`) and exact Parseval identity $\sum_{u=0}^{N-1} |C_E(u)|^2 = N \sum_{k=1}^{N-1} |\chi_2(x([k]P))|^2$. Normalized peak: $M_C(E) = \max_{1 \le u \le N-1} |C_E(u)| / \sqrt{N}$.

3. **Full-Spectrum Discrete-Log Additive-Coordinate Cross-Correlation:**
   $$D_E(u, a) = \sum_{k=1}^{N-1} e_N(u k) \cdot e_p(a\,x([k]P)), \qquad u \in \{1, \dots, N-1\}.$$
   Computed **exhaustively for every $u \in \{1, \dots, N-1\}$** via exact Bluestein FFT across `4` deterministic shifts $a \in \mathbb{F}_p^*$ per curve, verifying Parseval $\sum_{u=0}^{N-1} |D_E(u, a)|^2 = N(N-1)$. Normalized peak: $M_D(E) = \max_{a} \max_{1 \le u \le N-1} |D_E(u, a)| / \sqrt{N}$.

### 2.3 Controls for Panel 1
- **Negative Control (`random_permutation_null`):** For each curve, apply `3` independent Fisher-Yates permutations (from `panel1_perm_null`) to the exact multisets $\{\chi_2(x([k]P))\}_{k=1}^{N-1}$ and $\{x([k]P)\}_{k=1}^{N-1}$ and compute the identical full-spectrum Bluestein maxima $M_C^{\text{null}}, M_D^{\text{null}}$. Compare $M_C(E) / M_C^{\text{null}}$ and $M_D(E) / M_D^{\text{null}}$ and extreme-value scaling $M / \sqrt{\ln N}$.
- **Positive Control (`fp_star_multiplicative`):** On all `48` matched primes $p$, take the smallest primitive root $g$ of $\mathbb{F}_p^*$ (order $M = p - 1$) and evaluate both the punctured sum $C_{\text{mul}}(u) = \sum_{k=1}^{p-2} e_{p-1}(uk)\,\chi_2(g^k)$ and full-cycle sum $C_{\text{mul}}^{\text{full}}(u) = \sum_{k=0}^{p-2} e_{p-1}(uk)\,\chi_2(g^k)$ through the exact same Bluestein FFT detector. At $u^* = (p-1)/2$, $\chi_2(g^k) = (-1)^k$ coheres identically, giving $|C_{\text{mul}}^{\text{full}}(u^*)| = p - 1$ (`100%` coherence) and $|C_{\text{mul}}(u^*)| = p - 2$, with spectral Z-score $> 50\sigma$ above the permutation null.

## 3. Panel 2: Strassen Trilinear Tensor Rank & Young-Flattening Lower Bounds (`10..16b`)

### 3.1 Corpus and Relation Tensors
- **Curves (`14` prime-order curves):** `1` generic and `1` `j = 0` strictly prime-order curve at each bit-length $b \in \{10, 11, 12, 13, 14, 15, 16\}$.
- **Factor-Base Sizes:** $B \in \{16, 24, 32, 48, 64\}$.
- **Canonical Factor-Base Families (all points satisfy $y \le (p-1)/2$ so $P_i \ne -P_j$):**
  1. `interval_x`: first $B$ affine points in ascending $x \in [0, p-1]$.
  2. `qr_coset_x`: first $B$ affine points with $\chi_2(x) = +1$.
  3. `random_x`: $B$ distinct affine points sampled uniformly without replacement.
- **Two Exact $B \times B \times B$ Indicator Tensors per Cell:**
  1. **Homogeneous addition tensor:** $T_{i,j,k} = 1 \iff P_i + P_j = P_k$.
  2. **Target-shifted `m = 3` ECDLP tensor:** $T^{(Q)}_{i,j,k} = 1 \iff P_i + P_j + P_k = Q$, constructed strictly from curve coordinates of $Q$ (scalar-blind).

### 3.2 Exact Algebraic & Spectral Invariants
On every tensor $T \in \{0, 1\}^{B \times B \times B}$:
1. **Matricization Flattening Ranks:** Exact Gaussian elimination over both $\mathbb{F}_p$ and $\mathbb{F}_2$ for all three $B \times B^2$ unfoldings: $\text{rank}_{\mathbb{F}_p}(T_{(m)})$ and $\text{rank}_{\mathbb{F}_2}(T_{(m)})$ for $m \in \{1, 2, 3\}$.
2. **Exact Slice Rank & Linear-Combination Slice Rank:**
   - Individual slice max rank $\max_i \text{rank}_{\mathbb{F}_p}(S_i)$ and $\max_i \text{rank}_{\mathbb{F}_2}(S_i)$, verifying slice injectivity $\text{rank}(S_i) = \text{nnz}(S_i)$ on all elliptic homogeneous slices.
   - Linear-combination slice rank $r_{\text{comb}} = \max_{u \in U_{16}} \text{rank}_{\mathbb{F}_p}(\sum_i u_i S_i)$ across `16` deterministic probe vectors $u \in \mathbb{F}_p^B$.
3. **Strassen 1983 Commutator Lower Bound:** For `12` deterministic triples $(u, v, w) \in (\mathbb{F}_p^B)^3$, form $A = M(u), B_{\text{mat}} = M(v), C = M(w)$; extract a maximal invertible $r \times r$ pivot submatrix $A_{\text{sub}}$ (with matched $B_{\text{sub}}, C_{\text{sub}}$) and compute exact modular rank $c = \text{rank}_{\mathbb{F}_p}(B_{\text{sub}} A_{\text{sub}}^{-1} C_{\text{sub}} - C_{\text{sub}} A_{\text{sub}}^{-1} B_{\text{sub}})$, giving the unconditional lower bound:
   $$R_{\mathbb{F}_p}(T) \ge r + \left\lceil \frac{c}{2} \right\rceil.$$
   Take the maximum over all `12` triples and flattenings: $R_{\text{lb}}(T) = \max\big(\max_m \text{rank}(T_{(m)}), r_{\text{comb}}, \max_{(u,v,w)} (r + \lceil c/2 \rceil)\big)$.
4. **Real Gram Singular-Value Spectrum:** Compute exact eigenvalues $\{\sigma_i^2\}$ of the $B \times B$ symmetric PSD Gram matrix $G = T_{(1)} T_{(1)}^T$ over $\mathbb{R}$ via cyclic Jacobi eigendecomposition, reporting numerical rank ($\sigma_i > 10^{-9}\sigma_1$), top-1 energy concentration $\sigma_1^2 / \sum_i \sigma_i^2$, and effective spectral rank $\exp(H(\{\sigma_i^2 / \sum \sigma_j^2\}))$.

### 3.3 Controls & Matched Pollard $\rho$ Pricing
- **Positive Control (`planted_group_ap`):** Factor base $\{[i]P : 1 \le i \le B\}$ on each curve and size $B$. Because $2B < N$, $P_i + P_j = P_k \iff i + j = k$ (exact commuting Toeplitz shift slices), giving Strassen commutator rank `0` identically, flattening rank $B - 1$, symmetric tensor rank $\le 2B - 1$, and sharp top-singular-value concentration.
- **Negative Control (`random_sparse_tensor_null`):** For every natural `(curve, B, family)` tensor with `nnz` nonzeros, sample `3` independent uniformly random `nnz`-sparse $\{0, 1\}^{B \times B \times B}$ tensors (exact `nnz` matched!) and compute the identical flattening ranks, linear-combination slice ranks, Strassen commutator bounds, and Gram spectra.
- **Matched $W = 16$ Cycle-Free Pollard $\rho$ Baseline (`12..18b`):** Across all `48` curves of Panel 1 with `4` deterministic scalar-blind targets per curve (`192` instances total), run Teske $W = 16$-adding walk with Brent cycle detection and deterministic restart on degenerate collisions, verifying `[x_rec]P == Q` on `100%` of instances. Compare measured $S_\rho = \text{group\_ops}/\sqrt{N}$ against the $m = 3$ bilinear relation search costs (meet-in-the-middle $B^2 = N^{2/3}$ at $B = N^{1/3}$, and homogeneous linear-algebra threshold $B \ge N^{1/2}$ with tensor construction and $R_{\text{lb}}(T_E)$ pricing).

## 4. Panel 3: Zero-Dependency Lean 4 Formalization

File: `lean/CharacterTensorRank.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`#print axioms` checked `[pcc:unverified]`). Proves `>= 32` theorems covering discrete Parseval/orthogonality, multiplicative positive-control coherence, tensor flattening & slice-rank bounds, group-law slice injectivity, Strassen idempotent commutator factorization, Vandermonde AP tensor-rank upper bound $\le 2B - 1$, and birthday-barrier inequalities (`[pcc:unverified]`).

## 5. Invalidating & Censoring Conditions
- Any Bluestein FFT vs direct sum discrepancy $> 10^{-5}$ invalidates Panel 1.
- Any failure of the $\mathbb{F}_p^*$ positive control to achieve exact $|C_{\text{mul}}^{\text{full}}((p-1)/2)| = p - 1$ or $> 50\sigma$ separation invalidates the spectral detector.
- Any nonzero Strassen commutator rank on `planted_group_ap` homogeneous tensors invalidates the Strassen commutator implementation.
- Any unverified Pollard $\rho$ solve (`[x_rec]P != Q`) invalidates the baseline pricing.
- Any `sorry`, custom axiom, or build failure invalidates Panel 3.
