# Protocol: Wave 69A (`PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225`, `EXP-PCES-001`)

**Status:** Preregistered (Commit 1, prior to implementation and measurement).
**Owner:** Antigravity Wave 69A.
**Branch:** `research/prime-cayley-expander-spectral-gap-20261225`.
**Experiment Root:** `research/prime_field_cayley_expander_spectral_gap_20261225`.

---

## 1. Scientific Question

Can **spectral graph theory** — specifically Fiedler-vector ($v_2$) Laplacian spectral embeddings, Cheeger conductance partitioning, or slow-mixing bottlenecks on coordinate-induced $E(\mathbb{F}_p)$ graphs ($x$-proximity graphs, $S_3$-relation graphs, and $r$-adding Cayley/Schreier graphs) — recover scalar ordering $k$, community cosets, or any sub-rho ($< O(\sqrt{N})$) discrete-log shortcut on cold prime-order $E(\mathbb{F}_p)$? Conversely, how does the exact **Cayley-graph spectral gap** $1 - \lambda_2$ (Alon–Roichman rapid mixing and the Expander Mixing Lemma) quantitatively control both $r$-adding Pollard rho collision optimality and the $\Omega(\sqrt{N})$ generic graph-search floor?

---

## 2. Experimental Architecture (3 Panels + Zero-Dep Core Lean 4 Formalization)

All curves, seeds, and parameters are frozen in `SEEDS.json` using deterministic `splitmix64` PRNG streams. The Rust harness (`native/`, `#![forbid(unsafe_code)]`, zero external crates) executes all three panels cleanly within `< 20 s` under `tools/benchrec.py` (`commit_dirty: false`).

### 2.1 Panel 1 — Positive Controls (Cycle Fiedler Ordering & Planted Subgroup Coset Partitioning)

1. **Control 1A ($\mathbb{Z}/N\mathbb{Z}$ $2$-Generator Cycle Graph $C_N = \mathrm{Cay}(\mathbb{Z}/N\mathbb{Z}, \{+1, -1\})$):**
   - Sizes $N \in \{509, 1009, 2003\}$ ($9\text{b}..11\text{b}$).
   - Vertices are randomly permuted by a hidden bijection $\pi: \{0, \dots, N-1\} \to \{0, \dots, N-1\}$ so the spectral solver observes only the scrambled adjacency list.
   - Exact normalized adjacency eigenvalues $\lambda_j = \cos(2\pi j / N)$ satisfy $1 - \lambda_2 = 1 - \cos(2\pi/N) = \Theta(1/N^2)$ (slow mixing).
   - Using zero-dep deflated symmetric Lanczos (with Chebyshev polynomial spectral amplification $T_8(\tilde{A})$ preserving exact eigenvectors), extract the orthogonal Fiedler pair $(v_2, v_3)$ of the multiplicity-2 eigenspace $\lambda_1 = \lambda_2 = \cos(2\pi/N)$ and cross-check the eigenvalue against exact DFT.
   - Compute vertex angles $\theta(u) = \mathrm{atan2}(v_3(u), v_2(u))$ and verify:
     - Exact circular correlation $|\mathrm{circular\_corr}(\theta(u), 2\pi k(u)/N)| = 1.0000$ (within $10^{-6}$).
     - Exact cyclic discrete-log ordering recovery ($100.0\%$ adjacent-pair recovery along sorted $\theta$).

2. **Control 1B (Planted $2$-Coset and $3$-Coset Composite-Order Subgroup Graphs):**
   - Four composite-order curves $E(\mathbb{F}_p)$ with $2 \mid \#E$ (`coset2-a`, `coset2-b`) and $3 \mid \#E$ (`coset3-a`, `coset3-b`), frozen in `SEEDS.json`.
   - Construct an undirected graph on scrambled vertices with strong intra-coset connectivity ($d_{\mathrm{in}} = 16$ edges within the same coset $k \bmod c$) and weak inter-coset bridges ($d_{\mathrm{out}} = 1$ edge across cosets).
   - Extract normalized adjacency $\lambda_2, \lambda_3$ and Fiedler vectors $(v_2, v_3)$ via zero-dep symmetric Lanczos, compute Cheeger sweep conductance $h(G)$ along $v_2$, and partition vertices via $\mathrm{sgn}(v_2)$ ($c=2$) or angular $3$-way spectral clustering in $(v_2, v_3)$ ($c=3$).
   - Verify $h(G) \ll 1$, $\lambda_2 > 0.85$, and exact $100.0\%$ recovery of $k \bmod 2$ and $k \bmod 3$ up to coset relabeling.

### 2.2 Panel 2 — Exact Spectral Gap $1 - \lambda_2$, Alon–Roichman Rapid Mixing & Coordinate-Graph Fiedler Audit on Cold Prime-Order $E(\mathbb{F}_p)$

Across `16` cold prime-order $E(\mathbb{F}_p)$ curves spanning $9\text{b}..12\text{b}$ (`4` curves per bit-length, $N \in [269, 2143]$):

1. **Part 2A — Exact Abelian $r$-Adding Cayley Graph $\mathrm{Cay}(E(\mathbb{F}_p), \pm S)$ ($r \in \{2, 4, 8, 16, 32\}$):**
   - Sample $r$ deterministic nonzero shifts $S = \{s_1, \dots, s_r\} \subset (\mathbb{Z}/N\mathbb{Z})^*$ giving symmetric $2r$-regular Cayley graph $\mathrm{Cay}(E(\mathbb{F}_p), \pm S)$.
   - Compute the **exact full normalized spectrum** $\{\lambda_0, \dots, \lambda_{N-1}\}$ via exact character sums:
     $$\lambda_j = \frac{1}{r} \sum_{m=1}^{r} \cos\!\left(\frac{2\pi j s_m}{N}\right), \quad j = 0, \dots, N-1,$$
     recording $\lambda_2 = \max_{j \neq 0} \lambda_j$, nontrivial spectral radius $\lambda_* = \max_{j \neq 0} |\lambda_j|$, spectral gap $1 - \lambda_2$, and Ramanujan ratio $\lambda_* / (2\sqrt{2r-1}/(2r))$. Cross-check $\lambda_*$ against zero-dep deflated Lanczos on the explicit graph.
   - Compute exact total-variation mixing time $t_{\mathrm{mix}}(1/4) = \min\{t \ge 1 : \frac{1}{2}\|P_{\mathrm{lazy}}^t(0, \cdot) - U_N\|_1 \le 1/4\}$ of the lazy symmetric walk $P_{\mathrm{lazy}} = \frac{1}{2}(I + \frac{1}{2r}A)$ by exact probability-vector evolution on $\mathbb{Z}/N\mathbb{Z}$.

2. **Part 2B — Coordinate-Induced $S_3$-Relation Graph $G_{S_3}(B)$ and $x$-Window Proximity Graph $G_x(\delta)$:**
   - **$S_3$-Relation Graph $G_{S_3}(B)$:** Choose $B$ as the smallest $|B| = 16$ valid $x$-coordinates on $E(\mathbb{F}_p)$ (inducing $R_B = \{R \in E(\mathbb{F}_p) : x(R) \in B\}$, $|R_B| = 32$). Connect $(P, Q)$ iff $x(P + Q) \in B$ (exact $32$-regular symmetric sum graph; also audit loopless simple variant). Compute $\lambda_1, \lambda_2, \lambda_3$, Fiedler vector $v_2$, and Cheeger sweep conductance $h(G_{S_3}(B))$ via zero-dep symmetric Lanczos, cross-checked against exact Abelian sum-graph spectrum. Compare directly against:
     - `16` replicates of matched **random Abelian sum graph** $S_{\mathrm{rand}}(N, |B|)$ (same $N$, same $|B|$ uniformly random shifts — isolating pure $x$-coordinate geometry), and
     - `16` replicates of matched **Erdős–Rényi random graph** $G(N, d/N)$ (same $N$, same average degree $d$).
   - **$x$-Window Proximity Graph $G_x(\delta)$:** Choose window $\delta$ yielding average degree $d \approx 16$ on $E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ via $|x(P) - x(Q)| \le \delta$. Compute $\lambda_2$, Fiedler vector $v_2$, Cheeger sweep conductance $h(G_x(\delta))$, correlation $|\mathrm{corr}(v_2, x(P))|$ (testing geometric structure in $x$-space), and full scalar-leakage audit against $k$.

3. **Part 2C — Fiedler-Vector Scalar-Leakage Audit:**
   - On all `16` curves for both $G_{S_3}(B)$ and $G_x(\delta)$, evaluate:
     - $|\mathrm{corr}(v_2(P), \cos(2\pi k/N))|$,
     - $\mathrm{AUC}(v_2, k < N/2)$,
     - $\mathrm{AUC}(v_2, \mathrm{LSB}(k))$,
     - $\mathrm{AUC}(v_2, k \bmod 3)$,
     together with exact cohort $Z$-scores against matched random-permutation / Erdős–Rényi null replicates (`null_replicates = 16`).

### 2.3 Panel 3 — Expander Mixing Lemma Verification & Spectral-Gap-to-Pollard-Rho Collision Optimality ($12..18\text{b}$)

1. **Part 3A — Exact Expander Mixing Lemma (EML) Verification:**
   - Across all `16` prime-order curves from Panel 2, on both the $32$-regular $S_3$-relation graph $G_{S_3}(B)$ and the $32$-regular ($r=16$) Cayley graph $\mathrm{Cay}(E(\mathbb{F}_p), \pm S)$, test `128` subset pairs $(A, B)$ per family across three subset families (`x`-intervals, `scalar`-intervals, and uniform random subsets: `16 * 2 * 3 * 128 = 12,288` total pairs).
   - For each pair $(A, B)$, compute exact ordered edge count $e(A, B) = \sum_{u \in A, v \in B} A_{u,v}$, discrepancy $\Delta(A, B) = |e(A, B) - \frac{d}{N}|A||B||$, and exact EML bound $\mu_* \sqrt{|A||B|} = (d \lambda_*)\sqrt{|A||B|}$ (and tighter $\mu_* \sqrt{|A|(1-|A|/N)|B|(1-|B|/N)}$). Verify `100.0%` satisfaction (`0` violations) and record max tightness ratio $\Delta(A, B) / (\mu_* \sqrt{|A||B|})$.

2. **Part 3B — Live Verified $12..18\text{b}$ $r$-Adding Pollard Rho Collision Optimality:**
   - Across `8` cold prime-order $E(\mathbb{F}_p)$ curves (`2` each at `12b, 14b, 16b, 18b`) and $r \in \{2, 4, 8, 16, 32\}$, execute `48` independent deterministic solves per `(curve, r)` cell (`8 * 5 * 48 = 1,920` total solves), verifying $[k_{\mathrm{rec}}]G == Q$ on `100.0%` of solves.
   - Measure mean collision steps $T_{\mathrm{coll}}(N, r)$, Teske inflation ratio $C_{\mathrm{Teske}}(N, r) = T_{\mathrm{coll}}(N, r) / \sqrt{\pi N / 2}$, and OLS log-log scaling exponent $\alpha(r)$ across $12..18\text{b}$.
   - Pair with exact Cayley spectral gap $1 - \lambda_2(N, r)$ computed for every `(curve, r)` cell (exact character sums over $\mathbb{Z}/N\mathbb{Z}$), quantifying the monotone inverse correlation between spectral gap $1 - \lambda_2$ and Teske collision inflation $C_{\mathrm{Teske}}$ while verifying zero sub-rho ($\alpha < 0.45$ or $C_{\mathrm{Teske}} \ll 1$) escape.

### 2.4 Zero-Dependency Core Lean 4 Formalization (`lean/CayleyExpanderSpectralGap.lean`)

Build a zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`) module containing $\ge 65$ constructive kernel-checked theorems (`0 sorry`, `0` custom axioms, `lake build < 15 s`) formalizing:
1. Symmetric $d$-regular adjacency & normalized Laplacian operators (`d`-regular row sums, constant eigenvector $\lambda_0 = d$, orthogonality to $\mathbf{1}$).
2. Exact Rayleigh-quotient / Cauchy–Schwarz **Expander Mixing Lemma**: $(e(A, B) - \frac{d}{N}|A||B|)^2 \le \mu_*^2 |A| |B|$ and its integer-cleared form $(N \cdot e(A, B) - d |A| |B|)^2 \le N^2 \mu_*^2 |A| |B|$.
3. **Cheeger / Spectral-Gap Conductance Bound**: $1 - \lambda_2 \le 2 h(G)$ (easy Cheeger inequality from the Rayleigh quotient of cut indicators) and exact cut-edge lower bound $e(S, \bar{S}) \ge (d - \mu_*)\frac{|S|(N - |S|)}{N}$.
4. **$S_3$-Relation Subgraph Edge-Count Cap**: $e(B, B) \le \frac{d}{N}|B|^2 + \mu_* |B|$ forbidding super-random dense $S_3$ clusters.
5. **Symmetric $r$-Adding Cayley Walk Stationarity & Spectral Decay**: doubly stochastic transition kernel, uniform stationary distribution $\pi_u = 1/N$, variance contraction $\|P^t f - \bar{f}\|_2 \le \lambda_*^t \|f - \bar{f}\|_2$, and mixing-time upper bound from spectral gap $1 - \lambda_*$.
6. **Rapid-Mixing $\Omega(\sqrt{N})$ Birthday Collision Floor**: exact collision-probability union bound $\Pr[\text{collision in } T \text{ steps}] \le \frac{T(T-1)}{2N}$ and $\Omega(\sqrt{N})$ query floor.

---

## 3. Falsifiers & Stopping Criteria

`falsifier_triggered` is set to `true` if ANY of the following occur:
1. Any Panel 1 positive control fails to achieve `100.0%` cyclic ordering recovery (`|circular_corr| < 0.9999`) or `100.0%` planted $k \bmod 2$ / $k \bmod 3$ coset recovery.
2. Any Panel 2 cold prime-order $G_{S_3}(B)$ spectral gap deviates from matched random Abelian sum-graph null with cohort $|Z| \ge 3.0$, or ANY Fiedler scalar-leakage cohort metric (`|corr|`, `AUC(k<N/2)`, `AUC(LSB)`, `AUC(k mod 3)`) on $G_{S_3}(B)$ or $G_x(\delta)$ shows statistically significant scalar leakage (`|Z_cohort| >= 3.0` or `|mean_AUC - 0.50| >= 0.03`).
3. Any Panel 3 Expander Mixing Lemma test pair violates $|e(A, B) - \frac{d}{N}|A||B|| \le \mu_* \sqrt{|A||B|}$ (beyond $10^{-9}$ floating-point tolerance).
4. Any Panel 3 Pollard rho solve fails $[k_{\mathrm{rec}}]G == Q$, or $r = 32$ achieves a sub-rho scaling slope $\alpha(32) < 0.42$ or $C_{\mathrm{Teske}}(r=32) < 0.80$, or $C_{\mathrm{Teske}}(r=2) \le C_{\mathrm{Teske}}(r=32)$.
5. Lean 4 build fails, contains any `sorry` or custom `axiom`, or proves `< 65` theorems.

---

## 4. Reporting, Hygiene & Verification Gates

- Every empirical count, ratio, correlation, AUC, Z-score, exponent, and timing in prose/tables carries `[pcc:unverified]`; zero `PCC-*` claim IDs are minted.
- Clean-tree `python3 tools/benchrec.py` record closed with `commit_dirty: false`, `wall_s < 20.0`.
- `otto audit --reverify` exits `0` (`status: accept`) and `otto lint-prose REPORT.md` exits `0`.
- Publication-grade `REPORT.svg` and `REPORT.pdf` (each `< 64 KiB`).
- `native/target/` and `lean/.lake/` deleted prior to Commit 3; `python3 tools/prepush_research_gate.py --base origin/main` returns `STATUS: OK`.
