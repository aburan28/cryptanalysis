# Protocol: `k`-Uniform Hypergraph Phase Transitions (`k = 3` `S_4` & `k = 4` `S_5` Prime-Field `E(F_p)` Relation Hypergraphs vs Uniform Random `H_k(n, m)`) (`PRIME-HYPERGRAPH-K3-K4-MOLLOY-XORSAT-RANK-SEMAEV-20261225`)

- **Study ID:** `PRIME-HYPERGRAPH-K3-K4-MOLLOY-XORSAT-RANK-SEMAEV-20261225`
- **Expspec ID:** `EXP-HK34-001`
- **Wave:** `81C`
- **Branch:** `research/prime-hypergraph-k3-k4-molloy-xorsat-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, Z-score, or finding in prose and YAML is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` theorems, `0 sorry`), synthetic prime-order curves (`12b..18b`) and synthetic uniform/planted hypergraphs only.

## 1. Research Questions

Index calculus on prime-order elliptic curves $E(\mathbb{F}_p)$ using higher-arity Semaev summation polynomials ($S_4$ for $m = 3$, $S_5$ for $m = 4$) generates $k$-uniform signed relation hypergraphs $H \in \mathbb{F}_N^{|E| \times |B|}$ ($k \in \{3, 4\}$) over a coordinate-only factor base $B_x = \{P \in E(\mathbb{F}_p) : x(P) < M,\; y(P) < p/2\}$. A recurring speculation is that either (a) algebraic structure on $E(\mathbb{F}_p)$ induces early linear-rank collapse / subgroup-clique dependencies well below random-hypergraph thresholds, or (b) Structured Gaussian Elimination (`SGE`) degree-`1` leaf peeling dissolves the relation matrix cheaply, or (c) higher-arity $k = 3, 4$ relations reduce the required relation count $|E|$ sub-linearly in $|B|$ and beat generic Pollard $\rho$. We audit all three hypotheses rigorously:

- **Q1 (Live Positive Control A — Uniform Random $H_k(n, m)$ Phase Transitions, $k \in \{2, 3, 4\}$):** Do exact $2$-core leaf peeling (`SGE`) and exact sparse/dense $\mathbb{F}_N$-rank ($N$ prime) on uniform random simple signed $k$-uniform hypergraphs $H_k(n, m)$ ($n \in \{128, 256, 512\}$, $r = |E|/n \in [0.40, 1.10]$) reproduce all three classical phase-transition landmarks:
  1. $k = 2$: continuous $2$-core and cycle birth at $c_2 = 0.50000$,
  2. $k = 3$: discontinuous first-order $2$-core jump across Molloy's $c_3 = 0.81847$ followed by sharp $\mathbb{F}_N$-row-kernel birth ($\nu_{\text{row}} = |E| - \operatorname{rank}_{\mathbb{F}_N}(H) > 0$) across Dubois–Mandler's $c_3^* = 0.91794$, leaving a `~67%..80%` rigid $2$-core unpeeled at $r \in [0.95, 1.00]$,
  3. $k = 4$: sharper first-order $2$-core jump across Molloy's $c_4 = 0.77228$ and sharp kernel birth across Dubois–Mandler's $c_4^* = 0.97677$, leaving an `~86%..92%` rigid $2$-core unpeeled `[pcc:unverified]`?
- **Q2 (Live Positive Control B — Planted Subgroup-Clique Hypergraph Control):** When a planted subset $C \subset V$ ($|C| = \lfloor 0.15 n \rfloor$) concentrates `70%` of $k = 3$ or $k = 4$ relations inside $C$, does our detector immediately catch early $2$-core survival and early $\mathbb{F}_N$-kernel birth at $r \le 0.35 \ll c_3 = 0.81847$ with `> 20 sigma` separation from matched uniform random $H_k(n, m)$ `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit — Real $S_4$ ($k=3$) & $S_5$ ($k=4$) Hypergraphs vs Matched $H_k(n, m)$):** Across `28` prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`, coordinate-only factor bases $|B| \in \{64, 128, 256\}$) with `100%` group-law-verified simple signed $m = 3$ and $m = 4$ relations, do real $E(\mathbb{F}_p)$ hypergraphs match uniform random $H_3(n, m)$ and $H_4(n, m)$ across $r \in [0.65, 1.05]$ in (i) $2$-core survival fraction (`|Z| < 2`, rigid `~70%..90%` $2$-core stall at $r \in [0.95, 1.02]$), (ii) $\mathbb{F}_N$-kernel birth threshold (`0` early kernel dependencies for $r \le 0.80$ at $k = 3$ and $r \le 0.90$ at $k = 4$, matching $c_3^*$ / $c_4^*$ within `|Z| < 2`), and (iii) Poisson $\text{Pois}(k r)$ vertex degree distribution and clique-overlap statistics (`max |Z| < 2`, zero planted-clique enrichment) `[pcc:unverified]`?
- **Q4 (End-to-End Live ECDLP Benchmarks, `12b..18b`):** On all `28` prime-order curves (`100%` verified `[k_rec]G == Q`), how do live $m = 3$ `S_4` MITM index calculus (`s4_ic_m3_mitm`, optimal $|B| = \lceil 1.25 p^{1/3} \rceil$), live $m = 2$ `S_3` index calculus (`s3_ic_m2`), and matched cold $W = 16$ `<-1>`-negation Pollard $\rho$ (`pollard_rho_w16_neg`, `O(1)` RAM) compare in exact `ops30`, relation-count overhead $r_{\text{solve}} \ge c_k^*$ / $r_{\text{full}} \ge 1.0$, rigid $2$-core LA cost, peak memory, wall time, and OLS scaling exponents `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can we constructively prove (`>= 80` theorems, `0 sorry`, zero external deps, `leanprover/lean4:v4.34.1`, `lake build < 15 s`) the exact `k`-uniform hypergraph degree-sum handshaking identity, `2`-core minimum-degree & SGE leaf-peeling kernel-preservation theorem ($\dim\ker(H^T) = \dim\ker(2\text{-core}(H)^T)$ and empty $2$-core $\implies \dim\ker(H^T) = 0$), rank-nullity minimum-relation-count lower bound ($|E| \ge |B| - 1$), planted-clique early-collapse theorem, and the combined $S_4$ MITM $\Omega(p^{2/3})$ + rigid $2$-core barrier preserving $\Omega(\sqrt{p})$ `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Uniform Random $H_k(n, m)$ ($k \in \{2, 3, 4\}$, $n \in \{128, 256, 512\}$)

- **Hypergraph Ensemble:** Simple $k$-uniform signed hypergraphs on $n \in \{128, 256, 512\}$ vertices with $m = \operatorname{round}(r \cdot n)$ distinct $k$-element edges, each edge carrying uniform random nonzero signs $\sigma_j \in \{+1, -1\} \subset \mathbb{F}_N$ modulo prime $N = 2,147,483,647$ ($2^{31} - 1$).
- **Ratio Grid (`26` points across `[0.40, 1.10]`):**
  `[0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.74, 0.77, 0.79, 0.81, 0.82, 0.84, 0.86, 0.88, 0.90, 0.91, 0.92, 0.94, 0.95, 0.97, 0.98, 0.99, 1.00, 1.05, 1.10]`.
- **Replicates:** `24` independent graphs per `(k, r)` at $n = 128$, `16` at $n = 256$, and `12` at $n = 512$.
- **Exact Measurements per Trial:**
  - Exact `2`-core peeling (`SGE` degree-`1` leaf elimination): surviving vertex fraction $v_{\text{core}} = |V_{\text{core}}| / n$, surviving edge fraction $e_{\text{core}} = |E_{\text{core}}| / |E|$, peeled-step count.
  - Exact $\mathbb{F}_N$-rank via sparse-pivot Gaussian elimination on $H_{\text{core}}$ (plus `100%` cross-check against full unpeeled $H$ on all $n = 128$ trials to empirically verify exact kernel preservation $\nu_{\text{row}}(H) == \nu_{\text{row}}(H_{\text{core}})$).
  - Row nullity $\nu_{\text{row}} = |E| - \operatorname{rank}_{\mathbb{F}_N}(H) = |E_{\text{core}}| - \operatorname{rank}_{\mathbb{F}_N}(H_{\text{core}})$ and kernel-birth indicator $\mathbf{1}[\nu_{\text{row}} > 0]$.
  - Empirical transition estimates $\hat{c}_k$ (midpoint / steepest jump of $v_{\text{core}}$) and $\hat{c}_k^*$ (50% crossing of $P(\nu_{\text{row}} > 0)$) compared directly to Molloy's exact $c_2 = 0.50000$, $c_3 = 0.81847$, $c_4 = 0.77228$ and Dubois–Mandler's $c_3^* = 0.91794$, $c_4^* = 0.97677$.

## 3. Panel 2: Positive Control B — Planted Subgroup-Clique Hypergraph Control (`r <= 0.35`)

- **Model:** For $k \in \{3, 4\}$ and $n \in \{128, 256, 512\}$, fix a planted clique/subgroup subset $C \subset V$ of size $|C| = \lfloor 0.15 n \rfloor$. Each hyperedge is drawn uniformly from $\binom{C}{k}$ with probability $\rho_C = 0.70$, and uniformly from $\binom{V}{k}$ otherwise (`1 - \rho_C = 0.30`).
- **Ratio Grid:** `r in [0.15, 0.20, 0.25, 0.30, 0.35, 0.45, 0.60]` (`20` replicates per `(k, n, r)`), directly matched against `20` uniform random $H_k(n, m)$ replicates at identical `(k, n, r)`.
- **Metrics & Detector Calibration:**
  - $2$-core vertex survival fraction $v_{\text{core}}$ and $\mathbb{F}_N$-kernel birth rate $P(\nu_{\text{row}} > 0)$ at $r = 0.30$ and $r = 0.35$.
  - Clique-overlap detector statistic: (a) top-`15%`-degree induced-subgraph edge concentration $f_{15} = |E(V_{\text{top } 15\%})| / |E|$, and (b) vertex-degree Fano factor $\operatorname{Var}(\deg) / \mathbb{E}[\deg]$.
  - Compute exact $Z$-scores separating Control B from uniform random $H_k(n, m)$ (requiring `> 20 sigma` separation at $r = 0.35$).

## 4. Panel 3: Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit — Real `S_4` ($k=3$) & `S_5` ($k=4$) Hypergraphs (`28` Curves, `12b..18b`)

- **Prime-Order Curve Corpus (`28` Curves):**
  `4` deterministic prime-order curves $E: y^2 = x^3 + A x + B_c$ over $\mathbb{F}_p$ at each of `7` bit-lengths $b \in \{12, 13, 14, 15, 16, 17, 18\}$ (`28 >= 24` curves total). Every curve satisfies:
  - $p$ prime of exact bit-length $b$,
  - $N = \#E(\mathbb{F}_p)$ strictly prime (verified by exact point counting / Hasse-bound verification and Miller–Rabin), non-anomalous ($N \ne p$), $j(E) \notin \{0, 1728\}$,
  - Generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ of order $N$ and deterministic cold target $Q = [k_{\text{secret}}] G$ with $k_{\text{secret}} \in [2, N-2]$.
- **Coordinate-Only Factor Bases (`|B| in {64, 128, 256}`):**
  $B_x = \{P \in E(\mathbb{F}_p) : x(P) < M,\; y(P) < p/2\}$ with exact cardinality:
  - `|B| = 64` for `12b..14b` (`12` curves),
  - `|B| = 128` for `15b..16b` (`8` curves),
  - `|B| = 256` for `17b..18b` (`8` curves).
- **Unbiased Live Relation Harvesting (`100%` Group-Law Verified):**
  - Precompute a lossless chained multi-map $T_2$ of ALL $2 \binom{|B|}{2}$ canonical pairwise sums $P_u \pm P_v$ ($0 \le u < v < |B|$) keyed by $x$-abscissa.
  - For each independent randomized target $Q_i = [a_i]G + [b_i]Q$ ($a_i, b_i \in [1, N-1]$):
    - **`k = 3` (`S_4`):** scan $w \in \{0, \dots, |B|-1\}$ in a freshly randomized cyclic permutation order, probing $x(Q_i \mp P_w)$ in $T_2$; choose uniformly among valid disjoint bucket matches and verify exact curve equation $\sigma_1 P_{v_1} + \sigma_2 P_{v_2} + \sigma_3 P_{v_3} == Q_i$ with $v_1 < v_2 < v_3$ and no duplicate hyperedge.
    - **`k = 4` (`S_5`):** sample random disjoint pairs $(v_3, v_4)$ with random signs $(\sigma_3, \sigma_4)$, probe $x(Q_i - \sigma_3 P_{v_3} - \sigma_4 P_{v_4})$ in $T_2$, choose uniformly among disjoint matches, and verify $\sigma_1 P_{v_1} + \sigma_2 P_{v_2} + \sigma_3 P_{v_3} + \sigma_4 P_{v_4} == Q_i$ with $v_1 < v_2 < v_3 < v_4$ and no duplicate hyperedge.
- **Comparison Against Matched Uniform Random $H_k(|B|, m)$ (`r in [0.65, 1.05]`):**
  Evaluate every real $E(\mathbb{F}_p)$ hypergraph prefix across `15` ratios:
  `r in [0.65, 0.70, 0.75, 0.78, 0.80, 0.82, 0.85, 0.88, 0.90, 0.92, 0.95, 0.98, 1.00, 1.02, 1.05]`
  against `40` matched uniform random $H_k(|B|, m)$ replicates (identical $|B|$, $m$, and prime modulus $N$):
  1. $2$-core vertex & edge survival fraction ($Z$-score vs matched random $H_k$),
  2. $\mathbb{F}_N$-row-kernel birth rate $P(\nu_{\text{row}} > 0)$ and early-kernel count for $r \le 0.80$ ($k=3$) and $r \le 0.90$ ($k=4$),
  3. Vertex degree distribution (mean vs $k r$, Fano factor vs $\text{Pois}(k r)$ / matched random) and top-`15%` clique-overlap concentration $f_{15}$ ($Z$-score vs matched random).

## 5. Panel 4: End-to-End Live ECDLP Benchmarks (`28` Curves, `12b..18b`)

On all `28` prime-order curves (`12b..18b`) with shared counted $\mathbb{F}_p$ and $\mathbb{F}_N$ arithmetic (`fmul`, `finv`, `ops30 = fmul + 30 * finv`, `la_ops30`, `wall_ms`, `peak_bytes`), compare three `100%`-verified (`[k_rec]G == Q`) cold ECDLP solvers:
1. **`s4_ic_m3_mitm` (Live $m = 3$ `S_4` MITM Index Calculus):** Coordinate-only factor base $|B| = \max(24, \lceil 1.25\, p^{1/3} \rceil)$, build $T_2$ (all $2\binom{|B|}{2}$ pairwise sums charged in `ops30`), harvest simple $3$-relations until the first non-degenerate $\mathbb{F}_N$ row-kernel vector $w^T H = 0$ solves $k_{\text{rec}} = -(\sum w_i a_i)(\sum w_i b_i)^{-1} \bmod N$ (`[k_rec]G == Q`), AND continue harvesting up to full $|B|$-log recovery ($\operatorname{rank}_{\mathbb{F}_N}(H) = |B|$) to record both $r_{\text{solve}} = |E_{\text{solve}}|/|B|$ and $r_{\text{full}} = |E_{\text{full}}|/|B|$ plus rigid $2$-core fraction and exact `la_ops30`.
2. **`s3_ic_m2` (Live $m = 2$ `S_3` Index Calculus):** Same $|B| = \max(24, \lceil 1.25\, p^{1/3} \rceil)$, harvest simple $2$-relations $\sigma_1 P_{v_1} + \sigma_2 P_{v_2} = Q_i$ via exact $B_x$ hash lookup (all probe EC adds charged in `ops30`), solve via `2`-core peeling + $\mathbb{F}_N$ row kernel, verifying `[k_rec]G == Q`.
3. **`pollard_rho_w16_neg` (Matched Cold $W = 16$ `<-1>`-Negation Pollard $\rho$, `O(1)` RAM):** Canonical $y < p/2$ negation-quotient $W = 16$ adding walk with Brent cycle detection, evaluated on the primary target plus `3` extra cold targets per curve (`112` total verified rho solves), verifying `[k_rec]G == Q` on `100%` of solves.

Fit OLS log-log scaling $\log_2(\text{ops30}) = \hat{\alpha} \log_2(N) + \hat{\beta}$ with exact `95%` confidence intervals (`t_{0.975, df=26} = 2.0555`) for every solver.

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 80` Theorems, `0 sorry`)

- File: `lean/HypergraphMolloyXorsat.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `0 sorry`, standard axioms only).
- Proves `>= 80` constructive theorems across:
  1. `k`-uniform hypergraph degree-sum handshaking identity (`sum_{v in V} deg(v) = k * |E|`),
  2. `2`-core peeling, minimum degree `>= 2`, edge-to-vertex bound `k * |E_core| >= 2 * |V_core|`, termination, and rigid `2`-core SGE stall,
  3. Abstract `FieldLike F` linear algebra, degree-`1` unique variable elimination, exact row-kernel preservation under single and iterated leaf peeling (`RowKer H ≃ RowKer (twoCore H)`), and empty-`2`-core trivial-kernel theorem (`dim ker = 0`),
  4. Rank-nullity & minimum-relation-count theorem (`|E| >= |B| - 1` for full factor-base log recovery),
  5. Exact rational ordering of Molloy/Dubois–Mandler constants (`c_4 < c_3 < c_3^* < c_4^* < 1`, `c_3^* > 9/10`, `c_4^* > 19/20`) and planted subgroup-clique early-collapse theorem at $r \le 0.35$,
  6. Combined `S_4` MITM $\Omega(p^{2/3})$ + `S_3` $\Omega(p)$ + rigid `2`-core LA barrier strictly preserving the $\Omega(\sqrt{p})$ generic prime-field ECDLP barrier.

## 7. Invalidating & Censoring Conditions
- Any discrepancy between full-matrix $\mathbb{F}_N$-rank and `2`-core-peeled $\mathbb{F}_N$-rank invalidates the linear-algebra engine.
- Any harvested $E(\mathbb{F}_p)$ relation failing exact curve addition $\sum_{j=1}^k \sigma_j P_{v_j} == Q_i$ or simple distinct-vertex checks invalidates Panel 3.
- Any ECDLP solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom `axiom`, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
