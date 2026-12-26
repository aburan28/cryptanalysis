# Protocol: Prime-Field `E(F_p)` Exact Complete Functional-Graph Anatomy & Flajolet–Odlyzko Random-Mapping Optimality (`PRIME-FUNCTIONAL-GRAPH-FLAJOLET-ODLYZKO-20261225`)

- **Study ID:** `PRIME-FUNCTIONAL-GRAPH-FLAJOLET-ODLYZKO-20261225`
- **Expspec ID:** `EXP-PFGF-001`
- **Branch:** `research/prime-functional-graph-flajolet-odlyzko-20261225`
- **Base Commit:** `56c04064b5`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only), synthetic prime-order curves and synthetic primes only.

## 1. Scientific Objective & Research Questions

We exhaustively construct the **complete `N`-vertex functional graph** $G_F = (E(\mathbb{F}_p), \{(P, F(P)) : P \in E(\mathbb{F}_p)\})$ across `24` prime-order short Weierstrass curves $E(\mathbb{F}_p)$ (`10..14b`) for `5` distinct transition-map families, measuring every exact Flajolet–Odlyzko invariant ($\mathbb{E}[\lambda]$, $\mathbb{E}[\mu]$, $\mathbb{E}[\lambda + \mu]$, $|\text{Cyc}|$, $\#\text{components}$, leaf fraction $\Pr[\text{indeg} = 0]$, in-degree variance $\text{Var}(\text{indeg})$, and giant-component fraction) and proving why no unquotiented partition skewing or algebraic mixing beats the $\sqrt{\pi N / 2}$ random-mapping optimum `[pcc:unverified]`:

- **Q1 (Positive Controls — Exact Algebraic Deviations vs Flajolet–Odlyzko):**
  - *Control 1A (Lattès Doubling $F(P) = [2]P$ on `24` prime-order curves `10..14b`):* Does the exact $N$-vertex functional graph exhibit `0` leaves (`0.000%` vs `36.79%` Flajolet–Odlyzko), `100.0%` cyclic vertices, $\mathbb{E}[\lambda] = 0.000$, $\text{indeg}(v) = 1$ everywhere, `0` non-trivial rho-merges, and exact cycle partition $\#\text{components} = 1 + (N - 1)/\text{ord}_N(2)$ on `24/24` curves `[pcc:unverified]`?
  - *Control 1B ($\mathbb{F}_p^*$ Squaring $x \mapsto x^2 \bmod p$ on `16` primes `10..14b` with $2^e \mid (p-1)$, $e \ge 3$):* Does the exact $(p-1)$-vertex functional graph exhibit exact binary-tree tail depth $e$, $\mathbb{E}[\lambda] = e - 1 + 2^{-e}$, $|\text{Cyc}| = (p-1)/2^e$, $\Pr[\text{indeg} = 0] = 0.500000$, $\Pr[\text{indeg} = 2] = 0.500000$, and zero vertices with $\text{indeg} = 1$ or $\text{indeg} \ge 3$ on `16/16` primes `[pcc:unverified]`?
  - *Control 1C (True Uniform Random Mapping $F_{\text{rand}} : [0..N-1] \to [0..N-1]$):* Across `32` independent maps per curve (`768` complete graphs), do all invariants converge cleanly to Flajolet–Odlyzko theory ($\mathbb{E}[\lambda]/\sqrt{\pi N/8} \approx 1.00$, $\mathbb{E}[\mu]/\sqrt{\pi N/8} \approx 1.00$, $\mathbb{E}[\lambda+\mu]/\sqrt{\pi N/2} \approx 1.00$, $|\text{Cyc}|/\sqrt{\pi N/2} \approx 1.00$, leaf fraction $\approx e^{-1} = 0.3679$, max-component fraction $\approx 0.7578$) `[pcc:unverified]`?
- **Q2 (Exhaustive $N$-Vertex Census of $r$-Adding Walks, $r \in \{2, 4, 8, 16, 32, 64\}$):** Across `24` prime-order curves (`10..14b`, `16` seeded walks per `(curve, r)` = `384` complete graphs per `r`, `2,304` total), do all Flajolet–Odlyzko invariants obey exact bounded in-degree $\text{indeg}(v) \le r$, exact finite-$r$ binomial leaf law $(1 - 1/r)^r \to e^{-1}$, exact in-degree variance $\text{Var}(\text{indeg}) = 1 - 1/r$, and exact Teske inflation $\approx \sqrt{r/(r-1)}$ collapsing from `> 1.3x` at $r = 2$ to `~1.00x` at $r = 32, 64$ `[pcc:unverified]`?
- **Q3 (Partition-Skewing, Classic Pollard 3-Set, and $\langle -1 \rangle$ Quotient Audit):** Across all `24` prime-order curves (`64` full graphs per `(curve, rule)` = `1,536` graphs/rule) AND `64/64` live verified `[k_rec]G == Q` cold ECDLP solves (`16` fresh prime-order curves `12..18b`, `4` targets/curve, `320/320` total solves across `5` rules), do skewed partitions ($p_0 = 0.50$, $p_0 = 0.80$) and classic Pollard 3-set (`1/3` $+G$, `1/3` $+Q$, `1/3` $[2]P$) strictly inflate rho length via $\sigma^2(p) = 1 - \sum_i p_i^2 < 1 - 1/r$, while only $\langle -1 \rangle$ negation quotienting (`escape_full`, state space $N' = (N+1)/2$) attains a $\sqrt{2}$ constant speedup preserving $\Omega(\sqrt{N})$ `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):** Can we certify in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`) the Bijection Zero-Tail & Zero-Leaf Theorem (Lattès `[2]P`, `[3]P`), Functional-Graph Handshaking & Bounded `r`-Adding In-Degree (`indeg <= r`), Exact Cauchy–Schwarz Uniform-Weight Optimality & Variance Maximality, and the Generic Rho $\Omega(\sqrt{N})$ Floor with $\langle -1 \rangle$ Quotient $\le \sqrt{2}$ Bound `[pcc:unverified]`?

## 2. Exact `O(N)` Functional-Graph Analyzer Specification

For any finite mapping $F : \{0, \dots, M-1\} \to \{0, \dots, M-1\}$, the Rust analyzer computes in exact $O(M)$ time and space:
1. Exact in-degree histogram `indeg[v]` for every vertex $v$, asserting $\sum_v \text{indeg}[v] = M$, recording leaf count ($0$-indegree), `indeg == 1, 2, 3, >= 4`, `max_indeg`, merge vertices ($\text{indeg} \ge 2$), excess in-degree $\sum_v \max(0, \text{indeg}[v]-1)$ (asserted equal to leaf count), and exact sample in-degree variance $\text{Var}(\text{indeg}) = \frac{1}{M}\sum_v (\text{indeg}[v] - 1)^2$.
2. Exact 3-color path traversal assigning EVERY vertex $v$ its exact tail length $\lambda(v) \ge 0$, exact reached cycle length $\mu(v) \ge 1$, exact rho length $\rho(v) = \lambda(v) + \mu(v)$, and exact connected-component ID, asserting $\sum_c |C_c| = M$ and $|\text{Cyc}| = \#\{v : \lambda(v) = 0\} = \sum_c \text{cyc\_len}(c)$.
3. Exact Flajolet–Odlyzko normalized ratios:
   - $\mathbb{E}[\lambda] / \sqrt{\pi M / 8}$, $\mathbb{E}[\mu] / \sqrt{\pi M / 8}$, $\mathbb{E}[\lambda + \mu] / \sqrt{\pi M / 2}$, $|\text{Cyc}| / \sqrt{\pi M / 2}$,
   - $\#\text{components} / (\frac{1}{2}\ln(2M))$ and $\#\text{components} / (\frac{1}{2}(\ln(2M) + \gamma))$,
   - Leaf fraction $\Pr[\text{indeg} = 0]$ and giant-component fraction $\max_c |C_c| / M$.

Every elliptic-curve functional graph is verified against the exact affine Weierstrass group law (`ec_add` / `ec_double` over $\mathbb{F}_p$) on 100% of vertices for the primary seed of every curve and transition family (zero mocked group laws).

## 3. Panel Specifications

### Panel 1 — Positive Controls
- **1A (Lattès `[2]P`):** `24` prime-order curves (`10..14b`, bits `[10x4, 11x5, 12x5, 13x5, 14x5]`, deterministic from `panel1_curve_gen`). Exact full-graph construction of $P \mapsto [2]P$.
- **1B ($\mathbb{F}_p^*$ Squaring):** `16` primes (`10..14b`, bits `[10x3, 11x3, 12x3, 13x3, 14x4]`) with $2^e \mid (p-1)$ and $e \ge 3$ (deterministic from `panel1b_squaring_primes`). Exact full-graph construction of $x \mapsto x^2 \bmod p$ on $\{1, \dots, p-1\}$.
- **1C (Uniform Random Mappings):** `32` independent uniform random mappings $F_{\text{rand}} : [0..N-1] \to [0..N-1]$ per curve (`768` complete graphs, deterministic from `panel1c_random_maps`).

### Panel 2 — Exhaustive `r`-Adding Walk Census (`r in {2, 4, 8, 16, 32, 64}`)
- On the same `24` prime-order curves (`10..14b`), for each $r \in \{2, 4, 8, 16, 32, 64\}$ and `16` independent seeded walks per `(curve, r)` (`384` complete graphs per `r`, `2,304` total):
  - Sample `r` distinct nonzero steps $R_j = [a_j]G + [b_j]Q \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$.
  - Define affine-coordinate partition $h(P) = \text{splitmix64}(\text{seed}, x(P), y(P)) \bmod r$ (depends strictly on affine coordinates, never on discrete log $k$).
  - Construct the complete $N$-vertex functional graph $F_r(P) = P + R_{h(P)}$ and compare exact invariants against Flajolet–Odlyzko asymptotics, finite-$r$ binomial leaf prediction $(1 - 1/r)^r$, variance $1 - 1/r$, and Teske inflation $\sqrt{r/(r-1)}$.

### Panel 3 — Five Walk Rules (`24` Full Graphs + `64/64` Live Verified Cold ECDLP Solves `12..18b`)
Compare `5` walk families on identical curves:
1. `uniform_r32`: uniform $r = 32$ adding walk ($p_j = 1/32$, $\sigma^2 = 31/32$, $1/\sigma = 1.0160$).
2. `classic_3set`: Pollard's classic 3-set doubling-adding walk ($1/3$ $+G$, $1/3$ $+Q$, $1/3$ $[2]P$; $\sigma^2 = 2/3$, $1/\sigma = 1.2247$, historical Teske `~1.25x–1.30x`).
3. `heavy_skew_r32`: skewed $r = 32$ adding walk with $p_0 = 0.50$ and $p_1 = \dots = p_{31} = 0.50/31$ ($\sigma^2 = 0.7419$, $1/\sigma = 1.1610$).
4. `extreme_skew_r32`: extreme-skewed $r = 32$ adding walk with $p_0 = 0.80$ and $p_1 = \dots = p_{31} = 0.20/31$ ($\sigma^2 = 0.3587$, $1/\sigma = 1.6697$).
5. `neg_quotient_r32`: negation-quotiented $\langle -1 \rangle$ $r = 32$ adding walk on $E(\mathbb{F}_p)/\{\pm 1\}$ of exact size $N' = (N+1)/2$ using $x$-only partition $h(x(P))$ and stateless deterministic `escape_full` avoiding fruitless 1- and 2-cycles (theoretical $\mathbb{E}[\rho]/\sqrt{\pi N/2} \approx 1/\sqrt{2} = 0.7071$, and $\mathbb{E}[\rho]/\sqrt{\pi N'/2} \approx 1.016$).

- **Part 3A (Full-Graph Census):** `64` independent walk seeds per `(curve, rule)` across all `24` curves (`1,536` complete graphs per rule = `7,680` full graphs).
- **Part 3B (Live Verified Cold ECDLP Solves):** `16` fresh prime-order curves (`12..18b`, `4` cold targets per curve = `64` cold ECDLP instances) solved end-to-end with Brent cycle detection under all `5` walk rules (`320/320` live solves), verifying `[k_rec]G == Q` on every single solve, charging all steps including any degenerate-collision restarts, and fitting OLS log-log scaling slopes across `12..18b`.

### Panel 4 — Zero-Dependency Core Lean 4 Formalization (`v4.34.1`)
- File: `lean/FlajoletOdlyzkoGraph.lean` (`leanprover/lean4:v4.34.1`, zero dependencies, `>= 55` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`).

## 4. Invalidation & Reporting Gates
- Any curve order mismatch, affine EC vs index-map discrepancy, handshaking violation, or failed `[k_rec]G == Q` verification invalidates the run.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 4.
- Clean-tree `benchrec` (`commit_dirty: false`, `< 20 s`), `otto audit --reverify` (exit `0`), `otto lint-prose REPORT.md` (exit `0`), `REPORT.svg` (`< 64 KiB`), `REPORT.pdf` (`< 64 KiB`), and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`) are mandatory.
