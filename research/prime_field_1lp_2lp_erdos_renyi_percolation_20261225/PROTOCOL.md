# Wave 79D Protocol: Single-Large-Prime (`1LP`) & Double-Large-Prime (`2LP`) Graph Cycle Percolation Collapse in Prime-Field `E(F_p)` Index Calculus vs `F_p^*` `L[1/2]` Speedups

- **Study ID:** `PRIME-1LP-2LP-ERDOS-RENYI-PERCOLATION-COLLAPSE-20261225`
- **Experiment Spec:** `EXP-P12LP-001.yaml` (`experiment.yaml`)
- **Branch:** `research/prime-1lp-2lp-erdos-renyi-percolation-20261225`
- **Immutable Seed Manifest:** `SEEDS.json` (`splitmix64-v1`, master seed `202612257904`)
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or threshold in this protocol is pre-registered as `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Scientific Question & Mechanism

In multiplicative-group index calculus over $\mathbb{F}_p^*$ (and integer factoring via QS/NFS), single-large-prime (`1LP`) and double-large-prime (`2LP`) variations deliver genuine multi-fold relation-harvesting speedups by exploiting two interacting phenomena:

1. **Smoothness Size-Reduction:** Allowing one or two prime cofactors $L_i > B$ strictly reduces the remaining integer $x / \prod L_i$ that must split over the factor base $\mathcal{B}$, sharply increasing the Dickman smoothness probability $\rho(u)$.
2. **Erdős–Rényi Giant-Component Percolation ($|E| = |V| / 2$):** In `2LP`, partial relations $(L_1, L_2)$ form edges on large-prime vertices $V = |\mathcal{B}_L|$. Once $|E| / |V|$ crosses the critical Erdős–Rényi phase transition $0.50$ (mean degree $c = 2|E|/|V| = 1$), a giant component and $\beta_1 = |E| - |V| + CC(G)$ independent cycles explode into existence, yielding merged full $\mathcal{B}$-relations via `2`-core pruning and cycle elimination.

This study executes a methodical, calibrated audit testing whether `1LP` birthday merging or `2LP` Erdős–Rényi giant-component percolation can provide **any** sub-$\sqrt{p}$ or sub-$\rho$ speedup on cold prime-order elliptic curves $E(\mathbb{F}_p)$ (`12b..18b`), directly contrasted against live `F_p^*` `0LP`/`1LP`/`2LP` controls (`16b..28b`) and formal machine-checked Lean 4 proofs (`v4.34.1`, `>= 80` constructive theorems, `0 sorry`) `[pcc:unverified]`.

---

## 2. Experimental Panels

### Panel 1A — Positive Control: Exact Erdős–Rényi `G(V, E)` Giant-Component & Cycle-Birth Phase Transition

- **Parameters (`SEEDS.json`):** $V \in \{256, 512, 1024, 2048\}$, edge-to-vertex ratio $r = |E| / |V| \in \{0.25, 0.35, 0.45, 0.50, 0.55, 0.65, 0.75, 0.90, 1.05, 1.25\}$ (mean degree $c = 2r \in [0.50, 2.50]$), `8` deterministic random simple graphs per $(V, r)$ cell (`320` total graphs) `[pcc:unverified]`.
- **Measurements:** Largest connected component fraction $\text{LCC}/V$, connected components $CC(G)$, exact first Betti number (independent cycle count) $\beta_1 = |E| - |V| + CC(G)$, `2`-core vertex/edge survival, and cycle-count parity verification (`100%` exact Euler-rank agreement across `320/320` graphs) `[pcc:unverified]`.

### Panel 1B — Positive Control: Live `F_p^*` `0LP` vs `1LP` vs `2LP` Index Calculus (`16b..28b`)

- **Group Setup:** `14` deterministic safe primes $p = 2\ell + 1$ with $\ell$ prime (`2` primes each at bit-lengths `16, 18, 20, 22, 24, 26, 28`), primitive root $g \bmod p$, prime-order subgroup generator $g_{\text{sub}} = g^2 \bmod p$ of order $\ell$, and secret target $h = g_{\text{sub}}^{k^*} \bmod p$ `[pcc:unverified]`.
- **Matched Factor Base $\mathcal{B}$:** Same prime bound $B(b) \in \{29, 37, 47, 67, 83, 109, 139\}$ across `0LP`, `1LP`, and `2LP` for strict nested apples-to-apples comparison (`0LP ⊂ 1LP ⊂ 2LP`) `[pcc:unverified]`.
- **Large-Prime Rules:**
  - `0LP`: cofactor $C = 1$ after trial division by $q \le B$.
  - `1LP`: accepts `0LP` plus prime cofactor $B < L \le B^2$; merges collisions $L_a = L_b$ into full $\mathcal{B}$-relations.
  - `2LP`: accepts `0LP`, `1LP` ($L \le B^2$), plus `2LP` composite cofactors $C = L_1 L_2$ with $B < L_1 \le L_2 \le \lceil B^{1.5} \rceil$ (note: any cofactor $1 < C \le B^2$ with no prime factor $\le B$ is strictly prime, so genuine `2LP` pairs necessarily satisfy $B^2 < L_1 L_2 \le B^3$); merges via `2`-core pruning and signed spanning-forest cycle elimination over $\mathbb{F}_\ell$ (handling both even cycles and odd cycles via $2^{-1} \bmod \ell$).
- **Linear Algebra & Baseline:** All three arms solve the homogeneous system $A z = 0 \pmod{\ell}$ via zero-dependency **sparse Wiedemann over $\mathbb{F}_\ell$** ($M = A^T \operatorname{diag}(r) A$, Berlekamp–Massey minimal polynomial) and verify `100%` exact $g_{\text{sub}}^{k_{\text{rec}}} \equiv h \pmod{p}$. Matched cold `F_p^*` Pollard $\rho$ ($W = 16$, Brent cycle detection) is run on the same `14` primes and targets to measure the live sub-$\rho$ scaling exponent $\alpha_{\text{2LP}} < 0.35 \ll 0.50 = \alpha_\rho$ `[pcc:unverified]`.

### Panel 2 — Core Cold Prime-Field `E(F_p)` Audit (`32` Prime-Order Curves, `12b..18b`)

- **Curve Panel:** `32` deterministic non-anomalous generic prime-order curves $E(\mathbb{F}_p): y^2 = x^3 + ax + b$ (`8` curves each at `12b, 14b, 16b, 18b`, $\#E(\mathbb{F}_p) = N$ prime, $N \ne p$, $j \notin \{0, 1728\}$), with canonical small-$x$ factor base $\mathcal{B}$ of size $|\mathcal{B}| = \lceil N^{1/4} \rceil$ for `1LP` tests and $|\mathcal{B}_0| = \lceil N^{1/3} \rceil$ for `0LP` $m = 2$ baseline `[pcc:unverified]`.
- **Test 1 (`1LP` Sweep Across $|\mathcal{B}_L| \in \{|\mathcal{B}|, 2|\mathcal{B}|, 4|\mathcal{B}|, \lceil\sqrt{N}\rceil, \lfloor N/2 \rfloor, N\}$):**
  - Harvest live `1LP` partials $Q_t - P_j = L \in \mathcal{B}_L$ (canonical $x$-threshold set of exact size $|\mathcal{B}_L|$), merge collisions $Q_a - P_a = L = Q_b - P_b$ into `100%` group-verified full $\mathcal{B}$-relations $P_a - P_b = Q_a - Q_b$, and collect $|\mathcal{B}| + 4$ independent full relations per `(curve, |B_L|)` cell (`192` cells total) `[pcc:unverified]`.
  - Measure exact harvest probes, probes per merged relation, sparse Wiedemann ops, total `1LP` cost, and the exact invariant ratio $W_{\text{1LP}} / \sqrt{2|\mathcal{B}| N^2 / |\mathcal{B}_L|}$ verifying $W_{\text{1LP}} \ge \sqrt{2 |\mathcal{B}| N}$ for every $|\mathcal{B}_L| \le N$ `[pcc:unverified]`.
- **Test 2 (`2LP` Giant-Component Percolation Sweep Across $V = |\mathcal{B}_L| \in \{\lfloor\sqrt{N}/4\rfloor, \lfloor\sqrt{N}/2\rfloor, \lceil\sqrt{N}\rceil, 2\lceil\sqrt{N}\rceil\}$):**
  - Probe $L_2 = Q_t - L_1 \in \mathcal{B}_L$ for $L_1 \in \mathcal{B}_L$, building the `2LP` large-prime graph $G = (V, E)$ with `100%` verified group relations $L_1 + L_2 = Q_t$ across `128` `(curve, V)` cells `[pcc:unverified]`.
  - Track probes, $|E|$, $CC(G)$, $\text{LCC}/V$, and $\beta_1 = |E| - V + CC(G)$ at the exact Erdős–Rényi threshold $|E| = \lceil V/2 \rceil$ (and at first cycle birth $\beta_1 \ge 1$), verifying the **Exact $|\mathcal{B}_L|$ Cancellation Law**: $\text{probes}(|E| = V/2) / N \approx 0.50$ invariant across all `4` choices of $V$ `[pcc:unverified]`.
- **Test 3 (End-to-End Live Verified ECDLP Solves on `32/32` Curves, `12b..18b`):**
  - All five `E(F_p)` solvers must recover `100%` verified $[k_{\text{rec}}]G = Q$:
    1. `pollard_rho_neg_w16`: matched cold $\langle -1 \rangle$-Pollard $\rho$ ($W = 16$, stateless 2-cycle-free negation walk, `4` targets/curve = `128` solves, $O(1)$ RAM `< 1 KiB`) `[pcc:unverified]`.
    2. `ec_0lp_s3_ic`: balanced `0LP` $m = 2$ Semaev $S_3$ index calculus ($|\mathcal{B}| = \lceil N^{1/3} \rceil$, precomputed pair table + `S_3 = 0` verification + sparse Wiedemann mod $N$, $\Theta(N^{2/3})$) `[pcc:unverified]`.
    3. `ec_1lp_optimal_bl_ic`: optimal `1LP` index calculus ($|\mathcal{B}| = \lceil N^{1/4} \rceil, |\mathcal{B}_L| = N$, merged $\mathcal{B}$-relations + sparse Wiedemann mod $N$, $\Theta(N^{5/8})$) `[pcc:unverified]`.
    4. `ec_1lp_degenerate_b1`: degenerate boundary `1LP` ($|\mathcal{B}| = 1, |\mathcal{B}_L| = N$, birthday/BSGS collision collapse, $O(\sqrt{N})$ ops AND $O(\sqrt{N})$ RAM) `[pcc:unverified]`.
    5. `ec_2lp_percolation_ic`: live `2LP` percolation solver ($V = \lceil\sqrt{N}\rceil$, signed spanning-forest cycle elimination until live key recovery, $\Theta(N)$ ops) `[pcc:unverified]`.

### Panel 3 — Zero-Dependency Core Lean 4 Formalization (`v4.34.1`)

- File: `lean/Prime1lp2lpPercolation.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 80` constructive `theorem` declarations, `0 sorry`, `0 axiom`, `0 native_decide`, `#print axioms` restricted strictly to `[propext, Quot.sound]`, `lake build < 15 s`) `[pcc:unverified]`.
- Machine-checked theorems cover:
  1. Exact Graph Cycle-Space / Euler-Rank Identity ($\beta_1 = E - V + C$) via structural induction on edge-by-edge graph construction, `2`-core leaf-pruning invariance, forest characterization, and Erdős–Rényi percolation degree threshold $2E \ge V$.
  2. Exact `1LP` Birthday-Degeneration Theorem ($W_{\text{1LP}}^2 |\mathcal{B}_L| \ge 2 |\mathcal{B}| p^2 \implies W_{\text{1LP}}^2 \ge 2 |\mathcal{B}| p$ unconditionally for all $|\mathcal{B}| \ge 1, 1 \le |\mathcal{B}_L| \le p$, strict $\sqrt{2|\mathcal{B}|}$ loss vs $\sqrt{p}$ for $|\mathcal{B}| \ge 2$, monotonicity in $|\mathcal{B}_L|$, $\Omega(p^{5/8})$ bound at $|\mathcal{B}| = p^{1/4}$, and $\Omega(\sqrt{p})$ RAM collapse at $|\mathcal{B}| = 1$).
  3. Exact `2LP` Giant-Component Percolation Cancellation Theorem ($\text{probes} \cdot V \ge E \cdot p \land 2 E \ge V \implies 2 \cdot \text{probes} \ge p$ with $V$ cancelling identically, general $(b/a) p$ threshold cancellation, even/odd cycle elimination parity, and parallel-edge target collision).
  4. Structural separation between $\mathbb{F}_p^*$ cofactor size-reduction ($1 < C \le B^2$ prime vs $L_1 L_2 > B^2$) and $E(\mathbb{F}_p)$ group-translation uniformity, plus the complete complexity hierarchy $\sqrt{N} < N^{5/8} < N^{2/3} < N$.

---

## 3. Hard Verification & Invalidity Criteria

- **Invalidation triggers:**
  - Any `G(V, E)` graph violates $\beta_1 = |E| - |V| + CC(G)$ or fails to show giant-component explosion past $r = 0.50$.
  - Any `F_p^*` `0LP`/`1LP`/`2LP`/`rho` solve fails $g_{\text{sub}}^{k_{\text{rec}}} \equiv h \pmod{p}$, or `2LP` fails to beat `0LP` or fails $\alpha_{\text{2LP}} < 0.35$.
  - Any `E(F_p)` merged `1LP`/`2LP` relation fails group-law equality, any `0LP` relation fails $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$, or any E2E solve fails $[k_{\text{rec}}]G = Q$.
  - Lean 4 contains any `sorry`, `axiom`, `native_decide`, or non-standard axiom.
- **Reproducibility & Engineering Gates:**
  - Zero-dependency Rust crate (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release < 2 s`).
  - Clean-tree `tools/benchrec.py` run (`commit_dirty: false`, `wall_s < 20 s`), `/home/adamburan/work/otto/bin/otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf} < 64 KiB` each, `tools/prepush_research_gate.py --base origin/main` `STATUS: OK`.
