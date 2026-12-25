# Protocol: GAG-CONTRACTION-TOPOLOGY-20261223

## 1. Objective & Atlas Lead Context (`LEAD-ICE-gag-contraction-planner`)

Close the open `ic-engine` lead **`LEAD-ICE-gag-contraction-planner`** (*"Presentation planning for Semaev decomposition systems — `chain` vs `balanced_tree` vs `monolithic` Semaev diagram contractions under measured Gröbner F4 cost"*):
By Graphical Algebraic Geometry (`KN-LIT-c9e59d`, Gao–Shaikh–Kissinger, arXiv:2605.13993), a Semaev point-decomposition constraint $\sum_{i=1}^m s_i P_i = R$ ($s_i \in \{\pm 1\}$) on an ordinary Weierstrass curve $E : y^2 = x^3 + a x + b$ ($j(E) \notin \{0, 1728\}$, odd characteristic $p \ge 5$) is a string diagram of $m - 1$ biquadratic 3-point boxes
$$S_3(X_1, X_2, X_3) = (X_1 - X_2)^2 X_3^2 - 2\bigl((X_1 + X_2)(X_1 X_2 + a) + 2 b\bigr) X_3 + (X_1 X_2 - a)^2 - 4 b (X_1 + X_2) = 0.$$
Rewriting the diagram by keeping internal partial-sum abscissa wires, rewiring them as a binary merge tree, or contracting them symbolically via Sylvester resultants produces three sound algebraic presentations of the exact same outer span $(x_1, \dots, x_m)$:
1. **`chain` (`KN-TECH-b18366`):** keeps all $m - 2$ internal wires $w_1, \dots, w_{m-2}$ along a depth-$(m-1)$ linear path:
   $$S_3(x_1, x_2, w_1) = 0, \quad S_3(w_1, x_3, w_2) = 0, \quad \dots, \quad S_3(w_{m-2}, x_m, x_R) = 0.$$
2. **`balanced_tree`:** rewires the same $m - 1$ boxes of degree $4$ and $m - 2$ internal wires into a depth-$\lceil \log_2 m \rceil$ binary merge tree (at $m = 3$: $S_3(x_2, x_3, w_1) = 0, \, S_3(x_1, w_1, x_R) = 0$; at $m = 4$: $S_3(x_1, x_2, w_1) = 0, \, S_3(x_3, x_4, w_2) = 0, \, S_3(w_1, w_2, x_R) = 0$).
3. **`monolithic`:** contracts all internal wires symbolically via Sylvester resultants before Gröbner solving into a single classical summation equation $S_{m+1}(x_1, \dots, x_m, x_R) = 0$ of degree $2^{m-1}$ per variable and total degree $m \cdot 2^{m-1}$ ($12$ at $m = 3$, $32$ at $m = 4$):
   $$S_4(x_1, x_2, x_3, x_R) = \operatorname{Res}_{w_1}\bigl(S_3(x_1, x_2, w_1), \, S_3(w_1, x_3, x_R)\bigr), \qquad S_5(x_1, x_2, x_3, x_4, x_R) = \operatorname{Res}_{w_2}\bigl(S_4(x_1, x_2, x_3, w_2), \, S_3(w_2, x_4, x_R)\bigr).$$

Earlier `lead_sweep_20261110/LEAD-ICE-gag-contraction-planner` proved only that a naive unreduced Macaulay-count proxy ranks `monolithic` strictly costlier than `chain` everywhere and gives `balanced_tree / chain == 1.0` identically. This experiment executes the full frozen `msolve 0.11.0` F4 measurement across both **prime-field $E(\mathbb{F}_p)$ (`m = 3, 4`)** and **Weil-descended extension-field $E(\mathbb{F}_{p^3})$ (`n = m = 3`)**, alongside formal Lean 4 soundness/crossover proofs and **end-to-end cold prime-field blind ECDLP cost vs `engineered_mitm` and `cyclefree_pollard_rho`**.

## 2. Solvers, `msolve 0.11.0` F4 Instrument & Exact Verifiers (`#![forbid(unsafe_code)]` Zero-Dep Rust)

1. **Exact Symbolic Resultant Builders (`S_3`, `S_4`, `S_5`) over $\mathbb{F}_p$ and $\mathbb{F}_{p^3}$ Weil Restriction:**
   - Constructs $S_3$ directly, $S_4 = \operatorname{Res}_{w_1}(S_3, S_3)$ via the exact $4 \times 4$ Sylvester / Bézout quadratic resultant $(A_1 C_2 - A_2 C_1)^2 - (A_1 B_2 - A_2 B_1)(B_1 C_2 - B_2 C_1)$ (both over $\mathbb{F}_p$ and over $\mathbb{F}_{p^3} = \mathbb{F}_p[t]/(f(t))$ prior to Weil descent), and $S_5 = \operatorname{Res}_{w_2}(S_4, S_3)$ via exact $\binom{6}{2} = 15$-minor Laplace expansion of the $6 \times 6$ Sylvester determinant $\det \operatorname{Syl}_{4,2}(S_4, S_3)$ (`6,561` dense degree-$\le 8$ terms).
2. **`msolve 0.11.0` Classical F4 Execution & Telemetry Parser:**
   - Every presentation system appends a deterministic separating linear form $z - \sum_{v} c_v v = 0$ ($c_v \in [1, p-1]$) and invokes single-threaded classical F4:
     `msolve -v 2 -c 0 -P 1 -t 1 --signature-f4 0 -f <in.ms> -o <out.ms>`.
   - With `-c 0`, any non-separating linear form is detected cleanly and retried (up to `4` deterministic retries, charging `100%` of retry wall time and matrix work).
   - Parses `-v 2` F4 round tables for exact `max_f4_degree` (highest degree pair round reduced in F4), `peak_f4_cells` ($\max_{\text{round}}(\text{rows} \times \text{cols})$, cross-checked against `max. matrix data`), `total_f4_cells` ($\sum_{\text{round}}(\text{rows} \times \text{cols})$ across all F4 rounds), `ideal_degree` ($\dim_{\overline{\mathbb{F}}_p}$ of the quotient ring, `0` when $V = \emptyset$), and `net_wall_ms = max(0.0, raw_wall_ms - startup_median_ms)` net of calibrated 9-run trivial-system `msolve` startup time.
   - Extracts all $\mathbb{F}_p$-rational roots of the square-free elimination polynomial $w(z) \in \mathbb{F}_p[z]$, evaluates rational parametrizations $(x_1, \dots, x_m, w_1, \dots)$, verifies `100%` zero polynomial residuals in the internal Rust polynomial evaluator, and lifts $(x_1, \dots, x_m)$ to canonical signed point relations $\sum_{i=1}^m s_i P_i = R$ verified by exact curve addition.
3. **A/A Controls (`chain_aa`, `monolithic_aa`) & Exact Group-Law Enumerators:**
   - `chain_aa` solves the exact same instance under `chain` with an independent separating linear form **and** reversed leaf/wire variable permutation (`x_m, ..., x_1, w_{m-2}, ..., w_1, z`); `monolithic_aa` solves `monolithic` with an independent separating linear form and reversed leaf variable permutation (`x_m, ..., x_1, z`).
   - Every instance's canonical signed relation set is compared against an exact group-law tuple enumerator (`B^m` signed tuple enumerator on $E(\mathbb{F}_p)$ in Panel 1; exact $\mathbb{F}_p$-abscissa decomposition enumerator on $E(\mathbb{F}_{p^3})$ in Panel 2, cross-checked against $O(|\mathcal{F}|^2)$ pair enumeration in unit tests).

## 3. Experimental Panels (`< 90 s` Total Wall-Clock Budget)

- **Panel 1 — Prime-Field $E(\mathbb{F}_p)$ Contraction Topology Sweep (`p in {307, 1009, 4099, 16381}`):**
  - `4` primes $p \in \{307, 1009, 4099, 16381\}$ ($< 2^{15} < 2^{16}$) on canonical ordinary prime-order curves $E/\mathbb{F}_p : y^2 = x^3 + x + b$ ($j \notin \{0, 1728\}$, $|E(\mathbb{F}_p)| = r$ prime, $r \ne p$), with factor base $B = \{[k]G : 1 \le k \le |B|\}$ and membership polynomial $M_B(x_i) = \prod_{P \in B}(x_i - x(P)) = 0$.
  - **`m = 3`:** $|B| \in \{4, 6, 8\}$ (`12` cells); **`m = 4`:** $|B| \in \{3, 4, 5\}$ (`12` cells).
  - `4` matched instances per `(p, m, |B|)` cell (`2` Stream A + `2` Stream A': `1` planted decomposable target + `1` uniform blind scalar target per stream) $\times$ `5` arms (`chain`, `balanced_tree`, `monolithic`, `chain_aa`, `monolithic_aa`) = **`480` prime-field `msolve` F4 runs**.
- **Panel 2 — Extension-Field Weil-Descended $E(\mathbb{F}_{p^3})$ (`n = m = 3`, `p in {307, 1009, 4099}`, `30` Instances):**
  - `3` primes $p \in \{307, 1009, 4099\}$ over $\mathbb{F}_{p^3} = \mathbb{F}_p[t]/(f_p(t))$ ($t^3 + t + 1$, $t^3 + t + 9$, $t^3 + t + 1$) $\times$ `10` deterministic curve/planted-target instances per prime (`5` Stream A + `5` Stream A' = **`30` planted instances total**) $\times$ `5` arms (`chain`, `balanced_tree`, `monolithic` $S_4$, `chain_aa`, `monolithic_aa`) = **`150` Weil-descent `msolve` F4 runs**, replicating and Otto-auditing the atlas's `best_measured` `~0.110x` finding.
- **Panel 3 — End-to-End Cold Prime-Field $E(\mathbb{F}_p)$ Blind ECDLP Cost (`p in {307, 1009, 4099, 16381}`):**
  - `4` primes $\times$ `4` blind coordinate-only targets $Q = [x^*]G$ per prime (`2` Stream A + `2` Stream A' = `16` blind targets) $\times$ `5` cold blind ECDLP solvers = **`80` paired cold blind ECDLP solves**:
    1. `gag_f4_ic_chain`, `gag_f4_ic_balanced_tree`, `gag_f4_ic_monolithic`: cold $m = 3, |B| = 8$ generator-derived factor base $B = \{[\gamma_j]G\}_{j=1}^8$, random blind walks $R_t = [a_t]G + [b_t]Q$, solved end-to-end by an **in-process zero-dep Rust DRL F4 Gröbner solver** (zero OS `fork/exec` overhead, every $\mathbb{F}_p$ mul/sqr/inv charged in the shared `OpCounter` `ops30 = mul + sqr + 30 * inv`, plus calibrated `msolve`-F4 cell accounting) until a lifted signed relation $\sum_{i=1}^3 s_i P_{k_i} = R_t$ recovers $x^* \equiv b_t^{-1}(\sum s_i \gamma_{k_i} - a_t) \pmod r$.
    2. `engineered_mitm`: cold negation-folded Baby-Step Giant-Step / meet-in-the-middle hash join ($\lceil \sqrt{r / 2} \rceil$ baby steps using $\pm P$ abscissa symmetry, exact `ops30` and `wall_ns`).
    3. `cyclefree_pollard_rho`: cold 16-partition cycle-free r-adding Pollard's $\rho$ walk with negation/stateless doubling escape (exact `ops30` and `wall_ns`).

## 4. Correctness Gates & Frozen Numeric Falsifier

- **Exactness Gates:**
  1. `100%` (`630 / 630`) of `msolve` runs across Panel 1 (`480`) and Panel 2 (`150`) agree on canonical verified signed relation sets with exact group-law tuple enumeration (`0` mismatches), and `100%` of extracted parametrization roots vanish identically in the Rust polynomial evaluator.
  2. `100%` (`80 / 80`) of Panel 3 cold blind ECDLP solves satisfy $[x^*]G = Q$ from curve coordinates alone.
  3. Zero `sorry` and standard axioms only (`[propext, Classical.choice, Quot.sound]`) in `lean/GagContractionTopology.lean`.
- **Frozen Numeric Falsifier (`FALSIFIER-SUBRHO-PRIME-GAG-TOPOLOGY`):**
  **Any GAG contraction topology (`chain`, `balanced_tree`, or `monolithic`) simultaneously (1) lowers `msolve` F4 matrix cells beyond the measured A/A spread (`>= 20%` reduction and `> 2x` max A/A relative deviation) across `p in {307, 1009, 4099, 16381}` AND (2) achieves lower end-to-end cold prime-field $E(\mathbb{F}_p)$ blind ECDLP cost (in both counted field operations `ops30 = mul + sqr + 30 * inv` and wall-clock `wall_ns`) than BOTH `engineered_mitm` and `cyclefree_pollard_rho` at `p = 16,381` (with `100%` verified `[x^*]G == Q`).**
  *(Solver-stage presentation effects beyond A/A spread that do NOT beat `engineered_mitm` or `cyclefree_pollard_rho` in cold prime-field blind ECDLP are recorded as validated solver-stage presentation findings closing `LEAD-ICE-gag-contraction-planner`, not as sub-$\rho$ ECDLP speedups.)*

## 5. Governance & Freeze Discipline

Strict 3-commit protocol: Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and top `docs/ACTIVE.md` bullet (`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are never edited after Commit 1); Commit 2 implements zero-dep `#![forbid(unsafe_code)]` Rust in `native/` + zero-dep core Lean 4 (`leanprover/lean4:v4.34.1`) in `lean/`; Commit 3 records `results/measurements.json`, closed `tools/benchrec.py` record, `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`), `REPORT.{md,svg,pdf}` (`< 64 KiB`), and `tools/prepush_research_gate.py` (`STATUS: OK`), tagging every empirical number/claim `[pcc:unverified]` and minting zero `PCC-*` IDs.
