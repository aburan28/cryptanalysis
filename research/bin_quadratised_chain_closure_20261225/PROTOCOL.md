# Protocol: BIN-QUADRATISED-CHAIN-CLOSURE-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.
Atlas Lead: `LEAD-ICE-quadratised-chain-representation` (`open_blocked`, `best_measured: null`).

## 1. Scientific Question & Prior Context

Resolve the open `ic-engine` atlas lead **`LEAD-ICE-quadratised-chain-representation`** (*"Quadratised chain representations of the binary point decomposition (line norm form `mu = e_2`, generic `w = x_a x_b`, implied trace equations) against the cubic chained `S_3` system"*):

Over an ordinary binary elliptic curve $E_{a,b} / \mathbb{F}_{2^n} : y^2 + x y = x^3 + a x^2 + b$ ($b \ne 0$, odd $n$), intersecting $E_{a,b}$ with the line $y = \lambda x + \nu$ through three collinear points $P_a + P_b + (-U) = \mathcal{O}$ with abscissas $(x_a, x_b, x_U)$ yields Vieta's elementary symmetric relations (setting $\mu = \nu$):
$$e_1 = x_a + x_b + x_U = \lambda^2 + \lambda + a, \qquad e_2 = x_a x_b + x_a x_U + x_b x_U = \mu, \qquad e_3 = x_a x_b x_U = \mu^2 + b.$$
Eliminating $\mu$ gives the classical binary Semaev summation polynomial $S_3(x_a, x_b, x_U) = e_2^2 + e_3 + b = 0$, whose Weil descent over $\mathbb{F}_2$ has Boolean degree $3$ whenever all three abscissas are unknown (internal chain merges) and degree $2$ on the final merge ($x_U = x_R$ known). Furthermore, $e_1 = \lambda^2 + \lambda + a$ implies the $\mathbb{F}_2$-linear Artin-Schreier trace equation $\operatorname{Tr}_{\mathbb{F}_{2^n}/\mathbb{F}_2}(x_a + x_b + x_U + a) = 0$.

Prior work (`research/representation_leads_20261109/`) sized the systems and ran an exhaustive `S_3` root-triple census at $n \in \{11, 13\}$, but left the four-arm closure-degree experiment blocked and unexecuted (`best_measured: null`). This study executes the complete four-arm refutation (closure) degree and Boolean F4 audit alongside a zero-dependency core Lean 4 formalization.

## 2. Four Identical-Draw Representation Arms

For an $m$-point decomposition $P_1 + \dots + P_m = R$ with factor-base subspace $V = \operatorname{span}_{\mathbb{F}_2}(v_1, \dots, v_l) \subset \mathbb{F}_{2^n}$ ($\dim V = l$), left-chained via $m - 2$ internal wire abscissas $u_1, \dots, u_{m-2} \in \mathbb{F}_{2^n}$ and $m - 1$ merges $(x_a, x_b, x_U)$, every draw builds four Boolean polynomial systems over $\mathbb{F}_2[x_0, \dots, x_{N-1}] / \langle x_i^2 + x_i \rangle$:

1. **`arm1_chained_s3_cubic`:** Classical degree-3 Weil-descended chained $S_3(x_a, x_b, x_U) = 0$ per merge ($N_{\text{cubic}} = m l + (m - 2) n$ variables, $E = (m - 1) n$ equations, max Boolean degree $3$).
2. **`arm2_generic_quad_w` (Matched Quadratisation Control):** Structureless degree-2 quadratisation introducing $w_k \in \mathbb{F}_{2^n}$ per cubic merge ($k = 1, \dots, m - 2$):
   $$w_k + x_a x_b = 0, \qquad w_k^2 + (x_a^2 + x_b^2) x_U^2 + w_k x_U + b = 0,$$
   keeping degree-2 $S_3(u_{m-2}, x_m, x_R) = 0$ on the final merge ($N_{\text{quad}} = m l + 2(m - 2) n$ variables, $E = (2m - 3) n$ equations, max Boolean degree $2$).
3. **`arm3_geometric_mu_e2` (Candidate Geometric Quadratisation):** Geometric line-norm degree-2 quadratisation introducing $\mu_k = e_2(x_a, x_b, x_U)$ per cubic merge ($k = 1, \dots, m - 2$):
   $$\mu_k + x_a x_b + (x_a + x_b) x_U = 0, \qquad \mu_k^2 + \mu_k x_U + (x_a + x_b) x_U^2 + b = 0,$$
   keeping degree-2 $S_3(u_{m-2}, x_m, x_R) = 0$ on the final merge (identical variable count $N_{\text{quad}}$ and equation count $E = (2m - 3) n$ as `arm2_generic_quad_w`, max Boolean degree $2$).
4. **`arm4_chained_s3_plus_trace` (Candidate Implied-Trace Augmentation):** `arm1_chained_s3_cubic` augmented with the $m - 1$ explicit $\mathbb{F}_2$-linear trace equations $\operatorname{Tr}_{\mathbb{F}_{2^n}/\mathbb{F}_2}(x_a + x_b + x_U + a) = 0$, one per merge (identical variable count $N_{\text{cubic}}$ as `arm1_chained_s3_cubic`, $E = (m - 1)(n + 1)$ equations, max Boolean degree $3$).

Matched comparisons isolate representation effects at identical variable counts:
- **Pair A (Geometric vs Generic Quadratisation):** `arm3_geometric_mu_e2` vs `arm2_generic_quad_w` (identical $N_{\text{quad}}$).
- **Pair B (Implied Trace vs Cubic Base):** `arm4_chained_s3_plus_trace` vs `arm1_chained_s3_cubic` (identical $N_{\text{cubic}}$).
- **Cross-Pair (Quadratisation vs Cubic Chain):** `arm2`/`arm3` vs `arm1`/`arm4` (pricing the $+n(m-2)$ auxiliary-variable blowup).

## 3. Experimental Panels & Frozen Matrix (`< 40 s` Total Wall Budget)

- **Panel 1 — Exhaustive Binary Ordinary Curve Twist-Exclusion & Line-Norm Census (`n in {7, 9, 11}`):**
  - `12` curves total: `n in {7, 9, 11}` ($\mathbb{F}_2[t]/(t^7+t+1)$, $\mathbb{F}_2[t]/(t^9+t^4+1)$, $\mathbb{F}_2[t]/(t^{11}+t^2+1)$) $\times$ `4` curves per $n$ (`(0, 1)`, `(1, 1)`, `(0, b_r)`, `(1, b_r)` with deterministic $b_r \notin \{0, 1\}$).
  - Exhaustively enumerates every unordered pair $0 < x_1 < x_2 < 2^n$, solves $S_3(x_1, x_2, X) = 0$ for nonzero $x_3 \in \mathbb{F}_{2^n}^\times$, classifies `(on_curve_count, trace_zero)` for every root triple, lifts every 97th on-$E$ triple to verify $P_1 \pm P_2 = \pm P_3$, and verifies exact line-norm and triangular-involution identities on `1,000` random collinear triples per curve (`12,000` total).

- **Panel 2 — Exact Algebraic Size, Support & Single-Bit-Flip Census (`n in {13, 15, 17, 19} x m in {3, 4} x l in {4, 5} x a in {0, 1}`):**
  - Full `32`-cell grid over $\mathbb{F}_{2^{13}}$ ($t^{13}+t^4+t^3+t+1$), $\mathbb{F}_{2^{15}}$ ($t^{15}+t+1$), $\mathbb{F}_{2^{17}}$ ($t^{17}+t^3+1$), $\mathbb{F}_{2^{19}}$ ($t^{19}+t^5+t^2+t+1$) with Koblitz $(a, b) \in \{(0, 1), (1, 1)\}$, $m \in \{3, 4\}$, $l \in \{4, 5\}$ across all `4` arms (`128` planted Boolean systems).
  - Measures exact `nvars`, `neqs`, `max_degree`, `distinct_monomials`, `terms`, `terms_by_degree`, planted-solution satisfaction (`100%`), and single-bit-flip detection (`min(nvars, 32)` flips per system).

- **Panel 3 — Exact Four-Arm Boolean Macaulay / MutantXL-F4 Closure Degree (`D_close`) & Bitset RREF Benchmark (Zero-Dep Rust):**
  - `6` overdetermined cells (`E - N = n - m l >= 3`): `(13, 3, 3, a=0)`, `(13, 3, 3, a=1)`, `(15, 3, 3, a=0)`, `(17, 3, 3, a=0)`, `(19, 3, 3, a=0)`, `(11, 4, 2, a=0)`.
  - Per cell: `6` exhaustively verified unsatisfiable draws (random $x_R \in E_{a,b}$ verified undecomposable over all $m$-sums of factor-base points including 2-torsion $T = (0, \sqrt{b})$) + `2` planted satisfiable positive-control draws (`R = sum P_i` with distinct affine partial sums) = `48` draws $\times$ `4` arms = **`192` exact Rust Boolean MutantXL-F4 closure runs**.
  - Zero-dep `#![forbid(unsafe_code)]` Rust Boolean Macaulay / MutantXL-F4 solver over $\mathbb{F}_2[x]/\langle x_i^2 + x_i\rangle$ scanning $D = 2, 3, 4, 5$ with bounded MutantXL saturation and bitset Gaussian elimination:
    - Measures exact `D_close` (first degree $D$ at which `1` enters the saturated closure row space for UNSAT draws), plain XL refutation flag (`xl_refuted`), peak Macaulay rows, peak active columns, and exact counted bit-XOR operations (`ops_xor`).
    - On planted SAT draws: verifies `0` false refutations, `100%` zero residual of every echelon row at the planted assignment, and exact outer factor-base witness recovery.

- **Panel 4 — Independent `msolve 0.11.0` Native Boolean F4 (`-g 2 -v 2 -t 4`) Cross-Check & `(l = 4, m = 4)` Scaling Ladder:**
  - Invokes `msolve 0.11.0 -g 2 -v 2 -t 4` in native `boolean` ring mode ($x^2 = x$) on:
    1. **100% Exact Cross-Check of Panel 3:** all `6` Panel 3 cells $\times$ `8` draws (`6 UNSAT + 2 SAT`) $\times$ `4` arms = **`192` `msolve` runs**;
    2. **`l = 4` and `m = 4` Scaling Ladder (`n in {11, 13, 15}`):**
       - `(11, 3, 4, a=0)`: `4 UNSAT + 2 SAT` (`24` runs),
       - `(13, 3, 4, a=0)`: `4 UNSAT + 2 SAT` (`24` runs),
       - `(13, 3, 4, a=1)`: `3 UNSAT + 1 SAT` (`16` runs),
       - `(15, 3, 4, a=0)`: `2 UNSAT + 1 SAT` (`12` runs),
       - `(13, 4, 2, a=0)`: `2 UNSAT + 1 SAT` (`12` runs).
  - Total: **`280` `msolve 0.11.0` Boolean F4 runs** across `11` `(n, m, l, a)` cells (`70` identical-draw instances: `51` UNSAT + `19` planted SAT).
  - Records exact `max_f4_degree`, `peak_rows`, `peak_cols`, `peak_f4_cells`, `total_f4_cells`, `basis_size`, and `wall_ms`; on every planted SAT draw, extracts the complete outer factor-base solution set from the reduced Boolean Gröbner basis via exact unit-propagation + backtracking and verifies `100%` 4-arm witness set equality and exact elliptic-curve lift $\sum_{i=1}^m s_i P_i = R$.

- **Panel 5 — Zero-Dependency Core Lean 4 Formalization (`lean/BinQuadratisedChainClosure.lean`):**
  - `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 24` kernel-checked theorems, `0 sorry`, standard axioms only (`[propext, Classical.choice, Quot.sound]`).
  - Proves: (a) exact characteristic-2 elimination equivalence $(\exists \mu,\; \mu = e_2 \land \mu^2 + e_3 + b = 0) \iff S_3(x_a, x_b, x_U) = 0$ and the degree-2 substitution equivalence of `arm3_geometric_mu_e2`; (b) exact elimination equivalence of `arm2_generic_quad_w` and the explicit invertible triangular involution $\phi(w, x_a, x_b, x_U) = w + (x_a + x_b) x_U$ ($\phi \circ \phi = \mathrm{id}$) mapping `arm2` identically onto `arm3` at the polynomial level; and (c) exact Artin-Schreier telescoping identity $\operatorname{Tr}_n(\lambda^2 + \lambda) = \lambda^{2^n} + \lambda = 0$, proving $\operatorname{Tr}_n(x_a + x_b + x_U + a) = 0$ and twist-consistency on every $E$-rational collinear triple and internal-wire cancellation along chains.

## 4. Correctness Gates & Frozen Numeric Falsifier

- **Exactness Gates (Invalidation Criteria):**
  1. Panel 1: `0` mixed root triples, `0` twist-trace mismatches, `100%` sampled curve-lift pass, `12,000 / 12,000` line-norm & involution checks pass.
  2. Panel 2: `128 / 128` planted assignments vanish identically; `arm3` matches `arm2` in `nvars`, `neqs`, and `distinct_monomials` in `32 / 32` cells.
  3. Panel 3 & Panel 4: `0` false refutations on any planted SAT draw (`0 / 12` Rust, `0 / 19` `msolve`); `100%` (`192 / 192`) Rust MutantXL vs `msolve` UNSAT/SAT parity; `100%` (`19 / 19` draws, `76 / 76` solves) planted witness recovery and 4-arm outer solution set equality; `0` censored draws; total wall runtime `< 40 s`.
  4. Panel 5: `>= 24` Lean 4 theorems, `0 sorry`, standard axioms only.

- **Frozen Numeric Falsifier (`FALSIFIER-QUADRATISED-CHAIN-REDUCTION`):**
  Triggered if **EITHER**:
  1. `arm3_geometric_mu_e2` achieves a strictly lower closure/F4 refutation degree (`D_close` or `max_f4_degree`) than its matched control `arm2_generic_quad_w` on `>= 75%` of UNSAT draws in at least one cell AND strictly lower solver matrix work (`ops_xor` or `peak_f4_cells`) than `arm2_generic_quad_w`; **OR**
  2. `arm4_chained_s3_plus_trace` achieves a strictly lower closure/F4 refutation degree (`D_close` or `max_f4_degree`) than its matched control `arm1_chained_s3_cubic` on `>= 75%` of UNSAT draws in at least one cell AND reduces solver matrix work (`ops_xor` and `peak_f4_cells`) by `>= 20%`.

## 5. Governance & Freeze Discipline

Strict 3-commit protocol: Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and top `docs/ACTIVE.md` bullet (`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are never edited after Commit 1); Commit 2 implements zero-dep `#![forbid(unsafe_code)]` Rust in `native/` and zero-dep core Lean 4 (`leanprover/lean4:v4.34.1`) in `lean/`; Commit 3 records `results/measurements.json`, closed `tools/benchrec.py` record, `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`), `REPORT.{md,svg,pdf}` (`< 64 KiB` each), and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`), tagging every empirical number/claim `[pcc:unverified]` and minting zero `PCC-*` IDs.
