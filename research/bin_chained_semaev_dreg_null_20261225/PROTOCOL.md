# Protocol: Chained Semaev `S_3` Boolean Macaulay Rank Deficits vs Matched Nulls & Streaming `n = 15, D = 6` (`item C1`)

- **Experiment ID**: `EXP-DREG-NULL-001`
- **Target Lead**: `LEAD-ICE-chained-semaev-dreg-vs-semiregular` (`GOAL-DREG-001` / `EV-DREG-008` / `IDEA-20260805-f49efb` / `IDEA-20260808-11b8c7` / `IDEA-20260828-770aa4`)
- **Date Frozen**: `2026-12-25`
- **Scope**: Public synthetic ordinary binary elliptic curves $E/\mathbb{F}_{2^n}$ at toy scale ($n \in \{7, 9, 11, 12, 15\}$, $m = 3, t = 3$). Zero prime-field `E(F_p)` sub-rho claim; zero cryptographic-scale claim.

## 1. Scientific Question

`GOAL-DREG-001` / `EV-DREG-008` measured exact $\mathrm{GF}(2)$ Macaulay rank deficits on the Weil-descended Boolean chained Semaev system ($m = 3, t = 3$) against the Bardet–Faugère–Salvy semi-regular reference `sr_pred(n, D)` (for example, `1,322` at $n = 12, D = 5$ and `17,947` against arm P vs `10,837` against arm R at $n = 12, D = 6$ `[pcc:unverified]`), while `item C1` ($n = 15, D = 6$) previously failed infrastructure at `11.73–12.22 GiB` peak RSS during the CPython prepare phase (`> 8 GiB` floor) `[pcc:unverified]`.

This study resolves both blockers in one pre-registered protocol:
1. **Null-calibration resolution (`IDEA-20260805-f49efb`, `IDEA-20260808-11b8c7`)**: Decompose the observed Macaulay rank deficit into (a) variable-block incidence (`null_block_matched`), (b) bilinear/trilinear multidegree chaining topology (`null_topology_matched`), and (c) surviving elliptic/Semaev-specific structure (including the exact characteristic-2 trace-cancellation affine fall $\mathrm{Tr}(S_3(u, x_3, x_R)/x_R^2) = \mathrm{Tr}(u) + \mathrm{Tr}(x_3) + \mathrm{Tr}(B/x_R^2) = 0$).
2. **Streaming `item C1` resolution (`IDEA-20260828-770aa4`)**: Replace the CPython `frozenset`-of-`frozenset` Macaulay builder with a zero-dependency `#![forbid(unsafe_code)]` Rust bit-packed streaming builder (`u32` monomial masks, packed CSR, weight-1/2 peeling, bit-packed core elimination) executing cleanly below the `8 GiB` memory floor (target `< 2 GiB` RSS, `< 45 s` total `benchrec` wall time).
3. **Solving-degree cross-check**: Run `msolve 0.11.0` (`-g 1 -v 2`) over the Boolean ring across $n \in \{7, 9, 11, 12\}$ to test whether any surviving rank deficit lowers the F4 solving degree (`max_deg_F4`) relative to `null_topology_matched`.

## 2. Exact Mathematical System Definition

Over $\mathbb{F}_{2^n} = \mathbb{F}_2[\alpha]/(P_n(\alpha))$ (canonical primitive/irreducible polynomial $P_n$ fixed in code) and ordinary curve $E: Y^2 + XY = X^3 + A X^2 + B$ ($A = 1$, $B \in \mathbb{F}_{2^n}^\times$ seeded per draw, defaulting to $B = \alpha$ on the canonical seed):
- Let $m = t = 3$, $k = \lceil n/3 \rceil$, $V = \mathrm{span}_{\mathbb{F}_2}(1, \alpha, \dots, \alpha^{k-1})$, and $n_b = n + 3k$ Boolean variables ordered as $U = (u_0, \dots, u_{n-1})$, $X_1 = (x_{1,0}, \dots, x_{1,k-1})$, $X_2 = (x_{2,0}, \dots, x_{2,k-1})$, $X_3 = (x_{3,0}, \dots, x_{3,k-1})$.
- Draw a decomposable target $R = P_1 + P_2 + P_3 \in E(\mathbb{F}_{2^n})$ with $x(P_i) \in V$ and $R_X = x(R) \neq 0$ (matching `semaev_tree.py`).
- Form the two chained $S_3$ equations:
  - **Block B ($n$ cubics on $(U, X_1, X_2)$)**: $S_3(u, x_1, x_2) = (u x_1 + u x_2 + x_1 x_2)^2 + u x_1 x_2 + B = 0$.
  - **Block A ($n$ quadrics on $(U, X_3)$)**: $S_3(u, x_3, R_X) = (u x_3 + R_X u + R_X x_3)^2 + R_X u x_3 + B = 0$.
- Weil descent equates coefficients of $1, \alpha, \dots, \alpha^{n-1}$ in $\mathbb{F}_2[U, X_1, X_2, X_3]/(v^2 - v)$, yielding $2n$ Boolean equations ($n$ quadrics of Block A, $n$ cubics of Block B).

## 3. Experimental Arms (All Matched on Variable Count & Degree Histogram)

Every cell compares **five matched arms** with identical variable count $n_b = n + 3k$ and identical equation count ($n$ degree-2 + $n$ degree-3):
1. `chained_s3_true`: Exact Weil-descended chained $S_3$ system on synthetic ordinary curves $E/\mathbb{F}_{2^n}$ (decomposable targets $R_X$).
2. `null_semiregular_generic`: Dense uniform random Boolean polynomials over all $n_b$ variables ($n$ degree-2, $n$ degree-3) matching the Bardet–Faugère–Salvy semi-regular model `sr_pred(n, D)`. Serves as the positive calibration gate (`deficit = 0`).
3. `null_block_matched` (`IDEA-20260805-f49efb`): Uniform random Boolean polynomials restricted to the exact per-block variable sets — $n$ random degree-2 polynomials on the $n+k$ variables $(U, X_3)$ and $n$ random degree-3 polynomials on the $n+2k$ variables $(U, X_1, X_2)$.
4. `null_topology_matched` (`IDEA-20260808-11b8c7`): Uniform random Boolean polynomials matching the exact bilinear/trilinear multidegree sparsity and chaining topology of $S_3$ — Block A draws uniform coefficients on $\{1\} \cup U \cup X_3 \cup (U \times X_3)$ (no $u_a u_b$ or $x_{3,a} x_{3,b}$), and Block B draws uniform coefficients on $\{1\} \cup (U \times X_1) \cup (U \times X_2) \cup (X_1 \times X_2) \cup (U \times X_1 \times X_2)$ (forcing realized degree 2 for Block A and degree 3 for Block B).
5. `planted_low_dreg_degenerate` (Positive Control): A topology-matched system with a planted low-rank collapse in Block A (replacing 4 of the $n$ Block-A equations with linear combinations whose quadratic parts cancel into 4 independent affine forms over $(U, X_3)$), injecting genuine extra low-degree syzygies so we verify our rank-deficit detector flags genuine low-$d_{\text{reg}}$ departures with $> 10\sigma$ separation above `null_topology_matched`.

## 4. Ladder, Budget, and Determinism

- **Seeds**: Frozen in `SEEDS.json` in Commit 1 (never edited after Commit 1).
- **Arm A (Exact Macaulay Rank Ladder)**:
  - $n \in \{7, 9, 11, 12\}$, $D \in \{3, 4, 5\}$: 3 seeds per arm (except `null_semiregular_generic` at $n = 12, D = 5$: 1 deterministic calibration seed to keep wall time strictly `< 25 s`). Exact full $\mathrm{GF}(2)$ rank computed for every matrix.
  - $n = 12, D = 6$: 1 canonical seed (`seed = 2026`) per arm for streaming CSR + weight-1/2 peeling + exact core rank if `core_rows <= 20000`, else deterministic streaming core-slice rank (`slice_rows = 4096`) plus exact peeled rank bounds `[pivots_w1 + pivots_w2 + slice_rank, pivots_w1 + pivots_w2 + core_rows]`.
- **Arm B (Streaming `item C1: n = 15` Ladder & `msolve` Cross-Check)**:
  - $n = 15$ ($k = 5, n_b = 30$): exact full $\mathrm{GF}(2)$ rank at $D \in \{3, 4\}$ (3 seeds per arm) and $D = 5$ (1 canonical seed across structured arms + exact streaming CSR/peeling/slice at `item C1: n = 15, D = 6`).
  - Record exact `M(N, D) = sum_{j<=D} C(N, j)`, realized `nrows`, realized active `ncols`, streamed `nnz`, density, per-equation support `(min, mean, max)`, weight-1/2 peeling pivots, and process peak RSS (`VmHWM` from `/proc/self/status`).
  - `msolve 0.11.0` F4 cross-check (`-g 1 -v 2 -t 4`, per-run timeout `4 s`) on $n \in \{7, 9, 11, 12\}$ (3 seeds per arm for `chained_s3_true`, `null_block_matched`, `null_topology_matched`, `planted_low_dreg_degenerate`) recording exact F4 maximal step degree `max_deg_F4`, step count, and wall time.
- **Arm C (Scaling & Verdict)**:
  - Report `D_generic = sr_pred - rank_sem`, `D_block = rank_block - rank_sem`, `D_topo = rank_topo - rank_sem`, absorption shares `f_block = (sr_pred - rank_block) / D_generic` and `f_topo = (sr_pred - rank_topo) / D_generic`, residual relative deficit `D_topo / sr_pred`, seed spread before arm differences, and positive-control $z$-score.
- **Resource & Hygiene Caps**:
  - Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`), `cargo clippy --all-targets -- -D warnings` clean, bounded loop caps throughout.
  - Total `benchrec` wall time `< 45 s` (target `< 25 s`), peak RSS `< 2.0 GiB` (strictly below the `8 GiB` `item C1` floor).
  - Lean 4 formalization (`lean/ChainedSemaevDregNull.lean`, `leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms only) with `>= 25` theorems.

## 5. Stopping & Invalidation Rules

- If `null_semiregular_generic` fails to match `sr_pred(n, D)` with deficit `= 0` at any calibrated cell ($n \in \{7, 9, 11, 12\}, D \in \{3, 4, 5\}$), the rank instrument is invalidated and no negative conclusion may be reported.
- If `planted_low_dreg_degenerate` fails to separate from `null_topology_matched` by `> 10 sigma` (or `> 10x` seed spread) at $D \ge 4$, the rank-deficit detector is invalidated.
- If `item C1` ($n = 15, D = 6$) exceeds `8 GiB` peak RSS or hits an allocation failure, record it honestly as a memory-floor failure.
- Every empirical number in Markdown, YAML, and PR text carries `[pcc:unverified]`. Zero `PCC-*` claims are minted.
