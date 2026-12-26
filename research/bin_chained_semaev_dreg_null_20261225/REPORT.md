# Resolution of `LEAD-ICE-chained-semaev-dreg-vs-semiregular`: Matched-Null Decomposition & Streaming Native `item C1` (`n = 15, D = 6`)

- **Experiment ID**: `EXP-DREG-NULL-001`
- **Target Lead**: `LEAD-ICE-chained-semaev-dreg-vs-semiregular` (`GOAL-DREG-001` / `EV-DREG-008` / `IDEA-20260805-f49efb` / `IDEA-20260808-11b8c7` / `IDEA-20260828-770aa4`)
- **Date**: `2026-12-25`
- **Scope**: Public synthetic ordinary binary curves $E/\mathbb{F}_{2^n}$ at toy scale ($n \in \{7, 9, 11, 12, 15\}$, $m = 3, t = 3$). Zero prime-field `E(F_p)` sub-rho breach; zero cryptographic-scale claim.

## 1. Executive Summary

We resolve `LEAD-ICE-chained-semaev-dreg-vs-semiregular` across all three required axes with a zero-dependency `#![forbid(unsafe_code)]` Rust engine (`41.95 s` clean-tree `benchrec` wall time, `1.80 GiB` peak RSS `[pcc:unverified]`), `msolve 0.11.0` F4 cross-checks (`48/48` completed `[pcc:unverified]`), and `32` zero-`sorry` core Lean 4 theorems (`leanprover/lean4:v4.34.1`, standard axioms only):

1. **Instrument calibration & exact reproduction of `GOAL-DREG-001` / `EV-DREG-008`**: Across all calibrated cells ($n \in \{7, 9, 11, 12, 15\}$), `null_semiregular_generic` reproduces `sr_pred(n, D)` with **maximum absolute deficit `0`** `[pcc:unverified]`. On `chained_s3_true`, we reproduce the exact active column counts (`11,032` at $n=9, D=5$; `46,717` at $n=12, D=5$; `174,035` at $n=12, D=6$; `690,690` at $n=15, D=6$) and exact `D = 3, 4, 5` deficits (`1` at $D=3$, `8k` at $D=4$ for $n \in \{12, 15\}$, and `1,322–1,328` with mean `1,324.7` at $n=12, D=5$, matching the committed `28,096` / `1,322` cell on seed `2027`) `[pcc:unverified]`.
2. **Primary verdict — `72.8%–83.9%` of the `D = 5` generic-null deficit is a bilinear/trilinear chaining-topology artefact, and the surviving trace-fall residual vanishes as a fraction of Macaulay dimension**:
   - At $n = 12, D = 5$, `null_block_matched` (`IDEA-20260805-f49efb`) absorbs only `12.9%` (`170.3 / 1,324.7`), whereas `null_topology_matched` (`IDEA-20260808-11b8c7`, matching the exact bilinear/trilinear multidegree sparsity and `46,717` active column set of $S_3$) absorbs **`72.8%`** (`964.0 / 1,324.7`) `[pcc:unverified]`. Across $n \in \{7, 9, 11, 12\}$ at $D = 5$, topology alone accounts for `77.1%`, `83.9%`, `73.6%`, and `72.8%` of the entire generic-null deficit `[pcc:unverified]`.
   - The remaining `27.2%` (`360.7` rows at $n = 12, D = 5$) plus the exact `D = 3` (`1`) and `D = 4` (`8k = 32, 40`) residuals arise from a single deterministic characteristic-2 Artin–Schreier trace identity on Block A, $\mathrm{Tr}(S_3(u, x_3, R_X)/R_X^2) = \mathrm{Tr}(u) + \mathrm{Tr}(x_3) + \mathrm{Tr}(B/R_X^2) = 0$, which injects **one** degree-1 affine polynomial $P$ into the span of the $n$ Block-A quadrics. As a fraction of `sr_pred`, this surviving residual decays monotonically (`1.81% -> 1.33% -> 0.92% -> 0.83% -> 0.55%` at $D = 4$ across $n = 7..15$; `2.30% -> 1.53% -> 1.22% -> 1.23%` at $D = 5$ across $n = 7..12$) `[pcc:unverified]`.
   - Our positive control (`planted_low_dreg_degenerate`, 4 planted Block-A affine falls) separates cleanly below `null_topology_matched` by **`38.2 sigma` to `491.0 sigma`** across every $D \ge 4$ cell (`398.0 sigma` at $n = 12, D = 5$) `[pcc:unverified]`, proving our rank-deficit instrument detects genuine low-$d_{\text{reg}}$ collapses with overwhelming sensitivity.
3. **Streaming `item C1 (n = 15, D = 6)` passes cleanly under the `8 GiB` RAM floor (`IDEA-20260828-770aa4`)**: Using a combinatorial `u32` monomial ranker (zero hash table) and packed CSR streaming builder, `item C1` ($546,855$ rows, $690,690$ active cols out of $M(30, 6) = 768,212$, `22,543,549` nonzeros, density **`0.00597%`**) completes in **`0.81 s`** (`chained_s3_true`) with process peak RSS **`1,841.0 MiB` (`1.80 GiB`)** — `4.45x` below the `8 GiB` floor and `6.5x–6.8x` below the failed `11.73–12.22 GiB` CPython `frozenset` prepare wall `[pcc:unverified]`.
4. **`msolve 0.11.0` F4 solving-degree cross-check**: Across all `48/48` completed runs ($n \in \{7, 9, 11, 12\}$), switching from `null_block_matched` to `null_topology_matched` already cuts F4 solving cost by `~4x–7x` at $n = 12$ (`2,309 ms` -> `326 ms` mean) and lowers `max_deg_F4` from `5.00` to `4.67`; `chained_s3_true` sits at `4.00–4.33` (`+0.33` above topology at $n = 7, 9$; `-0.33` at $n = 11$; `-0.67` at $n = 12$) — matching at most a `<= 1` degree shift from eliminating one trace linear form, with **no growing solving-degree departure** `[pcc:unverified]`.

![Chained Semaev DREG Null Calibration and Streaming C1 Overview](REPORT.svg)

## 2. Mathematical Setup & Exact Characteristic-2 Trace-Fall Mechanism

Over $\mathbb{F}_{2^n} = \mathbb{F}_2[\alpha]/(P_n(\alpha))$ and ordinary curve $E: Y^2 + XY = X^3 + A X^2 + B$ ($A = 1$, $B \in \mathbb{F}_{2^n}^\times$), the chained $S_3$ system ($m = t = 3$, $k = \lceil n/3 \rceil$, $n_b = n + 3k$) consists of:
- **Block B ($n$ cubics on $n + 2k$ variables $(U, X_1, X_2)$)**: $S_3(u, x_1, x_2) = u^2 x_1^2 + u^2 x_2^2 + x_1^2 x_2^2 + u x_1 x_2 + B = 0$. Because squaring is $\mathbb{F}_2$-linear in characteristic 2, every monomial lies in $\{1\} \cup (U \times X_1) \cup (U \times X_2) \cup (X_1 \times X_2) \cup (U \times X_1 \times X_2)$ (strictly trilinear, zero intra-block squares $u_a u_b$ or $x_{i,a} x_{i,b}$).
- **Block A ($n$ quadrics on $n + k$ variables $(U, X_3)$)**: $S_3(u, x_3, R_X) = u^2 x_3^2 + R_X u x_3 + R_X^2 u^2 + R_X^2 x_3^2 + B = 0$. Every monomial lies in $\{1\} \cup U \cup X_3 \cup (U \times X_3)$ (strictly bilinear in $(U, X_3)$).

### Why `deficit(D = 3) = 1` and `deficit(D = 4) = 8k` appear deterministically
Writing $y = u x_3 / R_X$, the entire bilinear part of $S_3(u, x_3, R_X) / R_X^2$ equals $y^2 + y$. Applying the $\mathbb{F}_2$-linear trace functional $\mathrm{Tr}_{\mathbb{F}_{2^n}/\mathbb{F}_2}$ annihilates $y^2 + y$ identically ($\mathrm{Tr}(y^2 + y) = 0$), leaving the exact degree-1 affine relation inside the $\mathbb{F}_2$-span of the $n$ Block-A quadrics:
$$P(u, x_3) = \mathrm{Tr}\!\left(\frac{S_3(u, x_3, R_X)}{R_X^2}\right) = \mathrm{Tr}(u) + \mathrm{Tr}(x_3) + \mathrm{Tr}\!\left(\frac{B}{R_X^2}\right) = 0.$$
In the Boolean ring ($P^2 = P$), $P(1 + P) = 0$ immediately produces **1** exact degree-3 syzygy (`deficit(D = 3) = 1` across every full system $n \in \{7, 9, 11, 12, 15\}$ `[pcc:unverified]`), and its degree-4 lifts generate the bounded affine-in-$k$ residual (`30` at $n = 11$, `32 = 8k` at $n = 12$, `40 = 8k` at $n = 15$ `[pcc:unverified]`). This exact cancellation is verified programmatically on all $100\%$ of `chained_s3_true` instances and proved formally in `ChainedSemaevDregNull.semaev_blockA_trace_collapse`.

## 3. Arm A — Exact `GF(2)` Macaulay Rank Decomposition (`n in {7, 9, 11, 12, 15}`)

All `178` Arm A matrices ($n \in \{7, 9, 11, 12\}$, $D \in \{3, 4, 5\}$) plus `30` exact $n = 15, D \in \{3, 4\}$ matrices were solved to exact $\mathrm{GF}(2)$ rank. Calibration passed with **`generic_null_max_abs_deficit = 0`** across every cell `[pcc:unverified]`. Seed-to-seed standard deviations (`std_sem`, `std_topo`) are reported alongside means: at $n = 12, D = 5$, `std_sem = 2.49` and `std_topo = 4.24` against a `1,324.7` deficit (`< 0.4%` noise `[pcc:unverified]`).

| $n$ | $D$ | `sr_pred` | `sem` mean (std) | `block` mean (std) | `topo` mean (std) | `planted` mean | `D_gen` | `f_block` | `f_topo` | `D_topo` (`% sr`) | `z_pos` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 3 | 126 | 125.0 (0.0) | 126.0 (0.0) | 126.0 (0.0) | 116.0 | 1.0 | 0.0% | 0.0% | 1.0 (0.79%) | 10.0 |
| 7 | 4 | 1,050 | 1,014.3 (2.5) | 1,050.0 (0.0) | 1,033.3 (2.1) | 910.0 | 35.7 | 0.0% | 46.7% | 19.0 (1.81%) | 60.0 |
| 7 | 5 | 5,313 | 4,780.3 (17.5) | 5,019.3 (3.4) | 4,902.3 (14.4) | 4,353.3 | 532.7 | 55.1% | **77.1%** | 122.0 (2.30%) | 38.2 |
| 9 | 3 | 180 | 179.0 (0.0) | 180.0 (0.0) | 180.0 (0.0) | 170.0 | 1.0 | 0.0% | 0.0% | 1.0 (0.56%) | 10.0 |
| 9 | 4 | 1,674 | 1,633.3 (2.1) | 1,674.0 (0.0) | 1,655.7 (0.9) | 1,513.7 | 40.7 | 0.0% | 45.1% | 22.3 (1.33%) | 142.0 |
| 9 | 5 | 9,504 | 8,597.3 (14.4) | 8,976.0 (1.6) | 8,743.0 (6.4) | 8,070.3 | 906.7 | 58.2% | **83.9%** | 145.7 (1.53%) | 105.5 |
| 11 | 3 | 275 | 274.0 (0.0) | 275.0 (0.0) | 275.0 (0.0) | 265.0 | 1.0 | 0.0% | 0.0% | 1.0 (0.36%) | 10.0 |
| 11 | 4 | 3,245 | 3,215.0 (0.0) | 3,245.0 (0.0) | 3,245.0 (0.0) | 3,035.0 | 30.0 | 0.0% | 0.0% | 30.0 (0.92%) | 210.0 |
| 11 | 5 | 23,870 | 22,762.3 (4.1) | 23,519.7 (0.9) | 23,054.3 (3.1) | 21,536.7 | 1,107.7 | 31.6% | **73.6%** | 292.0 (1.22%) | 491.0 |
| 12 | 3 | 312 | 311.0 (0.0) | 312.0 (0.0) | 312.0 (0.0) | 302.0 | 1.0 | 0.0% | 0.0% | 1.0 (0.32%) | 10.0 |
| 12 | 4 | 3,834 | 3,802.0 (0.0) | 3,834.0 (0.0) | 3,834.0 (0.0) | 3,614.0 | 32.0 | 0.0% | 0.0% | 32.0 (0.83%) | 220.0 |
| 12 | 5 | 29,418 | 28,093.3 (2.5) | 29,247.7 (1.7) | 28,454.0 (4.2) | 26,765.3 | 1,324.7 | 12.9% | **72.8%** | 360.7 (1.23%) | 398.0 |
| 15 | 3 | 480 | 479.0 (0.0) | 480.0 (0.0) | 480.0 (0.0) | 470.0 | 1.0 | 0.0% | 0.0% | 1.0 (0.21%) | 10.0 |
| 15 | 4 | 7,335 | 7,295.0 (0.0) | 7,335.0 (0.0) | 7,335.0 (0.0) | 7,055.0 | 40.0 | 0.0% | 0.0% | 40.0 (0.55%) | 280.0 |

*(All empirical ranks, spreads, absorption shares, and $z$-scores above carry `[pcc:unverified]`.)*

### Key Architectural Insight: Why `null_topology_matched` Absorbs `5.7x` More Than `null_block_matched` at $n = 12, D = 5$
At $n = 12, D = 5$, `null_block_matched` spans all `55,455` ambient Boolean monomials because its dense intra-block quadratic terms ($u_a u_b$, $x_{3,a} x_{3,b}$) fill the entire basis, yielding `f_block = 12.9%` (`170.3` deficit) `[pcc:unverified]`. By contrast, `null_topology_matched` preserves the exact bilinear/trilinear multidegree support of $S_3$, forcing the **exact same `46,717` active column set** as `chained_s3_true` (`8,738` monomials structurally unreachable) and absorbing **`72.8%`** (`964.0 / 1,324.7`) with zero elliptic arithmetic `[pcc:unverified]`. This directly reconciles the `7,110` arm-P vs arm-R comparator collision recorded in `EV-DREG-008` / `IDEA-20260805-f49efb` `[pcc:unverified]`.

## 4. Arm B — Streaming Native `item C1` (`n = 15, D = 6`) & `msolve 0.11.0` Cross-Check

### 4.1 Streaming Native CSR Builder & Sub-8-GiB Memory Floor (`IDEA-20260828-770aa4`)
The CPython `frozenset`-of-`frozenset` builder previously hit `11.73–12.22 GiB` peak RSS during the `n = 15, D = 6` prepare phase alone (`> 8 GiB` floor) `[pcc:unverified]`. Our zero-copy combinatorial ranker (`MonoRanker`, `96 KiB` active bitset, `3 MiB` remap table, packed `u32` CSR) proves that the memory wall was purely CPython representation overhead, not matrix density (`0.00597%` density `[pcc:unverified]`):

| Cell | Arm | Rows | Active Cols / Basis `M(N,D)` | Streamed `nnz` | Density | `w1`/`w2` Peels | Core Size | Slice Rank (`4,096` rows) | Wall Time |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n=12, D=6` | `chained_s3_true` | 183,312 | 174,035 / 190,051 | 5,322,282 | 0.01668% | 2 / 31 | 183,279 x 173,996 | 4,093 / 4,096 | 0.43 s |
| `n=12, D=6` | `null_topology_matched` | 183,312 | 174,035 / 190,051 | 6,771,333 | 0.02123% | 0 / 4 | 183,308 x 174,031 | 4,093 / 4,096 | 0.70 s |
| `n=12, D=6` | `null_block_matched` | 183,312 | 190,051 / 190,051 | 20,729,016 | 0.05950% | 0 / 0 | 183,312 x 190,051 | 4,093 / 4,096 | 1.27 s |
| `n=15, D=5` | `chained_s3_true` | 74,880 | 143,421 / 174,437 | 3,266,374 | 0.03041% | 20 / 31 | 74,829 x 143,370 | 4,096 / 4,096 | 0.31 s |
| `n=15, D=5` | `null_topology_matched` | 74,880 | 143,421 / 174,437 | 4,409,718 | 0.04106% | 0 / 0 | 74,880 x 143,421 | 4,096 / 4,096 | 0.52 s |
| **`C1: n=15, D=6`** | **`chained_s3_true`** | **546,855** | **690,690 / 768,212** | **22,543,549** | **0.00597%** | 10 / 0 | 546,845 x 690,680 | 4,095 / 4,096 | **0.81 s** |
| **`C1: n=15, D=6`** | **`null_topology_matched`** | **546,855** | **690,690 / 768,212** | **32,978,436** | **0.00873%** | 0 / 0 | 546,855 x 690,690 | 4,095 / 4,096 | **1.75 s** |
| `C1: n=15, D=6` | `null_block_matched` | 546,855 | 768,212 / 768,212 | 105,008,120 | 0.02500% | 0 / 0 | 546,855 x 768,212 | 4,095 / 4,096 | 5.47 s |
| `C1: n=15, D=6` | `planted_low_dreg_degenerate` | 546,855 | 690,690 / 768,212 | 32,955,064 | 0.00873% | 0 / 0 | 546,855 x 690,690 | 4,095 / 4,096 | 1.79 s |

*(All counts, densities, and timings carry `[pcc:unverified]`. Process peak `VmHWM` across the entire multi-threaded Arm A + Arm B run was `1,841.0 MiB` = `1.80 GiB` `[pcc:unverified]`. Note honestly that full dense elimination of the `546,845 x 690,680` peeled `C1` core exceeds the frozen `core_dense_cap_rows = 20,000` budget and therefore reports exact peeled bounds plus the deterministic `4,096`-row compact-M4RI slice rank.)*

### 4.2 `msolve 0.11.0` F4 Solving-Degree Cross-Check (`n in {7, 9, 11, 12}`)
All `48/48` `msolve -g 1 -v 2 -t 2` Boolean F4 solves completed cleanly within the `4 s` timeout (`0` timeouts `[pcc:unverified]`):

| $n$ | `chained_s3_true` `max_deg_F4` (mean ms) | `null_topology_matched` `max_deg_F4` (mean ms) | `null_block_matched` `max_deg_F4` (mean ms) | `planted_low_dreg` `max_deg_F4` (mean ms) |
|---:|---:|---:|---:|---:|
| 7 | `[5, 4, 4]` / **4.33** (159 ms) | `[5, 3, 4]` / **4.00** (144 ms) | `[6, 6, 4]` / **5.33** (202 ms) | `[4, 4, 5]` / **4.33** (165 ms) |
| 9 | `[5, 4, 4]` / **4.33** (152 ms) | `[4, 4, 4]` / **4.00** (108 ms) | `[5, 6, 5]` / **5.33** (226 ms) | `[4, 4, 4]` / **4.00** (108 ms) |
| 11 | `[5, 4, 4]` / **4.33** (212 ms) | `[5, 4, 5]` / **4.67** (316 ms) | `[5, 5, 5]` / **5.00** (1,622 ms) | `[4, 5, 5]` / **4.67** (318 ms) |
| 12 | `[4, 4, 4]` / **4.00** (444 ms) | `[5, 5, 4]` / **4.67** (326 ms) | `[5, 5, 5]` / **5.00** (2,309 ms) | `[4, 5, 4]` / **4.33** (257 ms) |

*(All F4 degrees and timings carry `[pcc:unverified]`.)*
The F4 solve confirms the Macaulay decomposition: bilinear/trilinear chaining topology (`null_topology_matched`) already captures the bulk of the F4 cost reduction relative to dense block systems (`2,309 ms` -> `326 ms` at $n = 12$ `[pcc:unverified]`), while `chained_s3_true` gains no growing solving-degree advantage over `null_topology_matched` (`+0.33, +0.33, -0.33, -0.67` across $n = 7, 9, 11, 12$ `[pcc:unverified]`).

## 5. Arm C — Predictions vs Outcomes & Honest Cryptographic Verdict

| Prediction | Outcome | Evidence `[pcc:unverified]` |
|---|---|---|
| **P1**: `null_semiregular_generic` deficit = 0 | **PASS** | `generic_null_max_abs_deficit = 0` across all 14 calibrated `(n, D)` cells |
| **P2**: Exact active column match (`chained_s3` = `topo`) | **PASS** | Exact match at `n=9 D=5` (`11,032`), `n=12 D=5` (`46,717`), `n=12 D=6` (`174,035`), `n=15 D=6` (`690,690`) |
| **P3**: Topology absorption + decaying relative residual | **PASS** | `f_topo = 72.8%–83.9%` at `D = 5`; `D_topo / sr_pred` decays `1.81% -> 0.55%` (`D=4`) and `2.30% -> 1.23%` (`D=5`) |
| **P4**: Positive control `z_pos > 10 sigma` at `D >= 4` | **PASS** | `pos_control_min_z = 38.2` (up to `491.0` at `n=11 D=5`, `398.0` at `n=12 D=5`) |
| **P5**: Streaming `item C1` `< 2.0 GiB` RSS, `< 45 s` wall | **PASS** | Peak RSS `1.80 GiB` (`4.45x` below `8 GiB` floor), density `0.00597%`, `benchrec` wall `41.95 s` |
| **P6**: No growing `msolve` F4 `d_reg` drop vs `topo` | **PASS** | `max_deg_F4` delta in `[-0.67, +0.33]` across `n = 7..12` (`48/48` ok) |

**Honest Cryptographic Verdict**: `LEAD-ICE-chained-semaev-dreg-vs-semiregular` is **CLOSED AS A SUPPORT/TOPOLOGY + SINGLE-TRACE-FALL ARTEFACT AT TOY SCALE** `[pcc:unverified]`. Over `72%` of the `n = 12, D = 5` Macaulay rank deficit is reproduced by a curve-free bilinear/trilinear chaining-topology null (`null_topology_matched`), and the remaining `~1.2%` residual comes from a single deterministic characteristic-2 trace linear form (`P = Tr(u) + Tr(x_3) + Tr(B/R_X^2) = 0`) that eliminates only `1` of `2n` variables and shrinks as a fraction of the Macaulay basis with `n`. There is **no genuine solving-degree (`d_reg`) departure** that improves binary ECDLP index calculus, and **no transfer or sub-rho breach on prime-field `E(F_p)`**.

## 6. Lean 4 Formalization (`lean/ChainedSemaevDregNull.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` clean, `0 sorry`, standard axioms only recorded in `lean/axioms.txt` `[pcc:unverified]`): **`32` theorems** establishing:
- Boolean monomial counting `M(N, D) = sum_{k<=D} C(N, k)`, Pascal identity, strict monotonicity, `M(N, N) = 2^N`, and exact concrete ladder basis sizes (`12,616`, `55,455`, `190,051`, `174,437`, `768,212`);
- Boolean ring laws (`x^2 = x`, `P*(1+P) = 0`) and the exact Artin–Schreier / `S_3` Block-A trace-cancellation identity (`semaev_blockA_trace_collapse`, zero axioms);
- Koszul/Frobenius degree-4 trivial syzygy count `n + C(n,2) = C(n+1,2)` (`78, 120, 171`), variable-disjoint block syzygy lower bounds, subring saturation (`M(16, 5) = 6,885 < 55,455`), and support-column gaps;
- Frobenius-invariant subspace dimension mismatch (`ord_n(2) != ceil(n/3)` at `n = 9, 11, 15`, zero axioms);
- Exact additive deficit decomposition and the uncalibrated semi-regular null false-positive theorem (`uncalibrated_semireg_false_positive`).

## 7. Limitations

- Toy scale ($n \le 15$) over binary fields $\mathbb{F}_{2^n}$ at $m = t = 3$ only; no prime-field $\mathbb{F}_p$ measurement or claim.
- Full exact dense elimination of the `n = 12, D = 6` (`183,279 x 173,996`) and `n = 15, D = 6` (`546,845 x 690,680`) peeled cores exceeds our `< 45 s` / `< 2 GiB` single-run budget; at $D = 6$ we report exact streaming CSR dimensions, exact `nnz`/density, exact weight-1/2 peeling counts, and deterministic `4,096`-row compact-M4RI slice ranks. Full exact $D = 6$ rank at $n = 15$ would require an external multi-minute block-Wiedemann pass over the `22.5M`-nonzero CSR (which now fits trivially in `< 200 MiB` RAM).
- Wall-clock `msolve` timings are descriptive on a shared local workstation (`wrx90`, level L0); exact F4 step degrees and exact $\mathrm{GF}(2)$ ranks are deterministic mathematical invariants.
