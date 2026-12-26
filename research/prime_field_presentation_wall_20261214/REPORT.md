# Matched-|V| presentation sweep of the prime-field F4 wall — report

Study `PRIME-FIELD-PRESENTATION-WALL-20261214` · branch `research/prime-presentation-sweep-20261214` · PR #2827 · Conductor `T-736`.
Protocol frozen before measurement: [`PROTOCOL.md`](PROTOCOL.md). Seeds: [`SEEDS.json`](SEEDS.json). Figure: [`REPORT.svg`](REPORT.svg).

**Standing.** Public synthetic toy fixtures only. Every number in this report is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` identifier is minted, because this branch carries no coordinate-input evaluator `f(E, G, x(Q), y(Q))` (AGENTS.md, "Coordinate-Input Gate"). A difference in solving degree is a stage diagnostic: it is not a speedup, not an end-to-end gain, and not an ECDLP result.

**Decision word: OPEN LEAD.** The brief's prediction P3 - that the random base's solving degree `D` and max columns are within ±10 % of TOWER and of FLAT in every cell - fails: on the reproducible first-Gröbner-basis width it holds in 11 of 24 `(p, m, |V|, target)` cells [pcc:unverified] (8 of 24 on the receipt width [pcc:unverified]). Every failure at `m = 2` is the Kummer tower standing apart from RANDOM: 37 against 42, 126 against 141 and 276 against 369 first-basis columns (+13.5 %, +11.9 %, +33.7 %) and one degree lower at `|V| = 16` (4 against 5) [pcc:unverified]. RANDOM, FLAT and KERNEL agree in `D` in every cell except three planted cells of one instance [pcc:unverified]. At `m = 3` the tower is within ±10 % of RANDOM in both quantities at every size (0.5 % to 7.2 %) [pcc:unverified]. The brief's lead falsifier (a structured arm one degree or 25 % of the columns below RANDOM at three consecutive sizes) does not fire: the tower reaches those thresholds at `|V| = 16` only [pcc:unverified]. Under the frozen protocol, H0's falsifier fires at `(m = 2, |V| = 16)` in both instances and H1's does not fire [pcc:unverified]. The tower's low degree is paid for: at `m = 3`, `|V| = 16` the chain's first Gröbner basis takes 7.5 to 58 s of msolve where the dense presentation's takes 0.4 to 1.5 s [pcc:unverified]. Next test in §8.

![Solving degree and first-Gröbner-basis width against |V| per arm](REPORT.svg)

## 1. The question

A factor base is two separable things: the **set** `V` of abscissae, and the
**presentation** — the polynomial system that expresses `x in V`. At matched
`|V| = N` and matched arity `m`, does the F4 wall (solving degree, Macaulay
width, msolve cost) of the `m`-summand decomposition system depend on the
algebraic structure of `V`, or only on `(N, m)` and the presentation?

## 2. Prior art, and what is new here

`crypto:docs/ic/factor-base-encyclopedia/README.md` §0.1 records that for
`V = mu_N` a *dense* degree-`N` membership equation gives `D = 2^t + 2` where
the Petit–Kosters–Messeng *tower* gives `D = 5` at the same `N` — 66 against 5
at `N = 12` — and that a shape-matched null tower and the split Dickson tower
give the same `D`, width and step count as the Kummer tower. The programme's
write-up (`crypto:papers/ecdlp-index-calculus-program/sections/prime.tex`) adds
that the tower degree is *not* bounded: at `m = 2` it is 5 through `N = 18` and
6 at `N = 20, 22`.

Those comparisons vary the set and the presentation together. This study
separates them, which is what makes it distinct from the adjacent sibling lead
`isogeny-labs/crypto#8125` (Riemann–Roch rational-graph bases via Miller-divisor
trees, same-sign `m = 3` quotient-Horner, the `S_7` 3|3 bond rank and the
Miller-cocycle closure); none of its leads are re-implemented here.

The mechanism this study introduces is the **quotient-ring squaring chain**
(`qrs`). Write `f_V(X) = prod_{v in V} (X - v) = X^N + sum_{k<N} c_k X^k`. Then
membership of summand `i` can be presented as

```
y_1 = x_i^2,   y_2 = y_1^2,   ...,   y_{t-1} = y_{t-2}^2,
y_{t-1}^2 + sum_{k<N} c_k * prod_{j in bits(k)} z_j = 0        (z_0 = x_i, z_j = y_j)
```

— `t - 1` auxiliary variables and `t` equations per summand, every equation of
total degree at most `max(t, 2)`. This is faithful for **every** `V`, not only
for a Kummer base; and when `V = mu_N` we have `c_0 = -1` and `c_k = 0` for
`0 < k < N`, so the closing equation collapses to `y_{t-1}^2 - 1 = 0` and `qrs`
*is* the PKM tower. The tower is therefore a special case of a presentation
available to any set, and the decisive contrast is `random-qrs` against
`kummer-qrs` at matched `(N, m)`. That also makes `kummer-qrs` a built-in A/A
control.

**Sources checked** (`research-kb`, 2026-12-14; `ecdb-local` was unreachable all
session, ECONNREFUSED, so no ecdb curve fact was used):

| source_id | repo:path |
| --- | --- |
| `source:601058f8defc3b0c82b523447ce8819c` | `crypto:docs/ic/factor-base-encyclopedia/README.md` |
| `source:0ac2e5271a2e8868d253203f0f6976ab` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-pkm-tower-algebraic-oracle.yaml` |
| `source:c966bcfca1442a6d9f79f8e48e69b181` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-digit-presentation-solving-degree.yaml` |
| `source:13c233fff93bab742d135ed6c12bb7b6` | `crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md` |
| `source:bd62ec4bc276ee37594ec3a299600b09` | `crypto:papers/ecdlp-index-calculus-program/sections/prime.tex` |
| `source:519ade06afb63637fe1b578cedd7d96b` | `crypto-autoresearcher:ledger/questions/RQ-EQIC-8cb959.yaml` |
| `source:26e3dcc1ae1841714f9e6554bcbcd544` | `crypto-autoresearcher:ledger/hypotheses/H-ECDLP-30a2a1.yaml` |
| `source:db42901ddbb9199ca4c3b9b128f1c2f0` | `crypto:docs/status/IC_STATUS_REPORT_20261031.md` |
| `source:45eeea39e7a2cc440858b659d93c8c76` | `crypto-autoresearcher:knowledge/open-problems/KN-OPEN-8f3d27.md` |
| `source:abae5c25dda31ef721a7d9e56490c7c3` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-split-graph-secant-presentation.yaml` |

`IC_STATUS_REPORT_20261031` §3.1 records the coset / low-x / low-digit / random
base comparison (A13) as "Sage/Python/C; native rerun required". This Rust
instrument is that native rerun, crossed with the presentation axis.

## 3. Hypotheses, predictions and the decision rule, frozen before measurement

**Protocol** (`PROTOCOL.md` §1, §9; committed in `5e83f8ba0` before any measurement).

* **H0 (presentational).** At matched `|V| = N` and arity `m` the F4 wall is a function of the presentation and of `(N, m)` only. Falsifier: `random-qrs` or `kernel-qrs` exceeding `kummer-qrs` in solving degree at the same `(N, m)` in a majority of replicates.
* **H1 (structural).** The tower's low degree needs `mu_N`'s algebra; `random-qrs` sits strictly above `kummer-qrs`. Falsifier: `random-qrs` matching `kummer-qrs` in solving degree and within a factor of 2 in Macaulay width at every measured `(N, m)`.

**Brief** (`briefs/LEAD_F_PRESENTATION.md`), evaluated here as written wherever its arms exist in the frozen protocol:

* **P1** the bijection holds for every arm: every arm agrees with exhaustive enumeration on all targets.
* **P2** ordering `D_QRS <= D_TOWER <= D_FLAT` on tower bases.
* **P3**, the claim under test: `D` and max cols of RANDOM are within ±10 % of TOWER and FLAT at matched `(|V_x|, m)` on every cell.
* **P4** `KERNEL ≈ XDOUBLE ≈ KUMMER` within ±1 degree at matched `|V_x|`.
* **Lead falsifier of P3:** a structured arm lowers `D` by ≥1 or cols by ≥25 % against RANDOM at three consecutive sizes; then it is reported as an open lead with the next test and nothing more is claimed.
* **Decision rule:** if P3 holds, "the wall depends on `(|V_x|, m)`, not on base structure" closes `IDEA-20261109-42f44f` and `LEAD-SYN-S2`/B5 for this protocol; if P3 fails, "open lead".

**Arms.** The frozen protocol, not the brief, fixes the instances (sizes `|V| = 4, 8, 16`; two primes `p = 786433` and `p = 5767169`; a 300 s cap per msolve call) and it governs. The brief's arms map onto it as follows: TOWER is `kummer-qrs` (the squaring chain on `V = mu_N`, which is the Petit–Kosters–Messeng tower by the Kummer collapse); FLAT is the expanded degree-`N` membership polynomial, here the `dense` presentation on every base (the protocol's `flat` *set* is a different thing: the smallest on-curve abscissae, and it is measured under both presentations); KERNEL is the auxiliary-curve torsion kernel, measured under both presentations; RANDOM is the unstructured control under both presentations. The brief's QRS arm (the `S_m`-invariant quotient-ring system of PR #2794) and its XDOUBLE arm (x-only doubling chain) are not in the frozen protocol and were not measured; the `qrs` of this report is the quotient-ring squaring chain of `PROTOCOL.md` §3.

## 4. Exact inputs and source hashes

* **Seeds.** [`SEEDS.json`](SEEDS.json), schema `experiment-seeds/v1`, sha256 `8394f546f521588b07c9885af9e0b8dcc05f8d7b65825c8bfb32f878913b15be`; root `999ddd52659b9de7aed405cb0f9f69f450f46ae49c16cc0e0d95b51759be1855`; `freeze` reproduces the file byte for byte from the root (`selftest`) [pcc:unverified]. Child streams are `SHA256("<stream>" || root)`.
* **Protocol.** [`PROTOCOL.md`](PROTOCOL.md) as committed in `5e83f8ba0`, sha256 `17d28c762f56233aa8114c55e6a868fbaa69866cd78c153b37d4326d7f761fb8`.
* **Instances** (from `SEEDS.json`). `p = 786433`: `y^2 = x^3 + 401079 x + 393398`, generator `(150729, 778144)` of prime order `r = 196687`. `p = 5767169`: `y^2 = x^3 + 4623838 x + 4938697`, generator `(5704531, 216447)` of prime order `r = 117703` [pcc:unverified]. One auxiliary curve per `N in {4, 8, 16}` per instance, each with a point of exact order `2N + 1` (the kernel base).
* **Panel.** Sets `{flat, kummer, kernel, random}` × presentations `{dense, qrs}` × `m in {2, 3}` × `N in {4, 8, 16}` × targets `{planted, random}` × 2 instances, three replicates for the `random` set: 288 cells [pcc:unverified].
* **Solver.** msolve 0.9.4 (`/usr/bin/msolve`), degrevlex, `-v 2 -t 1`, `ulimit -v` 3,500,000 kB and a 300 s wall cap per call, one process pinned to CPU 15 [pcc:unverified].
* **Host.** AMD Ryzen Threadripper PRO 9975WX (64 hardware threads, 91 GB), shared with other sessions; load average 50 to 88 during the sweep, which ran from 2026-12-14T16:22Z to 17:34Z [pcc:unverified].
* **Receipts.** `results-summary.json` (586,930 bytes, sha256 `351171ec4f968c31b88b646cdc85068271d756b838d8d5b0393583e840035df5`); `cells.csv` (sha256 `d02a12e088deccebe43c551e365bc8f45dc96e00ced82cd922c33a81c5557227`); `cells.jsonl` (433,621 bytes, sha256 `0ab12714a4d4fe3c0513e67b89d58870e86d4c445a3dc69ce82b992333f58b64`, artifacts store); `cells-pilot.jsonl` (201,551 bytes, sha256 `0385cb08cb68035b9b3905ce29cc8965e66cbc67ba260b322a61f159626b65e3`, artifacts store); `rerun/results-summary.json` (sha256 `d82a378f2220b4bd08732b7a3a31a5ea0e7cf036ffd6e6f684950e1750efb8e2`); `lean/PresentationWall.lean` (sha256 `9a9a9d25db2dde4ef3e5576b9aefa7ae2159a6a73fe445ad92b34150377e97fc`).
* **Sources checked** (`research-kb`, 2026-12-14; `ecdb-local` was unreachable all session, ECONNREFUSED, so no ecdb curve fact was used):

| source_id | repo:path |
| --- | --- |
| `source:601058f8defc3b0c82b523447ce8819c` | `crypto:docs/ic/factor-base-encyclopedia/README.md` |
| `source:0ac2e5271a2e8868d253203f0f6976ab` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-pkm-tower-algebraic-oracle.yaml` |
| `source:c966bcfca1442a6d9f79f8e48e69b181` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-digit-presentation-solving-degree.yaml` |
| `source:13c233fff93bab742d135ed6c12bb7b6` | `crypto:research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md` |
| `source:bd62ec4bc276ee37594ec3a299600b09` | `crypto:papers/ecdlp-index-calculus-program/sections/prime.tex` |
| `source:519ade06afb63637fe1b578cedd7d96b` | `crypto-autoresearcher:ledger/questions/RQ-EQIC-8cb959.yaml` |
| `source:26e3dcc1ae1841714f9e6554bcb1cd544` | `crypto-autoresearcher:ledger/hypotheses/H-ECDLP-30a2a1.yaml` |
| `source:db42901ddbb9199ca1c3b9b128f1c2f0` | `crypto:docs/status/IC_STATUS_REPORT_20261031.md` |
| `source:45eeea39e7a2cc440858b659d93c8c76` | `crypto-autoresearcher:knowledge/open-problems/KN-OPEN-8f3d27.md` |
| `source:abae5c25dda31ef721a7d9e56490c7c3` | `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-split-graph-secant-presentation.yaml` |

`IC_STATUS_REPORT_20261031` §3.1 records the coset / low-x / low-digit / random base comparison (A13) as "Sage/Python/C; native rerun required" [pcc:unverified]. This Rust instrument is that native rerun, crossed with the presentation axis.

## 5. What was measured

Two widths appear below. The **receipt width** of a cell is the value in `results-summary.json`: the largest column count over every Gröbner computation msolve ran for that cell. The retained logs show that msolve 0.9.4 restarts F4 for its rational parametrisation - up to 11 computations in one cell - with the same solving degree and different matrices, and that the 300 s cap can cut that sequence short. The **first-basis width** is the largest column count of the first computation, the Gröbner basis of the input system itself; it is reproducible at fixed input (replay and re-run below) and is the quantity the structure comparison uses. The solving degree is the same in every computation of a cell. All of this is read from the receipts by the crate's `report` subcommand; nothing in §5-§7 is typed by hand [pcc:unverified].

### 5.1 Controls

- rows: **288**; status: `ok` 272, `timeout` 8, `not_constructed` 8, other 0 [pcc:unverified]
- exact oracle against msolve's closure count, solved cells: `agree` 272, `disagree` 0, other 0 [pcc:unverified]
- cost-censored rows with the first Gröbner computation complete: 5; of those, msolve's `degree of ideal` (read from the retained log) equals the oracle's closure count in 4, differs in 0, is absent in 1 [pcc:unverified]
- presentation-equivalence control (`dense` and `qrs` describe the same set): 272/272 pass [pcc:unverified]
- on-curve control: 272/272 pass [pcc:unverified]
- planted decomposition found by the exact oracle: 129/129 planted solved cells [pcc:unverified]
- planted (satisfiable) against random (unsatisfiable) targets, same base, same system shape, both rows exact: m = 2: identical `D` in 68/68, identical `D` and width in 68/68; m = 3: identical `D` in 62/65, identical `D` and width in 1/65 [pcc:unverified]
- msolve ran more than one Gröbner computation (its rational parametrisation restarts F4) in 67/280 cells with a retained log, and at least one computation was cut off by the cap in 7/280; the receipt's `macaulay_width` is the maximum over the computations that completed, the first computation's width is reproducible [pcc:unverified]
- instance 1 (p = 786433) against instance 2 (p = 5767169), same `(m, N, set, presentation, target, replicate)` with both rows exact: identical `D` in 130/133 pairs; differing: p786433-m3-N8-kernel-qrs-planted-r0: 6 vs 5, p786433-m3-N8-random-qrs-planted-r0: 6 vs 5, p786433-m3-N8-random-qrs-planted-r1: 6 vs 5 [pcc:unverified]

### 5.2 Censored cells (audit from the retained msolve logs)

| cell | status | phase (audit from the retained log) | Gröbner computations completed / started | D | width | cols | first-basis cols | F4 round lines | msolve elapsed s (first computation) | oracle rational / closure | reason |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `p786433-m2-N4-random-dense-planted-r1` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p786433-m2-N4-random-qrs-planted-r1` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p786433-m3-N4-random-dense-planted-r1` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p786433-m3-N4-random-qrs-planted-r1` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p786433-m3-N16-random-qrs-planted-r2` | timeout | first Gröbner computation complete; msolve killed later in its parametrisation (cost censored, degree exact; the row itself flags a lower bound, the retained log overrules it) | 10 / 11 | 6 | 13495 | 13342 | 13460 | 280 | 33.83 | 21 / 61 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |
| `p5767169-m2-N4-kernel-dense-planted-r0` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p5767169-m2-N4-kernel-qrs-planted-r0` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p5767169-m3-N4-kernel-dense-planted-r0` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p5767169-m3-N4-kernel-qrs-planted-r0` | not_constructed | no system constructed | — | — | — | — | — | — | — | — | the base has 0 of 4 abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists |
| `p5767169-m3-N16-flat-qrs-planted-r0` | timeout | first Gröbner computation complete; msolve killed later in its parametrisation (cost censored, degree exact; the row itself flags a lower bound, the retained log overrules it) | 2 / 3 | 6 | 13460 | 13200 | 13460 | 72 | 211.03 | 61 / 61 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |
| `p5767169-m3-N16-kernel-qrs-planted-r0` | timeout | first Gröbner computation complete; msolve killed later in its parametrisation (cost censored, degree exact; the row itself flags a lower bound, the retained log overrules it) | 1 / 2 | 6 | 18685 | 18685 | 13701 | 47 | 31.01 | 6 / 6 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |
| `p5767169-m3-N16-kernel-qrs-random-r0` | timeout | msolve killed inside the first Gröbner computation (lower bound) | 0 / 1 | ≥6 | ≥13701 | ≥13355 | — | 19 | — | 0 / 0 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |
| `p5767169-m3-N16-random-dense-planted-r0` | timeout | first Gröbner computation complete; msolve killed later in its parametrisation (cost censored, degree exact; the row itself flags a lower bound, the retained log overrules it) | 1 / 1 | 20 | 4879 | 4568 | 4879 | 71 | 210.28 | 25 / 61 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |
| `p5767169-m3-N16-random-qrs-planted-r0` | timeout | first Gröbner computation complete; msolve killed later in its parametrisation (cost censored, degree exact; the row itself flags a lower bound, the retained log overrules it) | 1 / 2 | 6 | 13460 | 13200 | 13460 | 46 | 117.61 | 25 / 61 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |
| `p5767169-m3-N16-random-qrs-planted-r1` | timeout | msolve killed inside the first Gröbner computation (lower bound) | 0 / 1 | ≥6 | ≥12541 | ≥12541 | — | 17 | — | 6 / 6 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |
| `p5767169-m3-N16-random-qrs-planted-r2` | timeout | msolve killed inside the first Gröbner computation (lower bound) | 0 / 1 | ≥6 | ≥13701 | ≥13355 | — | 19 | — | 6 / 6 | msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep) |

### 5.3 Replay against the pilot run

- cells solved in both runs: **135**; identical solving degree: **135/135**; identical Macaulay width: **135/135**; identical max columns: **135/135**; rows differing in any of the three: **0**; identical system input (`input_sha256`) in **135/135** [pcc:unverified]

### 5.4 Censor-audit re-run

- censor-audit re-run of 8 censored msolve cells under the same caps (300 s wall, 3.5 GB address space, one thread): 5 exited 0; on the identical input (`input_sha256` equal in every row) the re-run's solving degree equals the first sweep's reached degree in 8/8; where both runs completed the first Gröbner computation its max columns are identical in 5/5; and 5/8 cells completed more of msolve's restarted computations than the first sweep (those later computations are what the cap cut off) [pcc:unverified].

| cell | first sweep (audit) | re-run | same system input | first sweep: D / first-basis cols / computations completed | re-run: D / first-basis cols / computations completed | first sweep elapsed s (completed computations) | re-run elapsed s (all computations) |
| --- | --- | --- | --- | ---: | --- | --- | ---: |
| `p786433-m3-N16-random-qrs-planted-r2` | timeout (first computation complete) | timeout (first computation complete) | yes | 6 / 13460 / 10 | 6 / 13460 / 4 | 288.60 | 282.74 |
| `p5767169-m3-N16-flat-qrs-planted-r0` | timeout (first computation complete) | timeout (first computation complete) | yes | 6 / 13460 / 2 | 6 / 13460 / 4 | 282.01 | 255.94 |
| `p5767169-m3-N16-kernel-qrs-planted-r0` | timeout (first computation complete) | ok (first computation complete) | yes | 6 / 13701 / 1 | 6 / 13701 / 2 | 31.01 | 261.98 |
| `p5767169-m3-N16-kernel-qrs-random-r0` | timeout (lower bound) | ok (first computation complete) | yes | 6 / — / 0 | 6 / 13701 / 1 | — | 64.69 |
| `p5767169-m3-N16-random-dense-planted-r0` | timeout (first computation complete) | ok (first computation complete) | yes | 20 / 4879 / 1 | 20 / 4879 / 2 | 210.28 | 1.22 |
| `p5767169-m3-N16-random-qrs-planted-r0` | timeout (first computation complete) | timeout (first computation complete) | yes | 6 / 13460 / 1 | 6 / 13460 / 5 | 117.61 | 240.57 |
| `p5767169-m3-N16-random-qrs-planted-r1` | timeout (lower bound) | ok (first computation complete) | yes | 6 / — / 0 | 6 / 13701 / 2 | — | 231.35 |
| `p5767169-m3-N16-random-qrs-planted-r2` | timeout (lower bound) | ok (first computation complete) | yes | 6 / — / 0 | 6 / 13701 / 2 | — | 232.59 |

## 6. Results

### 6.1 p = 786433, planted targets

`†` first Gröbner computation complete, msolve cost censored (audit); `+` killed inside the first computation, lower bound. Medians over the replicates with an exact degree. `width` and `cols` are the receipt values, the maxima over every Gröbner computation msolve ran for the cell.

| m | \|V\| | presentation | vars | eqs | max deg | D `kummer` | D `flat` | D `kernel` | D `random` | width `kummer` | width `flat` | width `kernel` | width `random` | cols `kummer` | cols `flat` | cols `kernel` | cols `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 2 | 3 | 4 | 6 | 6 | 6 | 6 | 21 | 21 | 21 | 21 | 15 | 15 | 15 | 15 |
| 2 | 4 | `qrs` | 4 | 5 | 4 | 4 | 4 | 4 | 4 | 37 | 42 | 42 | 42 | 37 | 42 | 42 | 42 |
| 2 | 8 | `dense` | 2 | 3 | 8 | 10 | 10 | 10 | 10 | 45 | 45 | 45 | 45 | 39 | 39 | 39 | 39 |
| 2 | 8 | `qrs` | 6 | 7 | 4 | 4 | 4 | 4 | 4 | 126 | 141 | 141 | 141 | 126 | 141 | 141 | 141 |
| 2 | 16 | `dense` | 2 | 3 | 16 | 18 | 18 | 18 | 18 | 93 | 93 | 93 | 93 | 87 | 87 | 87 | 87 |
| 2 | 16 | `qrs` | 8 | 9 | 4 | 4 | 5 | 5 | 5 | 276 | 369 | 369 | 369 | 271 | 369 | 369 | 369 |
| 3 | 4 | `dense` | 4 | 5 | 4 | 7 | 7 | 7 | 7 | 199 | 202 | 202 | 211 | 199 | 202 | 202 | 211 |
| 3 | 4 | `qrs` | 7 | 8 | 4 | 5 | 5 | 5 | 5 | 435 | 473 | 473 | 518 | 435 | 473 | 473 | 518 |
| 3 | 8 | `dense` | 4 | 5 | 8 | 12 | 12 | 12 | 12 | 1086 | 1287 | 1287 | 1287 | 1086 | 1287 | 1287 | 1287 |
| 3 | 8 | `qrs` | 10 | 11 | 4 | 6 | 6 | 6 | 6 | 3793 | 4672 | 4672 | 4672 | 3793 | 4672 | 4672 | 4672 |
| 3 | 16 | `dense` | 4 | 5 | 16 | 20 | 20 | 20 | 20 | 8449 | 20349 | 20349 | 20349 | 8449 | 20349 | 20349 | 20349 |
| 3 | 16 | `qrs` | 13 | 14 | 4 | 6 | 6 | 6 | 6† | 17314 | 18685 | 18685 | 18685† | 17314 | 18685 | 18685 | 18685† |

#### p = 786433, planted targets: the first Gröbner computation (reproducible width), the number of Gröbner computations and their summed time

| m | \|V\| | presentation | first-basis cols `kummer` | first-basis cols `flat` | first-basis cols `kernel` | first-basis cols `random` | Gröbner computations started `kummer` | Gröbner computations started `flat` | Gröbner computations started `kernel` | Gröbner computations started `random` | summed msolve s `kummer` | summed msolve s `flat` | summed msolve s `kernel` | summed msolve s `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 21 | 21 | 21 | 21 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 4 | `qrs` | 37 | 42 | 42 | 42 | 2 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 8 | `dense` | 45 | 45 | 45 | 45 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 8 | `qrs` | 126 | 141 | 141 | 141 | 2 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `dense` | 93 | 93 | 93 | 93 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `qrs` | 276 | 369 | 369 | 369 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 4 | `dense` | 152 | 202 | 202 | 202 | 2 | 2 | 2 | 2 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 4 | `qrs` | 372 | 372 | 372 | 372 | 5 | 5 | 5 | 5 | 0.00 | 0.01 | 0.01 | 0.01 |
| 3 | 8 | `dense` | 1086 | 1012 | 1012 | 1012 | 2 | 2 | 2 | 2 | 0.05 | 0.10 | 0.05 | 0.07 |
| 3 | 8 | `qrs` | 2935 | 3147 | 3147 | 3147 | 6 | 2 | 2 | 2 | 1.21 | 0.95 | 1.11 | 1.09 |
| 3 | 16 | `dense` | 4816 | 4816 | 4816 | 4816 | 2 | 2 | 2 | 2 | 3.29 | 1.21 | 1.12 | 2.41 |
| 3 | 16 | `qrs` | 12856 | 13701 | 13701 | 13701 | 2 | 2 | 2 | 2 | 57.04 | 155.89 | 151.08 | 245.45 |

#### p = 786433, planted targets: the decisive contrast

| m | \|V\| | D `kummer-qrs` | D `random-qrs` | ΔD (random vs kummer) | width `kummer-qrs` | width `random-qrs` | width ratio random/kummer | first-basis cols `kummer-qrs` | first-basis cols `random-qrs` | first-basis ratio random/kummer |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 4 | 4 | 0 (+0.0%) | 37 | 42 | 1.14 | 37 | 42 | 1.14 |
| 2 | 8 | 4 | 4 | 0 (+0.0%) | 126 | 141 | 1.12 | 126 | 141 | 1.12 |
| 2 | 16 | 4 | 5 | 1 (+25.0%) | 276 | 369 | 1.34 | 276 | 369 | 1.34 |
| 3 | 4 | 5 | 5 | 0 (+0.0%) | 435 | 518 | 1.19 | 372 | 372 | 1.00 |
| 3 | 8 | 6 | 6 | 0 (+0.0%) | 3793 | 4672 | 1.23 | 2935 | 3147 | 1.07 |
| 3 | 16 | 6 | 6 | 0 (+0.0%) | 17314 | 18685 | 1.08 | 12856 | 13701 | 1.07 |

#### p = 786433, planted targets: degree against msolve cost

| m | \|V\| | set | dense D | qrs D | dense msolve s | qrs msolve s | dense cpu s | qrs cpu s | dense first-basis cols | qrs first-basis cols |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `kummer` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 37 |
| 2 | 4 | `flat` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 4 | `kernel` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 4 | `random` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 8 | `kummer` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 126 |
| 2 | 8 | `flat` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `kernel` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `random` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 16 | `kummer` | 18 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 276 |
| 2 | 16 | `flat` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `kernel` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `random` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 3 | 4 | `kummer` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 152 | 372 |
| 3 | 4 | `flat` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 202 | 372 |
| 3 | 4 | `kernel` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 202 | 372 |
| 3 | 4 | `random` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 202 | 372 |
| 3 | 8 | `kummer` | 12 | 6 | 0.02 | 0.09 | 0.02 | 0.08 | 1086 | 2935 |
| 3 | 8 | `flat` | 12 | 6 | 0.05 | 0.18 | 0.05 | 0.18 | 1012 | 3147 |
| 3 | 8 | `kernel` | 12 | 6 | 0.02 | 0.16 | 0.02 | 0.16 | 1012 | 3147 |
| 3 | 8 | `random` | 12 | 6 | 0.03 | 0.18 | 0.02 | 0.16 | 1012 | 3147 |
| 3 | 16 | `kummer` | 20 | 6 | 1.45 | 12.43 | 0.72 | 7.21 | 4816 | 12856 |
| 3 | 16 | `flat` | 20 | 6 | 0.50 | 27.25 | 0.49 | 27.03 | 4816 | 13701 |
| 3 | 16 | `kernel` | 20 | 6 | 0.49 | 57.72 | 0.48 | 36.12 | 4816 | 13701 |
| 3 | 16 | `random` | 20 | 6 | 1.12 | 52.34 | 0.56 | 33.94 | 4816 | 13701 |

### 6.2 p = 786433, random targets

`†` first Gröbner computation complete, msolve cost censored (audit); `+` killed inside the first computation, lower bound. Medians over the replicates with an exact degree. `width` and `cols` are the receipt values, the maxima over every Gröbner computation msolve ran for the cell.

| m | \|V\| | presentation | vars | eqs | max deg | D `kummer` | D `flat` | D `kernel` | D `random` | width `kummer` | width `flat` | width `kernel` | width `random` | cols `kummer` | cols `flat` | cols `kernel` | cols `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 2 | 3 | 4 | 6 | 6 | 6 | 6 | 21 | 21 | 21 | 21 | 15 | 15 | 15 | 15 |
| 2 | 4 | `qrs` | 4 | 5 | 4 | 4 | 4 | 4 | 4 | 37 | 42 | 42 | 42 | 37 | 42 | 42 | 42 |
| 2 | 8 | `dense` | 2 | 3 | 8 | 10 | 10 | 10 | 10 | 45 | 45 | 45 | 45 | 39 | 39 | 39 | 39 |
| 2 | 8 | `qrs` | 6 | 7 | 4 | 4 | 4 | 4 | 4 | 126 | 141 | 141 | 141 | 126 | 141 | 141 | 141 |
| 2 | 16 | `dense` | 2 | 3 | 16 | 18 | 18 | 18 | 18 | 93 | 93 | 93 | 93 | 87 | 87 | 87 | 87 |
| 2 | 16 | `qrs` | 8 | 9 | 4 | 4 | 5 | 5 | 5 | 276 | 369 | 369 | 369 | 271 | 369 | 369 | 369 |
| 3 | 4 | `dense` | 4 | 5 | 4 | 7 | 7 | 7 | 7 | 151 | 184 | 184 | 184 | 151 | 184 | 184 | 184 |
| 3 | 4 | `qrs` | 7 | 8 | 4 | 5 | 5 | 5 | 5 | 368 | 370 | 370 | 370 | 368 | 370 | 370 | 370 |
| 3 | 8 | `dense` | 4 | 5 | 8 | 12 | 12 | 12 | 12 | 1012 | 1012 | 1012 | 1012 | 1012 | 1012 | 1012 | 1012 |
| 3 | 8 | `qrs` | 10 | 11 | 4 | 6 | 6 | 6 | 6 | 3075 | 3147 | 3147 | 3147 | 3075 | 3147 | 3147 | 3147 |
| 3 | 16 | `dense` | 4 | 5 | 16 | 20 | 20 | 20 | 20 | 4816 | 4816 | 4816 | 4816 | 4816 | 4816 | 4816 | 4816 |
| 3 | 16 | `qrs` | 13 | 14 | 4 | 6 | 6 | 6 | 6 | 12856 | 13701 | 13701 | 13701 | 12856 | 13355 | 13355 | 13355 |

#### p = 786433, random targets: the first Gröbner computation (reproducible width), the number of Gröbner computations and their summed time

| m | \|V\| | presentation | first-basis cols `kummer` | first-basis cols `flat` | first-basis cols `kernel` | first-basis cols `random` | Gröbner computations started `kummer` | Gröbner computations started `flat` | Gröbner computations started `kernel` | Gröbner computations started `random` | summed msolve s `kummer` | summed msolve s `flat` | summed msolve s `kernel` | summed msolve s `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 21 | 21 | 21 | 21 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 4 | `qrs` | 37 | 42 | 42 | 42 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 8 | `dense` | 45 | 45 | 45 | 45 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 8 | `qrs` | 126 | 141 | 141 | 141 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `dense` | 93 | 93 | 93 | 93 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `qrs` | 276 | 369 | 369 | 369 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 4 | `dense` | 151 | 184 | 184 | 184 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 4 | `qrs` | 368 | 370 | 370 | 370 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 8 | `dense` | 1012 | 1012 | 1012 | 1012 | 1 | 1 | 1 | 1 | 0.02 | 0.02 | 0.02 | 0.02 |
| 3 | 8 | `qrs` | 3075 | 3147 | 3147 | 3147 | 1 | 1 | 1 | 1 | 0.17 | 0.16 | 0.64 | 0.23 |
| 3 | 16 | `dense` | 4816 | 4816 | 4816 | 4816 | 1 | 1 | 1 | 1 | 1.15 | 0.93 | 0.42 | 1.12 |
| 3 | 16 | `qrs` | 12856 | 13701 | 13701 | 13701 | 1 | 1 | 1 | 1 | 8.48 | 39.21 | 40.03 | 51.81 |

#### p = 786433, random targets: the decisive contrast

| m | \|V\| | D `kummer-qrs` | D `random-qrs` | ΔD (random vs kummer) | width `kummer-qrs` | width `random-qrs` | width ratio random/kummer | first-basis cols `kummer-qrs` | first-basis cols `random-qrs` | first-basis ratio random/kummer |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 4 | 4 | 0 (+0.0%) | 37 | 42 | 1.14 | 37 | 42 | 1.14 |
| 2 | 8 | 4 | 4 | 0 (+0.0%) | 126 | 141 | 1.12 | 126 | 141 | 1.12 |
| 2 | 16 | 4 | 5 | 1 (+25.0%) | 276 | 369 | 1.34 | 276 | 369 | 1.34 |
| 3 | 4 | 5 | 5 | 0 (+0.0%) | 368 | 370 | 1.01 | 368 | 370 | 1.01 |
| 3 | 8 | 6 | 6 | 0 (+0.0%) | 3075 | 3147 | 1.02 | 3075 | 3147 | 1.02 |
| 3 | 16 | 6 | 6 | 0 (+0.0%) | 12856 | 13701 | 1.07 | 12856 | 13701 | 1.07 |

#### p = 786433, random targets: degree against msolve cost

| m | \|V\| | set | dense D | qrs D | dense msolve s | qrs msolve s | dense cpu s | qrs cpu s | dense first-basis cols | qrs first-basis cols |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `kummer` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 37 |
| 2 | 4 | `flat` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 4 | `kernel` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 4 | `random` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 8 | `kummer` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 126 |
| 2 | 8 | `flat` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `kernel` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `random` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 16 | `kummer` | 18 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 276 |
| 2 | 16 | `flat` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `kernel` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `random` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 3 | 4 | `kummer` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 151 | 368 |
| 3 | 4 | `flat` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 184 | 370 |
| 3 | 4 | `kernel` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 184 | 370 |
| 3 | 4 | `random` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 184 | 370 |
| 3 | 8 | `kummer` | 12 | 6 | 0.02 | 0.17 | 0.02 | 0.17 | 1012 | 3075 |
| 3 | 8 | `flat` | 12 | 6 | 0.02 | 0.16 | 0.02 | 0.16 | 1012 | 3147 |
| 3 | 8 | `kernel` | 12 | 6 | 0.02 | 0.64 | 0.02 | 0.29 | 1012 | 3147 |
| 3 | 8 | `random` | 12 | 6 | 0.02 | 0.23 | 0.02 | 0.23 | 1012 | 3147 |
| 3 | 16 | `kummer` | 20 | 6 | 1.15 | 8.48 | 0.56 | 7.20 | 4816 | 12856 |
| 3 | 16 | `flat` | 20 | 6 | 0.93 | 39.21 | 0.93 | 29.56 | 4816 | 13701 |
| 3 | 16 | `kernel` | 20 | 6 | 0.42 | 40.03 | 0.42 | 37.11 | 4816 | 13701 |
| 3 | 16 | `random` | 20 | 6 | 1.12 | 51.81 | 0.57 | 29.63 | 4816 | 13701 |

### 6.3 p = 5767169, planted targets

`†` first Gröbner computation complete, msolve cost censored (audit); `+` killed inside the first computation, lower bound. Medians over the replicates with an exact degree. `width` and `cols` are the receipt values, the maxima over every Gröbner computation msolve ran for the cell.

| m | \|V\| | presentation | vars | eqs | max deg | D `kummer` | D `flat` | D `kernel` | D `random` | width `kummer` | width `flat` | width `kernel` | width `random` | cols `kummer` | cols `flat` | cols `kernel` | cols `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 2 | 3 | 4 | 6 | 6 | — | 6 | 21 | 21 | — | 21 | 15 | 15 | — | 15 |
| 2 | 4 | `qrs` | 4 | 5 | 4 | 4 | 4 | — | 4 | 37 | 42 | — | 42 | 37 | 42 | — | 42 |
| 2 | 8 | `dense` | 2 | 3 | 8 | 10 | 10 | 10 | 10 | 45 | 45 | 45 | 45 | 39 | 39 | 39 | 39 |
| 2 | 8 | `qrs` | 6 | 7 | 4 | 4 | 4 | 4 | 4 | 126 | 141 | 141 | 141 | 126 | 141 | 141 | 141 |
| 2 | 16 | `dense` | 2 | 3 | 16 | 18 | 18 | 18 | 18 | 93 | 93 | 93 | 93 | 87 | 87 | 87 | 87 |
| 2 | 16 | `qrs` | 8 | 9 | 4 | 4 | 5 | 5 | 5 | 276 | 369 | 369 | 369 | 271 | 369 | 369 | 369 |
| 3 | 4 | `dense` | 4 | 5 | 4 | 7 | 7 | — | 7 | 199 | 202 | — | 202 | 199 | 202 | — | 202 |
| 3 | 4 | `qrs` | 7 | 8 | 4 | 5 | 5 | — | 5 | 435 | 473 | — | 473 | 435 | 473 | — | 473 |
| 3 | 8 | `dense` | 4 | 5 | 8 | 12 | 12 | 12 | 12 | 1012 | 1287 | 1287 | 1287 | 1012 | 1287 | 1287 | 1287 |
| 3 | 8 | `qrs` | 10 | 11 | 4 | 6 | 6 | 5 | 5 | 3850 | 4672 | 2391 | 2391 | 3850 | 4672 | 1937 | 1937 |
| 3 | 16 | `dense` | 4 | 5 | 16 | 20 | 20 | 20 | 20† | 8449 | 20349 | 20349 | 20349† | 8449 | 20349 | 20349 | 20349† |
| 3 | 16 | `qrs` | 13 | 14 | 4 | 6 | 6† | 6† | 6† | 17314 | 13460† | 18685† | 13460† | 17314 | 13200† | 18685† | 13200† |

#### p = 5767169, planted targets: the first Gröbner computation (reproducible width), the number of Gröbner computations and their summed time

| m | \|V\| | presentation | first-basis cols `kummer` | first-basis cols `flat` | first-basis cols `kernel` | first-basis cols `random` | Gröbner computations started `kummer` | Gröbner computations started `flat` | Gröbner computations started `kernel` | Gröbner computations started `random` | summed msolve s `kummer` | summed msolve s `flat` | summed msolve s `kernel` | summed msolve s `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 21 | 21 | — | 21 | 1 | 1 | — | 1 | 0.00 | 0.00 | — | 0.00 |
| 2 | 4 | `qrs` | 37 | 42 | — | 42 | 1 | 1 | — | 1 | 0.00 | 0.06 | — | 0.00 |
| 2 | 8 | `dense` | 45 | 45 | 45 | 45 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 8 | `qrs` | 126 | 141 | 141 | 141 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `dense` | 93 | 93 | 93 | 93 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `qrs` | 276 | 369 | 369 | 369 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.01 | 0.00 |
| 3 | 4 | `dense` | 152 | 202 | — | 202 | 2 | 2 | — | 2 | 0.00 | 0.00 | — | 0.00 |
| 3 | 4 | `qrs` | 372 | 372 | — | 372 | 5 | 5 | — | 5 | 0.01 | 0.01 | — | 0.01 |
| 3 | 8 | `dense` | 1012 | 1012 | 1086 | 1086 | 2 | 2 | 2 | 2 | 0.10 | 0.07 | 0.09 | 0.07 |
| 3 | 8 | `qrs` | 3075 | 3147 | 1924 | 1924 | 2 | 2 | 12 | 12 | 0.76 | 0.96 | 2.02 | 1.93 |
| 3 | 16 | `dense` | 4816 | 4879 | 4816 | 4816 | 2 | 2 | 2 | 2 | 1.07 | 1.46 | 1.09 | 1.50 |
| 3 | 16 | `qrs` | 12856 | 13460 | 13701 | 13460 | 2 | 3 | 2 | 2 | 39.36 | 282.01 | 31.01 | 117.61 |

#### p = 5767169, planted targets: the decisive contrast

| m | \|V\| | D `kummer-qrs` | D `random-qrs` | ΔD (random vs kummer) | width `kummer-qrs` | width `random-qrs` | width ratio random/kummer | first-basis cols `kummer-qrs` | first-basis cols `random-qrs` | first-basis ratio random/kummer |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 4 | 4 | 0 (+0.0%) | 37 | 42 | 1.14 | 37 | 42 | 1.14 |
| 2 | 8 | 4 | 4 | 0 (+0.0%) | 126 | 141 | 1.12 | 126 | 141 | 1.12 |
| 2 | 16 | 4 | 5 | 1 (+25.0%) | 276 | 369 | 1.34 | 276 | 369 | 1.34 |
| 3 | 4 | 5 | 5 | 0 (+0.0%) | 435 | 473 | 1.09 | 372 | 372 | 1.00 |
| 3 | 8 | 6 | 5 | -1 (-16.7%) | 3850 | 2391 | 0.62 | 3075 | 1924 | 0.63 |
| 3 | 16 | 6 | 6 | 0 (+0.0%) | 17314 | 13460 | 0.78 | 12856 | 13460 | 1.05 |

#### p = 5767169, planted targets: degree against msolve cost

| m | \|V\| | set | dense D | qrs D | dense msolve s | qrs msolve s | dense cpu s | qrs cpu s | dense first-basis cols | qrs first-basis cols |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `kummer` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 37 |
| 2 | 4 | `flat` | 6 | 4 | 0.00 | 0.06 | 0.00 | 0.02 | 21 | 42 |
| 2 | 4 | `random` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 8 | `kummer` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 126 |
| 2 | 8 | `flat` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `kernel` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `random` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 16 | `kummer` | 18 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 276 |
| 2 | 16 | `flat` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `kernel` | 18 | 5 | 0.00 | 0.01 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `random` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 3 | 4 | `kummer` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 152 | 372 |
| 3 | 4 | `flat` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 202 | 372 |
| 3 | 4 | `random` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 202 | 372 |
| 3 | 8 | `kummer` | 12 | 6 | 0.04 | 0.20 | 0.04 | 0.19 | 1012 | 3075 |
| 3 | 8 | `flat` | 12 | 6 | 0.03 | 0.22 | 0.03 | 0.21 | 1012 | 3147 |
| 3 | 8 | `kernel` | 12 | 5 | 0.03 | 0.18 | 0.03 | 0.18 | 1086 | 1924 |
| 3 | 8 | `random` | 12 | 5 | 0.03 | 0.17 | 0.03 | 0.17 | 1086 | 1924 |
| 3 | 16 | `kummer` | 20 | 6 | 0.46 | 8.39 | 0.46 | 8.16 | 4816 | 12856 |
| 3 | 16 | `flat` | 20 | 6 | 0.58 | — | 0.58 | — | 4879 | 13460 |
| 3 | 16 | `kernel` | 20 | 6 | 0.47 | — | 0.46 | — | 4816 | 13701 |
| 3 | 16 | `random` | 20 | 6 | 0.73 | — | 0.53 | — | 4816 | 13460 |

### 6.4 p = 5767169, random targets

`†` first Gröbner computation complete, msolve cost censored (audit); `+` killed inside the first computation, lower bound. Medians over the replicates with an exact degree. `width` and `cols` are the receipt values, the maxima over every Gröbner computation msolve ran for the cell.

| m | \|V\| | presentation | vars | eqs | max deg | D `kummer` | D `flat` | D `kernel` | D `random` | width `kummer` | width `flat` | width `kernel` | width `random` | cols `kummer` | cols `flat` | cols `kernel` | cols `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 2 | 3 | 4 | 6 | 6 | 6 | 6 | 21 | 21 | 21 | 21 | 15 | 15 | 15 | 15 |
| 2 | 4 | `qrs` | 4 | 5 | 4 | 4 | 4 | 4 | 4 | 37 | 42 | 42 | 42 | 37 | 42 | 42 | 42 |
| 2 | 8 | `dense` | 2 | 3 | 8 | 10 | 10 | 10 | 10 | 45 | 45 | 45 | 45 | 39 | 39 | 39 | 39 |
| 2 | 8 | `qrs` | 6 | 7 | 4 | 4 | 4 | 4 | 4 | 126 | 141 | 141 | 141 | 126 | 141 | 141 | 141 |
| 2 | 16 | `dense` | 2 | 3 | 16 | 18 | 18 | 18 | 18 | 93 | 93 | 93 | 93 | 87 | 87 | 87 | 87 |
| 2 | 16 | `qrs` | 8 | 9 | 4 | 4 | 5 | 5 | 5 | 276 | 369 | 369 | 369 | 271 | 369 | 369 | 369 |
| 3 | 4 | `dense` | 4 | 5 | 4 | 7 | 7 | 7 | 7 | 151 | 184 | 184 | 184 | 151 | 184 | 184 | 184 |
| 3 | 4 | `qrs` | 7 | 8 | 4 | 5 | 5 | 5 | 5 | 368 | 370 | 370 | 370 | 368 | 370 | 370 | 370 |
| 3 | 8 | `dense` | 4 | 5 | 8 | 12 | 12 | 12 | 12 | 1012 | 1012 | 1012 | 1012 | 1012 | 1012 | 1012 | 1012 |
| 3 | 8 | `qrs` | 10 | 11 | 4 | 6 | 6 | 6 | 6 | 3075 | 3147 | 3147 | 3147 | 3075 | 3147 | 3147 | 3147 |
| 3 | 16 | `dense` | 4 | 5 | 16 | 20 | 20 | 20 | 20 | 4816 | 4816 | 4816 | 4816 | 4816 | 4816 | 4816 | 4816 |
| 3 | 16 | `qrs` | 13 | 14 | 4 | 6 | 6 | ≥6+ | 6 | 12856 | 13701 | ≥13701+ | 13701 | 12856 | 13355 | ≥13355+ | 13355 |

#### p = 5767169, random targets: the first Gröbner computation (reproducible width), the number of Gröbner computations and their summed time

| m | \|V\| | presentation | first-basis cols `kummer` | first-basis cols `flat` | first-basis cols `kernel` | first-basis cols `random` | Gröbner computations started `kummer` | Gröbner computations started `flat` | Gröbner computations started `kernel` | Gröbner computations started `random` | summed msolve s `kummer` | summed msolve s `flat` | summed msolve s `kernel` | summed msolve s `random` |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `dense` | 21 | 21 | 21 | 21 | 1 | 1 | 1 | 1 | 0.00 | 0.05 | 0.00 | 0.00 |
| 2 | 4 | `qrs` | 37 | 42 | 42 | 42 | 1 | 1 | 1 | 1 | 0.00 | 0.02 | 0.00 | 0.00 |
| 2 | 8 | `dense` | 45 | 45 | 45 | 45 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 8 | `qrs` | 126 | 141 | 141 | 141 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `dense` | 93 | 93 | 93 | 93 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 2 | 16 | `qrs` | 276 | 369 | 369 | 369 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 4 | `dense` | 151 | 184 | 184 | 184 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 4 | `qrs` | 368 | 370 | 370 | 370 | 1 | 1 | 1 | 1 | 0.00 | 0.00 | 0.00 | 0.00 |
| 3 | 8 | `dense` | 1012 | 1012 | 1012 | 1012 | 1 | 1 | 1 | 1 | 0.04 | 0.03 | 0.03 | 0.03 |
| 3 | 8 | `qrs` | 3075 | 3147 | 3147 | 3147 | 1 | 1 | 1 | 1 | 0.19 | 0.22 | 0.21 | 0.21 |
| 3 | 16 | `dense` | 4816 | 4816 | 4816 | 4816 | 1 | 1 | 1 | 1 | 0.43 | 0.59 | 0.44 | 0.43 |
| 3 | 16 | `qrs` | 12856 | 13701 | — | 13701 | 1 | 1 | — | 1 | 7.51 | 30.76 | — | 48.42 |

#### p = 5767169, random targets: the decisive contrast

| m | \|V\| | D `kummer-qrs` | D `random-qrs` | ΔD (random vs kummer) | width `kummer-qrs` | width `random-qrs` | width ratio random/kummer | first-basis cols `kummer-qrs` | first-basis cols `random-qrs` | first-basis ratio random/kummer |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 4 | 4 | 0 (+0.0%) | 37 | 42 | 1.14 | 37 | 42 | 1.14 |
| 2 | 8 | 4 | 4 | 0 (+0.0%) | 126 | 141 | 1.12 | 126 | 141 | 1.12 |
| 2 | 16 | 4 | 5 | 1 (+25.0%) | 276 | 369 | 1.34 | 276 | 369 | 1.34 |
| 3 | 4 | 5 | 5 | 0 (+0.0%) | 368 | 370 | 1.01 | 368 | 370 | 1.01 |
| 3 | 8 | 6 | 6 | 0 (+0.0%) | 3075 | 3147 | 1.02 | 3075 | 3147 | 1.02 |
| 3 | 16 | 6 | 6 | 0 (+0.0%) | 12856 | 13701 | 1.07 | 12856 | 13701 | 1.07 |

#### p = 5767169, random targets: degree against msolve cost

| m | \|V\| | set | dense D | qrs D | dense msolve s | qrs msolve s | dense cpu s | qrs cpu s | dense first-basis cols | qrs first-basis cols |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | `kummer` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 37 |
| 2 | 4 | `flat` | 6 | 4 | 0.05 | 0.02 | 0.02 | 0.01 | 21 | 42 |
| 2 | 4 | `kernel` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 4 | `random` | 6 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 21 | 42 |
| 2 | 8 | `kummer` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 126 |
| 2 | 8 | `flat` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `kernel` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 8 | `random` | 10 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 45 | 141 |
| 2 | 16 | `kummer` | 18 | 4 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 276 |
| 2 | 16 | `flat` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `kernel` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 2 | 16 | `random` | 18 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 93 | 369 |
| 3 | 4 | `kummer` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 151 | 368 |
| 3 | 4 | `flat` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 184 | 370 |
| 3 | 4 | `kernel` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 184 | 370 |
| 3 | 4 | `random` | 7 | 5 | 0.00 | 0.00 | 0.00 | 0.00 | 184 | 370 |
| 3 | 8 | `kummer` | 12 | 6 | 0.04 | 0.19 | 0.04 | 0.17 | 1012 | 3075 |
| 3 | 8 | `flat` | 12 | 6 | 0.03 | 0.22 | 0.03 | 0.22 | 1012 | 3147 |
| 3 | 8 | `kernel` | 12 | 6 | 0.03 | 0.21 | 0.03 | 0.21 | 1012 | 3147 |
| 3 | 8 | `random` | 12 | 6 | 0.03 | 0.21 | 0.03 | 0.21 | 1012 | 3147 |
| 3 | 16 | `kummer` | 20 | 6 | 0.43 | 7.51 | 0.42 | 7.33 | 4816 | 12856 |
| 3 | 16 | `flat` | 20 | 6 | 0.59 | 30.76 | 0.57 | 28.19 | 4816 | 13701 |
| 3 | 16 | `kernel` | 20 | ≥6 | 0.44 | — | 0.43 | — | 4816 | — |
| 3 | 16 | `random` | 20 | 6 | 0.43 | 48.42 | 0.42 | 30.68 | 4816 | 13701 |

### 6.5 Set-invariance of each presentation

#### `dense`

| m | \|V\| | quantity | `kummer`: distinct values (exact rows) | `flat`: distinct values (exact rows) | `kernel`: distinct values (exact rows) | `random`: distinct values (exact rows) | verdict |
| ---: | ---: | --- | --- | --- | --- | --- |
| 2 | 4 | D | 6 (4) | 6 (4) | 6 (3) | 6 (11) | identical across the four sets |
| 2 | 4 | first-basis cols | 21 (4) | 21 (4) | 21 (3) | 21 (11) | identical across the four sets |
| 2 | 8 | D | 10 (4) | 10 (4) | 10 (4) | 10 (12) | identical across the four sets |
| 2 | 8 | first-basis cols | 45 (4) | 45 (4) | 45 (4) | 45 (12) | identical across the four sets |
| 2 | 16 | D | 18 (4) | 18 (4) | 18 (4) | 18 (12) | identical across the four sets |
| 2 | 16 | first-basis cols | 93 (4) | 93 (4) | 93 (4) | 93 (12) | identical across the four sets |
| 3 | 4 | D | 7 (4) | 7 (4) | 7 (3) | 7 (11) | identical across the four sets |
| 3 | 4 | first-basis cols | 151, 152 (4) | 184, 202 (4) | 184, 202 (3) | 184, 202 (11) | varies with the set |
| 3 | 8 | D | 12 (4) | 12 (4) | 12 (4) | 12 (12) | identical across the four sets |
| 3 | 8 | first-basis cols | 1012, 1086 (4) | 1012 (4) | 1012, 1086 (4) | 1012, 1086 (12) | varies with the set |
| 3 | 16 | D | 20 (4) | 20 (4) | 20 (4) | 20 (12) | identical across the four sets |
| 3 | 16 | first-basis cols | 4816 (4) | 4816, 4879 (4) | 4816 (4) | 4816, 4879 (12) | varies with the set |

#### `qrs`

| m | \|V\| | quantity | `kummer`: distinct values (exact rows) | `flat`: distinct values (exact rows) | `kernel`: distinct values (exact rows) | `random`: distinct values (exact rows) | verdict |
| ---: | ---: | --- | --- | --- | --- | --- |
| 2 | 4 | D | 4 (4) | 4 (4) | 4 (3) | 4 (11) | identical across the four sets |
| 2 | 4 | first-basis cols | 37 (4) | 42 (4) | 42 (3) | 42 (11) | varies with the set |
| 2 | 8 | D | 4 (4) | 4 (4) | 4 (4) | 4 (12) | identical across the four sets |
| 2 | 8 | first-basis cols | 126 (4) | 141 (4) | 141 (4) | 141 (12) | varies with the set |
| 2 | 16 | D | 4 (4) | 5 (4) | 5 (4) | 5 (12) | varies with the set |
| 2 | 16 | first-basis cols | 276 (4) | 369 (4) | 369 (4) | 369 (12) | varies with the set |
| 3 | 4 | D | 5 (4) | 5 (4) | 5 (3) | 5 (11) | identical across the four sets |
| 3 | 4 | first-basis cols | 368, 372 (4) | 370, 372 (4) | 370, 372 (3) | 370, 372 (11) | varies with the set |
| 3 | 8 | D | 6 (4) | 6 (4) | 5, 6 (4) | 5, 6 (12) | varies with the set |
| 3 | 8 | first-basis cols | 2935, 3075 (4) | 3147 (4) | 1924, 3147 (4) | 1924, 3147 (12) | varies with the set |
| 3 | 16 | D | 6 (4) | 6 (4) | 6 (3) | 6 (10) | identical across the four sets |
| 3 | 16 | first-basis cols | 12856 (4) | 13460, 13701 (4) | 13701 (3) | 13460, 13701 (10) | varies with the set |

### 6.6 P3 cell by cell

| p | m | \|V\| | target | D TOWER | D RANDOM | ΔD vs TOWER (±10%) | first-basis cols TOWER | first-basis cols RANDOM | Δ cols vs TOWER (±10%) | D FLAT | first-basis cols FLAT | ΔD vs FLAT (±10%) | Δ cols vs FLAT (±10%) | P3 cell (first-basis cols) | P3 cell (receipt width) |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 786433 | 2 | 4 | planted | 4 | 4 | +0.0% (yes) | 37 | 42 | +13.5% (NO) | 4 | 42 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 786433 | 2 | 4 | random | 4 | 4 | +0.0% (yes) | 37 | 42 | +13.5% (NO) | 4 | 42 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 786433 | 2 | 8 | planted | 4 | 4 | +0.0% (yes) | 126 | 141 | +11.9% (NO) | 4 | 141 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 786433 | 2 | 8 | random | 4 | 4 | +0.0% (yes) | 126 | 141 | +11.9% (NO) | 4 | 141 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 786433 | 2 | 16 | planted | 4 | 5 | +25.0% (NO) | 276 | 369 | +33.7% (NO) | 5 | 369 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 786433 | 2 | 16 | random | 4 | 5 | +25.0% (NO) | 276 | 369 | +33.7% (NO) | 5 | 369 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 786433 | 3 | 4 | planted | 5 | 5 | +0.0% (yes) | 372 | 372 | +0.0% (yes) | 5 | 372 | +0.0% (yes) | +0.0% (yes) | yes | NO |
| 786433 | 3 | 4 | random | 5 | 5 | +0.0% (yes) | 368 | 370 | +0.5% (yes) | 5 | 370 | +0.0% (yes) | +0.0% (yes) | yes | yes |
| 786433 | 3 | 8 | planted | 6 | 6 | +0.0% (yes) | 2935 | 3147 | +7.2% (yes) | 6 | 3147 | +0.0% (yes) | +0.0% (yes) | yes | NO |
| 786433 | 3 | 8 | random | 6 | 6 | +0.0% (yes) | 3075 | 3147 | +2.3% (yes) | 6 | 3147 | +0.0% (yes) | +0.0% (yes) | yes | yes |
| 786433 | 3 | 16 | planted | 6 | 6 | +0.0% (yes) | 12856 | 13701 | +6.6% (yes) | 6 | 13701 | +0.0% (yes) | +0.0% (yes) | yes | yes |
| 786433 | 3 | 16 | random | 6 | 6 | +0.0% (yes) | 12856 | 13701 | +6.6% (yes) | 6 | 13701 | +0.0% (yes) | +0.0% (yes) | yes | yes |
| 5767169 | 2 | 4 | planted | 4 | 4 | +0.0% (yes) | 37 | 42 | +13.5% (NO) | 4 | 42 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 5767169 | 2 | 4 | random | 4 | 4 | +0.0% (yes) | 37 | 42 | +13.5% (NO) | 4 | 42 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 5767169 | 2 | 8 | planted | 4 | 4 | +0.0% (yes) | 126 | 141 | +11.9% (NO) | 4 | 141 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 5767169 | 2 | 8 | random | 4 | 4 | +0.0% (yes) | 126 | 141 | +11.9% (NO) | 4 | 141 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 5767169 | 2 | 16 | planted | 4 | 5 | +25.0% (NO) | 276 | 369 | +33.7% (NO) | 5 | 369 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 5767169 | 2 | 16 | random | 4 | 5 | +25.0% (NO) | 276 | 369 | +33.7% (NO) | 5 | 369 | +0.0% (yes) | +0.0% (yes) | NO | NO |
| 5767169 | 3 | 4 | planted | 5 | 5 | +0.0% (yes) | 372 | 372 | +0.0% (yes) | 5 | 372 | +0.0% (yes) | +0.0% (yes) | yes | yes |
| 5767169 | 3 | 4 | random | 5 | 5 | +0.0% (yes) | 368 | 370 | +0.5% (yes) | 5 | 370 | +0.0% (yes) | +0.0% (yes) | yes | yes |
| 5767169 | 3 | 8 | planted | 6 | 5 | -16.7% (NO) | 3075 | 1924 | -37.4% (NO) | 6 | 3147 | -16.7% (NO) | -38.9% (NO) | NO | NO |
| 5767169 | 3 | 8 | random | 6 | 6 | +0.0% (yes) | 3075 | 3147 | +2.3% (yes) | 6 | 3147 | +0.0% (yes) | +0.0% (yes) | yes | yes |
| 5767169 | 3 | 16 | planted | 6 | 6 | +0.0% (yes) | 12856 | 13460 | +4.7% (yes) | 6 | 13460 | +0.0% (yes) | +0.0% (yes) | yes | NO |
| 5767169 | 3 | 16 | random | 6 | 6 | +0.0% (yes) | 12856 | 13701 | +6.6% (yes) | 6 | 13701 | +0.0% (yes) | +0.0% (yes) | yes | yes |

## 7. Verdicts

**P1 (bijection).** The presentation-equivalence control, `dense` and `qrs` accept exactly the same `x`-assignments, passes on 272 of 272 solved cells; the independent exact oracle and msolve's closure count agree on 272 of 272 solved cells and on the 4 cost-censored cells whose log carries msolve's count; the planted decomposition is found by the oracle in 129 of 129 planted solved cells [pcc:unverified]. The algebraic content - the chain presents `V` and no other set, at every depth - is the kernel-checked theorem `qrs_complete` of §10.

- **P2 (ordering `D_QRS <= D_TOWER <= D_FLAT` on tower bases).** On a Kummer base the squaring chain's closing equation is the binomial `y^2 - 1` (the Kummer collapse, `kummer_collapse` in `lean/PresentationWall.lean`), so `qrs` on `mu_N` *is* the tower and the first inequality is an identity checked by the A/A control, not a measurement. The second inequality, `D(kummer-qrs) <= D(kummer-dense)`, holds in **24/24** `(p, m, N, target)` cells with both exact; over every base, `D(qrs) <= D(dense)` holds in **93/93** `(p, m, N, set, target)` cells. The brief's own `QRS` arm (the `S_m`-invariant quotient-ring system of PR #2794) was not re-measured here. [pcc:unverified]
- **P3 (structure vs RANDOM, first-Gröbner-basis cols).** `random-qrs` within ±10% of `kummer-qrs` (TOWER) and of `flat-qrs` (FLAT) in both `D` and columns, in **11/24** evaluable `(p, m, N, target)` cells; **fails** in 13: (p=786433, m=2, N=4, planted), (p=786433, m=2, N=4, random), (p=786433, m=2, N=8, planted), (p=786433, m=2, N=8, random), (p=786433, m=2, N=16, planted), (p=786433, m=2, N=16, random), (p=5767169, m=2, N=4, planted), (p=5767169, m=2, N=4, random), (p=5767169, m=2, N=8, planted), (p=5767169, m=2, N=8, random), (p=5767169, m=2, N=16, planted), (p=5767169, m=2, N=16, random), (p=5767169, m=3, N=8, planted) [pcc:unverified].
- **P3 (structure vs RANDOM, receipt width).** `random-qrs` within ±10% of `kummer-qrs` (TOWER) and of `flat-qrs` (FLAT) in both `D` and columns, in **8/24** evaluable `(p, m, N, target)` cells; **fails** in 16: (p=786433, m=2, N=4, planted), (p=786433, m=2, N=4, random), (p=786433, m=2, N=8, planted), (p=786433, m=2, N=8, random), (p=786433, m=2, N=16, planted), (p=786433, m=2, N=16, random), (p=786433, m=3, N=4, planted), (p=786433, m=3, N=8, planted), (p=5767169, m=2, N=4, planted), (p=5767169, m=2, N=4, random), (p=5767169, m=2, N=8, planted), (p=5767169, m=2, N=8, random), (p=5767169, m=2, N=16, planted), (p=5767169, m=2, N=16, random), (p=5767169, m=3, N=8, planted), (p=5767169, m=3, N=16, planted) [pcc:unverified].
- **P3 lead falsifier** (a structured arm lowers `D` by ≥1 or the first-Gröbner-basis columns by ≥25% against RANDOM at three consecutive sizes): does **not** fire - no structured arm meets the threshold at all three sizes (|V| = 4, 8, 16) in any arity, target kind or instance [pcc:unverified].
- **P4 (KERNEL ≈ XDOUBLE ≈ KUMMER within ±1 degree).** `|D(kernel) - D(kummer)| <= 1` in **43/43** `(p, m, N, target, presentation)` cells with both exact; the degrees differ, by one, in 5 of them: (m=2, N=16, qrs): kernel 5 against kummer 4, in 4 of the 4 `(instance, target kind)` cells (p=786433, planted, p=786433, random, p=5767169, planted, p=5767169, random); (m=3, N=8, qrs): kernel 5 against kummer 6, in 1 of the 4 `(instance, target kind)` cells (p=5767169, planted). The brief's `XDOUBLE` arm (x-only doubling chain on the auxiliary curve) is not in the frozen protocol and was not measured. [pcc:unverified]
- **H0 (presentational) falsifier, PROTOCOL.md §9** (`random-qrs` or `kernel-qrs` exceeding `kummer-qrs` in solving degree at the same `(N, m)` in a majority of replicates): **fires** in 4 `(p, m, N, arm)` cells, at (m = 2, N = 16) in both instances, every time against the Kummer base: random-qrs at (p=786433, m=2, N=16): above `kummer-qrs` in 6/6 exact replicates, D 5 vs 4; kernel-qrs at (p=786433, m=2, N=16): above `kummer-qrs` in 2/2 exact replicates, D 5 vs 4; random-qrs at (p=5767169, m=2, N=16): above `kummer-qrs` in 6/6 exact replicates, D 5 vs 4; kernel-qrs at (p=5767169, m=2, N=16): above `kummer-qrs` in 2/2 exact replicates, D 5 vs 4 [pcc:unverified].
- **H1 (structural) falsifier, PROTOCOL.md §9** (`random-qrs` matching `kummer-qrs` in solving degree and within a factor of 2 in Macaulay width at every measured `(N, m)`): the match fails in 5 of 24 evaluable `(p, m, N, target)` cells, so the falsifier does **not** fire and H1 is **not refuted**. The degrees differ in 5 of them ((p=786433, m=2, N=16, planted): D kummer 4, random 5; (p=786433, m=2, N=16, random): D kummer 4, random 5; (p=5767169, m=2, N=16, planted): D kummer 4, random 5; (p=5767169, m=2, N=16, random): D kummer 4, random 5; (p=5767169, m=3, N=8, planted): D kummer 6, random 5): `random-qrs` strictly ABOVE `kummer-qrs` at (m = 2, N = 16), below it at (m = 3, N = 8); rows: (p=786433, m=2, N=16, planted): D 5 vs 4, width 369 vs 276; (p=786433, m=2, N=16, random): D 5 vs 4, width 369 vs 276; (p=5767169, m=2, N=16, planted): D 5 vs 4, width 369 vs 276; (p=5767169, m=2, N=16, random): D 5 vs 4, width 369 vs 276; (p=5767169, m=3, N=8, planted): D 5 vs 6, width 2391 vs 3850 [pcc:unverified].
- **Decision (brief LEAD F).** P3 fails on **11/24** cells (first-Gröbner-basis columns); by the brief's rule - P3 holds: "the wall depends on (|V_x|, m), not on base structure"; P3 fails: "open lead" - the decision word is **OPEN LEAD** [pcc:unverified].

## 8. The open lead and the next test

**What is open.** The one structured arm that separates from RANDOM is the Kummer tower, i.e. the squaring chain whose closing equation is the binomial `y^2 - 1`. At `m = 2` it is 12 to 34 % narrower than RANDOM, FLAT and KERNEL at every size and one degree lower at `|V| = 16` [pcc:unverified]. The three non-Kummer bases are indistinguishable from each other in `D` at every cell except the three planted cells of §12, and in first-basis width they agree exactly or within 2 % [pcc:unverified]. So the wall is a function of the presentation and of `(N, m)` for every base whose closing equation is not a binomial, and the question the brief asked becomes: is the tower's advantage a step at `|V| = 16` or does it grow with `|V|`, and is it the binomial shape or `mu_N`'s algebra that buys it [pcc:unverified]?

**Next test (not run here; it needs sizes outside the frozen protocol).** Hold `m = 2` and the instance fixed and run `kummer-qrs`, `random-qrs` and `flat-qrs` at `|V| = 16, 32, 64` (`t = 4, 5, 6`), planted and random targets, with the cap raised so that msolve's parametrisation passes finish. The brief's own lead falsifier decides: one degree or 25 % of the first-basis columns below RANDOM at three consecutive sizes turns the step into a lead; otherwise the tower's advantage is bounded to `|V| = 16`. A second arm separates shape from algebra: a base whose closing equation has two terms but is not a binomial (for example `x^N - c`, a coset of `mu_N`, available at every `N` here because `p = k * 2^18 + 1`). If that arm tracks the tower, the advantage is the sparse closing equation, available to any base with a sparse membership polynomial; if it tracks RANDOM, it is `mu_N` itself.

**What is not claimed.** Nothing here is a cost statement: at `m = 3` the chain's first Gröbner basis costs 8 to 58 s of msolve where the dense presentation's costs 0.4 to 1.5 s at `|V| = 16` [pcc:unverified], so the degree drop does not buy time at these sizes, and the on-curve fractions of the arms differ by construction (§12).

## 9. Measured costs and the charged interval

The charged interval was fixed in `PROTOCOL.md` §8 before measurement and is the same for every arm and for the reference. Two quantities are reported per cell, in the same binary and the same unit.

* **msolve cost** - wall and CPU seconds of msolve's own report, the solving degree, the Macaulay width, the largest matrix, pairs reduced, rows reduced and zero reductions - is in every row of `results-summary.json` and summarised in the "degree against msolve cost" tables of §6 (first-computation seconds) [pcc:unverified].
* **The index-calculus arm's own counted operations** (base construction, system construction, exact oracle, witness check, recovery) are recorded per row as `ic_field_add`, `ic_field_mul`, `ic_field_inv` and `ic_group_ops`; over the solved cells their largest values are 168,960 additions, 1,119,232 multiplications, 20,480 inversions and 0 group operations [pcc:unverified].

**Declared gap.** msolve's internal field operations are not instrumented by this harness, so every end-to-end total that includes the Gröbner stage is unknown, never zero, and no ratio against the reference arm is reported [pcc:unverified]. The reference arm is the matched same-target negation-map Pollard rho in the same binary, same affine arithmetic and same counters; `PKM_BAL` and the recorded PKM tower degrees of the encyclopedia are cited from their own frozen records in §2 and were not re-run.

- p = 786433, r = 196687: solved=true, `[d]G = Q` recomputed=true, scalar matches the fixture=true, group ops=25041, field mul=1052096, field add=149654, field inv=25026, walk steps=24659, distinguished points=7, wall=0.006289 s [pcc:unverified]
- p = 5767169, r = 117703: solved=true, `[d]G = Q` recomputed=true, scalar matches the fixture=true, group ops=41576, field mul=1954467, field add=248580, field inv=41553, walk steps=40993, distinguished points=5, wall=0.053309 s [pcc:unverified]

## 10. Lean obligation

[`lean/PresentationWall.lean`](lean/PresentationWall.lean), core Lean 4 `leanprover/lean4:v4.35.0` (Lean 4.35.0, commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`), zero dependencies (`lakefile.toml` has no `[[require]]`), no `sorry`, no custom axiom, no `native_decide`. `lake build` exits 0 and `lean PresentationWall.lean` exits 0 with the audit below; the receipt is [`lean/lean-receipt.json`](lean/lean-receipt.json) (`status: lean_kernel_check_pass`, source sha256 `9a9a9d25db2dde4ef3e5576b9aefa7ae2159a6a73fe445ad92b34150377e97fc`). `lean4checker` is not installed on this host. Every statement is over an arbitrary `Lean.Grind.CommRing R`; `F_p` is such a ring, which is mathematics and not a formal step in this file.

| result (`PROTOCOL.md` §7) | Lean declaration | statement | status |
| --- | --- | --- | --- |
| 1. chain variables are the iterated squares, every depth | `qrs_chain_pow`, `chain_determined` | `sq x n = x ^ (2 ^ n)`; `z 0 = x` and `z (j+1) = z j * z j` for `j < s` give `z j = x ^ (2 ^ j)` for `j <= s` | kernel-checked; axioms `propext, Quot.sound` |
| 1. bit-indexed product identity, every depth | `bitProd_pow` | `k < 2 ^ t` implies `prod_{j in bits(k)} x ^ (2 ^ j) = x ^ k` | kernel-checked; `propext, Classical.choice, Quot.sound` |
| 1. closing expression = `f_V(x)` on a chain | `closes_value`, `closingSum_eq_polySum` | on a chain assignment the closing expression equals `x ^ (2 ^ (s+1)) + sum_{k < 2 ^ (s+1)} c k * x ^ k` | kernel-checked; `propext, Classical.choice, Quot.sound` |
| 2. faithfulness, both directions, every depth | `qrs_complete` | `(exists z, Chain x z s /\ Closes c z s) <-> Root c x s` | kernel-checked; `propext, Classical.choice, Quot.sound` |
| 3. Kummer collapse, every depth | `kummer_collapse` | for `c = (-1, 0, 0, ...)`: `Closes c z s <-> z s * z s - 1 = 0` | kernel-checked; `propext, Classical.choice, Quot.sound` |
| 1-3 at the measured levels `t = 2, 3, 4` | `closes_t2/t3/t4`, `qrs_closing_eq_t2/t3/t4`, `qrs_complete_t2/t3/t4`, `kummer_collapse_t2/t3/t4` | the explicit quartic, octic and degree-16 closing equations of `present.rs`, expanded in `x` | kernel-checked; `propext, Classical.choice, Quot.sound` |

`#print axioms` on all 24 theorems reports only the three standard Lean foundations `propext`, `Classical.choice` and `Quot.sound`; `sorryAx` occurs nowhere in the output [pcc:unverified]. The readable proofs are the standard ones: the chain identity is induction on the depth with `x ^ (a + a) = x ^ a * x ^ a`; the product identity is induction on the depth with the low bit of `k` peeled off and `k / 2` shifted; faithfulness is "a chain solution has `z j = x ^ (2 ^ j)`, so the closing expression is `f_V(x)`" and, conversely, "`z j = x ^ (2 ^ j)` is a chain solution whenever `f_V(x) = 0`"; the collapse is "`c 0 * 1 = -1` and every other coefficient multiplies zero".

**Gap, verbatim.** The protocol allowed the per-level fallback ("where the full statement cannot be formalised for general `t`"); it was not needed. What is not formalised: (a) the link between the terms of this file (`bitProd`, `closingSum`, `Chain`, `Closes`) and the byte output of the Rust builder - that link is checked by the instrument's presentation-equivalence control and `selftest`, not by a proof; (b) Semaev's `S_3`, the chained `m = 3` decomposition system and msolve's solving degree, which the protocol did not ask for; (c) an instance for `ZMod p`, which core Lean does not provide.

## 11. Claim limits

Toy sizes only (`p < 2^23`, `|V| <= 16`, `m <= 3`) [pcc:unverified]. Nothing here extrapolates to NIST size. No `PCC-*` identifier is minted: this branch carries no coordinate-input evaluator over all nonzero scalars of a control curve, so the study mints zero `PCC-*` claims and every result sentence carries `[pcc:unverified]`. A difference in solving degree is a stage diagnostic; it is not a speedup, not an end-to-end gain, and not an ECDLP result. No sub-rho claim is made or implied.

## 12. What the receipts do not show

* **Host contention set the censoring.** The sweep ran pinned to one core that other sessions' builds shared, at load average 50 to 88 on 64 hardware threads. In the censor-audit re-run the dense cell `p5767169-m3-N16-random-dense-planted-r0` ran its first Gröbner computation in 0.43 s where the sweep had needed 210.28 s, on the identical input with the identical round table (71 rounds, largest matrix 4515 x 4568) [pcc:unverified]. The eight censored cells were censored by wall-clock contention, not by problem size. The msolve seconds in §6 are therefore upper bounds of the solver's cost on a quiet core and are not compared across arms as timings; the degree and the first-basis width are.
* **msolve's restarted computations.** 67 of 280 logged cells contain more than one Gröbner computation and in 7 the cap cut one [pcc:unverified]. A receipt width of such a cell depends on how many computations finished; the pilot-versus-full replay (135 of 135 identical widths and column counts) and the re-run (5 of 5 identical first-basis widths) show that each computation is itself reproducible [pcc:unverified]. Any msolve-based width comparison in the lab should read the first computation, as the `report` subcommand now does.
* **Planted targets are not all generic.** 18 of the 129 solved planted cells draw all `m` summands from one abscissa and 20 more, all at `m = 3`, from two [pcc:unverified]. Their solving degree is unchanged except in one base/target combination: at `p = 5767169`, `m = 3`, `|V| = 8`, the planted targets of replicates 0 and 1 of the kernel and random bases have 29 closure solutions against 3 to 6 for the other planted targets of that size, and there the chain solves at `D = 5` with a first-basis width of 1924 against 3147, where every other `qrs` cell of that size has `D = 6` and the dense presentation has `D = 12` as everywhere [pcc:unverified]. This is a target effect (the kernel and random bases show it alike) and it breaks P3 in one cell, in the direction of RANDOM sitting below the structured arms; it is reported, not used. Random targets give unsatisfiable systems, whose solving degree is a refutation degree; it equals the planted degree in 130 of 133 pairs [pcc:unverified].
* **On-curve fractions differ by construction.** The flat base is 100 % on the measured curve; the Kummer, kernel and random bases have median on-curve fractions of 44 % to 75 % depending on size [pcc:unverified]. That is a known confound for any relation-yield statement; this study measures the algebraic wall, not yield, and records the fraction in every row.

## 13. Reproduce

```sh
cd native/presentation-wall
cargo test --release && cargo clippy --all-targets -- -D warnings
cargo build --release
./target/release/presentation-wall selftest
./target/release/presentation-wall freeze \
  --root 999ddd52659b9de7aed405cb0f9f69f450f46ae49c16cc0e0d95b51759be1855 \
  --out ../../SEEDS.json          # must reproduce the committed file byte for byte
taskset -c 15 ./target/release/presentation-wall run \
  --seeds ../../SEEDS.json --out ../.. --timeout 300 --mem-kb 3500000
./target/release/presentation-wall report --results ../../results-summary.json --logs ../../msolve \
  --pilot ../../cells-pilot.jsonl --rerun ../../rerun/results-summary.json
./target/release/presentation-wall svg --results ../../results-summary.json --out ../../REPORT.svg --logs ../../msolve
cd ../../lean && lake build && lean PresentationWall.lean
# raw rows (in the artifacts store, see .artifacts.json):
ARTIFACTS_REMOTE=file://<clone of isogeny-labs/artifacts>/store \
  python3 tools/artifacts/artifacts.py pull research/prime_field_presentation_wall_20261214
```

The censor-audit re-run of §5.4 is the same `run` command with `--out ../../rerun` and one `--only <cell>` per censored msolve cell.

## 14. Raw receipts

* In Git: `results-summary.json` (the 288 rows with every parsed msolve field and the reference arm), `cells.csv`, `msolve/{{cell}}.ms`, `.out` and `.log` of 277 cells, `rerun/` (the eight re-run cells with their msolve inputs and logs), `lean/lean-receipt.json`, `REPORT.svg`.
* In the artifacts store `isogeny-labs/artifacts`, study `20261214-prime-field-presentation-wall` (PRs #4 and #6 there; pointers in `.artifacts.json` and `msolve/.artifacts.json`): `cells.jsonl`, `cells-pilot.jsonl` and the three msolve logs over 64 KiB. Transport: the lab's Git store; S3 was not used (owner, 2026-12-14).
