# Pre-Registered Predictions (`EXP-DREG-NULL-001`)

Frozen in Commit 1 prior to code implementation or empirical execution. Every quantitative target below is a pre-registered hypothesis `[pcc:unverified]`.

## P1 — Generic Semi-Regular Calibration Gate (Zero Deficit)
- **Metric**: `deficit_generic_null(n, D) = sr_pred(n, D) - rank(null_semiregular_generic)` across $n \in \{7, 9, 11, 12\}$ and $D \in \{3, 4, 5\}$ (plus $n = 15, D \in \{3, 4\}$).
- **Prediction**: Exactly `0` on every calibrated cell `[pcc:unverified]`. Any nonzero value invalidates the rank instrument.

## P2 — Active Column-Set Reproduction & Support Gap
- **Metric**: Realized active Macaulay column count `ncols` for `chained_s3_true`, `null_topology_matched`, `null_block_matched`, and `null_semiregular_generic`.
- **Prediction**:
  - `chained_s3_true` matches the committed `GOAL-DREG-001` column counts (`11,032` at $n=9, D=5$; `46,717` at $n=12, D=5$; `174,035` at $n=12, D=6$; `690,690` at $n=15, D=6$) `[pcc:unverified]`.
  - `null_topology_matched` reproduces the exact same active column set (within `< 0.1%` if a sparse draw omits a boundary term), whereas `null_semiregular_generic` spans the full Boolean basis `M(n_b, D) = sum_{j<=D} C(n_b, j)` (`12,616`, `55,455`, `190,051`, `768,212` respectively) `[pcc:unverified]`.

## P3 — Decomposition of the `EV-DREG-008` Deficit into Block/Topology Support vs Characteristic-2 Trace Fall
- **Metric**:
  - `D_generic = sr_pred - rank(chained_s3_true)`
  - `D_block = rank(null_block_matched) - rank(chained_s3_true)`
  - `D_topo = rank(null_topology_matched) - rank(chained_s3_true)`
  - Absorption fractions `f_block = (sr_pred - rank_block) / D_generic` and `f_topo = (sr_pred - rank_topo) / D_generic`.
- **Prediction**:
  - At $D = 3$ ($n \ge 9$): `chained_s3_true` has `D_generic = 1` and `D_topo = 1` (`f_topo = 0.0`) because of the exact characteristic-2 Semaev identity $\mathrm{Tr}(S_3(u, x_3, R_X)/R_X^2) = \mathrm{Tr}(u) + \mathrm{Tr}(x_3) + \mathrm{Tr}(B/R_X^2) = 0$, which injects 1 affine polynomial $P$ into the span of the $n$ Block-A quadrics and hence 1 degree-3 syzygy $P(1+P) = 0$ `[pcc:unverified]`.
  - At $D = 4$ and $D = 5$: we pre-declare the decision bands from `IDEA-20260805-f49efb` and `IDEA-20260808-11b8c7`:
    - `f_topo >= 0.50`: topology/support sparsity absorbs the majority of the `sr_pred` deficit.
    - `f_topo <= 0.15`: the deficit is predominantly elliptic / trace-fall specific rather than pure block/topology incidence.
    - `0.15 < f_topo < 0.50`: hybrid mechanism (both block/topology sparsity and the trace-cancellation affine fall contribute materially).
  - Crucially, across $n \in \{9, 11, 12, 15\}$ at fixed $D \in \{4, 5\}$, the **relative residual deficit `D_topo / sr_pred` decays monotonically with `n`** (vanishing fraction, `< 5%` at $n = 12, D = 5$ and strictly smaller at $n = 15, D = 5$) `[pcc:unverified]`.

## P4 — Positive Control Sensitivity (`planted_low_dreg_degenerate`)
- **Metric**: Separation `z_pos = (mean(rank_topo) - mean(rank_planted)) / max(std(rank_topo), 1.0)` at $D \in \{4, 5\}$.
- **Prediction**: `z_pos > 10.0` at every cell $n \in \{7, 9, 11, 12\}, D \in \{4, 5\}$ `[pcc:unverified]`, proving our exact rank-deficit instrument detects genuine low-$d_{\text{reg}}$ algebraic collapses cleanly above topology-matched null noise.

## P5 — Streaming `item C1` (`n = 15, D = 6`) Memory & Throughput Floor
- **Metric**: Streamed `nnz`, density `nnz / (nrows * ncols)`, and process peak RSS (`VmHWM`) for `n = 15, D = 6` (`nrows = 546,855`, `ncols_ub = 768,212`).
- **Prediction**:
  - Density `< 0.1%` (`nnz` on the order of `3e7–6e7`, confirming the `11.73–12.22 GiB` Python wall was CPython `frozenset` representation overhead rather than matrix density) `[pcc:unverified]`.
  - Peak RSS `< 2.0 GiB` (over `4x` below the `8 GiB` floor) and total `benchrec` wall time `< 45 s` `[pcc:unverified]`.

## P6 — `msolve 0.11.0` F4 Solving-Degree Cross-Check
- **Metric**: Exact F4 maximal step degree `max_deg_F4` over the Boolean ring for `chained_s3_true` vs `null_topology_matched` and `planted_low_dreg_degenerate` on $n \in \{7, 9, 11, 12\}$.
- **Prediction**: `max_deg_F4(chained_s3_true)` does not achieve a growing reduction below `max_deg_F4(null_topology_matched)` with increasing `n` (difference in `[-1, +1]`, consistent with eliminating at most one linear trace equation out of $n_b = 2n$ variables), whereas `planted_low_dreg_degenerate` exhibits lower or faster F4 collapse `[pcc:unverified]`.
