# Pre-Registered Predictions (`PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Exact $\mathbb{P}^2$ Plane-Curve Interpolation & Cayley–Bacharach Uniqueness):** Across all `28` prime-order curves (`12b..18b`), exact zero-dep $\mathbb{F}_p$ interpolation achieves `100.0%` algebraic-geometric parity: `2,800/2,800` secant lines ($P_1 + P_2 + P_3 = \mathcal{O}$), `1,400/1,400` conics ($\sum_{i=1}^6 P_i = \mathcal{O}$, zero remainder mod $\prod_{i=1}^5 (x - x_i)$), `560/560` Cayley–Bacharach cubics ($\sum_{i=1}^9 P_i = \mathcal{O}$, zero remainder mod $\prod_{i=1}^8 (x - x_i)$), and `560/560` (`100.0%`) exact Cayley–Bacharach $9$-point uniqueness across independent cubics in the $2$-dimensional $8 \times 10$ nullspace (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any parity or uniqueness failure (`< 100%`) `[pcc:unverified]`.

- **P2 (Positive Control B — Dense-FB Geometric IC Solvability):** Across all `12` small prime-order curves (`9b..11b`, dense $|B| \approx p / 4$), purely geometric $\mathbb{P}^2$ relation harvesting + exact $\mathbb{F}_N$ linear algebra recovers exact `[k_rec]G == Q` on `12/12` curves for ALL THREE degrees `d in {1, 2, 3}` (`36/36`, `100.0%`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed recovery (`< 36/36`) `[pcc:unverified]`.

- **P3 (Panel 3A — Degree-Invariant `|B|/p` `1`-Residual Hit Rate & Monotonic Per-Trial Cost):** Across all `28` cold curves (`12b..18b`, `84,000` total random interpolations = `28,000` per degree `d in {1, 2, 3}`), all three degrees exhibit empirical `P(P_{3d} in B)` matching uniform `|B| / p` (`obs / thy in [0.95, 1.05]`, `max |Z| < 2.0`, zero smoothness boost from higher degree $d$), while per-trial field cost `ops30` increases strictly monotonically `d = 1 < d = 2 < d = 3` (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If $d = 2$ or $d = 3$ achieved `obs / thy > 1.15` with `Z > 3.0` (`[pcc:unverified]`).

- **P4 (Panel 3B — `2`-Residual Pencil `S_3` Equivalence):** Across `28` cold curves (`112,000` pencil evaluations across $d \in \{2, 3\}$), `2,800/2,800` (`100.0%`) split pairs satisfy exact $P_a(t) + P_b(t) = -Q_{\text{fixed}}$ and $S_3(x_a, x_b, x_{\text{sum}}) = 0$, and unconditional $2$-residual hit rates for both conic pencils ($d = 2$) and cubic pencils ($d = 3$) match exact $S_3$ density $(|B|/p)^2 / 2$ (`obs / thy in [0.90, 1.10]`, `|Z| < 2.5`) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* Any $S_3 \ne 0$ discrepancy or `obs / thy > 1.25` with `Z > 3.0` (`[pcc:unverified]`).

- **P5 (Panel 3C — Exact `3d` Row-Weight & `2`-Core LA Penalty):** At matched factor-base dimension (`R = round(0.85 * M_match)`), mean nonzero row weight scales linearly as `~3` ($d = 1$), `~6` ($d = 2$), `~9` ($d = 3$), and `2`-core column and row survival fractions increase strictly monotonically `d = 1 < d = 2 < d = 3` (`[pcc:unverified]`).

- **P6 (Panel 4 — End-to-End Live Benchmarks on `28` Cold Curves `12b..18b`):** All solvers achieve `100.0%` verified `[k_rec]G == Q` recovery (`112/112` for `pollard_rho_w16_neg`; `28/28` each for `line_d1_ic`, `conic_d2_ic`, and `cubic_d3_cayley_bacharach_ic`). `pollard_rho_w16_neg` scales at OLS `fmul_eq` slope in `[0.45, 0.55]` with $O(1)$ RAM (`< 2 KiB`) and wins `28/28` curves against all three plane-curve IC solvers. All three plane-curve IC solvers scale at OLS `fmul_eq` slope in `[0.80, 1.10]`, with strict monotonic cost ordering `pollard_rho_w16_neg < line_d1_ic < conic_d2_ic < cubic_d3_cayley_bacharach_ic` on `28/28` curves (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If `conic_d2_ic` or `cubic_d3_cayley_bacharach_ic` achieved OLS slope `< 0.65` or beat `pollard_rho_w16_neg` on any curve (`[pcc:unverified]`).

- **P7 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):** `lean/CayleyBacharachPlaneCurveWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound` at most) (`[pcc:unverified]`).
