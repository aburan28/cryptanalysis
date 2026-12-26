# Protocol: Prime-Field Pollard-Rho Mixing, Cayley Expander Spectral Wall, & Cycle-Finder Hierarchy (`PRIME-POLLARD-RHO-MIXING-EXPANDER-SPECTRAL-WALL-20261225`)

- **Study ID:** `PRIME-POLLARD-RHO-MIXING-EXPANDER-SPECTRAL-WALL-20261225`
- **Experiment Spec:** `EXP-PRWM-001` (`EXP-PRWM-001.yaml` / `experiment.yaml`)
- **Wave:** Antigravity Wave 87C (2026-12-25)
- **Frozen Seed Manifest:** `SEEDS.json` (immutable after Commit 1)
- **Scope:** Public synthetic ordinary prime-order elliptic curves $E(\mathbb{F}_p): y^2 = x^3 + ax + b$ ($h = 1$, $p$ prime, $N = \#E(\mathbb{F}_p)$ prime, $p \ne N$, $j \notin \{0, 1728\}$, $\operatorname{Aut}(E) = \{\pm 1\}$) across `9b..18b`. No external or challenge curves are used.

## 1. Core Scientific Question

How much real constant-factor speedup on prime-field $E(\mathbb{F}_p)$ ECDLP comes from optimizing Pollard-rho walk mixing (`classic 3`-partition $\to$ Teske $r = 20$ adding walks + spectral-gap-maximized Ramanujan multipliers) and cycle detection (`Floyd -> Brent -> Nivasch -> Distinguished Points` + `<-1>` negation), AND why do ALL further mixing improvements ($r = 64, 256$, Ramanujan-optimal Cayley generators, non-backtracking walks) saturate rigidly at the Flajolet–Odlyzko birthday asymptote $\sqrt{\pi / 4}\sqrt{N} = 0.886227\sqrt{N}$ with zero sub-$\sqrt{N}$ escape? `[pcc:unverified]`

## 2. Experimental & Formal Design (Five Panels)

All curves in `SEEDS.json` are independently verified at startup via deterministic `u64` Miller–Rabin primality of $p$ and $N$, Hasse bound $|p + 1 - N| \le 2\sqrt{p}$, non-singularity $4a^3 + 27b^2 \not\equiv 0 \pmod p$, ordinary $j \notin \{0, 1728\}$, $p \ne N$, on-curve $G$, and $[N]G = \mathcal{O}$ with $G \ne \mathcal{O}$. Every live ECDLP solve is verified by exact scalar multiplication `[k_rec]G == Q`.

### Panel 1 — Positive Control A: Exact Cayley-Graph Spectral Gap `1 - lambda_2`, Parseval Conservation, & Total-Variation Mixing Time (`16` Prime Orders, `9b..12b`, `N in [503, 4099]`)
- **Instances:** `16` verified prime orders $N \in [503, 4099]$ (`9b..12b`) $\times$ `7` walk sizes $r \in \{3, 4, 8, 16, 20, 32, 64\}$ = **`112` spectral cells** (plus a `16`-curve degraded consecutive-step `{1, 2, 3}` sanity control).
- **Exact Computations:**
  1. Exact complex Cayley-graph eigenvalues $\lambda_m = \frac{1}{r}\sum_{j=1}^r e^{2\pi i m a_j / N}$ for all $m = 0, \dots, N-1$.
  2. Exact Parseval conservation check: $\left|\sum_{m=0}^{N-1} |\lambda_m|^2 - N/r\right| < 10^{-9}$ on `112/112` (`100.0%`) cells.
  3. Exact Welch / Alon–Boppana spectral lower bound check: $\lambda_2 := \max_{1 \le m < N} |\lambda_m| \ge \sqrt{\frac{N - r}{r(N - 1)}}$ (`0/112` violations).
  4. Exact spectral gap $\gamma(r) = 1 - \lambda_2$, exact $L_2$ mixing time $t_{L_2}(1/2) = \min\{t \ge 1 : \sqrt{\sum_{m=1}^{N-1} |\lambda_m|^{2t}} \le 1/2\}$, and exact Total-Variation (`L_1`) mixing time $t_{\mathrm{mix}}(1/4) = \min\{t \ge 1 : \frac{1}{2}\|P^t \delta_0 - u\|_1 \le 1/4\}$ via direct sparse propagation on $\mathbb{Z}/N\mathbb{Z}$ (cap `t_max = 10000`).

### Panel 2 — Positive Control B: Live Constant-Factor Engineering Hierarchy (`24` Prime-Order Curves, `12b..16b`, `12` Seeds/Curve = `288` Solves/Algo)
- **Instances:** `24` verified ordinary prime-order $E(\mathbb{F}_p)$ curves (`5` each at `12, 13, 14, 15b`; `4` at `16b`) $\times$ `12` deterministic target scalars $k \in [2, N-2]$ = **`288` solves per algorithm** (`1,728` total verified solves).
- **Six Algorithms (exact `C_walk = E[L_coll] / sqrt(N)` via passive collision observer AND `C_total = E[total_ops] / sqrt(N)` counting every walk + cycle-detection EC group op):**
  1. `classic_3branch_floyd`: Classic Pollard 3-partition ($P + G$, $2P$, $P + Q$ by $x(P) \bmod 3$) with Floyd tortoise-and-hare (`3` EC ops/iter).
  2. `teske_r20_floyd`: Teske $r = 20$ adding walk ($P + M_j$, $j = \mathrm{hash}(x(P)) \bmod 20$) with Floyd (`3` EC ops/iter).
  3. `teske_r20_brent`: Teske $r = 20$ adding walk with Brent power-of-2 checkpointing (`1` EC op/iter).
  4. `teske_r20_nivasch`: Teske $r = 20$ adding walk with Nivasch 1-stack monotonic key table (`1` EC op/iter, $O(\log N)$ stack).
  5. `teske_r20_dp`: Teske $r = 20$ adding walk with multi-trail Distinguished Points (DP mask targeting $2^d \approx 0.05\sqrt{N}$, `1`-op stride restart, fruitless-cycle cap $L_{\max} = 16 \cdot 2^d$).
  6. `teske_r20_neg_dp`: Teske $r = 20$ adding walk on the negation quotient $E(\mathbb{F}_p)/\langle -1 \rangle$ (canonical representative $y \le (p-1)/2$, deterministic state-only 2-cycle lookahead escape, short-cycle ring guard, and DP trails with fruitless-cycle cap $L_{\max} = 16 \cdot 2^d$).
- Table setup ops are also recorded and reported separately for full cost transparency.

### Panel 3 — Core Cold Prime-Field `E(F_p)` Birthday Saturation Wall (`28` Cold Prime-Order Curves, `12b..18b`, `8` Seeds/Curve = `224` Solves/Config)
- **Instances:** `28` disjoint cold ordinary prime-order $E(\mathbb{F}_p)$ curves (`4` per bit-length `12..18b`) $\times$ `8` seeds/curve = **`224` solves per walk config** (`1,120` verified solves across `5` walk configs).
- **Five Walk Variants (all on $E(\mathbb{F}_p)/\langle -1 \rangle$ with DP + deterministic 2-cycle & fruitless-cycle escape):**
  1. `teske_r20_neg_dp`: Baseline optimal Teske $r = 20$.
  2. `teske_r64_neg_dp`: High-degree Teske $r = 64$ (`3.2x` step count).
  3. `teske_r256_neg_dp`: Ultra-high-degree Teske $r = 256$ (`12.8x` step count).
  4. `ramanujan_opt_r16_neg_dp`: Cold spectral-gap-maximized $r = 16$ multipliers $(u_j, v_j)$ selected on $\mathbb{Z}/N\mathbb{Z}$ (zero knowledge of $k$) to minimize exact Cayley $\lambda_2 = \max_{1 \le m < N} |\lambda_m|$ over candidate draws; realized effective spectral gap also logged.
  5. `nonbacktrack_r20_neg_dp`: State-deterministic 1-step and 2-step non-backtracking $r = 20$ walk forbidding both immediate negation 2-cycles and 2-step reversals purely as a function of canonical point $P$.
- **Statistical Tests:** Pooled `C_walk` and `C_total` with `2000`-resample deterministic bootstrap 95% CIs, Welch two-sample $Z$-test of every upgraded config against `teske_r20_neg_dp`, and OLS log-log scaling exponent $\alpha$ across `12b..18b` (`28` curves).

### Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves, `12b..18b`, `1,344` Verified Solves)
- Evaluates the `6` key algorithms (`classic_3branch_floyd`, `teske_r20_floyd`, `teske_r20_brent`, `teske_r20_neg_dp`, `teske_r256_neg_dp`, `ramanujan_opt_r16_neg_dp`) across the exact same `28` cold curves $\times$ `8` seeds = **`1,344` verified solves**.
- Reports OLS log-log exponents with `2000`-resample bootstrap 95% CIs, empirical `C_total = ops / sqrt(N)`, `C_walk`, wall time (ms), and peak working RAM (bytes), plus bit-exact A/A replay check (`32` runs).

### Panel 5 — Core Lean 4 Formalization (`lean/PollardRhoMixingExpanderWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, $\ge 105$ public constructive theorems, `0 sorry`, standard axioms only, `lake build` $< 15\text{ s}$.
- Machine-checks: (1) Birthday unordered-pair upper bound $T(T-1) \ge N \implies T^2 > N$, (2) Cycle-finder $1.0\times$ lower bound and exact Floyd/Brent/Nivasch/DP hierarchy, (3) Exact integer-scaled Cayley Parseval conservation $\sum_{m=0}^{N-1} E_m = N r \implies (N - 1)\max_{m \ge 1} E_m \ge r(N - r)$ (Welch–Alon–Boppana spectral floor), and (4) Exact $\langle -1 \rangle$ negation quotient size $(N + 1)/2$, $\sqrt{2}$ speedup cap, and deterministic 2-cycle escape.

## 3. Invalidation & Censoring Rules
- Any curve failing startup primality, Hasse, non-singularity, $j \notin \{0, 1728\}$, or $[N]G = \mathcal{O}$ invalidates the run.
- Any single solve failing `[k_rec]G == Q` or hitting the hard safety step cap (`100 * sqrt(N) + 20000`) invalidates the run (or is recorded explicitly as censored, never silently dropped).
- Any Panel 1 Parseval error $\ge 10^{-9}$ or Welch / Alon–Boppana bound violation invalidates Panel 1.
- Any A/A replay discrepancy (`ratio != 1.0` or nonzero op diff) invalidates the run.
