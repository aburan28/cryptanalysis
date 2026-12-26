# Pre-Registered Predictions (`PRIME-SAT-CDCL-TSEITIN-ALGEBRAIC-DEGREE-EC-SCALARMUL-20261225`)

All thresholds, expected ranges, and falsifier gates below are frozen before code implementation and benchmark execution (`[pcc:unverified]`).

- **P1 (Positive Control A — Polynomial `F_2` XOR-SAT & Exact Tiny-Bitwidth Tseitin EC-DLP):**
  - **Control A1 (`F_2` XOR-SAT):** `48/48` (`100%`) full-rank $\mathbb{F}_2$ systems ($n \in \{16, 24, 32, 48\}$) solve exactly via Gaussian-XOR elimination with `log2(ops)` OLS slope vs $n = \log_2(2^n)$ strictly `< 0.25` (`<< 0.50`, expected `[0.08, 0.20]`) and polynomial degree vs $\log_2(n)$ in `[2.3, 3.2]` (`[pcc:unverified]`).
  - **Control A2 (Exact Tiny-Bitwidth Tseitin EC-DLP):** `16/16` (`100%`) tiny prime-order $E(\mathbb{F}_p)$ instances ($b \in \{4, 5, 6, 7\}$) recover exact $k$ ($[k_{\text{rec}}]G = Q$ and $k_{\text{rec}} = k_{\text{true}}$) via our zero-dep Rust CDCL solver, with `100%` exhaustive gate-by-gate evaluation parity across all $k \in [1, N-1]$ on $b \in \{4, 5\}$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed $\mathbb{F}_2$ solve, any Tseitin evaluation mismatch, any failed tiny EC-DLP recovery, or `F_2` XOR-SAT slope vs $n$ `>= 0.30` (`[pcc:unverified]`).

- **P2 (Positive Control B — Partial-Bit / Leaky-Bits Tseitin-CDCL Collapse):**
  - Across `24` prime-order curves ($b \in \{8..12\}$) and $r \in \{2, 3, 4\}$ unknown bits (`72` instances), Tseitin-CDCL recovers `72/72` (`100%`) exact keys with every solve finishing in $\le 2^r$ conflicts and OLS slope of $\log_2(\text{conflicts})$ vs $\log_2(N)$ collapsing to `< 0.15` (centered near `0.0`) for each fixed $r$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed partial-bit recovery, any solve exceeding $2^r$ conflicts, or fixed-$r$ slope vs $\log_2(N)$ `>= 0.20` (`[pcc:unverified]`).

- **P3A (Cold Tseitin Zero-Propagation & Exponential CDCL Conflict Wall):**
  - Across `21` exact unconstrained cold prime-order $E(\mathbb{F}_p)$ solves ($b \in \{4..10\}$) and `6` capped probes ($b \in \{11, 12\}$), fixing $(G, Q)$ bits forces **exactly `0`** secret $k$-bits by root unit propagation (`0%` free bits), Tseitin variable/clause counts scale cubically in $b$ (`log2(V)` vs `log2(b)` slope in `[2.5, 3.5]`), and unconstrained cold CDCL conflicts scale exponentially with OLS slope vs $\log_2(N)$ strictly `>= 0.70` (expected `[0.80, 1.05]`, strictly worse than Pollard $\rho$'s `0.50`) (`[pcc:unverified]`).
  - *Falsifier (Obstruction Breached / Positive Lead):* If cold unconstrained CDCL conflicts scale with OLS slope `< 0.45` vs $\log_2(N)$, OR if root unit propagation forces `>= 1` secret $k$-bit on any cold target, OR if Tseitin-CDCL beats `W = 16` Pollard $\rho$ on any `12..18b` cold curve (`[pcc:unverified]`).

- **P3B (Cold Boolean ANF / Walsh–Hadamard / Quadratic Bit-Clause Wall):**
  - Across `28` cold prime-order curves ($12..18\text{b}$, `28,000` cold targets), **`0/28`** cold curves exhibit any global Bonferroni-significant ($\alpha = 0.01$) degree-1 linear/XOR or degree-2 quadratic (`x_i & x_j`, `x_i ^ y_j`) bit-correlation shortcut, with mean bias-corrected mutual information `|MI_bc| < 0.002` bits and holdout `|AUC - 0.5| < 0.05` (matching finite-sample white noise), whereas **`28/28` (`100%`)** matched $\mathbb{F}_2$ shift-XOR positive-control maps trigger Bonferroni detection with `MI_bc > 0.80` bits and `|AUC - 0.5| > 0.45` (`[pcc:unverified]`).
  - *Falsifier (Obstruction Breached / Positive Lead):* If `>= 1` cold prime-order $E(\mathbb{F}_p)$ curve exhibits a reproducible Bonferroni-significant ($\alpha = 0.01$) degree-1 or degree-2 bit-clause shortcut with holdout `|AUC - 0.5| >= 0.08` (`[pcc:unverified]`).

- **P4 (E2E Head-to-Head Benchmarks — `W = 16` Pollard $\rho$ vs Tseitin-CDCL):**
  - On all `28` cold curves (`12..18b`), `W = 16` negation Pollard $\rho$ solves `112/112` (`100%`) targets with OLS step slope in `[0.44, 0.56]` and $O(1)$ peak memory `< 2 KiB`, whereas Tseitin-CDCL solves **`0/28`** cold `12..18b` targets within its generous conflict budget and extrapolates to orders-of-magnitude higher work at `18b` (`> 100x` conflicts, `> 10^6x` clause-ops) and `256b` (`> 10^{35}x` conflicts above `2^{128}` Pollard $\rho$) (`[pcc:unverified]`).

- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  - `lean/SatCdclTseitinEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` (target `150..190`) public constructive theorems, `0 sorry`, zero `native_decide`, and standard axioms `[propext, Quot.sound]` only (`[pcc:unverified]`).
