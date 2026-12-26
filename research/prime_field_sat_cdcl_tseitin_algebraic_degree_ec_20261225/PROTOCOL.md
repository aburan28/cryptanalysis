# Wave 98D Protocol: Prime-Field `E(F_p)` Boolean SAT / CDCL Tseitin Bit-Blasting & Algebraic-Degree Wall

- **Campaign Slug:** `PRIME-SAT-CDCL-TSEITIN-ALGEBRAIC-DEGREE-EC-SCALARMUL-20261225`
- **Experiment ID:** `EXP-PSAT-001`
- **Branch:** `research/prime-sat-cdcl-tseitin-ec-20261225`
- **Directory:** `research/prime_field_sat_cdcl_tseitin_algebraic_degree_ec_20261225`
- **Scope:** Cold, coordinate-only, prime-order prime-field elliptic curves $E(\mathbb{F}_p): y^2 = x^3 + ax + b$ (no side-channel bits, no smooth subgroup cofactor, no pairings/anomalous lifts).

All quantitative thresholds, target counts, and predicted ranges in this protocol are preregistered prior to code implementation and measurement (`[pcc:unverified]`).

## 1. Research Question

Can Boolean SAT / CDCL solving (exact Tseitin CNF bit-blasting of scalar multiplication $[k]G = Q$ over $\mathbb{F}_p$, 2-watched-literal unit propagation, 1-UIP conflict-driven clause learning, and $\mathbb{F}_2$ Gaussian-XOR elimination) or low-degree Boolean algebraic normal form (ANF) / Walsh–Hadamard bit-correlation shortcuts achieve any sub-Pollard-$\rho$ ($< O(N^{1/2})$) discrete-logarithm algorithm on cold, coordinate-only, prime-order $E(\mathbb{F}_p)$?

## 2. Exact Bit-Blasted Tseitin Circuit Architecture

To ensure an authentic, purely algebraic, zero-oracle encoding of $[k]G = Q$:

1. **Scalar Representation & Canonical Range:** The unknown discrete logarithm $k \in \{1, \dots, N-1\}$ is represented by $b = \lceil \log_2(N+1) \rceil$ Boolean input variables $k_0, \dots, k_{b-1}$, constrained by exact Tseitin comparator gates enforcing $1 \le k \le N-1$ (eliminating $k = 0$ and $k \ge N$ wrap-around).
2. **Purely Forward-Functional Windowed-2 Projective $\mathbb{F}_p$ Scalar Multiplication:**
   - Using fixed public curve multiples $P_{t,d} = [d \cdot 4^t]G$ for $d \in \{1,2,3\}$ across $2$-bit windows $t = 0, \dots, \lceil b/2 \rceil - 1$, window $0$ initializes the projective accumulator $(X, Y, Z, \text{inf})$ via an exact $4$-way constant MUX.
   - Each subsequent window $t \ge 1$ performs a $3$-way constant MUX for $P_t$, followed by exact bit-blasted $\mathbb{F}_p$ mixed projective point addition $(X_1, Y_1, Z_1) + (x_2, y_2, 1)$ built strictly from direct Tseitin encodings of `NOT`, `AND`, `OR`, `XOR`, `MUX`, half-adder, full-adder, constant-folded modular reduction ($\bmod p$), and shift-and-add $\mathbb{F}_p$ multipliers.
   - Because $1 \le k \le N-1$, whenever window $t \ge 1$ is active and the accumulator is non-infinite, the partial sum $s_t$ satisfies $0 < s_t < d_t 4^t$ and $s_t + d_t 4^t \le k < N$, guaranteeing $Acc_t \neq \pm P_t$ and $Z_{\text{final}} \neq 0 \pmod p$ for the unique valid scalar $k$.
   - The output constraint asserts projective equality $X_{\text{final}} \equiv x_Q Z_{\text{final}} \pmod p$, $Y_{\text{final}} \equiv y_Q Z_{\text{final}} \pmod p$, $Z_{\text{final}} \neq 0$, and $\neg \text{inf}_{\text{final}}$.
3. **Zero Nondeterministic Witnesses:** Every internal wire is a deterministic Boolean function of $(k_0, \dots, k_{b-1})$, so fixing $(k_0, \dots, k_{b-1})$ deterministically evaluates the entire circuit via unit propagation alone.
4. **Steel-Man CDCL Decision Policy:** The zero-dependency Rust CDCL solver implements 2-watched literals, chronological/non-chronological 1-UIP conflict analysis with learned clauses, and prioritizes deciding the $b$ key variables $k_0, \dots, k_{b-1}$ first (preventing exponential thrashing in the $O(b^3)$ internal Tseitin variables). A cross-check on $b \in \{4,5,6\}$ compares against unconstrained VSIDS to confirm key-first CDCL is a strict steel-man (`[pcc:unverified]`).

## 3. Five-Panel Experimental Design

### Panel 1: Positive Control A — Polynomial $\mathbb{F}_2$ XOR-SAT & Exact Tiny-Bitwidth Tseitin EC-DLP Inversion
- **Control A1 ($\mathbb{F}_2$ XOR-SAT):** Generate `48` random full-rank $\mathbb{F}_2$ linear systems ($n \in \{16, 24, 32, 48\}$, `12` seeds each) from `SEEDS.json` and solve via our zero-dep `GF(2)` Gaussian-XOR elimination engine. Verify `48/48` (`100%`) exact solutions $Ax = b \pmod 2$ and measure polynomial $O(n^3)$ scaling (`log2(ops)` OLS slope vs $n = \log_2(2^n)$ strictly `<< 0.50`) (`[pcc:unverified]`).
- **Control A2 (Exact Tseitin EC-DLP Soundness):** Generate `16` prime-order $E(\mathbb{F}_p)$ curves across $b \in \{4, 5, 6, 7\}$ bits ($p \in [11, 127]$, `4` curves per bitwidth). Verify exhaustive gate-by-gate circuit evaluation parity across all $k \in \{1, \dots, N-1\}$ on the $b \in \{4, 5\}$ curves, and verify `16/16` (`100%`) exact cold CDCL recovery ($[k_{\text{rec}}]G = Q$ and $k_{\text{rec}} = k_{\text{true}}$) (`[pcc:unverified]`).

### Panel 2: Positive Control B — Partial-Bit / Leaky-Bits Tseitin-CDCL Collapse
- Across `24` prime-order $E(\mathbb{F}_p)$ curves ($b \in \{8, 9, 10, 11, 12\}$ bits: `5, 5, 5, 5, 4` curves), test $r \in \{2, 3, 4\}$ unknown scalar bits (`72` total instances) by supplying $(b - r)$ true bits of $k$ as root unit clauses in the Tseitin CNF of $[k]G = Q$.
- Verify `72/72` (`100%`) exact recovery with conflict counts bounded by $O(2^r)$ and OLS slope of $\log_2(\text{conflicts})$ vs $\log_2(N)$ collapsing near `0.0` (`< 0.15`) for each fixed $r \in \{2, 3, 4\}$ (`[pcc:unverified]`).

### Panel 3A: Exact Tseitin CNF Size, Zero-Propagation, & Exponential CDCL Conflict Wall on Cold $E(\mathbb{F}_p)$
- Across `21` cold prime-order $E(\mathbb{F}_p)$ curves ($b \in \{4, 5, 6, 7, 8, 9, 10\}$, `3` curves per bitwidth) run exact unconstrained CDCL to completion (`21/21` exact solves), plus `6` deterministic capped probes at $b \in \{11, 12\}$ (`3` curves each, conflict cap `300`, recording exact censored/solved status).
- Measure exact Tseitin variable count $V(b)$, clause count $C(b)$, ratio $C/V$, root-level forced secret $k$-bits (confirming `0` forced $k$-bits on cold targets), mean learned clause length, decision count $\text{Dec}(b)$, and conflict count $\text{Conf}(b)$ vs $\log_2(N)$ (`[pcc:unverified]`).

### Panel 3B: Cold Boolean ANF / Walsh–Hadamard / Low-Degree Bit-Clause & Pairwise Correlation Wall
- Across `28` cold prime-order $E(\mathbb{F}_p)$ curves ($b \in \{12, 13, 14, 15, 16, 17, 18\}$, `4` curves per bitwidth) and `1,000` cold random targets per curve (`28,000` targets total):
  1. Test centered single-bit linear / Walsh–Hadamard correlations between every bit of $x(Q), y(Q)$ and every scalar bit $k_j$.
  2. Test degree-2 quadratic Boolean ANF / 2-clause biases ($x(Q)_i \land x(Q)_j$ vs $k_m$, and $x(Q)_i \oplus y(Q)_j$ vs $k_m$).
  3. Apply per-curve and global Bonferroni correction ($\alpha = 0.01$).
  4. Compute Miller–Madow bias-corrected mutual information $\text{MI}_{\text{bc}}$ and 50/50 holdout `|AUC - 0.5|` of linear + degree-2 bit predictors.
  5. Contrast against `28` matched positive-control $\mathbb{F}_2$ shift-XOR affine maps (`28,000` samples) where degree-1 and degree-2 bit leakage must be `28/28` (`100%`) Bonferroni-detected (`[pcc:unverified]`).

### Panel 4: E2E Head-to-Head Benchmarks (`W = 16` Pollard $\rho$ vs Tseitin-CDCL)
- On the exact same `28` cold prime-order curves ($12..18\text{b}$):
  - Run `W = 16` negation Pollard $\rho$ on `4` cold targets/curve (`112/112` verified solves, $O(1)$ working memory `< 2 KiB`, OLS step slope `~ 0.50`).
  - Run matched Tseitin-CDCL probes under deterministic generous conflict budgets (`128` at `12..13b`, `64` at `14..15b`, `32` at `16..18b`), verifying `0/28` cold solves while already exceeding Pollard $\rho$'s total arithmetic work, and compute empirical extrapolation of CDCL conflicts and clause-ops at `18b` and `256b` (`secp256k1`) (`[pcc:unverified]`).

### Panel 5: Zero-Dependency Core Lean 4 Formalization
- Author `lean/SatCdclTseitinEcWall.lean` under `leanprover/lean4:v4.34.1` with zero external packages (`0` Mathlib), `>= 120` public constructive theorems (target `150..190`), `0 sorry`, zero `native_decide`, standard axioms `[propext, Quot.sound]` only, and `lake build` wall time `< 15 s` (`[pcc:unverified]`).

## 4. Reproducibility, Hygiene & Safety Constraints

- Zero external Rust crates (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` with `0` warnings).
- Strict wall-time guards (`timeout 15 cargo test --release`, `timeout 30 <binary>`, `timeout 120 lake build`), targeting total native benchmark runtime `< 3 s` (`benchrec` wall time `< 10 s`, well under `20 s`).
- Clean-tree `benchrec` (`commit_dirty: false`), Otto certificate verification (`otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md`), and `REPORT.md`/`REPORT.svg`/`REPORT.pdf` each strictly `< 64 KiB`.
- Every empirical metric, slope, count, ratio, and timing figure carries `[pcc:unverified]`; zero `PCC-*` IDs are minted (`[pcc:unverified]`).
