# Protocol: Prime-Field `E(F_p)` MCMC, Simulated Annealing, & Fitness-Landscape Ruggedness Audit (`PRIME-MCMC-ANNEALING-LANDSCAPE-RUGGEDNESS-20261225`)

- **Study ID:** `PRIME-MCMC-ANNEALING-LANDSCAPE-RUGGEDNESS-20261225`
- **Expspec ID:** `EXP-PMAL-001`
- **Branch:** `research/prime-mcmc-annealing-landscape-ruggedness-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, Z-score, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 65` theorems, `0 sorry`), public synthetic curves only.

## 1. Research Questions

Black-box combinatorial optimizers and statistical-physics metaheuristics — **Steepest-Descent Bit-Flip Hill-Climbing**, **Simulated Annealing (`SA`)**, **Parallel Tempering (`PT`) / Replica-Exchange MCMC**, and **Genetic Algorithms (`GA`)** — solve smooth or unimodal search problems in polynomial time $O(b)$ to $O(b^2)$ (`b = log_2 N`) by exploiting autocorrelation and global fitness-distance funnels. We test rigorously whether ANY coordinate objective $L(k) = \operatorname{dist}(x([k]G), x(Q))$ on cold prime-order elliptic curves $E(\mathbb{F}_p)$ exhibits exploitable landscape geometry, or whether cold prime-order $E(\mathbb{F}_p)$ induces a maximally rugged white-noise ($NK$-model $K = N - 1$) landscape with a strict $\Omega(N)$ memoryless-search floor — losing by $\Omega(\sqrt{N})$ to $O(1)$-memory Pollard $\rho$:

- **Q1 (Positive Controls — Smooth / Monotone & Live Smart Anomalous Funnels):** When genuine funnel geometry exists — (1A) `L_ham_k(k) = d_H(k, k*)` and `L_mod(k) = min(|k - k*|, N - |k - k*|)` over `16..32b`, and (1B) live Smart anomalous `#E(F_p) = p` curves (`16..24b`) under the exact $p$-adic lift $L_{\text{Smart}}(k) = d_H(\phi_{\text{Smart}}([k]G), \phi_{\text{Smart}}(Q))$ — do all four zero-dependency optimizers recover `100.0%` of exact global optima in $O(b)..O(b^2)$ evaluations (OLS slope `~0.05..0.12` vs `0.50` Pollard $\rho$), with Weinberger autocorrelation $\rho(1) = 1 - 2/b \to 0.90..0.94$, Jones–Forrest $r_{\text{FDC}} \ge 0.99$ (`1.0000` on `L_ham_k`, `L_mod`, `L_Smart`), and `0` spurious local minima `[pcc:unverified]`?
- **Q2 (Fitness-Landscape Geometry of Cold Prime-Order `E(F_p)`):** Across `24` cold prime-order $E(\mathbb{F}_p)$ curves (`10..18b`), `5` natural coordinate objectives (`L_abs`, `L_circ`, `L_ham`, `L_xy`, `L_s3`), and `2` scalar neighborhoods (`hamming` bit-flip hypercube `k ^ (1 << j)` and `cyclic` additive `k +- 1, k +- 2^j`), do Weinberger $\rho(1), \rho(2)$ and Jones–Forrest $r_{\text{FDC}}$ (cyclic & Hamming) collapse identically to `0.000` (pooled `max |Z| < 2.0` vs matched uniform random permutations), and does the exhaustive local-minima & steepest-descent basin census on `10..13b` (`12` curves, every $k \in [1, N-1]$) match the exact white-noise combinatorial laws `1 / (b + 1)` (hypercube) and `1 / 3` (cyclic line) with `O(1)` global-optimum basin size `[pcc:unverified]`?
- **Q3 (Live Metaheuristics Shootout vs Cold `W = 16` Pollard $\rho$):** In end-to-end verified `[k_rec]G == Q` recovery across `10..15b` (`18` curves, `2` targets/curve = `36` targets/solver) and a `10x`-rho fixed-budget hit-rate audit at `16..18b` (`6` curves, `4` targets/curve = `24` targets/solver), do all four metaheuristics (`hill_climb_restarts`, `simulated_annealing`, `parallel_tempering`, `genetic_algorithm`) scale as $\Omega(N)$ (`OLS slope >= 0.90`, `~1.00`) — strictly `2x` worse exponent than `W = 16` Pollard $\rho$ (`alpha_rho ~ 0.50`) — losing monotonically by `> 20x..500x` by `14..15b` and hitting `0%` at `18b` under `10x` Pollard $\rho$'s `ops30` budget `[pcc:unverified]`?
- **Q4 (Machine-Checked Foundations in Zero-Dep Core Lean 4):** Can we formally prove No-Free-Lunch permutation-invariance symmetry, the `d`-regular white-noise local-minima expectation `(d + 1) * E[#local_min] = N` (`1/(b+1)` hypercube & `1/3` cyclic line), exact hypercube autocorrelation `rho(1) = 1 - 2/b` vs `0` for white noise, the `Omega(N)` memoryless-search expected-hitting-time lower bound (`E[T] >= (N+1)/2`) and `Omega(sqrt(N))` gap against birthday/Pollard $\rho$, and the `r_FDC = 0` drift-vanishing & basin-collapse theorems in zero-dep core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`) `[pcc:unverified]`?

## 2. Panel 1: Positive Controls (`16..32b` Synthetic Funnels & `16..24b` Live Smart Anomalous Curves)

### 2.1 Control 1A — Smooth / Monotone Landscapes (`16..32b`)
Deterministically sampled from `SEEDS.json` (`panel1a_smooth_gen`) across bit-lengths `[16, 18, 20, 22, 24, 26, 28, 30, 32]` (`2` targets per bit-length = `18` instances per landscape):
1. **`L_ham_k(k) = popcount(k ^ k*)`** on $\{0, 1\}^b$ (`N = 2^b`) under the `b`-hypercube bit-flip neighborhood `k ^ (1 << j)` (`deg = b`).
2. **`L_mod(k) = min(|k - k*|, N - |k - k*|)`** on $\mathbb{Z}/2^b\mathbb{Z}$ (`N = 2^b`) under the binary-stride cyclic neighborhood `{ (k +- 2^j) mod N : 0 <= j < b }` (`deg = 2b`) for optimization, plus unit cyclic line `k +- 1` (`deg = 2`) for Weinberger autocorrelation calibration.

For every instance, execute all four exact optimizers (`hill_climb_restarts`, `simulated_annealing`, `parallel_tempering`, `genetic_algorithm`) and verify:
- `100.0%` (`144/144`) exact recovery `k_rec == k*`,
- OLS `log_2(evals)` vs `log_2(N) = b` slope `~0.04..0.14` (`O(b)..O(b^2)` vs `0.50` Pollard $\rho$, yielding `>> 100x..10,000x` speedup over $\sqrt{N}$ by `32b`),
- Exact Weinberger autocorrelation $\rho(1) = 1 - 2/b$ on `L_ham_k` (`0.875` at `16b`, `0.900..0.9375` across `20..32b`) and $\rho_{\text{cyc1}}(1) > 0.999$ on `L_mod`,
- Jones–Forrest $r_{\text{FDC}} \ge 0.99$ (`1.0000` exact on both `L_ham_k` and `L_mod`).

### 2.2 Control 1B — Live Smart Anomalous `#E(F_p) = p` `p`-Adic Distance Landscape (`16..24b`)
Deterministically construct `10` live anomalous prime-field elliptic curves (`2` each at `[16, 18, 20, 22, 24]b`) via class-number-1 CM ($D \in \{-11, -19, -43, -67, -163\}$, $p = (|D| v^2 + 1)/4$ prime, verifying `[p]G == O` with $G \ne \mathcal{O}$ so $\#E(\mathbb{F}_p) = p$ by Hasse's theorem).
- Implement the exact Hensel lift $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ and projective $[p]\tilde{P} \bmod p^2$ Smart elliptic logarithm $\phi_{\text{Smart}}: E(\mathbb{F}_p) \to \mathbb{F}_p$ normalized by $\psi(G)^{-1} \bmod p$ (using native `u128` arithmetic since $p^2 < 2^{50}$).
- Cross-check $\phi_{\text{Smart}}([k]G) == k \pmod p$ on random scalars on every curve.
- Define $L_{\text{Smart}}(k) = d_H(\phi_{\text{Smart}}([k]G), \phi_{\text{Smart}}(Q))$ (computing actual $[k]G \in E(\mathbb{F}_p)$ and live $\phi_{\text{Smart}}$ at every query!), verify:
  - `100.0%` (`40/40`) exact `[k_rec]G == Q` recovery by all four optimizers in $O(b)..O(b^2)$ evaluations,
  - `r_FDC == 1.0000`, `rho(1) = 1 - 2/b -> 0.875..0.917`,
  - `0` spurious local minima (`1,000` random steepest-descent starts per curve = `10,000/10,000` direct convergence to `k*` with `0` traps).

## 3. Panel 2: Exact Fitness-Landscape Geometry of Cold Prime-Order `E(F_p)` (`24` Curves `10..18b`)

### 3.1 Curve Corpus (`24` Cold Prime-Order `E(F_p)` Curves)
Deterministically sampled from `SEEDS.json` (`panel2_curve_gen`) across bit-lengths:
`[10, 10, 10, 11, 11, 11, 12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 17, 17, 18, 18]`.
Each curve $E: y^2 = x^3 + A x + B_c$ over $\mathbb{F}_p$ satisfies:
- Prime $p \in [0.95 \cdot 2^b, 2^b - 1]$ (ensuring near-full hypercube occupancy on `[1, N-1]`),
- Strictly prime order $N = \#E(\mathbb{F}_p) \in [0.93 \cdot 2^b, 2^b - 1]$ with $N \ne p$ (non-anomalous), $4A^3 + 27 B_c^2 \not\equiv 0 \pmod p$, and $j(E) \notin \{0, 1728\}$,
- Generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ and deterministic scalar-blind target $Q = [k^*]G$ with $k^* \in [2, N-2]$.

### 3.2 Five Natural Coordinate Objectives & Two Neighborhoods
For $P_k = [k]G = (x_k, y_k)$ and $Q = (x_Q, y_Q)$:
1. `L_abs(k) = |x_k - x_Q|`
2. `L_circ(k) = min(|x_k - x_Q|, p - |x_k - x_Q|)`
3. `L_ham(k) = popcount(x_k ^ x_Q)`
4. `L_xy(k) = |x_k - x_Q| + |y_k - y_Q|`
5. `L_s3(k) = |(x_k^2 mod p) - (x_Q^2 mod p)|`

Neighborhoods over valid scalar domain $V = \{1, \dots, N-1\}$:
1. **`hamming` (`b`-hypercube):** $N_H(k) = \{ k \oplus 2^j : 0 \le j < b \} \cap V$ (mean degree $\approx b$ since $N \ge 0.93 \cdot 2^b$).
2. **`cyclic` (additive):** Multi-scale additive neighborhood $N_C(k) = \{ (k \pm 1) \bmod N, (k \pm 2^j) \bmod N : 1 \le j < b \} \cap V$ for autocorrelation walks, AND exact unit cyclic line $N_{\pm 1}(k) = \{ (k - 1) \bmod N, (k + 1) \bmod N \} \cap V$ (`deg = 2`) for both autocorrelation and exhaustive local-minima census.

### 3.3 Landscape Ruggedness Metrics & Matched Random-Permutation Null
1. **Weinberger `1`-step & `2`-step Autocorrelation $\rho(1), \rho(2)$:** Computed exhaustively over all directed edges / 2-step random-walk paths on `10..13b` (`12` curves) and via `8,192` random-walk transitions per curve on `14..18b` (`12` curves), across all `5` objectives $\times$ `2` neighborhoods (`hamming` and `cyclic`). Standardized against matched random-permutation variance (`SE = 1 / sqrt(M_eff)` and empirical `32`-permutation null on `10..13b`).
2. **Jones–Forrest Fitness-Distance Correlation $r_{\text{FDC}}$:** Exact Pearson correlation between $L(k)$ and BOTH cyclic distance $d_{\text{cyc}}(k, k^*) = \min(|k - k^*|, N - |k - k^*|)$ and Hamming distance $d_H(k, k^*)$, computed exhaustively over all $k \in [1, N-1]$ on `10..13b` and over `8,192` uniform scalars per curve on `14..18b`, across all `5` objectives.
3. **Exhaustive Local-Minima & Steepest-Descent Basin-of-Attraction Census (`10..13b`, `12` curves, EVERY $k \in [1, N-1]$):**
   - Count every strict local minimum ($L(k) < L(k')$ for all $k' \in N(k)$) on BOTH the `b`-hypercube $N_H$ and the cyclic line $N_{\pm 1}$.
   - Compare the four continuous coordinate objectives (`L_abs`, `L_circ`, `L_xy`, `L_s3`) directly against BOTH the exact combinatorial white-noise laws `1 / (b + 1)` (and exact graph-degree $\frac{1}{|V|}\sum_{k \in V} \frac{1}{\deg(k)+1}$) and `1 / 3`, AND against `32` matched uniform permutations of the curve's exact fitness multiset.
   - For discrete `L_ham` (which has only `b + 1` integer levels and high tie probability), compare BOTH strict local minima and tie-broken strict local minima against the exact `32`-permutation matched-multiset null and `1 / (b + 1)` / `1 / 3`.
   - Trace deterministic steepest descent from EVERY $k \in [1, N-1]$ to its trapping local minimum to obtain the exact basin-of-attraction size $|B(k^*)|$ of the global optimum (verifying $|B(k^*)| = O(1)$ / fraction $\Theta(b/N)$ on hypercube and $\Theta(1/N)$ on cyclic line, vs `100.0%` on positive controls).

## 4. Panel 3: Live Metaheuristics Shootout vs Cold `W = 16` Pollard $\rho$ (`10..18b`)

### 4.1 Five Live Solvers & Shared Cost Accounting
All solvers use the exact same counted $\mathbb{F}_p$ arithmetic (`fmul`, `finv`, `ops30 = fmul + 30 * finv`) and exact curve-law verification `[k_rec]G == Q`. Primary Panel 3 objective: `L_abs(k) = |x([k]G) - x(Q)|` (hitting `L_abs(k) == 0` yields `x([k]G) == x(Q)`, from which checking `[k]G == Q` or `[N - k]G == Q` recovers the exact secret scalar `k*`).
1. **`hill_climb_restarts`**: Steepest-descent bit-flip hill-climbing evaluating all `b` Hamming neighbors via incremental `1`-EC-add updates `[k ^ 2^j]G = [k]G +- [2^j]G`; upon reaching any strict local minimum with `L > 0`, restarts from a fresh uniform random $k_0 \in [1, N-1]$.
2. **`simulated_annealing` (`SA`)**: Metropolis–Hastings single-bit-flip annealing with geometric cooling schedule `T(t) = T_0 * alpha^t` over `4 * b`-step epochs (`T_0 = 0.25 * p`, `T_min = 0.002 * p`), reheating/restarting across epochs to guarantee ergodicity and exact recovery.
3. **`parallel_tempering` (`PT`)**: Replica-Exchange MCMC with `R = 8` replicas across geometrically spaced temperatures `T_0 < ... < T_7` (`T_0 = 0.002 * p` to `T_7 = 0.50 * p`), running Metropolis bit-flip sweeps with exact adjacent-replica swap acceptance $\min(1, \exp((1/T_r - 1/T_{r+1})(L_r - L_{r+1})))$ and hot-replica mixing.
4. **`genetic_algorithm` (`GA`)**: Population size `32`, tournament selection (`k = 3`), uniform bitwise crossover, per-bit mutation `1 / b`, elitism (`2`), and diversity restart when population collapses to a single local trap.
5. **`pollard_rho_w16` (Reference Baseline)**: Cold `O(1)`-RAM Teske `W = 16`-adding walk with Brent cycle detection and deterministic restart on degenerate collisions (`peak_bytes < 2 KiB`).

### 4.2 Exact Recovery Shootout (`10..15b`) & Fixed-Budget Audit (`16..18b`)
- **Exact Verified Recovery (`10..15b`):** On all `18` curves (`10, 11, 12, 13, 14, 15b`; `3` curves per bit-length, `2` targets per curve = `36` targets/solver = `180` total solves), run ALL `5` solvers to `100.0%` exact verified `[k_rec]G == Q` recovery. Fit OLS log-log slopes (`95%` CIs) on `evals`, `group_ops`, `ops30`, and `wall_ms` vs $\log_2(N)$.
- **Fixed-Budget Hit-Rate Audit (`16..18b`):** On the `6` curves at `16, 17, 18b` (`2` curves per bit-length, `4` targets per curve = `24` targets), run `pollard_rho_w16` to `100.0%` exact verified recovery (`24/24`), then run all `4` metaheuristics under a strict **`10x` Pollard $\rho$ `ops30` budget** (matched to the mean `ops30` of Pollard $\rho$ at that curve's bit-length; `96` total fixed-budget runs) and record exact recovery hit rates (`0%` expected at `18b`).

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization

- File: `lean/McmcAnnealingLandscapeRuggedness.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 65` constructive theorems, `0 sorry`, standard axioms only (`#print axioms` verified), `lake build < 15 s`.
- Covers: (1) No-Free-Lunch permutation-invariance symmetry, (2) `d`-regular white-noise local-minima expectation `(d + 1) * E[#local_min] = N` (`1/(b+1)` hypercube & `1/3` cyclic line), (3) exact hypercube autocorrelation `rho(1) = 1 - 2/b` for Hamming distance vs `0` for uniform white noise, (4) exact memoryless-search `Omega(N)` expected-hitting-time lower bound (`E[T] >= (N+1)/2`) and strict `Omega(sqrt(N))` gap against birthday/Pollard $\rho$, and (5) `r_FDC = 0` drift-vanishing and steepest-descent basin-collapse theorems.

## 6. Invalidating & Censoring Conditions
- Any Panel 1 positive-control recovery failure (`< 100.0%`) or Smart `p`-adic homomorphism failure (`phi_Smart([k]G) != k mod p`) invalidates Panel 1.
- Any Panel 3 solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
