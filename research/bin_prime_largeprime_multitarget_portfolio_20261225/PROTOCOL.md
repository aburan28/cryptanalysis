# Protocol: Prime-Field `E(F_p)` & Binary Koblitz `E_a(F_{2^n})` Single/Double Large-Prime (`1LP`/`2LP`) Graph-Cycle IC and Multi-Target Batch IC / Restart Portfolios vs Kuhn–Struik Batch Rho (`BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225`)

- **Study ID:** `EXP-BPLM-001` (`BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225`)
- **Resolves & Closes:** `LEAD-ICB-large-prime-variants` and `LEAD-ICB-multi-target-and-portfolio`
- **Branch:** `research/bin-prime-largeprime-multitarget-portfolio-20261225` (branched off restored `origin/main`)
- **Scope & Verification Discipline:** Standalone toy-to-small-scale live end-to-end Rust solvers (`100%` of all DLP recoveries cryptographically verified via `[k_rec]G == Q` or `g^{k_rec} == h mod p`, zero mocks, zero scalar-leakage), plus machine-checked core Lean 4 (`v4.34.1`) proofs. Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`; zero `PCC-*` IDs are minted. No deployed curve break is claimed `[pcc:unverified]`.

---

## 1. Research Questions

1. **Q1 (`F_p^*` Positive Control — Live `0LP`/`1LP`/`2LP` Graph-Cycle IC vs Matched `F_p^*` Pollard Rho):** On `12` safe primes `p = 2q + 1` spanning `24..32` bits (`3` primes each at `24, 26, 28, 32` bits, `3` independent targets per prime = `36` targets), do genuine `1LP` and `2LP` (union-find + signed cycle extraction + 2-core peeling + sparse Wiedemann) index-calculus solvers dramatically reduce relation-collection trials vs `0LP` (`>= 2x–5x`) AND achieve strictly sub-rho scaling (`alpha < 0.50`) beating matched `F_p^*` Pollard rho `[pcc:unverified]`?
2. **Q2 (`LEAD-ICB-large-prime-variants` — `E(F_p)` & Binary Koblitz `E_a(F_{2^n})` `0LP`/`1LP`/`2LP` Graph-Cycle Audit):** On `12` prime-order prime-field curves `E(F_p)` (`14..20` bits, `|Aut| = 2` via `<-1>`) and `6` binary Koblitz curves `E_a(F_{2^n})` (`n in {17, 19, 23}`, `|Aut| = 2n` via `<-1, tau>`), do scalar-blind `1LP` (free-leg single large prime) and `2LP` (double large prime with full `G_LP` giant-component merging + 2-core peeling + sparse Wiedemann) overcome the `Omega(sqrt(N / |Aut|))` birthday barrier, or do they reduce to a birthday search in the expanded base `B \cup L_1` that loses to matched `W = 16` Pollard rho (with `<-1, tau>` quotient on Koblitz) at every scale `[pcc:unverified]`?
3. **Q3 (`LEAD-ICB-multi-target-and-portfolio` — Multi-Target Batch IC `L in {1, 4, 16, 64}` & IC+Rho Restart Portfolios vs Batch Kuhn–Struik Pollard Rho):** On `12` prime-order `E(F_p)` curves (`14..18` bits) and `6` binary Koblitz curves `E_a(F_{2^n})` (`n in {17, 19, 23}`), across batch sizes `L in {1, 4, 16, 64}` (`100%` verified `[k_j]G == Q_j`):
   - Does single-table Batch Kuhn–Struik Pollard rho empirically achieve exact `L^{+0.50}` total-work (`L^{-0.50}` per-target) scaling?
   - Does Batch IC (`S_setup + L * S_online`) ever beat Batch Kuhn–Struik rho, or does the break-even target count `L* = Omega(S_setup^2 / N_orb)` diverge with `N` (with `4 * S_setup * S_online / N_orb > 1` implying `L*_actual = infinity` by AM-GM)?
   - Can ANY time-sliced parallel portfolio `(p_IC, 1 - p_IC)` or sequential restart portfolio (`rho` up to cutoff `t_0`, then `IC`) beat pure Kuhn–Struik rho on the measured empirical solve-time distributions whenever `T_IC / E[T_rho] >= 1`, contrasted against a calibrated heavy-tailed NWUE positive control where restarts DO win `[pcc:unverified]`?
4. **Q4 (Core Lean 4 `v4.34.1` Formal Verification):** Can we constructively prove `>= 55` theorems (`0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `lake build < 15 s`) establishing the **Large-Prime Birthday Equivalence Theorem**, the **Kuhn–Struik Multi-Target & Batch-IC Amortization Theorem** (both `L* -> infinity` for `S_online = 0` and unconditional AM-GM no-breakeven for `4 S_setup S_online >= N`), and the **Restart Portfolio Dominance Theorem** (both sequential NBUE/IFR/Rayleigh/geometric and time-sliced parallel dominance, plus heavy-tail NWUE separation) `[pcc:unverified]`?

---

## 2. Exact Mathematical Models & Algorithms

### 2.1 Large-Prime Graph `G_LP`, Signed Cycle Extraction, 2-Core Peeling, & Sparse Wiedemann
Over any prime-order cyclic group `<G>` of odd prime order `r` (whether the order-`q` subgroup of `F_p^*` with `p = 2q + 1`, prime-order `E(F_p)` with `Aut = <-1>`, or the prime-order subgroup `r` of Koblitz `E_a(F_{2^n})` with `Aut = <-1, tau>` of order `2n`), let `B` be the factor base and `L_1` (`B \cap L_1 = \emptyset`) be the large-prime pool:
- Every `0LP` relation is a self-loop at `ROOT` directly yielding a linear equation over `Z / r Z` in `B`.
- Every `1LP` relation involves one element `q_1 \in L_1`, forming an edge `(ROOT, q_1)` in `G_LP`.
- Every `2LP` relation involves two elements `(q_1, q_2) \in L_1^2`, forming an edge `(q_1, q_2)` with exact `Z / r Z` coefficients in `G_LP`.
- **2-Core Peeling:** Repeatedly prune all degree-1 vertices in `G_LP` (excluding `ROOT`), preserving Euler cycle rank `E - V + C` identically.
- **Exact Signed Union-Find Cycle Extraction over `Z / r Z`:** Maintain connected components of `G_LP`, each either `ROOT`-ed (every vertex expressed explicitly in terms of `B` and `(G, Q)`) or unrooted (each vertex `v` expressed as `c_v * root_C + base(v)` mod `r`). Any closing edge `(u, v)` in the same component either cancels `root_C` (even/balanced cycle -> immediate full `B`-relation) or yields a non-zero multiple `d * root_C = base` (`d != 0 mod r`, invertible since `r` is prime -> immediately roots the entire component `C`).
- **Sparse Linear Algebra:** Solve the resulting full `B`-relation matrix over `Z / r Z` via **sparse Wiedemann** (random projection + Berlekamp–Massey minimal polynomial over `F_r` + Krylov null-vector synthesis, with deterministic seed fallback to sparse Gaussian elimination only if a Krylov projection is degenerate; all linear-algebra field ops charged truthfully).

### 2.2 Koblitz Curve Instantiation (`n in {17, 19, 23}`) & `<-1, tau>` Quotient
For binary Koblitz curves `E_a(F_{2^n}): y^2 + x y = x^3 + a x^2 + 1` (`a in {0, 1}`):
- `n = 17, a = 0` has `#E_0(F_{2^{17}}) = 130,972 = 2^2 * 137 * 239` (largest prime `r = 239`, `N_orb = 7`, too small for nontrivial `1LP`/`2LP` graphs).
- The five exact prime-subgroup Koblitz curves over `n in {17, 19, 23}` are: `K17_a1` (`#E = 2 * 65,587`, `N_orb = 1,929`), `K19_a0` (`#E = 4 * 130,873`, `N_orb = 3,444`), `K19_a1` (`#E = 2 * 262,543`, `N_orb = 6,909`), `K23_a0` (`#E = 4 * 2,095,853`, `N_orb = 45,562`), and `K23_a1` (`#E = 2 * 4,196,903`, `N_orb = 91,237`).
- To cover `>= 6` distinct Koblitz curve instances across `n in {17, 19, 23}`, we instantiate `K17_a1` under two distinct irreducible trinomial bases (`x^{17}+x^3+1` and `x^{17}+x^5+1`, yielding independent factor-base coordinate orderings) alongside `K19_a0`, `K19_a1`, `K23_a0`, and `K23_a1` (`6` Koblitz instances total).
- On every Koblitz curve, `\tau(x, y) = (x^2, y^2)` satisfies `\tau(G) = [\lambda_\tau] G` (`\lambda_\tau^2 - \mu \lambda_\tau + 2 \equiv 0 \pmod r`, `\mu = (-1)^{1-a}`), verified explicitly at startup; canonical orbit reduction `canon(P)` collapses the `2n`-element `<-1, \tau>` orbit into one canonical representative with exact `Z / r Z` multiplier `s * \lambda_\tau^{-j} mod r`.

### 2.3 Panel 2 Elliptic-Curve `0LP`/`1LP`/`2LP` Free-Leg Accounting
On each elliptic curve (`N_orb = (r - 1) / |Aut|`), we choose factor base `B` and disjoint large-prime pool `L_1` (`M = |B| + |L_1|`) strictly from canonical `x`-coordinates (100% scalar-blind). For `m = 2` free-leg decomposition `R = \pm U \pm V` (`U, V \in B \cup L_1`), we record BOTH:
1. **Full Live Charged Ops (`ops_full`):** `table_build + collection_ops + graph_merge_ops + la_ops` (every curve addition and `Z/rZ` field op charged truthfully).
2. **Idealized Oracle-Free Floor (`ops_oracle_floor`):** `setup_M + collection_trials + graph_merge_ops + la_ops` (zero table-build cost, crediting an idealized `1`-op `m=2` decomposition oracle).
Both accounting models are compared against matched `W = 16` cycle-escaped Pollard rho (`<-1>` on `E(F_p)`, `<-1, tau>` on Koblitz).

### 2.4 Panel 3 Batch IC, Kuhn–Struik Batch Rho, & Restart Portfolios
- **Arm A (Batch IC):** Pay `S_setup` once per curve (`table_build + collection + LA` for `0LP` or `1LP/2LP` tuned base), then solve each of the `L in {1, 4, 16, 64}` independent targets `Q_1, ..., Q_L` via live online descent (`rG + Q_j \in B \pm B`), verifying `[k_j]G == Q_j` for `100%` of targets.
- **Arm B (Batch Kuhn–Struik Pollard Rho):** Pure-`G` deterministic `r_step = 32` step function `P -> canon(P + u_{h(P)} G)` shared across all `L` targets with a single shared distinguished-point (DP) table and adaptive DP density (`< 6%` tail overhead). Target 1 runs `W = 16` parallel walks (`8` pure-`G` + `8` `Q_1`) to solve `k_1` and seed the known-log DP table; targets `Q_2, ..., Q_L` walk into the growing shared known-log table, solving every target and adding its trail's DPs to the shared table. Every recovered key is verified `[k_j]G == Q_j`.
- **Arm C (Restart Portfolios):** Evaluated directly on the empirical solve-time samples (`16` independent Kuhn–Struik replicates at `L = 1`, `8` replicates at `L in {4, 16, 64}`) across all `18` curves:
  - **Time-sliced parallel:** `W_par(p) = min(T_IC / p, T_rho / (1 - p))` for `p in {0.0, 0.05, 0.10, 0.20, 0.30, 0.50, 0.70, 0.90, 1.0}`.
  - **Sequential restart:** `W_seq(t_0) = min(T_rho, t_0) + 1_{T_rho > t_0} * T_IC` for `t_0 / E[T_rho] in {0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00}`.
  - **Heavy-tailed NWUE positive control:** Synthetic bimodal distribution (`50%` at `t = 1`, `50%` at `t = 100`, `E[T] = 50.5`, `T_IC = 60.0 > E[T]`), verifying that sequential restart at `t_0 = 2` achieves `E[W_seq] = 31.5 = 0.6238x` (`> 37%` speedup) when `T` is heavy-tailed NWUE.

---

## 3. Reproducibility, Verification & Hygiene
- PRNG: deterministic `splitmix64-v1` strictly seeded from immutable `SEEDS.json` (never modified after Commit 1).
- Rust crate (`native/`): zero external dependencies, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` with `0` warnings, `cargo test --release` `< 2 s`.
- Lean 4 (`lean/LargePrimeMultiTargetPortfolio.lean`): zero external dependencies, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `lake build` `< 15 s`.
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`, **`< 25 s`**), pinned Otto V0 verification (`otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`), `REPORT.svg` & `REPORT.pdf` (`< 64 KiB` each), and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
