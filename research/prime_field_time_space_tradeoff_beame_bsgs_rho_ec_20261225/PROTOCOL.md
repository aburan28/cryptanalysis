# Protocol: Branching-Program Time–Space Tradeoffs, Variable-Space BSGS, DP/Rainbow Precomputation, & Compact Bit-Advice vs Cold Prime-Order `E(F_p)` ECDLP (`PRIME-BRANCHING-PROGRAM-TIME-SPACE-TRADEOFF-BEAME-BSGS-RHO-EC-20261225`)

- **Study ID:** `PRIME-BRANCHING-PROGRAM-TIME-SPACE-TRADEOFF-BEAME-BSGS-RHO-EC-20261225`
- **Expspec ID:** `EXP-PBPT-001`
- **Wave:** Wave 106D
- **Branch:** `research/prime-time-space-tradeoff-beame-bsgs-rho-ec-20261225`
- **Base Commit:** `8e30ea7469`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `timeout 15 cargo test --release` `< 2 s`) and zero-dependency core Lean 4 (`lean/BranchingProgramTimeSpaceTradeoffEcWall.lean`, `leanprover/lean4:v4.34.1`, `>= 165` constructive theorems, `0 sorry`, `0` custom axioms, `[propext, Quot.sound]` only).

## 1. Core Scientific Question

Test rigorously whether **memory-intensive data structures, Hellman/Rainbow/Distinguished-Point (DP) preprocessing tables, variable-space Baby-Step Giant-Step (BSGS), or branching-program bit-advice tables** can break either:
1. the single-target (`K = 1`) total-work barrier $W_{\text{tot}} = P + T_{\text{online}} = \Omega(\sqrt{N})$, or
2. the Corrigan-Gibbs–Kogan (CGK) / Hellman / Bernstein–Lange online time–space tradeoff $S \cdot T_{\text{online}}^2 = \Omega(N)$

on coordinate-only prime-order $E(\mathbb{F}_p)$ ECDLP `[pcc:unverified]`.

- **Q1 (Panel 1 — Positive Control A: Variable-Space BSGS AM-GM U-Curve & Multi-Target DP Amortization):** Across `24` prime-order curves (`12..18b`) and `5` table-size schedules $S \in \{\lceil N^{1/6}\rceil, \lceil N^{1/4}\rceil, \lceil N^{1/3}\rceil, \lceil N^{1/2}\rceil, \lceil N^{2/3}\rceil\}$, does exact variable-space BSGS achieve `100%` (`120/120` curve-schedule cells) verified `[k_rec]G == Q` solves, exact online tradeoff $T_{\text{online}} \le \lceil N/S \rceil$ (`mean T*S/N ~ 0.50`), and a strict AM-GM total-work U-curve $W_{\text{tot}}(S) = S + T_{\text{online}}$ with its **unique global minimum at $S = \lceil\sqrt{N}\rceil$** on `24/24` curves? And across `16` prime-order curves (`12..15b`, `K = 32` targets/curve, `512/512` verified per `S`), does a live Distinguished-Point precomputed table of size $S \in \{\lceil N^{1/4}\rceil, \lceil N^{1/3}\rceil\}$ genuinely speed up online time $T_{\text{online}}$ as $S$ grows when amortized over `K = 32` targets, while keeping single-target total work $P + T_{\text{online}} \ge \Omega(\sqrt{N})$ and online work locked at $S \cdot T_{\text{online}}^2 = \Omega(N)$ `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B: Weak/Smooth-Subgroup Space Compression):** Across `24` smooth-order curves $E(\mathbb{F}_p)$ (`12..20b`, largest prime factor $q_{\max} \le 37$), does Pohlig–Hellman + tiny-table BSGS (`S = ceil(sqrt(q_max)) <= 7` entries) achieve `24/24` (`100%`) verified `[k_rec]G == Q` solves with tiny memory (`<= 7` points) and sub-rho total work (`OLS << 0.50`), proving our time–space harness immediately detects sub-rho compression whenever group-order structure exists `[pcc:unverified]`?
- **Q3 (Panel 3A — Cold Prime-Order Single-Target Total-Work Wall Across All Space Regimes):** Across `28` cold prime-order `E(F_p)` curves (`4` curves/bitwidth `12..18b`, `4` targets/curve = `112` solves per regime), do `0/28` curves achieve sub-rho total work (`OLS < 0.45`) in ANY of the `6` space regimes (`O(1)`-RAM `W = 16` negation Pollard $\rho$, `S = N^{1/4}`, `N^{1/3}`, `N^{1/2}`, `N^{2/3}` BSGS, and `S = N^{1/3}` single-target DP precomputation), with exact OLS slopes matching theory (`~0.75`, `~0.67`, `~0.50`, `~0.67`, `~0.67`, `~0.50`) and `O(1)`-RAM `W = 16` negation Pollard $\rho$ (`720 B` RAM) beating `S = N^{1/4}`, `N^{1/3}`, `N^{2/3}` BSGS and single-target DP precomputation on `28/28` curves `[pcc:unverified]`?
- **Q4 (Panel 3B — Compact Bit-Advice / Coordinate-Sketch Zero-Compression Wall):** Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `1,000` training points and `1,000` held-out targets/curve = `28,000` held-out targets), does a compact `S = ceil(N^{1/3})`-entry coordinate-hash / prefix sketch table fail to predict `LSB(k)` or compress search entropy (`0/28` leaking curves, `mean ROC-AUC ~ 0.50`, `MI_bc ~ 0`, `max |Z| < 3.5`, `0/28` curves beating CGK $S \cdot T^2 = \Omega(N)$) `[pcc:unverified]`?
- **Q5 (Panel 4 — E2E Head-to-Head Benchmark & Panel 5 — Pure Core Lean 4 Formalization):** Does the E2E head-to-head benchmark (`112/112` verified solves per arm) confirm `O(1)`-RAM `W = 16` negation Pollard $\rho$ (`720 B`, `OLS ~ 0.50`) matches `S = N^{1/2}` BSGS (`O(sqrt(N))` RAM, `OLS ~ 0.50`) asymptotically while decisively beating `S = N^{1/3}` BSGS (`OLS ~ 0.67`) and `S = N^{1/3}` single-target DP precomputation (`28/28` curve wins), and does `lean/BranchingProgramTimeSpaceTradeoffEcWall.lean` certify `>= 165` constructive theorems (`0 sorry`, `0` custom axioms, `[propext, Quot.sound]` only, `< 15 s` build) covering AM-GM BSGS, weighted AM-GM CGK cubic bound, Shoup pair-counting, multi-target amortization, and concrete `secp256k1` tradeoffs `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Exact Variable-Space BSGS AM-GM U-Curve & Amortized Multi-Target DP Table

### 2.1 Sub-Panel 1A — Variable-Space BSGS AM-GM U-Curve (`24` Curves `12..18b`)
- **Corpus:** `24` deterministic cold prime-order `E(F_p)` curves across `12..18b` (`SEEDS.json`, `j(E) not in {0, 1728}`, verified prime order $N = \#E(\mathbb{F}_p)$).
- **Schedules:** `5` table-size schedules $S \in \{\lceil N^{1/6}\rceil, \lceil N^{1/4}\rceil, \lceil N^{1/3}\rceil, \lceil N^{1/2}\rceil, \lceil N^{2/3}\rceil\}$ (`24 x 5 = 120` curve-schedule cells).
- **Protocol:** On each curve, draw `16` independent uniform random targets `k in [1, N-1]` and run exact variable-space BSGS across all `5` schedules (`120` cells, `1,920` individually verified `[k_rec]G == Q` solves).
- **Metrics:** Exact verification rate (`120/120` cells, `1,920/1,920` solves), `max(T_online / ceil(N/S)) <= 1.0`, `mean(T_online * S / N) ~ 0.50`, and exact AM-GM U-curve total work $W_{\text{tot}}(S) = S + \overline{T}_{\text{online}}(S)$ confirming unique global minimum at $S = \lceil\sqrt{N}\rceil$ on `24/24` curves.

### 2.2 Sub-Panel 1B — Amortized Multi-Target (`K = 32`) Distinguished-Point Table (`16` Curves `12..15b`)
- **Corpus:** `16` deterministic prime-order `E(F_p)` curves (`4` per bitwidth `12..15b`).
- **Protocol:** For each table size $S \in \{\lceil N^{1/4}\rceil, \lceil N^{1/3}\rceil\}$, set DP step scale $\theta = \max(2, \lfloor\sqrt{N/S}\rfloor)$, build a Bernstein–Lange DP table of `S` distinct DP endpoints (recording exact preprocessing group ops `P`), and then solve `K = 32` fresh uniform random targets online using the shared table (`512` solves per `S`, `1,024` total solves; falling back cleanly to online walk if an attempt misses so `100%` of targets solve and verify `[k_rec]G == Q`).
- **Metrics:** `512/512` (`100%`) verified solves per `S`, genuine online-time speedup (`mean T_online(N^{1/3}) < mean T_online(N^{1/4})`), amortized total work `P/32 + T_online`, single-target total work `P + T_online >= Omega(sqrt(N))`, and CGK product $S \cdot T_{\text{online}}^2 / N = \Omega(1)$.

## 3. Panel 2: Positive Control B — Weak/Smooth-Subgroup Space Compression (`24` Curves `12..20b`)

- **Corpus:** `24` deterministic smooth-order cyclic curves $E(\mathbb{F}_p)$ across `12..20b` (`q_max <= 37`, verified `[N]G == O` and `[N/q]G != O` for all prime factors `q | N`).
- **Solver:** Exact Pohlig–Hellman prime-power lifting + tiny-table BSGS (`S = ceil(sqrt(q_max)) <= 7` table entries).
- **Metrics:** `24/24` (`100%`) verified `[k_rec]G == Q` solves, peak baby-table entries `<= 7`, total group ops and OLS log-log slope `<< 0.50` vs `log_2(N)`.

## 4. Panel 3A & Panel 4: Cold Prime-Order Single-Target Total-Work Wall & E2E Head-to-Head Shootout (`28` Cold Curves `12..18b`)

- **Corpus:** `28` deterministic cold prime-order `E(F_p)` curves (`4` per bitwidth `12..18b`), `4` independent uniform targets per curve (`112` solves per regime, `672` total verified solves).
- **Six Space Regimes (`K = 1` single-target):**
  1. `pollard_rho_neg_w16`: `O(1)`-RAM `W = 16` `<-1>`-quotient Brent Pollard $\rho$ (`720 B` live working-set RAM),
  2. `bsgs_n14`: $S = \lceil N^{1/4}\rceil$ BSGS,
  3. `bsgs_n13`: $S = \lceil N^{1/3}\rceil$ BSGS,
  4. `bsgs_n12`: $S = \lceil N^{1/2}\rceil$ BSGS (optimal AM-GM BSGS),
  5. `bsgs_n23`: $S = \lceil N^{2/3}\rceil$ BSGS (over-allocated table),
  6. `dp_precomp_n13_k1`: $S = \lceil N^{1/3}\rceil$ single-target (`K = 1`) DP precomputation (`W_tot = P + T_online`).
- **Metrics:** `112/112` verified `[k_rec]G == Q` per regime, exact `W_tot = P + T_online` OLS log-log slopes with `95%` CIs, exact live peak RAM bytes + RAM OLS slopes, `ops30`, wall time, and per-curve win/loss counts against `pollard_rho_neg_w16`.

## 5. Panel 3B: Compact Bit-Advice / Coordinate-Sketch Branching-Program Zero-Compression Wall (`28` Cold Curves `12..18b`, `28,000` Held-Out Targets)

- **Corpus:** Same `28` cold prime-order `E(F_p)` curves (`12..18b`).
- **Protocol:** On each curve, sample `1,000` disjoint training pairs `(k_i, [k_i]G)` and build a compact `S = ceil(N^{1/3})`-entry coordinate-hash & prefix sketch table storing empirical `LSB(k)` counts per bucket (Laplace-smoothed posterior score). Evaluate strictly out-of-sample on `1,000` fresh cold targets `Q_j = [k_j]G` per curve (`28,000` total held-out targets).
- **Metrics:** Exact Mann–Whitney ROC-AUC, prediction accuracy, standardized `Z`-score vs `0.50`, Miller–Madow bias-corrected mutual information `MI_bc` (bits), implied CGK ratio `S * T_eff^2 / N`, and count of leaking curves (`|Z| >= 3.5` or `ROC-AUC > 0.56`).

## 6. Panel 5 (Formal Verification): Zero-Dependency Core Lean 4 (`v4.34.1`, `>= 165` Theorems)

- File: `lean/BranchingProgramTimeSpaceTradeoffEcWall.lean` (`leanprover/lean4:v4.34.1`, NO Mathlib, `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `[propext, Quot.sound]` only, `timeout 15 lake build`).
- Formalizes:
  1. Exact BSGS AM-GM total-work theorem `T * S >= N -> (T + S)^2 >= 4 * N`, unique minimum at `T = S`, and strict penalty of `N^{1/6}, N^{1/4}, N^{1/3}, N^{2/3}` schedules;
  2. Exact weighted AM-GM Corrigan-Gibbs–Kogan cubic bound `S * T^2 >= N -> 4 * (S + T)^3 >= 27 * N` via exact polynomial identity `4*(S+T)^3 - 27*S*T^2 = (T - 2*S)^2 * (4*T + S)`;
  3. Exact Shoup Generic Group Model pair-counting bound (`Q = P + T` queries produce at most `Q*(Q-1)/2` pairs, forcing `(P + T)^2 >= N` regardless of RAM `S`);
  4. Exact multi-target (`K >= 1`) vs single-target (`K = 1`) amortization & Kuhn–Struik scaling theorems;
  5. Branching-program bit-advice pigeonhole / counting bounds and Pohlig–Hellman smooth-order positive-control compression theorems;
  6. Concrete `secp256k1` (`N > 2^255`) tradeoff theorems (`S = 2^64 => T > 2^95`, `P + T > 2^127`, `S + T > 2^85`).

## 7. Invalidating & Censoring Conditions

- Any failed `[k_rec]G == Q` verification across Panels 1A, 1B, 2, 3A, or 4 invalidates that panel.
- Any smooth-order curve in Panel 2 with `q_max > 37` or failed `[N]G == O` / cyclicity check invalidates Panel 2.
- Any train/test target overlap in Panel 3B invalidates Panel 3B.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 5.
- Any command exceeding its wall timeout is recorded censored and never silently dropped.
