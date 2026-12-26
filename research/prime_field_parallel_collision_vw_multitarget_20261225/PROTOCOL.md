# Protocol: Parallel Collision Search (van Oorschot–Wiener `P`-Processor Distinguished-Point Rho), Multi-Target (`1`-of-`M` & `M`-of-`M`) Speedup, Fake Re-Randomization Cancellation, and Single-Target Total-Work Conservation on Prime-Field `E(F_p)` (`PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225`)

- **Study ID:** `PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225`
- **Expspec ID:** `EXP-PPVW-001`
- **Branch:** `research/prime-parallel-collision-vw-multitarget-20261225`
- **Base Commit:** `0f676a343`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` public theorems, `0 sorry`), synthetic prime-order curves `E(F_p)` (`12b..18b`) only.

## 1. Core Scientific Question

Why does van Oorschot–Wiener (`VW`) distinguished-point (`DP`) parallel collision search achieve linear `P`-fold wall-time speedup (`T_wall ~ sqrt(N) / P`) AND genuine multi-target `O(sqrt(N / M))` per-target (and precomputed-table online) speedup across `M` independent users (`Q_1, ..., Q_M`), YET fail to reduce **total work** `W = P * T_wall` below `Omega(sqrt(N))` for a single cold target `Q = [k]G` (even when `Q` is synthetically re-randomized into `M` shifted targets `Q_j = Q + [r_j]G` or solved cold as `1`-of-`M`)?

We resolve this across five tightly linked experimental and machine-checked panels:
- **Q1 (Panel 1 — Positive Control A):** Does exact `P`-processor VW distinguished-point collision search (`<-1>`-negation, `W = 16`, bounded fruitless-cycle escape) across `P in {1, 2, 4, 8, 16, 32}` on `20` prime-order `E(F_p)` curves (`14b..18b`) achieve linear wall-depth speedup (`P = 32` beating `P = 1` by `~20x..30x`, OLS slope in `P` `~ -0.95..-1.00`) while strictly conserving total work `W_total >= W_serial` in exact agreement with `E[W_total] = sqrt(pi * N / 4) + P / theta` (`R^2 > 0.95`) `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B):** Across `20` prime-order curves (`14b..18b`) and `M in {1, 4, 16, 64}` independent keys `Q_1, ..., Q_M = [k_j]G`, how do (a) cold **`M`-of-`M` all-keys batch recovery**, (b) curve-precomputed shared-table **`1`-of-`M` first-key recovery** (`W_pre = ceil(sqrt(M * N))`), and (c) cold zero-precomp **`1`-of-`M` first-key recovery** (`W_pre = 0`) scale in total work and per-target/online work as a function of `M` `[pcc:unverified]`?
- **Q3 (Panel 3 — Single-Target `M = 1` Conservation, DP Pareto Wall, & Fake Re-Randomization Collapse):** Across `28` cold prime-order `E(F_p)` curves (`12b..18b`), does sweeping `(P, theta) in {1, 4, 16} x {2^{-2}, 2^{-4}, 2^{-6}}` yield `0` sub-`sqrt(N)` total-work violations with invariant OLS exponent `~ 0.50` and exact tail-vs-table Pareto conservation `W_tail * S_DP ~ P * W_total`? And when a single target `Q` is expanded into `M = 64` shifted copies `Q_j = Q + [r_j]G`, do `100%` of cross-target `(Q_i, Q_j)` collisions (`~97%..98%` of all collisions under uniform `{G, Q_1..Q_64}` seeding) cancel `k` identically, keeping useful-collision total work `>= 1.00x` of single-target `M = 1` `[pcc:unverified]`?
- **Q4 (Panel 4 — Head-to-Head End-to-End Benchmarks):** On identical seeded instances across all `28` curves (`12b..18b`, `100%` verified `[k_rec]G == Q`), what are the exact OLS log-log exponents with bootstrap `95%` CIs, wall-depth vs total-work ratios, DP memory footprints, and win rates comparing `vw_genuine_mofm_64_per_target`, `vw_precomp_1of64_online`, `vw_cold_1of64_multitarget`, `vw_single_target_p1_w16`, `vw_single_target_p16_dp`, and `vw_fake_rerandomized_m64` `[pcc:unverified]`?
- **Q5 (Panel 5 — Core Lean 4 Formalization):** Can we prove all four core algebraic and combinatorial laws—Fake-Multi-Target `k`-Cancellation, Parallel Total-Work Conservation & Birthday Pair-Count Invariance (including the cold `1`-of-`M` birthday floor), VW Tail-vs-Communication Pareto AM-GM Inequality, and Kuhn–Struik Multi-Target Work Dichotomy—in zero-dependency core Lean 4 (`v4.34.1`, `>= 105` constructive public theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Corpus & Curve Verification (`28` Prime-Order `E(F_p)` Curves `12b..18b`)

Deterministically sampled from `SEEDS.json` (`corpus_curve_gen`) with `4` curves at each bit-length `b in {12, 13, 14, 15, 16, 17, 18}` (`28` curves total; indices `8..27` form the `20`-curve `14b..18b` corpus for Panels 1 and 2). Every curve `E: y^2 = x^3 + A x + B (mod p)` satisfies:
- `p` is prime of exact bit-length `b` (`2^{b-1} <= p < 2^b`),
- non-singular (`4 A^3 + 27 B^2 != 0 mod p`) and ordinary generic (`j(E) not in {0, 1728}`),
- exact group order `N = #E(F_p)` computed via exact Legendre-symbol sum and verified strictly prime (`N != p`, excluding anomalous curves),
- generator `G in E(F_p) \ {O}` verified to satisfy `[N]G == O`.

## 3. Walk Engines & Bounded Cycle-Escape Policy

### 3.1 Single-Target VW `P`-Processor `<-1>`-Negation `W = 16` Walk
- Canonical equivalence class: `canon(x, y) = (x, min(y, p - y))`; negating `P = [a]G + [b]Q` negates `(a, b) -> (-a mod N, -b mod N)`.
- `W = 16` deterministic random offsets `M_r = [alpha_r]G + [beta_r]Q` (`alpha_r, beta_r in [1, N-1]`).
- **Memoryless 1-step 2-cycle symmetry-breaking:** Given canonical `X`, let `r = h(x(X)) mod 16` and `S = X + M_r`. If `S != O` has `y(S) > (p-1)/2` and `h(x(S)) mod 16 == r` and `x(X) < x(S)`, advance index `r <- (r + 1) mod 16` so no canonical negation 2-cycle can form while preserving pure state-dependence `f(X)`.
- **Distinguished point (DP) predicate:** `x(X) & ((1 << d) - 1) == 0` (`theta = 2^{-d}`).
- **Strict walk bound & fruitless-cycle escape:** Every trail is bounded by `L_max = 20 * (1 << d)` (`20 / theta`) steps. Any trail reaching `L_max` without hitting a DP is aborted, its steps are charged to `total_steps` (and logged in `fruitless_escapes`), and the processor reseeds cleanly at a fresh deterministic `(a_0, b_0)`.
- **Synchronous `P`-processor lockstep execution:** In each round `t`, all `P` processors execute one step simultaneously; when a DP collides in the shared DP table, exact recovery `k_rec = (a_2 - a_1) * (b_1 - b_2)^{-1} mod N` (checking both `+-` sign alignments) is verified via `[k_rec]G == Q`.

### 3.2 Multi-Target VW DP Walk (Pure-`G` Offsets, `W = 16`)
- Offsets are pure generator multiples `M_r = [alpha_r]G` (`r = 0..15`), so any trail starting at `[a_0]G + s_0 Q_j` (`s_0 in {0, +1}`, or `{0, +1, -1}` under negation) maintains an exact sparse linear form `[a_t]G + s_t Q_j`.
- **Panel 2 (`M`-of-`M` All-Keys Batch Recovery, zero precomp):** Uses `<-1>`-negation pure-`G` walk (`W = 16`, `d = 2`, `theta = 1/4`) with a weighted Union-Find component graph over `{0 (known G-root), 1..M}`. A collision between `X_1 = [a_1]G + s_1 Q_i` and `X_2 = [a_2]G + s_2 Q_j` solves an entire connected component whenever (i) one side is known (`G`-root or solved key) or (ii) an opposite-sign cycle closes (`+-2 k_root = c mod N`), and merges distinct unknown components via `k_j = +-k_i + c mod N`. Solved targets are immediately retired so subsequent trails focus solely on remaining unsolved targets. Every recovered key verifies `[k_j]G == Q_j`.
- **Panel 2 (`1`-of-`M` Precomputed Curve `G`-Table vs Cold Online `1`-of-`M`):**
  - *Precomputed curve `G`-table (`W_pre = ceil(sqrt(M * N))`):* Pre-populates a shared pure-`G` DP table with `W_pre` steps of `G`-trails (`s = 0`), then runs online trails from `{Q_1, ..., Q_M}` until the first target hits the table and verifies `[k_j]G == Q_j`. Records BOTH `online_steps` (`~ O(sqrt(N / M))`) and `total_steps = W_pre + online_steps` (`>= 2 sqrt(N)`).
  - *Cold online `1`-of-`M` (`W_pre = 0`):* Runs the exact same multi-target VW DP engine from an empty table (`G` + `{Q_1, ..., Q_M}`) until the first key verifies `[k_j]G == Q_j`, testing empirically whether cold `1`-of-`M` breaks `Omega(sqrt(N))`.
- **Panel 3B (Fake Multi-Target Re-Randomization `Q_j = Q + [r_j]G`, `M = 64`):** Uses the non-negated pure-`G` additive multi-target walk (`s = +1` for `Q_j`, `s = 0` for `G`, `W = 16`, `d = 2`), tracking exact counts of all collisions, cross-target `(Q_i, Q_j)` `k`-cancelling collisions (`Q_i - Q_j = [r_i - r_j]G`, `0 * k = 0`), and useful `(Q_j, G)` solving collisions under both uniform `{G, Q_1, ..., Q_64}` seeding and optimal `50/50` `G`-vs-`Q_j` seeding.

## 4. Panel Specifications

1. **Panel 1:** `20` curves (`14b..18b`) x `P in {1, 2, 4, 8, 16, 32}`: primary `d = 1` (`12` seeds/cell = `1,440` solves) + tail-overhead `d = 3` (`8` seeds/cell = `960` solves). Fit `T_wall` OLS slope in `P` with bootstrap `95%` CI, measure `P = 32` vs `P = 1` wall-depth speedup, and compute exact `R^2` of observed mean `W_total` vs `sqrt(pi * N / 4) + P / theta`.
2. **Panel 2:** `20` curves (`14b..18b`) x `M in {1, 4, 16, 64}` (`4` seeds/cell = `320` runs per mode): measure `M`-of-`M` total & amortized per-target work (`100%` of all `M` keys verified), precomputed-table `1`-of-`M` online & total work (`100%` verified), and cold `1`-of-`M` total work (`100%` verified). Fit OLS log-log slopes in `M` with bootstrap `95%` CIs.
3. **Panel 3A:** `28` curves (`12b..18b`) x `P in {1, 4, 16}` x `d in {2, 4, 6}` (`4` seeds/cell = `1,008` verified solves). Verify `0` sub-`sqrt(N)` violations, OLS slope `~ 0.50` in every cell, and DP Pareto tradeoff (`W_tail ~ P / theta` vs `S_DP ~ theta * W_total`).
4. **Panel 3B:** `28` curves (`12b..18b`) x `4` seeds (`112` verified solves per seeding): expand single `Q` into `M = 64` shifted copies `Q_j = Q + [r_j]G`, measure exact `k`-cancellation fraction and useful-collision total-work ratio vs single-target `M = 1`.
5. **Panel 4:** `28` curves (`12b..18b`, `100%` verified) head-to-head across `vw_genuine_mofm_64_per_target`, `vw_precomp_1of64_online`, `vw_cold_1of64_multitarget`, `vw_single_target_p1_w16`, `vw_single_target_p16_dp`, and `vw_fake_rerandomized_m64` with `1,000`-resample bootstrap `95%` CIs, memory (`bytes`), and win rates.
6. **Panel 5:** Zero-dep core Lean 4 (`lean/ParallelCollisionVwMultiTarget.lean`, `v4.34.1`, `>= 105` constructive public theorems, `0 sorry`, standard axioms only, `< 15 s` build).

## 5. Invalidating & Censoring Conditions
- Any recovered discrete log failing `[k_rec]G == Q` (or `[k_j]G == Q_j`) invalidates the panel.
- Any walk hitting a hard safety cap without resolving is reported as censored and never silently dropped.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
