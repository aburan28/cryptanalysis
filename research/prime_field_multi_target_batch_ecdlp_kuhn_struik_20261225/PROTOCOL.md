# Protocol: Wave 104B — Prime-Field `E(F_p)` Multi-Target Batch ECDLP, Kuhn–Struik Scaling, and the Self-Shifted Single-Target Collision Wall (`PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225`)

- **Study ID:** `PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225`
- **Experiment ID:** `EXP-PBAT-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_multi_target_batch_ecdlp_kuhn_struik_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

In **Multi-Target Batch ECDLP** (Kuhn–Struik 2001 / Oorschot–Wiener 1999), solving `T` genuinely independent targets `Q_1, ..., Q_T` on the same prime-order elliptic curve `E(F_p)` using a shared distinguished-point (DP) table or shared baby-step table achieves total work `W_tot(T) = Theta(sqrt(T * N))` — delivering a genuine **`sqrt(T)` amortized per-target speedup** `W_tot(T) / T = Theta(sqrt(N / T))` [pcc:unverified].

This study methodically tests and formally certifies **why** this genuine `sqrt(T)` multi-target amortization **never** yields any sub-rho speedup on a **single cold target `Q`**: synthesizing `T` self-shifted copies `Q_i = Q + [r_i]G` still obeys total group work `W_tot(T) = Omega(sqrt(N))` for all `T >= 1` (zero speedup for `T <= sqrt(N)`), and strictly degrades to `W_tot(T) >= T >> sqrt(N)` once `T > sqrt(N)` [pcc:unverified].

The study is structured into five rigorous panels:

1. **Panel 1 (Positive Control A — Live Multi-Target Oorschot–Wiener / Kuhn–Struik Batch Pollard Rho):**
   Implements exact zero-dep `#![forbid(unsafe_code)]` Rust multi-target DP negation-map Pollard rho with dynamic affine-DSU target retirement across `24` prime-order `E(F_p)` curves (`12..18b`) and batch sizes `T in {1, 4, 16, 64}` (`2,040` total target recoveries across all cells) [pcc:unverified].
2. **Panel 2 (Positive Control B — Live Batch BSGS Amortization):**
   Verifies exact Batch BSGS with optimal baby-step table `B = ceil(sqrt(T * N))` across `16` prime-order `E(F_p)` curves (`12..18b`, `T in {1, 4, 16, 64}`, `1,360` total target recoveries), confirming `W_tot(T) <= 2 * sqrt(T * N)` and `OLS ~ +0.50` in both `log2(T)` and `log2(N)` [pcc:unverified].
3. **Panel 3A (Exact Refutation of the Self-Shifted Single-Target Fallacy `Q_i = Q + [r_i]G`):**
   Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` cold targets per curve = `112` targets per `T`, `560` solves total) and `T in {1, 4, 16, 64, 256}`, honestly charges every shift addition `Q_i = Q + [r_i]G` plus every walk step until the first collision recovering `k`, testing invariance (`|Welch Z| < 2.0` vs `T = 1`) for `T <= sqrt(N)` and degradation `W_tot >= T >> sqrt(N)` for `T > sqrt(N)` [pcc:unverified].
4. **Panel 3B (Cold `E(F_p)` Multi-Target Pairwise Difference & Cross-Target Leakage Wall):**
   Across the same `28` cold prime-order `E(F_p)` curves (`12..18b`) with `T = 64` simultaneous cold targets per curve (`1,792` targets, `56,448` unordered target pairs), evaluates ROC AUC, Hanley–McNeil null Z-scores, and Miller–Madow bias-corrected mutual information `MI_bc` between pairwise public coordinate features (`x(Q_i) - x(Q_j) mod p`, `x(Q_i)/x(Q_j) mod p`, `x(Q_i - Q_j)`) and secret pairwise labels (`(k_i - k_j mod N) < N/2`, `LSB(k_i ^ k_j)`), calibrated against an additive-group positive control [pcc:unverified].
5. **Panel 4 (E2E Head-to-Head Benchmarks) & Panel 5 (Core Lean 4 Formalization):**
   - Panel 4 directly compares single-target `W = 16` negation-map Pollard rho (`112/112` solves, `O(1)` RAM), genuine `T = 64` multi-target Oorschot–Wiener DP rho (`1,536/1,536` solves), and self-shifted `T`-copy single-target rho (`T = 1..256`, `560/560` solves) on matched `12..18b` prime-order curves [pcc:unverified].
   - Panel 5 formalizes the exact collision-counting, self-shifted invariance, Kuhn–Struik batch AM-GM, `1`-of-`T` security floor, and concrete `secp256k1` theorems in zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) [pcc:unverified].

## 2. Curve Ensemble & Deterministic Generation

All curves are ordinary (`#E(F_p) != p`) short-Weierstrass prime-order curves `E(F_p): y^2 = x^3 + A x + B` with `b`-bit primes `p in (2^{b-1}, 2^b)` and prime group order `N = #E(F_p)` verified exactly via full quadratic-character point counting plus exact generator order check `[N]G == O` (`G != O`):
- **Panel 1:** `24` curves (`6` each at `b in {12, 14, 16, 18}`).
- **Panel 2:** `16` curves (`4` each at `b in {12, 14, 16, 18}`).
- **Panel 3A, 3B, 4:** `28` curves (`7` each at `b in {12, 14, 16, 18}`).

## 3. Exact Algorithm & Accounting Rules

### 3.1 Panel 1 — Multi-Target Oorschot–Wiener / Kuhn–Struik DP Negation Pollard Rho
- Shared negation-map `r`-adding walk (`R = 16` steps `S_j = [u_j]G`), canonicalizing every point `P = (x, y)` to `can(P) = (x, min(y, p - y))` and tracking exact linear representation `(a, b, target_idx)` with `b in {+1, -1}` (`P = [a]G + [b]Q_i`).
- Distinguished-point predicate `(mix64(x) & dp_mask) == 0` with `dp_bits = (b - 12) / 2` (`1/theta in {1, 2, 4, 8}` for `b in {12, 14, 16, 18}`, strictly independent of `T`).
- Round-robin advancement across all currently unsolved target walkers; shared `HashMap<u64, DpEntry>` + affine Disjoint Set Union (DSU) merging cross-target relations `b_1 Q_i - b_2 Q_j = (a_2 - a_1) G` and retiring entire connected components immediately upon hitting any known-dlog DP or any opposite-sign intra-component collision (`+/- 2 Q_r = delta G`).
- Every recovered scalar `k_i` is certified by exact elliptic curve scalar multiplication `[k_i]G == Q_i`.
- Recorded metrics per `(curve, T)`: total group operations `W_tot(T)`, amortized ops per target `W_tot(T) / T`, parallel rounds to first target solved `R_first(T)`, total ops to first target `W_first_tot(T)`, and OLS slopes in `log2(T)` and `log2(N)`.

### 3.2 Panel 2 — Batch BSGS with `B = ceil(sqrt(T * N))`
- For each `(curve, T)`, compute `B = ceil(sqrt(T * N))`, build the shared baby-step table `{[j]G : 0 <= j < B}` (`B - 1` group additions), compute `Step = -B G` (`1` addition + negation), and run giant steps for each of the `T` targets until `[k_i]G == Q_i` is recovered and verified.
- Count every baby-step and giant-step group operation honestly (`W_tot(T)`), verifying `W_tot(T) <= 2 * sqrt(T * N)` across all `64` `(curve, T)` cells.

### 3.3 Panel 3A — Self-Shifted Single-Target Fallacy Refutation
- On `28` curves (`4` cold targets/curve = `112` targets per `T`), synthesize `T in {1, 4, 16, 64, 256}` shifted copies `Q_0 = Q`, `Q_i = Q_{i-1} + S_{i % R}` (`T - 1` shift additions honestly charged — the minimum possible `1` op/shift), then run the identical negation-map DP Pollard rho round-robin across the `T` walkers until the first collision recovers `k` (`[k_rec]G == Q`).
- Total work `W_tot(T) = (T - 1) + walk_ops`. Compare every `T in {4, 16, 64, 256}` against `T = 1` via two-sample Welch `Z` per bit size and pooled, plus `OLS` in `log2(N)`.

### 3.4 Panel 3B — Cross-Target Pairwise Leakage Wall
- `28` curves x `T = 64` targets (`1,792` targets, `56,448` pairs).
- Three pairwise public features (`x_diff_mod_p`, `x_ratio_mod_p`, `x_point_diff`) x two pairwise secret labels (`dk_half`, `xor_lsb`) = `6` channels per curve (`168` total tests).
- Report mean AUC, max `|Z|` (Hanley–McNeil null SE), mean & max `MI_bc` (8-bin Miller–Madow bias-corrected mutual information), curve-level leak count (`|Z| >= 4.0` Bonferroni threshold; also check `max |Z| < 3.5`), and additive-group positive control (`AUC ~ 1.0`, `MI_bc ~ 1.0`, `|Z| > 30`).

### 3.5 Panel 4 — E2E Head-to-Head Benchmark
- Single-target `W = 16` negation-map Pollard rho with `O(1)`-RAM Brent cycle detection on the exact same `28 x 4 = 112` targets as Panel 3A, compared head-to-head against Panel 1 (`T = 64` genuine multi-target) and Panel 3A (`T = 1..256` self-shifted single-target).

### 3.6 Panel 5 — Core Lean 4 Formalization
- File: `research/prime_field_multi_target_batch_ecdlp_kuhn_struik_20261225/lean/MultiTargetBatchEcdlpKuhnStruikWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`.

## 4. Invalidation & Epistemic Hygiene Rules

- `SEEDS.json` is frozen in Commit 1 and never modified thereafter.
- Any failed `[k_rec]G == Q` verification in Panel 1, 2, 3A, or 4 invalidates the study.
- Any failure of Panel 1 (`sqrt(T)` batch speedup) or Panel 2 (`W_tot <= 2 * sqrt(T * N)`) or Panel 3B's additive positive control invalidates the study.
- Every empirical number, ratio, slope, count, or timing claim in `.md`, `.yaml`, `docs/ACTIVE.md`, and PR prose carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
