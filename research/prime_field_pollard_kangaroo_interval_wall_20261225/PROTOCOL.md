# Protocol: Wave 85A — Pollard's Kangaroo (`lambda` Method), Gaudry–Schost Multi-Kangaroo, Galbraith–Pollard–Ruprai `<-1>`-Equivalence Kangaroo, Split-Interval `sqrt(M)` Penalty, & Cold Full-Range `W = N` Dominance by `<-1>`-Pollard Rho on Prime-Field `E(F_p)` (`PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225`)

- **Study ID:** `PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225`
- **Experiment ID:** `EXP-PPKG-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_pollard_kangaroo_interval_wall_20261225/SEEDS.json` (immutable after Commit 1)
- **Branch:** `research/prime-pollard-kangaroo-interval-wall-20261225`

## 1. Scientific Objective

This study resolves the exact algorithmic and structural boundary separating **short-interval ECDLP** (`k in [a, a + W]`, `W << N`) from **cold full-range ECDLP** (`k in [0, N)`, `W = N`) on prime-order short-Weierstrass elliptic curves `E(F_p)` across five preregistered panels [pcc:unverified]:

1. **Panel 1 — Positive Control A (Live Short-Interval `W = N^{1/2}` & `W = N^{3/4}` Kangaroo Sub-Rho Recovery, `24` Prime-Order Curves `12b..22b`):**
   Implements zero-dependency Distinguished-Point (`DP`) **Standard `2`-Kangaroo**, **Gaudry–Schost `4`-Kangaroo** (`2` tame + `2` wild centered on `[-W/2, W/2]`), and **Galbraith–Pollard–Ruprai (`GPR`) `<-1>`-Equivalence Kangaroo** (working on `E / <-1>` with deterministic cycle-escape) and verifies `100.0%` exact `[k_rec]G == Q` recovery with live sub-rho OLS exponents **`~ 0.25`** (`W = N^{1/2}`) and **`~ 0.375`** (`W = N^{3/4}`), strictly beating matched cold `W = 16` `<-1>`-Pollard rho (`OLS ~ 0.50`) by **`10x..100x+`** at `20b..22b` [pcc:unverified].
2. **Panel 2 — Positive Control B (Exact Constant-Factor Hierarchy on Centered Intervals `W = N`, `24` Curves `12b..16b`, `192` Solves per Algorithm):**
   Measures the exact empirical constant `C = E[group_ops] / sqrt(W)` across `4` solvers (`768` verified solves total): `standard_2_kangaroo` (`C ~ 2.00..2.20`) > `gaudry_schost_4_kangaroo` (`C ~ 1.65..1.85`) > `gpr_neg_kangaroo` (`C ~ 1.35..1.55`) > `pollard_rho_w16_neg` (`C ~ 0.89..1.05`), demonstrating that even with `<-1>` symmetry, full-range Kangaroo strictly loses to `<-1>`-Pollard rho [pcc:unverified].
3. **Panel 3 — Core Cold Full-Range `W = N` Obstruction (Split-Interval `M`-Bucket `sqrt(M)` Penalty & Zero Cold Interval Localization):**
   - **Panel 3A (`M in {1, 4, 16, 64}` across `20` Curves `12b..16b`):** Partitions `[0, N)` into `M` disjoint contiguous buckets of width `W = N / M` and sweeps Kangaroo across buckets until exact `[k_rec]G == Q` recovery (`100.0%`), verifying exact `sqrt(M)` total-work inflation (OLS slope in `log_2(M)` `~ +0.50`, `M = 64` **`~ 6x..8x` worse** than `M = 1`) [pcc:unverified].
   - **Panel 3B (`28,000` Cold Targets across `28` Curves `12b..18b`):** Audits whether coordinate-only observables (`x(Q)/p`, `y(Q)/p`, `Legendre(x(Q)/p)`, `x([2]Q)/p`) localize `k in [0, N)` into top/bottom half, quartile, or octant, testing `AUC in [0.493, 0.507]`, Miller–Madow bias-corrected `MI_bc <= 0.0002` bits, and full conditional entropy `H(k | obs) == log_2 N` [pcc:unverified].
4. **Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves `12b..18b`, `100%` Verified `[k_rec]G == Q`) [pcc:unverified]:**
   Head-to-head comparison on identical seeded instances of `planted_sqrt_n_gpr_kangaroo` (`28/28`), `pollard_rho_w16_neg` (`112/112`), `gpr_neg_kangaroo_full` (`112/112`), `gaudry_schost_4k_full` (`112/112`), `standard_2k_full` (`112/112`), and `split_16bucket_kangaroo` (`28/28`), reporting OLS log-log exponents with `2,000`-resample bootstrap 95% CIs, empirical `C = ops / sqrt(N)`, wall time, and exact win rates [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization (`lean/PollardKangarooIntervalWall.lean`):**
   Certifies `>= 105` constructive/algebraic theorems in zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, `< 15 s` build) covering exact Kangaroo & `<-1>`-negation scalar recovery, optimal jump-size AM-GM floor `(W + 4 m^2)^2 >= 16 W m^2`, split-interval `M`-bucket `sqrt(M)` inflation and arbitrary-partition Cauchy–Schwarz superadditivity `(sum s_i)^2 > sum W_i`, exact rational Kangaroo-vs-Rho constant ordering `pi/4 < 1.36^2 < 1.66^2 < 2.00^2` and interval crossover bounds, and cold zero-leakage interval conservation [pcc:unverified].

## 2. Algorithmic Specifications & Cost Accounting

All group operations are exact affine elliptic-curve additions and doublings on short-Weierstrass prime-order curves `E: y^2 = x^3 + A x + B (mod p)` (`p = 3 mod 4`, exact prime order `N = #E(F_p)` verified by Hasse-interval BSGS and deterministic Miller–Rabin). Point negation `-P = (x, p - y)` is counted as `0` group additions (standard `<-1>` equivalence convention). Every claimed recovery `k_rec` is checked by exact scalar multiplication `[k_rec]G == Q` [pcc:unverified].

1. **`standard_2_kangaroo` (DP `1` tame + `1` wild):**
   Shift `Q' = Q - [a + W/2]G = [k']G` (`k' in [-W/2, W/2]`). Tame starts at `[1]G` (`d_T = 1`), wild starts at `Q'` (`d_W = 0`). Positive coprime jump table (`R = 32`, `gcd = 1`) tuned to mean jump `m = max(1, round(0.50 * sqrt(W)))`. Alternating `1` tame step, `1` wild step, storing distinguished points `(x, y)` with density `theta = 2^{-dp_bits}` (`dp_bits = max(1, floor(log2(sqrt(W))) - 5)`). If wild exceeds `max_steps = ceil(12 * sqrt(W)) + 256` without collision, wild re-seeds at `Q' + [r]G` (counted in ops) to guarantee termination.
2. **`gaudry_schost_4_kangaroo` (DP `2` tame + `2` wild centered on unfolded `E(F_p)`):**
   Shift `Q' = Q - [a + W/2]G = [k']G`. Tame walks start uniformly in `[-W/4, W/4]` via a `1`-add triangle-wave Weyl cursor (`45%` of walks); wild-plus walks start in `Q' + [-W/2, W/2]` (`27.5%`) and wild-minus walks start in `-Q' + [-W/2, W/2]` (`27.5%`). Short DP walks (`R = 64` distinct positive jumps, bounded length `<= 8 / theta`) store `(x, y)` DPs and solve on any Tame-Wild or Wild+-Wild- collision (`2 k' = d_- - d_+ mod N`).
3. **`gpr_neg_kangaroo` (Galbraith–Pollard–Ruprai `<-1>`-Equivalence Kangaroo on `E / <-1>`):**
   Shift `Q' = Q - [a + W/2]G = [k']G`. Tame walks start in `[0, W/4]` (`45%` of walks) and wild walks start in `Q' + [-W/2, W/2]` (`55%` of walks) via `1`-add triangle-wave Weyl cursors. At each step, canonicalize `P` to `y <= p/2` (`P -> -P`, flipping `(sgn, d) -> (-sgn, -d)`), apply memoryless jump `s(x(P))` from `R = 64` distinct jumps, and abort the short walk immediately if `x(P)` repeats within the walk (memoryless cycle escape with zero merging distortion). Canonical DP `x`-keys solve on any `(sgn_1 - sgn_2) != 0` collision via `(sgn_1 - sgn_2) * k' = d_2 - d_1 (mod N)`.
4. **`pollard_rho_w16_neg` (Matched `W = 16` Teske Adding Walk with `<-1>` Negation):**
   Single-walk `r = 16` (width `W = 16`) Teske adding walk on `E / <-1>` with canonicalization `y <= p/2`, memoryless 2-cycle/self-hit restart, and DP table (`theta = 2^{-dp_bits}` with `dp_bits = max(1, floor(log2(sqrt(N))) - 5)`), recovering `k = (a_2 - a_1) * (b_1 - b_2)^{-1} mod N` on any non-degenerate `b_1 != b_2` collision.
5. **`split_M_bucket_kangaroo` (Panel 3A & Panel 4):**
   Partitions `[0, N)` into `M` disjoint contiguous intervals `[b_i, b_{i+1})` of width `W_i = b_{i+1} - b_i`. Sweeps `standard_2_kangaroo` across buckets `i = 0, ..., M-1` with per-bucket search budget `B_bucket = ceil(4.0 * sqrt(W_i))` on pass `1` (doubling budget on any subsequent pass if a rare tail exceeds `4 * sqrt(W_i)`), charging every group operation across all visited buckets until exact `[k_rec]G == Q` recovery.

## 3. Panel Curve & Trial Schedules

All curves and targets are deterministically generated from `SEEDS.json` via `splitmix64-v1`:
- **Panel 1:** `24` prime-order curves (`4` each at `b in {12, 14, 16, 18, 20, 22}`), `4` seeds/curve -> `96` solves per `(width, algorithm)` pair across `W = floor(N^{1/2})`, `W = floor(N^{3/4})`, and cold `pollard_rho_w16_neg` (`672` total verified solves) [pcc:unverified].
- **Panel 2:** `24` prime-order curves (`8` each at `b in {12, 14, 16}`), `8` seeds/curve -> `192` solves per algorithm x `4` algorithms = `768` total verified solves at `W = N` [pcc:unverified].
- **Panel 3A:** `20` prime-order curves (`6` at `12b`, `7` at `14b`, `7` at `16b`), `4` seeds/curve x `4` bucket counts `M in {1, 4, 16, 64}` = `320` total verified solves [pcc:unverified].
- **Panel 3B:** `28` prime-order curves (`7` each at `b in {12, 14, 16, 18}`), `1,000` cold targets/curve = `28,000` targets, `4` coordinate observables x `{half, quartile, octant}` localization tests [pcc:unverified].
- **Panel 4:** Same `28` curves (`7` each at `b in {12, 14, 16, 18}`): `planted_sqrt_n_gpr_kangaroo` (`28`), `pollard_rho_w16_neg` (`112`), `gpr_neg_kangaroo_full` (`112`), `gaudry_schost_4k_full` (`112`), `standard_2k_full` (`112`), `split_16bucket_kangaroo` (`28`) = `504` total verified E2E solves [pcc:unverified].

## 4. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any single failed `[k_rec]G == Q` verification across any panel (`0` tolerance) invalidates the study.
- Any curve failing exact prime-order verification or on-curve generator verification invalidates the study.
- Failure of Panel 1 positive controls (`W = N^{1/2}` slope outside `[0.20, 0.30]` or failing to beat cold rho by `>= 10x` at `20b..22b`) invalidates the study.
- Any `sorry`, custom `axiom`, or `native_decide` in `lean/PollardKangarooIntervalWall.lean`, or theorem count `< 105`, fails Panel 5.
- Every empirical number, ratio, exponent, and finding in `.md`, YAML, and PR body carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
