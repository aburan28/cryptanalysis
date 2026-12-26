# Protocol: Random Self-Reducibility (`RSR`) of Prime-Field `E(F_p)` ECDLP, Worst-Case to Average-Case Amplification, and the Weak-Pocket Obstruction Wall (`PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225`)

- **Study ID:** `PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225`
- **Expspec ID:** `EXP-PRSR-001`
- **Branch:** `research/prime-random-self-reducibility-pocket-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` public theorems, `0 sorry`), public synthetic prime-order and composite-order curves only.

## 1. Core Scientific Question

By Random Self-Reducibility (`RSR`) of prime-order elliptic curves $E(\mathbb{F}_p)$ (`#E = N` prime), sampling $(a, b) \leftarrow \mathbb{F}_N^* \times \mathbb{F}_N$ maps any worst-case challenge $Q = [k]G$ to $Q' = [a]Q + [b]G = [k']G$ with $k' = (a k + b) \bmod N$ uniformly distributed on $\mathbb{F}_N$, and recovers $k = (k' - b) a^{-1} \bmod N$. Consequently, any algorithm solving a $\delta$-fraction of keys in time $T_{\text{pocket}}$ immediately solves **every** worst-case key in expected time $T_{\text{eff}} = T_{\text{pocket}} / \delta$.

We test rigorously across five experimental and formal panels why `RSR` amplifies a genuine $O(1)$ weak-key pocket ($\delta \gg N^{-1/2}$) into a live sub-rho worst-case solver, yet strictly blocks every cold coordinate-defined pocket (small $x(Q)$, $B$-smooth $x(Q)$, low-Hamming-weight $x(Q)$) and every short-interval rerandomization pocket ($W = \delta N \implies T_{\text{eff}} = \sqrt{N / \delta} > \sqrt{N}$) on prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Control A — Live `RSR` Worst-Case Amplification):** Does our exact `RSR` rerandomizer on `24` prime-order curves (`12b..22b`) with worst-case adversarial keys placed strictly outside the pocket achieve `100.0%` exact `[k_rec]G == Q` recovery with geometric `1/delta` scaling across `delta in {1/4, 1/8, 1/16, 1/32}` (`A1`), and live sub-rho OLS slope `~ 0.25 << 0.50` beating matched `W = 16` `<-1>`-Pollard rho by `10x..100x+` at `20b..22b` for a planted `delta = N^{-1/4}` `O(1)`-pocket oracle (`A2`) `[pcc:unverified]`?
- **Q2 (Positive Control B — Composite Subgroup Non-Transitivity vs Prime-Order `F_N^*` Transitivity):** On `20` composite-order curves (`#E = d * r`, `d in {3, 5, 7, 11, 13}`), does invertible scalar multiplication `[a]Q` preserve `ord(Q)` and record `0/2,000` crossings from full-order points into `E[d]`, whereas on `20` prime-order curves `Q' = [a]Q + [b]G` hits every target point `R in E(F_p)` uniformly with `1/N` probability (`chi^2 / df ~ 1.0`, `100%` uniformity pass) `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field `delta`-Pocket Obstruction Audit):** Across `28` cold prime-order curves (`12b..18b`), does short-interval rerandomization (`W = delta * N`, `delta in {1, 1/4, 1/16, 1/64}` on `20` curves `12b..16b`) strictly inflate `T_eff(delta)` as `O(sqrt(N / delta))` (OLS slope `~ +0.50` in `1/delta`, `delta = 1/64` `~8x` worse than `delta = 1`), and do `28,000` pocket-conditioned points across small-`x`, `B`-smooth-`x`, and low-Hamming-`x` pockets (`delta in {1/4, 1/8, 1/16}`) confirm `obs / delta ~ 1.00`, `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits, and uniform KS pass (`0` key-space shrinkage) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks):** On `28` cold prime-order curves (`12b..18b`, `100%` verified `[k_rec]G == Q`), how do `rsr_planted_o1_pocket_control` (`28/28`), `pollard_rho_w16_neg` (`112/112`), `rsr_small_x_pocket_then_rho` (`112/112`), and `rsr_short_interval_kangaroo_d16` (`28/28`) compare in OLS log-log exponents (with bootstrap `95%` CIs), `fmul_eq`, wall time, and win rates `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can we machine-check the exact `RSR` affine bijection over `Fin N`, worst-case-to-uniform distribution invariance, prime-order transitivity vs composite subgroup obstruction, the exact short-interval Kangaroo penalty theorem (`T_eff >= c * sqrt(N / delta) > c * sqrt(N)`), coordinate pre-filter overhead, and the exact `RSR` sub-rho equivalence / contrapositive weak-pocket impossibility theorem in `lean/RandomSelfReducibilityPocketWall.lean` (`>= 105` public theorems, `0 sorry`, `v4.34.1`, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: Live `RSR` Worst-Case Amplification (`24` Curves `12b..22b`)

- **Corpus:** `24` synthetic prime-order curves $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ (`#E = N` prime, $j(E) \notin \{0, 1728\}$) across bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 20, 21, 21, 22, 22, 22]`.
- **Worst-Case Placement:** Every challenge key $k$ is explicitly placed outside the planted pocket (`k in [floor(N/2), N - 2]`, while planted pockets occupy `[0, W_pocket)` with `W_pocket <= N/4`).
- **A1 (Fixed-Density `delta in {1/4, 1/8, 1/16, 1/32}`):** `40` independent solves per `(curve, delta)` (`3,840` total solves) using fresh independent `(a, b) <- F_N^* x F_N`, `Q' = [a]Q + [b]G`. Verify `100.0%` `[k_rec]G == Q`, empirical `obs / (1 / delta) in [0.90, 1.10]`, and OLS log-log slope in `1 / delta` `~ +1.00`.
- **A2 (Sub-`sqrt(N)` Density `delta = N^{-1/4}` `O(1)`-Pocket Oracle vs `W = 16` `<-1>`-Pollard Rho):** Across all `24` curves (`4` seeded worst-case solves/curve = `96` solves, `24/24` curve-level verified), run `RSR` amplification (incremental `1`-EC-add randomized `RSR` walk from `Q'_0 = [a_0]Q + [b_0]G`, updating both `a_t` and `b_t` via a precomputed random basis of `[u_j]Q + [v_j]G` so `Q'_t = [a_t]Q + [b_t]G` holds identically on every trial) against matched `W = 16` `<-1>`-negation-map Pollard rho (`96/96` solves). Verify live sub-rho OLS slope `~ 0.25 << 0.50` in `trials` (and `<< 0.50` in `fmul_eq`) and `10x..100x+` speedup over `W = 16` `<-1>`-Pollard rho at `20b..22b`.

## 3. Panel 2 — Positive Control B: Composite Non-Transitivity vs Prime-Order Transitivity

- **Composite-Order Curves (`20` Curves, `12b..16b`):** Each curve has `#E = d * r` with `d in {3, 5, 7, 11, 13}`, `gcd(d, r) = 1`, `r > 100`, and a verified full-order point `Q` (`ord(Q) = d * r`, `[r]Q != O`, `[d]Q != O`) plus a `d`-torsion point `T = [r]Q` (`ord(T) = d`). Across `100` random invertible multipliers `a <- (Z / #E Z)^*` per curve (`2,000` trials total), verify:
  - `ord([a]Q) == ord(Q)` on `2,000/2,000` trials,
  - `[d]([a]Q) != O` (`0/2,000` crossings into `E[d]`), and
  - `[d]([a]T) == O` (`2,000/2,000` trapped in `E[d]`, `0/2,000` escapes).
- **Prime-Order Curves (`20` Curves, `7b..9b`):** On each prime-order curve `#E = N`, draw `30 * N` independent uniform `(a, b) <- F_N^* x F_N`, compute `Q' = [a]Q + [b]G`, bin all `N` points of `E(F_p)`, and run exact Pearson chi-squared test (`df = N - 1`, expected `30` hits per point). Verify `20/20` curves pass uniformity (`chi^2 / df ~ 1.0`, `p > 0.001`) and also confirm exact exhaustive hit multiplicity `N - 1` on the smallest curve.

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` `delta`-Pocket Obstruction Audit (`28` Curves `12b..18b`)

- **Corpus:** `28` cold prime-order curves (`4` per bit-length `12b..18b`, `#E = N` prime, `j not in {0, 1728}`).
- **Panel 3A (Short-Interval Rerandomization Trap):** On the `20` curves `12b..16b`, for `delta in {1, 1/4, 1/16, 1/64}` (`4` solves per cell = `320` solves total), set `W = ceil(delta * N)` and repeatedly rerandomize `Q' = [a]Q + [b]G` followed by a scalar-blind bounded Pollard Kangaroo on `[0, W)` capped at `4 * sqrt(W)` EC steps per trial (with strict outer trial cap `max(256, 24 / delta)`). Verify `100%` `[k_rec]G == Q` recovery, measure `T_eff(delta)` in EC steps and `fmul_eq`, and fit the OLS slope of `log2(T_eff)` vs `log2(1 / delta)` (predict `~ +0.50`, `delta = 1/64` `~8x` worse than `delta = 1`).
- **Panel 3B (Coordinate-Defined Cold Pockets):** Across all `28` curves (`12b..18b`), define three purely `x(Q')`-dependent pockets calibrated to exact density `delta in {1/4, 1/8, 1/16}`:
  1. `small_x`: `x(Q') < floor(delta * p)`,
  2. `smooth_x`: `x(Q')` is `B(p, delta)`-smooth (prime smoothness bound `B` chosen per `(p, delta)` to match `delta` most closely, recording both nominal `delta` and exact `F_p` density `delta_B`),
  3. `low_hw`: `popcount(x(Q')) < h_max` or `(popcount(x(Q')) == h_max && x(Q') < x_cut)` calibrated to exact density `delta`.
  Collect `1,000` pocket-conditioned points per curve (`28,000` total) via independent `(a, b) <- F_N^* x F_N`, `Q' = [a]Q + [b]G`, verifying `obs / delta ~ 1.00`, and audit `k' = (a k + b) mod N` via four scalar features (`MSB`, `LSB`, `k' mod 3`, `k' < N/2`), computing ROC-AUC, Miller–Madow bias-corrected `MI_bc` (bits), and uniform Kolmogorov–Smirnov (`KS`) test on `k' / N`.

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`)

Shared counted prime-field cost model: `fmul` (exact $\mathbb{F}_p$ multiplications/squarings), `finv` (exact $\mathbb{F}_p$ inversions), `fmul_eq = fmul + 30 * finv`, `steps` (EC operations / oracle queries), and `wall_us`. Compare four exact verified arms on identical seeded worst-case targets across all `28` curves (`12b..18b`):
1. `rsr_planted_o1_pocket_control` (`28/28` verified, `delta = N^{-1/4}` `O(1)`-pocket oracle),
2. `pollard_rho_w16_neg` (`28 * 4 = 112/112` verified, `W = 16` `<-1>`-negation-map Brent Pollard rho, `O(1)` RAM),
3. `rsr_small_x_pocket_then_rho` (`28 * 4 = 112/112` verified, rerandomize into `delta = 1/16` small-`x` pocket then solve with identical `W = 16` `<-1>`-Pollard rho, charging full pre-filter cost),
4. `rsr_short_interval_kangaroo_d16` (`28/28` verified, rerandomize + bounded `delta = 1/16` Kangaroo).

Compute OLS log-log exponents vs `log2(N)` with `2,000`-resample deterministic bootstrap `95%` CIs, `fmul_eq`, wall time, and pairwise win rates.

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization

- File: `lean/RandomSelfReducibilityPocketWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 105` public theorems, `0 sorry`, standard axioms only).
- Machine-checks: (1) constructive `RSR` affine bijection over `Fin N` with cardinality & worst-case-to-uniform distribution invariance, (2) prime-order `F_N^*` transitivity vs composite subgroup obstruction, (3) `RSR` amplification `T_eff = T_pocket / delta`, (4) exact short-interval Kangaroo penalty `(den * T_pocket)^2 >= c^2 * (den * num) * N > c^2 * num^2 * N`, (5) cold coordinate-pocket pre-filter penalty, and (6) `RSR` sub-rho equivalence & contrapositive weak-pocket wall.

## 7. Invalidating & Censoring Conditions
- Any failed `[k_rec]G == Q` verification in Panels 1, 3A, or 4 invalidates the run.
- Any composite-order crossing (`> 0/2,000`) or prime-order uniformity failure invalidates Panel 2.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 5.
- Any loop hitting a retry cap without solving is recorded censored and never silently dropped.
