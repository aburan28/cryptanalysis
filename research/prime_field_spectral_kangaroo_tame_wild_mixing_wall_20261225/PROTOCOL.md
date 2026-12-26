# Protocol: Spectral Kangaroo Tame–Wild Mixing Wall on Prime-Order `E(F_p)` (`PRIME-ELLIPTIC-CURVE-SPECTRAL-KANGAROO-TAME-WILD-MIXING-WALL-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-CURVE-SPECTRAL-KANGAROO-TAME-WILD-MIXING-WALL-20261225`
- **Expspec ID:** `EXP-PKNG-001`
- **Branch:** `research/prime-spectral-kangaroo-tame-wild-mixing-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, slope, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 150` theorems, `0 sorry`, standard axioms only), public synthetic prime-order curves only.

## 1. Research Questions

Pollard's Lambda / Kangaroo method (`2.0 * sqrt(W)`), Gaudry–Schost / Galbraith–Pollard–Ruprai 4-kangaroo (`1.71 * sqrt(W)`), and Galbraith–Ruprai negation-map equivalence-class kangaroo (`1.36 * sqrt(W)`) achieve the sharpest known **constant-factor** improvements for bounded-interval `E(F_p)` ECDLP using `O(1)` distinguished-point RAM. We test methodically and prove formally why step-size tuning, multi-kangaroo swarms (`M = 2, 4, 8`), negation equivalence classes, and coordinate-structured jump partitions (`x mod r`, Legendre-weighted, `y`-parity-biased) can ONLY compress the leading constant (`2.0 -> ~1.36`) and NEVER breach the `Theta(sqrt(W))` / `Theta(sqrt(N))` asymptotic exponent on cold full-interval prime-order `E(F_p)`:

- **Q1 (Positive Control A — Narrow-Interval `O(N^{1/4})` Recovery):** Across `24` prime-order `E(F_p)` curves (`14..22b`, `96` targets `k in [a, a + W]` with `W = floor(sqrt(N))`), do our zero-dependency Rust distinguished-point kangaroo engines (classical 2-kangaroo, 4-kangaroo GPR/GS, and Galbraith–Ruprai negation-map kangaroo) recover `96/96` (`100.0%`) exact `[k_rec]G == Q` discrete logs at OLS scaling slope `~ 0.25 << 0.50`, beating full-range `W = 16` Pollard rho by `> 10x` at `22b` `[pcc:unverified]`?
- **Q2 (Positive Control B — AM-GM U-Curve & Multi-Kangaroo Compression):** Across `16` prime-order curves (`14..18b`, full interval `W = N`, `64` targets), does sweeping normalized mean step `c = m / sqrt(W) in {0.15, 0.25, 0.375, 0.50, 0.75, 1.00}` for classical 2-kangaroo trace the exact convex AM-GM U-curve `S(c) = 2c + 1/(2c)` minimized near `c = 0.50` (`~ 2.0 * sqrt(W)`) and degraded smoothly at both `0.15` and `1.00`, while 4-kangaroo and negation-map kangaroo compress the leading constant from `~ 2.0` down toward `~ 1.4..1.7`, and `M in {2, 4, 8}` parallel swarms preserve `Theta(sqrt(W))` total group operations `[pcc:unverified]`?
- **Q3 (Cold Full-Interval `Theta(sqrt(N))` Lock & Jump-Partition Invariance):** Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` targets/curve = `112` solves per family, `448` kangaroo solves total), do all `4` kangaroo families—(1) classical 2-kangaroo (hash-of-`x`), (2) 4-kangaroo GPR/GS (hash-of-`x`), (3) Galbraith–Ruprai negation-map kangaroo, and (4) coordinate-structured jump partition (`x mod r` + Legendre `(x/p)`-weighted + `y`-parity-biased)—achieve `112/112` (`100.0%`) recovery while remaining strictly locked at OLS slope in `[0.44, 0.56]`, with coordinate-structured partitions yielding zero speedup over hash-of-`x` (`|Welch Z| < 2.0`) `[pcc:unverified]`?
- **Q4 (Walk-Mixing, Birthday-Overlap Constant Floor, Non-Homing & Head-to-Head vs Pollard Rho):** Across the `28` cold curves (`112` solves/engine), do normalized collision times `T / sqrt(N)` obey the expected constant ordering `rho_neg <= neg_kang <= 4kang <= 2kang` (`S_2kang ~ 1.9..2.2`, `S_4kang ~ 1.6..1.9`, `S_neg ~ 1.3..1.6`), with zero scalar-homing correlation (`|r| ~ 0`, `0/28` anomalous homing curves) and `O(1)` DP RAM `[pcc:unverified]`?
- **Q5 (Machine-Checked Lean 4 Wall):** Can we certify the AM-GM kangaroo constant floor `(W/m + 4m)^2 >= 16W` (equality iff `2m = sqrt(W)`), multi-kangaroo total-work invariance, negation `sqrt(2)` (`0.5`-bit) cap, interval-reduction separation (`N^{1/4}` vs `N^{1/2}`), jump-partition invariance, and concrete `secp256k1` `>= 2^{128}` full-interval security in zero-dependency core Lean 4 (`v4.34.1`, `>= 150` theorems, `0 sorry`, `[propext, Quot.sound]` only) `[pcc:unverified]`?

## 2. Corpus Generation & Shared Arithmetic Model

- **Curve Corpus:** All curves $E: y^2 = x^3 + Ax + B \pmod p$ are deterministically sampled from `SEEDS.json` (`splitmix64-v1`) with strictly prime order $N = \#E(\mathbb{F}_p)$ (verified by exact point counting / Hasse-BSGS + Miller–Rabin + `[N]G == O`), $4A^3 + 27B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$, and generator $G \in E(\mathbb{F}_p)\setminus\{\mathcal{O}\}$.
- **Shared Cost Accounting:** Every solver runs over the exact same counted $\mathbb{F}_p$ arithmetic (`fmul`, `finv`, `ops30 = fmul + 30 * finv`, `group_ops`, `dp_peak_entries`, `peak_bytes`, `wall_ms`). Every single solve is verified by exact `[k_rec]G == Q`.
- **Distinguished Point (DP) Policy:** DP predicate `dp_hash(x(P)) & dp_mask == 0` with `dp_bits = max(0, floor(log2(sqrt(W) / 24)))` (for Panel 1 narrow intervals, `sqrt(W) / 12`), keeping stored DPs `O(1)` (`~12..64` entries, `< 4 KiB` RAM) and DP overshoot `< 8%` of `sqrt(W)`. Every walk carries an explicit step cap (`max_ops = 100 * sqrt(W) + 5000`) to guarantee zero hangs.

## 3. Five Experimental Panels

### Panel 1: Positive Control A — Narrow-Interval `W = floor(sqrt(N))` (`24` Curves, `14..22b`, `96` Targets)
- `24` prime-order curves spanning `14..22b` (`[14,14,14, 15,15, 16,16,16, 17,17, 18,18,18, 19,19, 20,20,20, 21,21,21, 22,22,22]`), `4` narrow-interval targets per curve (`a` uniform in `[1, N - W - 2]`, `k in [a, a + W]`, `W = floor(sqrt(N))`).
- Engines:
  1. `kang_2_hash`: Classical 2-kangaroo (1 tame at `a + W/2`, 1 wild at `Q`, `r = 32` coprime stratified jumps, `m = 0.50 * sqrt(W)`).
  2. `kang_4_gs`: 4-kangaroo Galbraith–Pollard–Ruprai / Gaudry–Schost (2 tame at `0` even / `1` odd in centered `[-W/2, W/2]`, 2 wild at `+Q'` and `-Q' + G`, `r = 32` even jumps with per-coset mean `0.375 * sqrt(W)`, total jump mean `0.75 * sqrt(W)`).
  3. `kang_neg_gr`: Galbraith–Ruprai negation-map equivalence-class kangaroo (`P ~ -P`, canonical `y <= p/2`, deterministic 2-cycle breaking, DP-walk in tame `[0, W/2]` and wild `k' + [-W/4, W/4]` with 1-add precomputed restart table).
  4. `rho_neg_full`: Full-range `W = 16` negation Pollard rho baseline on the same `96` targets.
- Metrics: exact verification `96/96` (`100.0%`), OLS log-log `group_ops` & `ops30` slopes vs `N` (confirming `~ 0.25 << 0.50`), and `22b` speedup ratio `rho_neg_full / kang_*` (`> 10x`).

### Panel 2: Positive Control B — AM-GM U-Curve & Multi-Kangaroo Compression (`16` Curves, `14..18b`, `64` Targets)
- `16` prime-order curves (`14..18b`), full interval `W = N`, `4` targets/curve = `64` targets.
- Sweep `c = m / sqrt(W) in {0.15, 0.25, 0.375, 0.50, 0.75, 1.00}` for classical 2-kangaroo (`384` verified solves), comparing empirical `S(c) = mean(group_ops / sqrt(W))` against theoretical `2c + 1/(2c)`.
- Run `kang_4_gs` and `kang_neg_gr` on the same `64` targets to measure constant compression `~ 2.0 -> ~ 1.7 -> ~ 1.4`.
- Run `M in {2, 4, 8}` parallel kangaroo swarms (`M/2` tame + `M/2` wild) on the `16` curves (`64` targets) to measure parallel wall-steps `T_par` vs total group operations `M * T_par`, verifying total-work invariance.

### Panel 3A: Cold Full-Interval `Theta(sqrt(N))` Lock (`28` Curves, `12..18b`, `112` Solves/Engine, `448` Total)
- `28` cold prime-order curves (`4` curves each at `12, 13, 14, 15, 16, 17, 18b`), `4` cold full-interval targets `k in [1, N-1]` per curve (`112` targets).
- Four kangaroo engines:
  1. `kang_2_hash` (hash-of-`x` step partition),
  2. `kang_4_gs` (4-kangaroo hash-of-`x`),
  3. `kang_neg_gr` (Galbraith–Ruprai negation-map equivalence classes),
  4. `kang_2_coord` (coordinate-structured jump partition: `x mod r` combined with Legendre symbol `(x/p)` jump-weight modulation and `y`-parity bias, matched mean jump `m = 0.50 * sqrt(N)`).
- Metrics: `112/112` verification per engine (`448/448` total), OLS slopes with `95%` CIs (`t_{0.975, df=26} = 2.0555`), Welch `Z`-test between `kang_2_coord` and `kang_2_hash`.

### Panel 3B: Cold Walk-Mixing, Birthday-Overlap Constant Floor & Non-Homing Audit (`28` Curves)
- Normalized collision-time distributions `S = group_ops / sqrt(N)` (mean, median, std, CV, 90th percentile) across all `4` kangaroo families on the `112` cold targets.
- Non-homing correlation audit: Pearson `r` between `k / N` and normalized collision time `S` (and excess post-overlap collision steps `(T - 2*|k - N/2|/m) / sqrt(N)`), per-curve homing `Z`-scores (threshold `|Z| >= 3.0`), and jump-bucket chi-square uniformity audit.

### Panel 4: E2E Head-to-Head Benchmarks vs `W = 16` Negation Pollard Rho (`28` Curves, `12..18b`)
- Run matched `W = 16` negation Pollard rho (`rho_neg_w16`, `112/112` verified solves, `O(1)` RAM) on the identical `112` cold targets from Panel 3A.
- Verify exact constant ordering `rho_neg <= neg_kang <= 4kang <= 2kang` across `group_ops / sqrt(N)` and `ops30 / sqrt(N)`, with all `5` engines locked in `OLS in [0.44, 0.56]`.

### Panel 5: Core Lean 4 Formalization (`lean/SpectralKangarooTameWildMixingWall.lean`)
- Pure Core Lean 4 (`leanprover/lean4:v4.34.1`), zero external dependencies, `lake build < 15 s`, `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only.
- Certifies: AM-GM kangaroo constant floor `(W/m + 4m)^2 >= 16W` & equality iff `2m = sqrt(W)`, U-curve strict monotonicity away from optimum, multi-kangaroo total-work invariance, negation equivalence-class `sqrt(2)` (`0.5`-bit) cap and `|Aut(E)| in {2, 4, 6}` bounds, narrow-interval `N^{1/4}` vs full-interval `N^{1/2}` separation, jump-partition invariance, DP RAM–overshoot tradeoff, and concrete `secp256k1` `>= 2^{128}` full-interval security.

## 4. Invalidating & Censoring Conditions
- Any failed `[k_rec]G == Q` verification in Panels 1–4 invalidates the run.
- Any `sorry`, custom axiom, or `native_decide` in Lean 4 invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
