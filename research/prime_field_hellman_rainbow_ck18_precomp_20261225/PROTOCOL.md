# Protocol: Wave 94B — Time-Memory Tradeoffs (Hellman 1980, Oechslin Rainbow 2003, Bernstein–Lange / `CK18` Precomputation-with-Advice) & the `S * T^2 >= Omega(N)` Single-Target Total-Work Wall on Prime-Field `E(F_p)`

- **Study ID:** `PRIME-HELLMAN-RAINBOW-CK18-PRECOMPUTATION-ST2-WALL-20261225`
- **Spec ID:** `EXP-PCK8-001`
- **Branch:** `research/prime-hellman-rainbow-ck18-precomp-20261225`
- **Date:** `2026-12-26`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claim IDs are minted.

## 1. Research Question

Time-memory tradeoff algorithms — Hellman tables (`1980`), Oechslin Rainbow tables (`2003`), and the Bernstein–Lange (`2013`) / Corrigan-Gibbs–Kogan (`CK18`) precomputation-with-advice algorithm — achieve genuinely sub-rho **online** ECDLP time `T = O(N^{1/3})` on prime-order `E(F_p)` using `S = O(N^{1/3})` stored Distinguished Points (`S * T^2 = Theta(N)`). Does precomputation-with-advice or Rainbow-table inversion break the `Omega(sqrt(N))` total-work wall for cold single-target prime-order `E(F_p)` ECDLP — or does the `CK18` `S * T^2 >= Omega(N)` law strictly force offline precomputation `W_offline = S * T = Omega(N^{2/3}) >> Omega(N^{1/2})`, making total single-target work `W_total = S * T + T >= 2 * sqrt(N) = Omega(N^{1/2})` ALWAYS (with unique minimum at `S = 1`) and yielding `0` cross-curve transfer?

## 2. Corpus & Deterministic Reproducibility

All curves, generators, targets, walk offsets, reduction functions, and bootstrap resamples are generated deterministically via `splitmix64-v1` using the frozen seeds in `SEEDS.json`:
- **Prime-Order `E(F_p)` Generation:** Short Weierstrass curves `y^2 = x^3 + a*x + b (mod p)` with `4a^3 + 27b^2 != 0 (mod p)`. Exact prime group order `N = #E(F_p)` is certified via BSGS over the Hasse interval `[p + 1 - floor(2*sqrt(p)), p + 1 + floor(2*sqrt(p))]` (requiring a unique hit `N` with `is_prime(N)` and `[N]G = O`, which mathematically proves `#E(F_p) = N` for all `p >= 512`), cross-checked against exact Legendre sums in unit tests.
- **Panel 1 Corpus (`20` curves, `12b..19b`):** `2` curves each at `12, 13, 18, 19` bits and `3` curves each at `14, 15, 16, 17` bits.
- **Panel 2 Corpus (`16` curves, `10b..15b`):** `3` curves each at `10, 11, 12, 13` bits and `2` curves each at `14, 15` bits.
- **Panel 3 & 4 Corpus (`28` cold curves, `12b..18b`):** `4` independent cold curves at each bit-length `12, 13, 14, 15, 16, 17, 18` (`28` curves total), plus `28` independent paired cold curves `E_2` (`14` same-prime different-`(a,b)` + `14` distinct-prime) for cross-curve transfer testing.

## 3. Five-Panel Experimental Design

### Panel 1 — Positive Control A: Live Bernstein–Lange / `CK18` `O(N^{1/3})` Online Precomputation (`20` Curves, `12b..19b`)
- Pure `G`-walk map `f(P) = P + [u_{h(P)}]G` (`W = 16` deterministic curve-specific offsets `u_j in [1, N-1]`, `h(P) = mix(x(P)) mod 16`).
- Smooth DP predicate `dp_hit(P) <=> (mix64(x(P) ^ salt) mod T_dp) == 0` with `T_dp = ceil(N^{1/3})`.
- **Offline phase:** Generate `S = ceil(N^{1/3})` distinct DP chains (storing ONLY `(dp_x, dp_y_bit, a_dp)` where `[a_dp]G = P_dp`; cycle-cap `8 * T_dp`). Count every offline group addition in `W_offline`.
- **Online phase:** For `8` fresh cold targets `Q = [k]G` per curve (`160` targets total), launch `r`-randomized walks from `Q + [r]G` until hitting a stored DP (`[a_dp]G = Q + [r + delta]G => k_rec = (a_dp - r - delta) mod N`), verifying `[k_rec]G == Q` on `100%` of recoveries.
- **Metrics:** Online steps `W_online` OLS slope vs `log2(N)` (predicted `~0.33 << 0.50` `[pcc:unverified]`), total single-target work `W_total = W_offline + W_online` OLS slope (predicted `~0.67 >> 0.50` `[pcc:unverified]`), and `CK18` invariant `S * W_online^2 / N` across all `20` curves.

### Panel 2 — Positive Control B: Live Oechslin Rainbow Table vs Hellman Table (`16` Curves, `10b..15b`)
- Exact one-way scalar-multiplication map `f_E(k) = x([k]G)` (`k in {1, ..., N-1}`) with chain verification checking `[k_cand]G == Q` or `[N - k_cand]G == Q` (`100%` exact recovery check).
- **2A (Single-Table Merge Audit, `m = ceil(N^{2/3})`, `t = ceil(N^{1/3})`):** Compare a single `m x t` Hellman table (`1` reduction function `R`) vs a single `m x t` Oechslin Rainbow table (`t` distinct reduction functions `R_0..R_{t-1}`) on exact unique covered keys, endpoint collisions, cross-column merges, and theoretical coverage formulas (`1 - exp(-m*t/N)` vs Oechslin recurrence `1 - prod(1 - m_j/N)`).
- **2B (Matched-Memory Multi-Table Hellman vs Single-Table Rainbow, `M = ceil(N^{2/3})`, `t = ceil(N^{1/3})`):** Compare `r = t` Hellman tables of `ceil(M/r) x t` against a single `M x t` Rainbow table across `32` cold targets per curve (`512` queries). Measure coverage, online `f_E` evaluations, false alarms, `T * M^2 / N^2`, and OLS scaling vs `log2(N)`.

### Panel 3 — Core Cold `E(F_p)` `S * T^2 >= N` & Zero-Transfer Wall (`28` Cold Curves, `12b..18b`)
- **3A (5-Regime `S * T^2` Tradeoff Sweep):** Sweep `S in {1, ceil(N^{1/6}), ceil(N^{1/4}), ceil(N^{1/3}), ceil(N^{1/2})}` with `T_dp = max(1, ceil(sqrt(N / S)))` across all `28` curves (`4` targets/curve/regime = `560` verified recoveries). Confirm `W_online` tracks `sqrt(N / S)`, `S * W_online^2 / N = Theta(1)`, and single-target total work `W_total(S) = W_offline + W_online` attains its unique global minimum at `S = 1` while strictly increasing for every `S > 1`.
- **3B (Cross-Curve Non-Transferability Wall):** Query `E_1`'s `S = ceil(N_1^{1/3})` DP table against `28` independent cold curves `E_2` (`14` same-prime + `14` distinct-prime, `4` targets/curve = `112` cold targets, budgeted at `4x` online budget). Measure verified recoveries (predicted `0/28` curves, `0/112` targets), spurious `dp_x` collisions, ROC-AUC (`~0.50`), and Miller–Madow bias-corrected mutual information `MI_bc` (`~0.000` bits).
- **3C (Poly-Log Advice Collapse, `S = ceil(log2(N))`):** On all `28` curves (`112` targets), restrict advice to `S = ceil(log2(N))` stored DPs. Measure online OLS slope (`~0.45..0.50`, locked at `Omega(sqrt(N / log N))` — NOT sub-rho!) and total work vs cold Pollard rho.

### Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`, `112` Targets)
Head-to-head live benchmark on identical `(curve, target)` instances:
1. `ck18_dp_precomp_online` (`S = ceil(N^{1/3})`): online steps (`OLS ~ 0.33`) and total single-target work (`W_offline + W_online`, `OLS ~ 0.67`).
2. `cold_ec_pollard_rho_w16_neg` (`<-1>`-negation `W = 16` Brent cycle-detection Pollard rho, `O(1)` RAM): total work (`OLS ~ 0.50`), checking win rate vs `CK18` total work across all `28/28` curves.
3. `ck18_polylog_advice_online` (`S = ceil(log2(N))`): online and total work (`OLS ~ 0.45..0.50`).
4. `ck18_cross_curve_transfer_probe`: cross-curve recovery rate (`0/28` curves, `0/112` targets).

### Panel 5 — Core Lean 4 Formalization (`lean/HellmanRainbowCk18PrecompEcWall.lean`)
Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`):
- Exact AM-GM single-target total-work theorem (`N <= S * T^2 -> 4 * N <= (S * T + T)^2`) and unique global minimum at `S = 1`.
- Exact multi-target amortization law (`N <= S * T^2 -> 4 * K * N <= (S * T + K * T)^2`).
- Exact Hellman/Rainbow `T * M^2 >= N^2` inferiority (`T_hr = T_ck18^4` at equal memory `M = S`) and Oechslin Rainbow `2x` online advantage over multi-table Hellman.
- Exact poly-log advice collapse and cross-curve non-transferability theorems.
- Exact concrete `secp256k1` (`N ~ 2^{256}`) precomputation penalty (`S = 2^{85}`, `T = 2^{86}`, `W_offline = 2^{171} = 2^{43} * 2^{128}` `+43` bits over rho, storage `> 10^9` Exabytes).

## 4. Invalidation & Runtime Gates
- Any recovered key failing `[k_rec]G == Q` invalidates the run.
- Both `timeout 15 cargo test --release` (`< 2 s`) and `timeout 30 <binary>` (`wall_s < 5 s`, strictly `< 20 s`) must pass cleanly.
- `#![forbid(unsafe_code)]`, zero external crates, `cargo clippy --all-targets -- -D warnings` = `0` warnings.
- Lean 4: `>= 120` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s`.
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`), Otto `verify` + `audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` `< 64 KiB`, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
