# Protocol: Wave 88A — Cheon's `q`-DLOG / `q`-SDH Auxiliary-Power Sub-Rho (`O(N^{1/4})`) vs Cold `(G, [k]G)` Smooth-`(N - 1)` Invariance & `CDH`-Oracle Barrier on Prime-Order `E(F_p)` (`PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225`)

- **Study ID:** `PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225`
- **Experiment ID:** `EXP-PCHN-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_cheon_sdh_smooth_nm1_wall_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

Cheon's `q`-DLOG / `q`-SDH algorithm (EUROCRYPT 2006) solves the elliptic curve discrete logarithm problem directly on **prime-order `E(F_p)`** in `O(sqrt(N / d) + sqrt(d))` group-action steps — achieving **`O(N^{1/4})`** sub-rho complexity when a divisor `d ~ sqrt(N)` divides `N - 1` (and `O(sqrt((N + 1)/d) + sqrt(d))` / `O(N^{1/3})` when `d | (N + 1)`) — whenever the solver is handed the auxiliary power point **`Q_d = [k^d]G`** (or `(G, [k]G, ..., [k^d]G)` for `d | (N + 1)`) [pcc:unverified].

This study establishes experimentally and formally why Cheon's algorithm breaks `O(sqrt(N))` live on prime-order `E(F_p)` with auxiliary power input `[k^d]G`, yet produces **zero speedup** for cold `(G, Q = [k]G)` ECDLP even on prime-order curves whose `N - 1` is maximally smooth (`d ~ sqrt(N)` available), because synthesizing `[k^d]G` from `(G, [k]G)` reduces to `CDH`/`DLP` itself [pcc:unverified].

## 2. Five-Panel Experimental & Formal Design

### 2.1 Panel 1 — Positive Control A: Live Exact Cheon `d | (N - 1)` Algorithm Achieving `O(N^{1/4})` (`24` Curves, `14b..24b`)
- **Curve Ensemble:** `24` deterministically seeded prime-order `E(F_p)` curves (`4` curves at each rung `b in {14, 16, 18, 20, 22, 24}`), verified `#E(F_p) = N` prime via Hasse-interval BSGS, with smooth `N - 1` (`lpf(N - 1) <= 47`) providing an explicit even divisor `d | (N - 1)` with even `m = (N - 1) / d` and `d in [0.5 * sqrt(N), 2.0 * sqrt(N)]` [pcc:unverified].
- **Exact Cheon `d | (N - 1)` Algorithm (`(E, G, Q = [k]G, Q_d = [k^d]G)`):**
  1. Compute an exact primitive root `zeta` of `F_N^*` from the complete prime factorization of `N - 1`. Write `k = zeta^u mod N` (`u in [0, N - 1)`) with `u = u_0 + m * v`, `0 <= u_0 < m = (N - 1)/d`, `0 <= v < d`.
  2. **Stage 1 (`O(sqrt(N / d))`):** Since `k^d = zeta^{d * u_0} mod N` lies in `H = <g_1>` (`g_1 = zeta^d`, order `m`), run exact `<-1>`-halved BSGS in `E(F_p)` over `H` (`[g_1^{-j}] Q_d` vs `[g_1^{i * s_1}] G`, `s_1 = ceil(sqrt(m / 2))`) to recover exact `u_0` satisfying `[g_1^{u_0}] G == Q_d`.
  3. **Stage 2 (`O(sqrt(d))`):** Write `k = zeta^{u_0} * g_2^v` (`g_2 = zeta^m`, order `d`, `0 <= v < d`) and run exact `<-1>`-halved BSGS in `E(F_p)` over `<g_2>` (`[g_2^{-j}] Q` vs `[zeta^{u_0} * g_2^{i * s_2}] G`, `s_2 = ceil(sqrt(d / 2))`) to recover exact `v` and `k_rec = zeta^{u_0 + m * v} mod N`.
  4. Certify `[k_rec]G == Q` on `24/24` (`100.0%`) curves [pcc:unverified].
- **Metrics & Incumbent Comparison:** Record exact `cheon_steps` (`baby_steps + giant_steps`, matching Cheon 2006 Theorem 1's `O(sqrt(N/d) + sqrt(d))` group-action steps), full raw `cheon_ec_ops` (every EC addition/doubling including fixed-base comb precomputation), and matched `W = 16` `<-1>`-Floyd Pollard rho (`rho_ec_ops`, `rho_steps`) on identical `(E, G, Q)` targets. Compute log-log OLS slopes and `20b..24b` speedup ratios [pcc:unverified].

### 2.2 Panel 2 — Positive Control B: Exact `d`-Sweep Tradeoff & `d | (N + 1)` Cheon Extension
- **Panel 2A (`d`-Sweep Tradeoff, `12` Curves `16b..20b`):**
  - `12` prime-order curves (`4` per rung at `b in {16, 18, 20}`) with smooth `N - 1` (`lpf(N - 1) <= 29`).
  - For each curve, select `6` exact divisors `d | (N - 1)` closest to `{1, N^{1/6}, N^{1/3}, N^{1/2}, N^{2/3}, N - 1}` (`72` runs total).
  - Run exact Cheon `d | (N - 1)` on every `(curve, d)` pair, verify `72/72` (`100.0%`) `[k_rec]G == Q`, and check that cost `T(d)` tracks `c * (sqrt(N/d) + sqrt(d))`, minimizing strictly at `d ~ N^{1/2}` (`T_min ~ 2 * N^{1/4}`) and rising symmetrically back to `O(sqrt(N))` at `d = 1` and `d = N - 1` [pcc:unverified].
- **Panel 2B (`d | (N + 1)` Norm-1 Torus `T_2(F_N)` Extension, `12` Safe-Order Curves `14b..18b`):**
  - `12` prime-order curves (`4` per rung at `b in {14, 16, 18}`) where `N = 2q + 1` has **`q = (N - 1)/2` prime** (blocking `d | (N - 1)` Cheon), yet `N + 1` is smooth (`lpf(N + 1) <= 47`) with an explicit even divisor `d = 2 * d' | (N + 1)` near `sqrt(N)`.
  - Given `(G, [k]G, [k^2]G, ..., [k^d]G)`, embed `k -> alpha(k) = (k + t)/(k - t)` into the cyclic norm-1 torus `T_2(F_N) <= F_{N^2}^*` of order `N + 1` (with quadratic non-residue `eta in F_N^*`, `t^2 = eta`).
  - Form the exact degree-`2d' = d` points `R_0 = [f_0(k)^2 + eta f_1(k)^2]G`, `R_1 = [2 f_0(k) f_1(k)]G`, `R_den = [(k^2 - eta)^{d'}]G` directly as linear combinations of `(G, [k]G, ..., [k^d]G)`, run Stage 1 BSGS in `T_2(F_N)` of order `m' = (N + 1)/d'` (`O(sqrt((N + 1)/d))` steps), and Stage 2 BSGS over order `d'` (`O(sqrt(d))` steps) using `(G, [k]G, [k^2]G)`, recovering `alpha(k) = a + b*t` and `k_rec = (a + 1) * b^{-1} mod N`. Verify `12/12` (`100.0%`) exact `[k_rec]G == Q` recovery [pcc:unverified].

### 2.3 Panel 3 — Core Cold Prime-Field `E(F_p)` Cohort Comparison (`28` Cohort U vs `28` Cohort S, `12b..18b`)
- **Cohort U (Ultra-Smooth `N - 1`):** `28` prime-order `E(F_p)` curves (`4` per rung across `12b..18b`), `N - 1` smooth (`lpf(N - 1) <= 37`) with explicit even `d | (N - 1)` in `[0.5 * sqrt(N), 2.0 * sqrt(N)]`.
- **Cohort S (Safe-Order `N = 2q + 1`):** `28` matched prime-order `E(F_p)` curves (`4` per rung across `12b..18b`) with `(N - 1)/2` prime.
- **Panel 3A (Zero Cold Multiplicative-Index Leakage, `28,000` Cold Targets):**
  - Sample `1,000` uniform targets `u in [0, N - 1)`, `k = zeta^u mod N`, `Q = [k]G` on each of the `28` Cohort U curves (`28,000` targets total).
  - Test the `4` coordinate observables `(x(Q), y(Q), Legendre(x(Q)/p), x([2]Q))` against the `3` Cheon multiplicative subgroup labels (`u mod d`, `u mod ((N-1)/d)`, and coset element `k^{(N-1)/d} mod N`) using exact rank-based ROC `AUC` and `4`-bin Miller–Madow bias-corrected mutual information `MI_bc` (bits) [pcc:unverified].
- **Panel 3B (Zero Coordinate-Only `[k^2]G` / `[k^d]G` Squaring-Oracle Approximation, `5,600` Cold Targets):**
  - On each of the `28` Cohort U curves, fit exact `F_p` degree `<= 3` coordinate polynomials in the reduced curve basis `{1, x, x^2, x^3, y, x*y, x^2*y}` (and full `10`-monomial basis) on training pairs `(Q_i, x([k_i^2]G))` and `(Q_i, x([k_i^d]G))` and evaluate on `200` held-out cold test targets per curve (`5,600` test targets). Also run a positive control verifying `100.0%` algebraic recovery of `x([2]Q)` via the rational doubling formula [pcc:unverified].

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cohort U + `28` Cohort S, `12b..18b`)
Five matched arms on identical seeded instances (all `100%` verified `[k_rec]G == Q`):
1. `cheon_aux_kd_cohort_u`: Cohort U WITH auxiliary `[k^d]G` (`28/28` verified) [pcc:unverified].
2. `cheon_aux_kd_cohort_s`: Cohort S safe-order `N = 2q + 1` WITH auxiliary `[k^2]G` (`d = 2`, `28/28` verified) [pcc:unverified].
3. `cold_rho_w16_cohort_u`: Cohort U cold `W = 16` `<-1>`-Floyd Pollard rho (`4` targets/curve = `112/112` verified) [pcc:unverified].
4. `cold_rho_w16_cohort_s`: Cohort S cold `W = 16` `<-1>`-Floyd Pollard rho (`4` targets/curve = `112/112` verified) [pcc:unverified].
5. `cold_emulated_cheon_via_rho`: Emulating `[k^d]G` on Cohort U by solving `Q` via cold rho first, computing `[k^d]G`, then running Cheon (`28/28` verified, strictly `> 1.0x` slower than cold rho on `28/28` curves) [pcc:unverified].

### 2.5 Panel 5 — Core Lean 4 Formalization (`lean/CheonSdhAuxPowerWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, no custom `axiom`, no `native_decide`, build `< 15 s` [pcc:unverified].
- Formalizes: (1) exact Cheon multiplicative subgroup decomposition & reconstruction, (2) AM-GM `2 * N^{1/4}` optimal floor and `3 * (N + 1)^{1/3}` three-term floor, (3) safe-order `N = 2q + 1` Cheon immunity (`max(2q/d, d) >= q`) and `4 | (N + 1)` contrast, (4) Cheon-to-`CDH` / squaring-oracle reduction, cold emulation strict overhead, and `T_2(F_N)` Cayley norm-1 polynomial identities.

## 3. Invalidation & Hygiene Rules

- Any solver recovery failing exact `[k_rec]G == Q` invalidates the run.
- Any failure of Panel 1 (`< 24/24` or slope outside `[0.20, 0.30]`), Panel 2A (`< 72/72` or minimum not at `d ~ sqrt(N)`), or Panel 2B (`< 12/12`) invalidates the positive controls.
- All empirical claims, ratios, and exponents remain tagged `[pcc:unverified]`; zero `PCC-*` claims are minted.
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`), Otto `verify` + `audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`) are mandatory before push.
