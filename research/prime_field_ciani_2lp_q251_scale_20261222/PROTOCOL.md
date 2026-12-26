# Protocol: CIANI-2LP-Q251-SCALE-20261222

**Status:** FROZEN (Commit 1 — do not edit after commit)
**Follow-Up To:** PR `#3355` (`CIANI-1LP-2LP-SCALE-20261222`)
**Lead Tracked:** `docs/ACTIVE.md` / `LEAD-TRF-ciani-plane-quartic-cubic-descent` (`EXP-PEXT-c1a403`)

## 1. Research Question
Dropping the slow `O(|B|^2)` `native_s3` baseline from PR `#3355`, can we push `O(log q)` 2-division Vélu-routed `F_{q^3}` Ciani `(2,2,2)` descent (`ciani_full_only`, `ciani_1lp_2core`, `ciani_2lp_gain_2core`) to `q in {67, 83, 103, 127, 151, 199, 251}` (whichever fit cleanly in `< 90 s` total compute) under strict **100% Pure IC** (`|B U L| < 0.45 * sqrt(r)`), compare against a low-variance `n >= 20` independent-target `cyclefree_pollard_rho` baseline, measure both **cold single-target** and **amortized multi-target (`K = 1, 10, 50`)** cost, and determine whether `2-LP` balanced cycles close and beat `1-LP` by `>= 10%` at `q >= 127`?

## 2. Test Curves & Parameters
- Base primes: `q in {67, 83, 103, 127, 151, 199, 251}` (all prime; irreducible cubic `z^3 - c_1 z - c_0` chosen deterministically as smallest over `F_q`). Only the prefix fitting cleanly within the `< 90 s` total compute budget is run.
- Curve family: short Weierstrass `E: y^2 = x^3 + a x + b` over `F_{q^3}` possessing an `F_{q^3}`-rational 2-torsion point `T = (x_0, 0)` (found blindly by the solver via `O(log q)` Cantor-Zassenhaus root finding on `x^3 + a x + b = 0`, followed by Vélu 2-isogeny `E -> E_Ciani`), satisfying:
  - Nonsingular (`4 a^3 + 27 b^2 != 0`),
  - `a != 0` and `b != 0` (so `j(E) != 0, 1728`),
  - Strictly ordinary (`t_E = q^3 + 1 - #E(F_{q^3})` satisfies `t_E mod q != 0`),
  - Large prime subgroup order `n = r` with `12 * r >= q^3` and `r > 50`,
  - Generator `G` of exact order `r`.
- Group order `#E(F_{q^3})` is computed deterministically via Shanks BSGS over the Hasse interval `[q^3 + 1 - 2*q^{3/2}, q^3 + 1 + 2*q^{3/2}]` (using even order from rational 2-torsion).

## 3. Four-Method Comparison (Exact Base-Field `FPM` + Wall-Clock `ns/solve`)
`native_s3` is dropped entirely. Every method starts cold with `(E, G, Q, r)` only (never sees `x_secret` or `x_0`), counts **all** base-field `F_q` multiplications (`FPM`) including routing, factor-base construction, relation search, and linear algebra / rho setup, and measures wall-clock `ns/solve` in release mode:

1. **`ciani_full_only`**: Fast `O(log q)` 2-division Vélu routing `E -> E_Ciani`, factor base `B = { P = (x, y) in E_Ciani(F_{q^3}) : x in F_q }` (canonical mod negation), exact `M^{-1}` cubic-GCD `S_3` elimination for `0`-LP full relations, and streaming sparse `Z/rZ` elimination.
2. **`ciani_1lp_2core`**: Same routing and `B`, plus **1-LP** collision elimination (`|B U L| <= floor(0.42 * sqrt(r)) < 0.45 * sqrt(r)`) with streaming `2`-core pruning.
3. **`ciani_2lp_gain_2core`**: Same routing, `B`, and `1`-LP relations, plus **2-LP** signed gain-graph cycle closing (strictly enforcing `|B U L| <= floor(0.42 * sqrt(r)) < 0.45 * sqrt(r)`) with streaming `2`-core pruning.
4. **`cyclefree_pollard_rho`**: Cold blind 16-branch distinguished-point Pollard rho with stateless 1-step doubling escape (no negation trap), run on **`n = 20` independent blind targets** per prime to obtain a low-variance `sqrt(r)` baseline (reporting mean, median, and std dev).

## 4. Cold & Amortized Multi-Target Accounting (`K = 1, 10, 50`)
- **Cold single-target (`K = 1`):** Stream A and independent Stream A' each solve one blind target `Q` from scratch.
- **Amortized multi-target (`K = 1, 10, 50`):** For each prime `q` and each Ciani arm, measure:
  - **Offline precomputation (`precomp_fpm`, `precomp_ns`):** routing `E -> E_Ciani`, building `B`, and solving the factor-base discrete logs `{log_G(P_i)}` using target-free relations `R = a*G` until `B` reaches rank (or all queried `P_i` are solved).
  - **Online query cost (`online_fpm`, `online_ns`):** mean over `m = 10` independent blind targets `Q_j = [x_j]G` to descend `R_j = a*G + Q_j` into the precomputed factor base (or `1`-LP table) and recover `[x_j]G == Q_j`.
  - **Amortized cost per target:** `precomp / K + mean_online` for `K in {1, 10, 50}`.
  - For `cyclefree_pollard_rho`, every target is independent, so amortized cost equals the 20-target mean for all `K`.

## 5. Pure IC Budget Enforcement
- At every `q` and for both `1`-LP and `2`-LP arms, enforce `max_lp = max(0, floor(0.42 * sqrt(r)) - |B|)` and record `|B|`, `|L_used|`, `|B U L|`, and `ratio = |B U L| / sqrt(r)`.
- Strict Pure IC requires `|B U L| / sqrt(r) < 0.45` across every measured cell.

## 6. Controls & Replication
- **Blind streams:** Stream A and independent Stream A' for all Ciani arms across all tested primes.
- **Low-variance baseline:** `n = 20` independent blind targets per prime for `cyclefree_pollard_rho`.
- **Exact recovery check:** `100%` of invocations must verify `[x_recovered]G == Q` on the original curve `E`.
- **Planted positive control:** `x_secret = 7` verified across all 4 methods on `q = 67`.
- **A/A determinism control:** re-running all 3 Ciani arms with identical seeds at `q = 83` must produce bit-identical `total_fpm` and `x_recovered`.

## 7. Frozen Falsifiers
- **Primary Falsifier (Cold Crossover vs `rho`):** `SUPPORTED` iff, at the largest tested prime `q >= 127` (mean across Stream A and Stream A'), **at least one** of `ciani_1lp_2core` or `ciani_2lp_gain_2core`:
  1. Strictly beats `cyclefree_pollard_rho` (20-target mean) in **cold single-target `FPM`**, **AND**
  2. Strictly beats `cyclefree_pollard_rho` (20-target mean) in **cold single-target wall-clock `ns/solve`**, **AND**
  3. Satisfies `|B U L| / sqrt(r) < 0.45`, **AND**
  4. Achieves `100%` exact recovery `[x_recovered]G == Q`.
  Otherwise **`FALSIFIED`**.
- **Secondary Falsifier (`2-LP` vs `1-LP`):** `SUPPORTED` iff, at the largest tested prime `q >= 127` (mean across Stream A and Stream A'), `ciani_2lp_gain_2core` strictly beats `ciani_1lp_2core` by **`>= 10%`** in cold single-target `total_fpm` (`2lp_fpm <= 0.90 * 1lp_fpm`). Otherwise **`FALSIFIED`**.

## 8. Governance & Reporting
- Zero-dependency standalone Rust crate (`#![forbid(unsafe_code)]`), `cargo test --release`, `cargo clippy --all-targets -- -D warnings`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proving amortized multi-target crossover and `2-LP` signed gain-graph balance/potential invariants (`0 sorry`, standard axioms only).
- Otto certificate audit (`/home/adamburan/work/otto/bin/otto audit --reverify`, exit `0`, `accept`).
- All empirical figures tagged `[pcc:unverified]`; zero `PCC-*` IDs minted.
- Delete `native/target/` and `lean/.lake/` after all builds/tests pass.
