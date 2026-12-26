# Protocol: CIANI-1LP-2LP-SCALE-20261222

**Status:** FROZEN (Commit 1 — do not edit after commit)
**Lead Closed:** `docs/ACTIVE.md:208` / `LEAD-TRF-ciani-plane-quartic-cubic-descent` (`EXP-PEXT-c1a403`)
**Prior Reference:** PR `#3270` (`FQ2-FQ3-DESCENT-VS-RHO-20261222`), which achieved `O(log q)` 2-division Vélu routing (`~2,200x` speedup over PR `#3230` scan) and beat `native_s3` by `7.17x` at `q = 47`, while trailing `cyclefree_pollard_rho` (`0.052x`) at toy scale.

## 1. Research Question
Does adding **1-LP** and **2-LP signed gain-graph Diem secant-line sieving** with streaming **`2`-core pruning** to fast `O(log q)` 2-division Vélu-routed `F_{q^3}` Ciani `(2,2,2)` descent lower the empirical scaling exponent and cross over **both** `ciani_full_only` and `cyclefree_pollard_rho` under strict **100% Pure IC** (`|B U L| < 0.45 * sqrt(n)`) on strictly ordinary `j != 0, 1728` curves?

## 2. Test Curves & Parameters
- Base primes: `q in {31, 47, 67, 83, 103, 127}` (all prime; irreducible cubic `z^3 - c_1 z - c_0` chosen deterministically as smallest over `F_q`).
- Curve family: short Weierstrass `E: y^2 = x^3 + a x + b` over `F_{q^3}` possessing an `F_{q^3}`-rational 2-torsion point `T = (x_0, 0)` (found blindly by the solver via `O(log q)` Cantor-Zassenhaus root finding on `x^3 + a x + b = 0`, followed by Vélu 2-isogeny `E -> E_Ciani`), satisfying:
  - Nonsingular (`4 a^3 + 27 b^2 != 0`),
  - `a != 0` and `b != 0` (so `j(E) != 0, 1728`),
  - Strictly ordinary (`t_E = q^3 + 1 - #E(F_{q^3})` satisfies `t_E mod q != 0`),
  - Large prime subgroup order `n = r` with `12 * r >= q^3` and `r > 50`,
  - Generator `G` of exact order `r`.
- Group order `#E(F_{q^3})` is computed deterministically via Shanks BSGS over the Hasse interval `[q^3 + 1 - 2*q^{3/2}, q^3 + 1 + 2*q^{3/2}]` (using even order from rational 2-torsion).

## 3. Five-Method Comparison (All Cold, Exact Base-Field `FPM` + Wall-Clock `ns/solve`)
Every method starts cold with `(E, G, Q, r)` only (never sees `x_secret` or `x_0`), counts **all** base-field `F_q` multiplications (`FPM`) including routing, factor-base construction, relation search, and linear algebra / rho setup, and measures wall-clock `ns/solve` in release mode:

1. **`ciani_full_only`**: Fast `O(log q)` 2-division Vélu routing `E -> E_Ciani`, factor base `B = { P = (x, y) in E_Ciani(F_{q^3}) : x in F_q }` (canonical mod negation), exact `M^{-1}` cubic-GCD `S_3` elimination for `0`-LP full relations `R = s_0 P_0 + s_1 P_1 + s_2 P_2`, and streaming sparse `Z/rZ` elimination.
2. **`ciani_1lp_2core`**: Same routing and `B`, plus **1-LP** Diem secant-line relations `R = s_0 P_0 + s_1 P_1 + s_L L` (canonical `L in L_set` outside `B`, capped so `|B U L| <= floor(0.42 * sqrt(r)) < 0.45 * sqrt(r)`) with streaming `2`-core pruning (leaf vertices of degree 1 are pruned; vertices promoted to degree `>= 2` yield eliminated `B`-relations or direct `col_G`/`col_Q` solves).
3. **`ciani_2lp_gain_2core`**: Same routing, `B`, and `1`-LP relations, plus **2-LP** signed gain-graph cycle closing (`R - s_0 P_0 = s_1 L_1 + s_2 L_2` with `L_1, L_2 in L_set`, still strictly enforcing `|B U L| <= floor(0.42 * sqrt(r)) < 0.45 * sqrt(r)`), maintained in a signed potential union-find / sparse gain-graph solver with streaming `2`-core pruning.
4. **`native_s3`**: Baseline direct `S_3` `R - P_0 - P_1 in +-B` scan on `E` (no Vélu routing, no `M^{-1}` elimination).
5. **`cyclefree_pollard_rho`**: Cold blind target, 16-branch distinguished-point Pollard rho with stateless 1-step doubling escape (no negation trap), matching PR `#3270`.

## 4. Pure IC Budget Enforcement
- At every `q` and for both `1`-LP and `2`-LP arms, we enforce `max_lp = max(0, floor(0.42 * sqrt(r)) - |B|)` and record:
  - `|B|`, `|L_used|`, `|B U L|`, and `ratio = |B U L| / sqrt(r)`.
- Strict Pure IC requires `|B U L| / sqrt(r) < 0.45` across every measured cell.

## 5. Streams, Controls & Replication
- **Stream A (blind):** 1 deterministic blind secret `x_secret` per `(q, stream)` from `SEEDS.json` (`stream_a_secret_seed`).
- **Stream A' (independent replicate):** independent blind secret `x_secret'` from `SEEDS.json` (`stream_ap_secret_seed`) on the same curves, verifying replication across independent secrets.
- **Exact recovery check:** every single cell and method must verify `[x_recovered]G == Q` on the original curve `E` (not merely `E_Ciani`).
- **Planted positive control:** `x_secret = 7` verified across all 5 methods on `q = 31`, plus Vélu homomorphism check `phi(P + Q) == phi(P) + phi(Q)`.
- **A/A determinism control:** re-running `ciani_full_only`, `ciani_1lp_2core`, and `ciani_2lp_gain_2core` with identical seeds at `q = 47` must produce bit-identical `total_fpm` and `x_recovered`.

## 6. Frozen Falsifier
The scaling hypothesis is **SUPPORTED** if and only if, at the largest tested prime `q` (mean across Stream A and Stream A'), **at least one** of `ciani_1lp_2core` or `ciani_2lp_gain_2core`:
1. Strictly beats `cyclefree_pollard_rho` in **total `FPM` (`ops/solve`)**, **AND**
2. Strictly beats `cyclefree_pollard_rho` in **wall-clock `ns/solve`**, **AND**
3. Satisfies `|B U L| / sqrt(r) < 0.45` (strict Pure IC), **AND**
4. Achieves `100%` exact recovery `[x_recovered]G == Q` across both Stream A and Stream A'.

Otherwise the verdict is **`FALSIFIED`**.

## 7. Governance & Reporting
- Zero-dependency standalone Rust crate (`#![forbid(unsafe_code)]`), `cargo test --release`, `cargo clippy --all-targets -- -D warnings`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proving signed gain-graph cycle-balance, `2`-core preservation, and Ciani `V_4` involution quotient invariants (`0 sorry`, standard axioms only).
- Otto certificate audit (`/home/adamburan/work/otto/bin/otto audit --reverify`, exit `0`, `accept`).
- All empirical figures tagged `[pcc:unverified]`; zero `PCC-*` IDs minted.
- Delete `native/target/` and `lean/.lake/` after all builds/tests pass.
