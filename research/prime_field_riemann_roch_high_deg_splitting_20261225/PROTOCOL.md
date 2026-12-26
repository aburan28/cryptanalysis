# Protocol: High-Degree Riemann–Roch Splitting Divisors on Prime-Order `E(F_p)` vs Genus-3 `Jac(C_3)` (`EXP-PRRD-001`)

**Study ID:** `PRIME-RIEMANN-ROCH-HIGH-DEGREE-SPLITTING-DIVISOR-EC-20261225`  
**Experiment Spec:** `EXP-PRRD-001` (`EXP-PRRD-001.yaml`)  
**Wave:** 96D  
**Date:** 2026-12-25  
**Scope:** Prime-field elliptic curves `E(F_p)` of prime order `N` (`12b..18b`) contrasted directly against genus-`3` hyperelliptic Jacobians `Jac(C_3)(F_p)` (`p` in `5b..8b`, `|Jac(C_3)| ~ p^3` in `15b..24b`) `[pcc:unverified]`.

## 1. Research Question

Can **non-Semaev relation discovery via high-degree Riemann–Roch spaces `L(m(O))`** (`m in {3, 4, 5, 6, 8}`, `dim L(m(O)) = m`) with special splitting conditions — including prescribed higher-multiplicity tangencies (`2(P_1) + ...`, `3(P_1) + ...`), `s`-free-zero subspaces (`s in {1, 2, 3}`), or `Q`-shifted pole divisors `L((Q) + (m-1)(O))` — harvest `B`-smooth relations faster than `O(sqrt(N))` on cold prime-order `E(F_p)` `[pcc:unverified]`? How does this compare directly against genus-`3` hyperelliptic Riemann–Roch / Mumford index calculus on `Jac(C_3)` `[pcc:unverified]`?

## 2. Algebraic Model & Constructions

### 2.1 Prime-Order `E(F_p)` Riemann–Roch Spaces `L(m(O))`
For a short Weierstrass elliptic curve `E: y^2 = x^3 + a x + b` over `F_p` (`p > 3`, `4a^3 + 27b^2 != 0`, prime order `N = #E(F_p)` with `N != p`, `a != 0`, `b != 0`):
- The space `L(m(O))` has exact dimension `dim L(m(O)) = m` for all `m >= 1` (`g = 1`, `rrDim(m, 1) = m + 1 - 1 = m`) `[pcc:unverified]`.
- Exact monomial basis up to `m = 8`: `{1, x, y, x^2, x*y, x^3, x^2*y, x^4}` with pole orders `{0, -2, -3, -4, -5, -6, -7, -8}` at `O`.
- Every `f in L(m(O))` decomposes uniquely as `f(x, y) = A(x) + y * B(x)` with norm polynomial `N(f)(x) = A(x)^2 - B(x)^2 * (x^3 + a x + b) in F_p[x]`.
- **Higher-multiplicity tangency zeros `ord_P(f) >= k` (`k in {1, 2, 3}`):** Since `N` is an odd prime, every affine point `P = (x_0, y_0)` has `y_0 != 0`, so `t = x - x_0` is a local uniformizer at `P`. Expanding `y(t) = y_0 + y_1 t + y_2 t^2 + O(t^3)` along `y^2 = (x_0 + t)^3 + a(x_0 + t) + b` yields:
  - `y_1 = (3 x_0^2 + a) / (2 y_0)`
  - `y_2 = (3 x_0 - y_1^2) / (2 y_0)`
  - Imposing `[t^0]f = [t^1]f = ... = [t^{k-1}]f = 0` gives `k` exact `F_p`-linear equations on the `m` coefficients of `f`.
- **1-Residual extraction (`s = 1`):** Given prescribed affine points `P_1, ..., P_r` with multiplicities `c_1, ..., c_r` satisfying `sum c_i = m - 1`, solving the `(m-1) x m` linear system over `F_p` yields `f = A(x) + y B(x)` (unique up to scaling when rank is `m - 1`). Exact polynomial division of `N(f)(x)` by `D(x) = prod_i (x - x(P_i))^{c_i}` yields a degree-`<= 1` quotient `q(x)`:
  - If `deg(q) == 0`, the residual zero is `P_m = O`.
  - If `deg(q) == 1`, `x_m = -q_0 / q_1`, and `y_m = -A(x_m) / B(x_m)` when `B(x_m) != 0` (or `y_m = -y_i` when `B(x_m) == 0` and `x_m == x_i`).
  - Abel–Jacobi identity: `sum c_i P_i + P_m == O`.
- **`Q`-shifted pole divisors `L((Q) + (m-1)(O))`:** Realized canonically as `{ g / (x - x_Q) : g in L((m+1)(O)), g(-Q) = 0 }` (exact dimension `(m + 1) - 1 = m`), imposing `g(-Q) = 0` and `g(P_i) = 0` (`i = 1..m-1`) so `sum P_i + P_m == Q` `[pcc:unverified]`.
- **`s = 2` free-zero subspace `V subset L(m(O))` (`m in {4, 6}`):** Prescribing `m - 2` zeros in `B` yields a `2D` kernel `span(f_0, f_1)`. For any `lambda in F_p`, `f_lambda = f_0 + lambda f_1` has exact residual quadratic `q_2(x; lambda) = N(f_lambda)(x) / D(x) = Q_0(x) + lambda Q_1(x) + lambda^2 Q_2(x)`. Factoring `q_2(x; lambda)` over `F_p` tests whether BOTH free zeros `(P_{m-1}, P_m)` are `F_p`-rational and simultaneously belong to `B` `[pcc:unverified]`.

### 2.2 Genus-`3` Hyperelliptic `Jac(C_3)` Positive Control
For a genus-`3` imaginary hyperelliptic curve `C_3: y^2 = f_7(x)` (monic squarefree degree-`7` polynomial over `F_p`, `p` in `5b..8b`, prime Jacobian order `N = |Jac(C_3)(F_p)| ~ p^3` in `15b..24b`):
- Exact Riemann–Roch dimension: `dim L(m(O)) = m + 1 - 3 = m - 2` for `m >= 6`, with Weierstrass gaps `{1, 3, 5}` (`ord_O(x) = -2`, `ord_O(y) = -7`) `[pcc:unverified]`.
- Exact order `N = L(1)` is certified by exact point counts `#C_3(F_p)`, `#C_3(F_{p^2})` (giving `e_1, e_2` of `L(T)`) plus Weil-bounded BSGS on `e_3 in [-20 p^{3/2}, 20 p^{3/2}]` and primality verification of `N` with `[N]G == 0` `[pcc:unverified]`.
- Gaudry–Thériault Mumford index calculus runs a `W = 16` additive Cantor walk over reduced Mumford divisors `D = div(u(x), v(x))` (`deg u <= 3`), testing complete splitting `x^p == x (mod u(x))` (yield `~ 1/6` into `|FB| ~ p/2` factor-base classes), followed by Markowitz sparse Gaussian elimination over `F_N` to recover `[k_rec]G == Q` `[pcc:unverified]`.

## 3. Experimental Panels

1. **Panel 1 (Exact Constructive `L(m(O))` & Higher-Multiplicity Abel–Jacobi Calibration Positive Control A):**
   - `24` prime-order curves spanning `12b..18b`.
   - `12` `(m, pattern)` configurations across `m in {3, 4, 5, 6, 8}` covering simple zeros `(1,1,1)`, `(1,1,1,1)`, `(1^5)`, `(1^6)`, `(1^8)`, double/triple tangencies `(2,1)`, `(2,1,1)`, `(2,2)`, `(3,1)`, `(2,2,1)`, `(2,1,1,1,1)`, `(3,2,2,1)` x `10` trials/curve = `2,880` calibrations, plus `4` `Q`-shifted `L((Q)+(m-1)(O))` (`m in {3, 4, 5, 6}`) x `5` trials/curve = `480` calibrations (`3,360` total) `[pcc:unverified]`.
   - Gate: `100.0%` (`3,360/3,360`, exceeding `> 2,400/2,400`) exact zero-sum verification `[pcc:unverified]`.
2. **Panel 2 (Live Genus-`3` Hyperelliptic `Jac(C_3)` Index-Calculus Positive Control B):**
   - `12` prime-order genus-`3` curves `C_3: y^2 = f_7(x)` with `p` in `5b..8b` (`|Jac(C_3)| ~ p^3` in `15b..23.5b`).
   - Verify exact genus-`3` Riemann–Roch dimensions (`m = 0..10`) and Weierstrass gaps `{1, 3, 5}` on `12/12` curves.
   - Run live Gaudry–Thériault Mumford index calculus vs matched `W = 16` Cantor Pollard rho on `12/12` curves, verifying `[k_rec]G == Q` on all `12/12` curves and fitting OLS log-log scaling in `log2 |Jac(C_3)|` `[pcc:unverified]`.
3. **Panel 3 (Core Prime-Field Cold `E(F_p)` High-Degree `L(m(O))` & `s`-Free-Zero Splitting Wall):**
   - `28` cold prime-order curves (`4` per rung `12b..18b`), exact x-ordered factor base `|B| = floor(sqrt(N))`.
   - **3A:** `28` curves x `8` `(m, pattern)` configurations (`m3, m4, m5, m6, m8` simple; `m6` double tangency; `m8` triple tangency `(3,2,2,1)`; `m5` `Q`-shifted) x `200` trials = `44,800` Riemann–Roch functions (`> 40,000`). Measure observed hit rate vs exact uniform `|B|/N`, curve-level enrichment (`z > 3.0`), per-trial `O(m^3)` field ops, and leakage (`AUC`, bias-corrected `MI_bc`) `[pcc:unverified]`.
   - **3B:** `s = 2` free-zero subspace splitting on `28` curves x `m in {4, 6}` x `24,000` `lambda` samples = `1,344,000` trials via exact quadratic pencil `q_2(x; lambda)`. Measure split rate (`~ 0.500`), simultaneous `B`-hit rate vs `(|B|/N)^2 / 2`, and `100%` Abel–Jacobi verification on split pairs `[pcc:unverified]`.
   - **3C:** Monotonicity of per-trial and full-harvest `Omega(m^3 * N)` field ops across `m in {3, 4, 5, 6, 8}` plus zero-leakage audit `[pcc:unverified]`.
4. **Panel 4 (End-to-End Live Benchmarks — `28` Cold Curves `12b..18b` + `Jac(C_3)` Sub-Rho Control):**
   - Five live tracks:
     1. `jac_c3_rr_gaudry_subrho_control` (`12/12` verified, strictly sub-rho `OLS < 0.42 << 0.50`)
     2. `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `4` targets/curve, `O(sqrt(N))`, `O(1)` RAM `< 2 KiB`)
     3. `cold_ec_rr_m3_ic_harvest` (`28/28` live full `|B|`-relation harvest, `Omega(N)`)
     4. `cold_ec_rr_m6_tangency_ic_harvest` (`28/28` live full `|B|`-relation harvest, `O(m^3 * N)`)
     5. `cold_ec_rr_s2_subspace_harvest` (`28/28` curves at optimal `B_opt = round(N^{2/3})` with `32` live verified `s = 2` relations/curve scaled to `|B_opt|` + sparse LA `B_opt^2`, `Omega(N^{4/3})`) `[pcc:unverified]`.
5. **Panel 5 (`>= 120` `0-sorry` Core Lean 4 Formalization):**
   - Zero-dep Lean 4 (`leanprover/lean4:v4.34.1`) module `lean/RiemannRochHighDegSplittingEcWall.lean` with `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, compiling in `< 15 s` `[pcc:unverified]`.

## 4. Implementation, Reproducibility, and Safety Rules

- **Zero external dependencies** in both Rust (`native/Cargo.toml` empty `[dependencies]`, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings) and Lean 4 (`lean-toolchain` `leanprover/lean4:v4.34.1`) `[pcc:unverified]`.
- **Immutable seeds:** `SEEDS.json` (`splitmix64-v1`) is frozen in Commit 1 before any code execution.
- **Timeouts & runtime budget:** `timeout 15 cargo test --release` (`< 2 s`) and `timeout 30 <binary>` (`< 5 s` target, `< 20 s` hard limit).
- **Attestation:** Clean-tree `tools/benchrec.py` (`commit_dirty: false`), Otto `verify` + `audit --reverify` + `lint-prose REPORT.md`, and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
