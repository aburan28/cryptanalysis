# Protocol: Wave 89A — Boolean Algebraic Immunity (`AI(f)`), Courtois–Meier `F_2`-Annihilator Attacks, Reed–Muller ANF, & Walsh Nonlinearity vs Prime-Order `E(F_p)` Discrete-Log Bit Functions (`PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225`)

- **Study ID:** `PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225`
- **Experiment ID:** `EXP-PAIB-001`
- **Date Frozen:** `2026-12-25`
- **Branch:** `research/prime-boolean-algebraic-immunity-ec-20261225`
- **Seed Manifest:** `research/prime_field_boolean_algebraic_immunity_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Question

Why do Courtois–Meier `F_2`-annihilator linear-algebra attacks (`f * g = 0` or `(1 + f) * g = 0`) shatter low-algebraic-immunity Boolean functions (`AI(f) <= 2`) in polynomial time, and why does even-order `2 | #E(F_p)` expose `LSB(k)` directly through the Kummer `2`-descent quadratic character `((x(Q) - r) / p) == (-1)^k`, yet on prime-order `E(F_p)` the discrete-log bit maps `(x(Q), y_sign) |-> LSB(k)` and `x(Q) |-> MSB(k_x)` saturate maximal Boolean algebraic immunity (`AI ~ floor(n/2)`), maximal Reed–Muller ANF degree (`deg_ANF >= n - 1`), and random-function Walsh nonlinearity (`NL(f)`), forcing Courtois–Meier `F_2` linear algebra to cost `Omega(C(n, floor(n/2))^2) = Omega(N^2 / log N)` (`>> Omega(sqrt(N))` Pollard rho) `[pcc:unverified]`?

## 2. Five Experimental & Formal Panels

### 2.1 Panel 1 — Positive Control A: Exact Zero-Dep `F_2` Algebraic Immunity `AI(f)`, Reed–Muller ANF, Walsh–Hadamard `NL(f)`, & Live Courtois–Meier Annihilator Attack
- **Engine:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`) implementing:
  1. Exact `F_2` Fast Möbius Transform computing the Reed–Muller Algebraic Normal Form (`ANF`) and exact degree `deg_ANF(f)`, checked by involution `Mobius(Mobius(f)) == f` `[pcc:unverified]`.
  2. Exact `i64` Fast Walsh–Hadamard Transform (`FWHT`) computing exact Walsh nonlinearity `NL(f) = 2^{n-1} - (1/2) max_a |W_f(a)|`, checked by exact `i128` Parseval identity `sum_a W_f(a)^2 == 2^{2n}` (and `2^n * |S|` on restricted supports) `[pcc:unverified]`.
  3. Exact bit-packed `u64` Meier–Pasalic–Carlet `F_2` Gaussian-elimination annihilator solver searching degrees `d = 0, 1, ..., ceil(n/2)` for nonzero `g` with `deg(g) <= d` satisfying `f * g = 0` or `(1 + f) * g = 0`, explicitly verifying every recovered annihilator across all `2^n` inputs.
- **Test Suite (`24` planted Boolean functions across `n in {8, 9, 10}`):**
  - `8` non-constant affine functions (`3` at `n=8`, `3` at `n=9`, `2` at `n=10`): verify exact `AI(f) == 1`, `deg_ANF(f) == 1`, `NL(f) == 0`, and explicit degree-`1` annihilator `g` verified `f(x) * g(x) == 0` on all `2^n` inputs `[pcc:unverified]`.
  - `8` quadratic-annihilated high-ANF functions (`3` at `n=8`, `3` at `n=9`, `2` at `n=10`), constructed by setting `f(x) = 0` on `q(x) = 1` for a full-rank quadratic `q(x)` and random balanced bits on `q(x) = 0`: verify exact `AI(f) == 2`, high ANF degree (`deg_ANF >= n - 2`), nonzero `NL(f) > 0`, and `100.0%` exact nonzero degree-`2` annihilator `g` verified `f(x) * g(x) == 0` on all `2^n` inputs `[pcc:unverified]`.
  - `8` high-`AI` functions (`4` Majority functions `Maj_n` and `4` balanced random functions across `n in {8, 9, 10}`): verify exact `AI(f) in {floor(n/2), ceil(n/2)}` (exact `AI(Maj_n) == ceil(n/2)`) `[pcc:unverified]`.

### 2.2 Panel 2 — Positive Control B: Even-Order `2 | #E(F_p)` Kummer `LSB(k)` Algebraic Collapse
- **Ensemble:** `16` deterministically generated even-order curves (`4` per bit-size `9b, 10b, 11b, 12b`) with `#E(F_p) = 2 * N` (`N` odd prime), explicit rational `2`-torsion root `r in F_p` satisfying `r^3 + A*r + B == 0 (mod p)`, and generator `G` of exact order `2*N` with Legendre symbol `((x(G) - r) / p) == -1`.
- **Audit:** Across `1,000` random non-special points `Q = [k]G` (`Q != O, (r, 0)`) per curve (`16,000` points total), evaluate the Kummer `2`-descent character `pred(Q) = (1 - ((x(Q) - r) / p)) / 2` and verify `16,000/16,000` (`100.0%`) exact `LSB(k)` recovery, ROC `AUC = 1.0000`, and bias-corrected mutual information `MI_bc = 1.0000` bits `[pcc:unverified]`.

### 2.3 Panel 3 — Core Cold Prime-Order `E(F_p)` Algebraic Immunity, ANF, & Out-of-Sample Annihilator Audit
- **3A. Exhaustive `n in {7, 8, 9, 10}` Prime-Order Curves (`16` curves, `4` per bit-size `7b..10b`, `N in [101, 1031]`):**
  - Enumerate the full curve group `[1]G, ..., [N-1]G` and form exact truth tables for:
    - `f_LSB(x, y_sign) = LSB(dlog_G(P))` on the `N - 1` curve points `S_{xy} subset F_2^{n+1}` (`(x << 1) | y_sign`), plus its `x`-section `h_LSB(x) = f_LSB(x, 0)` on the `(N - 1)/2` `x`-coordinates `S_x subset F_2^n`.
    - `f_MSB(x) = MSB(min(k, N - k))` on `S_x subset F_2^n` (`1` iff `2 * k_x >= (N - 1)/2`).
  - Run exact support-restricted bit-packed `F_2` Gaussian elimination for `d = 1, 2, 3, 4` (quotienting out the vanishing ideal of `S` via `rank(A_1) < rank(A_S)` and `rank(A_0) < rank(A_S)`), exact zero-padded Reed–Muller `deg_ANF`, and exact support-restricted & zero-padded Walsh nonlinearity `NL`, comparing each curve against `16` matched random Boolean functions on the exact same support `S` (negation-symmetric `g(x, 1) = 1 ^ g(x, 0)` on `S_{xy}` to match `LSB(N-k) = 1 ^ LSB(k)`, and uniform balanced on `S_x`) `[pcc:unverified]`.
- **3B. `12b..18b` (`28` Cold Prime-Order Curves, `4` per bit-size) Bounded-Degree `d <= 2` & `d <= 3` Annihilator Generalization Test (`14,000` Held-Out Cold Targets):**
  - Per curve, draw `500` labeled training points `(Q_i, k_i)` and `500` disjoint held-out cold targets (`28 * 500 = 14,000` targets).
  - Run exact `F_2` Gaussian elimination for degree-`<= 2` annihilators over full `(x, y_sign)` (`m = b + 1 <= 19`, `D(m, 2) <= 191 < 250`) and degree-`<= 3` annihilators over top `8` coordinate bits (`D(8, 3) = 93 < 250`) on both `f_LSB` and `f_MSB`, plus matched L2-regularized degree-`<= 2` and degree-`<= 3` monomial classifiers evaluated on all `14,000` held-out cold targets for ROC `AUC` and `MI_bc`, alongside `28` matched planted `AI = 2` controls `[pcc:unverified]`.

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves `12b..18b` + Controls)
Compare five benchmark arms with `100%` `[k_rec]G == Q` checking on all ECDLP solves `[pcc:unverified]`:
1. `planted_ai2_courtois_meier_control` (`24` Panel 1 + `28` Panel 3B planted controls, `100%` exact recovery),
2. `even_order_kummer_lsb_control` (`16/16` curves, `16,000/16,000` exact `LSB(k)` recovery),
3. `pollard_rho_w16_neg` (`28` cold curves x `4` seeds = `112/112` checked solves, `W = 16` negation-map cycle-free walk, `O(1)` RAM, OLS slope `~ 0.50`) `[pcc:unverified]`,
4. `cold_ec_deg2_annihilator_probe` (`0/28` cold generalizing annihilators / recoveries),
5. `cold_ec_courtois_meier_la_floor` (exact Courtois–Meier `F_2` linear-algebra cost `C(n, floor(n/2))^2` and `D(n, floor(n/2))^2`, OLS slope `~ 2.0` vs `N`, exponentially dominated by Pollard rho on `28/28` curves) `[pcc:unverified]`.

### 2.5 Panel 5 — Zero-Dependency Core Lean 4 Formalization (`lean/BooleanAlgebraicImmunityEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `< 15 s` build.
- Core theorem blocks:
  1. `F_2` annihilator algebra and exact support-partition theorem (`|supp(f)| + |supp(!f)| = 2^n`, `min(|supp(f)|, |supp(!f)|) <= 2^{n-1}`).
  2. Binomial sum `sum_{k=0}^n C(n, k) = 2^n`, symmetry `C(n, n - k) = C(n, k)`, and the exact Courtois–Meier upper bound `AI(f) <= ceil(n / 2)` (`2 * sum_{k=0}^{floor(n/2)} C(n, k) > 2^n` for even `n`, `2 * sum_{k=0}^{ceil(n/2)} C(n, k) > 2^n` for all `n >= 1`).
  3. Exact central binomial exponential lower bound `4^m <= (2 * m + 1) * C(2 * m, m)` and Courtois–Meier quadratic LA cost dominance over `O(2^m) = O(sqrt(N))` Pollard rho.
  4. Exact odd-order `x`-coordinate `LSB(k)` ambiguity theorem (`N` odd -> `(N - k) % 2 != k % 2` while `x(-Q) = x(Q)`, contrasted with even-order parity preservation).

## 3. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen in Commit 1 and never modified.
- Any `F_2` Möbius involution error, Parseval identity mismatch, unverified annihilator witness, failed `[k_rec]G == Q` check, or failure of Panel 1 (`100%`) or Panel 2 (`100%`) positive controls invalidates the study.
- Every empirical number, count, ratio, exponent, and finding carries `[pcc:unverified]`. Zero `PCC-*` claims are minted.
