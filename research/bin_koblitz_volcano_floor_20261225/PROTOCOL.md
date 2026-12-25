# Protocol: Explicit K-163 / K-283 Conductor-Floor Vélu Isogenies & Clean A/A-Passing `m in {29, 37, 41, 51}` Multi-Level Koblitz Volcano Replication

- **Experiment ID:** `EXP-BIN-KOBLITZ-VOLCANO-FLOOR-001`
- **Target Lead:** `LEAD-STR-koblitz-volcano-descendants` (`GOAL-ENDO-001`)
- **Problem Records Resolved:**
  1. `problems/m51-deep-volcano-levels-not-constructed.md`
  2. `problems/koblitz-vertical-isogeny-maps-not-persisted.md`
- **Date Frozen:** `2026-12-25`
- **Transfer to Prime-Field `E(F_p)`:** `transfers_to_prime_field_fp: false` (binary Koblitz degree-2 Frobenius `tau^2 - mu*tau + 2 = 0` and characteristic-2 ordinary volcano structure are specific to `GF(2^m)`).

---

## 1. Research Question

`LEAD-STR-koblitz-volcano-descendants` retains exactly two open `revisit_when` items:
1. A clean, A/A-passing multi-level Koblitz isogeny-volcano replication across `m in {29, 37, 41, 51}` (closing the narrowly failed A/A control gate and missing explicit vertical maps in `problems/m51-deep-volcano-levels-not-constructed.md`).
2. Persisted, deterministically verified explicit conductor-floor vertical isogeny maps and algebraic duals for `K-163` (`sect163k1`, `ell = 45,641`) and `K-283` (`sect283k1`, `ell = 1,697`) (plus `ECC2K-130`, `K-233`, and `m = 51`), together with charged-`S` / 5-arm cost comparison against the crater `tau`-orbit baseline (`problems/koblitz-vertical-isogeny-maps-not-persisted.md`).

We resolve both items via three tightly coupled, independently verifiable panels:
- **Panel 1 (Multi-Level Koblitz Volcano Replication, `m in {29, 37, 41, 51}`):** Exact multi-level volcano construction with characteristic-2 Vélu `ell`-isogenies, clean A/A-calibrated (`±1.5%` ratio gate and simultaneous 99% CI within `±0.15` bits) negation-quotiented Pollard rho across all volcano levels (`L = 0` crater through floor), crater `tau`-quotiented rho control (`sqrt(m)` speedup over negation-rho, `sqrt(2 m)` over unquotiented), DP-sampled step/distribution analysis on `m in {41, 51}`, and `m_ic in {2, 3}` index-calculus relation-yield parity across levels.
- **Panel 2 (NIST Koblitz Conductor Factorization & Persisted Vertical-Isogeny Maps, `m in {131, 163, 233, 283}`):** Exact zero-dependency Rust `BigInt` (`u64`-limb) Lucas trace `t_m` and conductor `v_m` (`t_m^2 + 7 v_m^2 = 4 * 2^m`) computation and small odd prime factorization (`ell | v_m`), explicit persisted forward and algebraic dual characteristic-2 Vélu vertical isogeny maps `phi_ell : E_crater -> E_floor` and `dual(phi_ell) : E_floor -> E_crater` in `results/koblitz_floor_maps.json` for `m in {37, 41, 51, 131, 163, 283}`, `100%` homomorphism and two-sided dual composition verification on random prime-order subgroup points, exact minimum non-integer endomorphism degree `d_min(c) = (1 + 7 c^2)/4 >= c^2`, and charged 5-arm ECDLP cost accounting.
- **Panel 3 (Zero-Dependency Core Lean 4 Formalization):** Machine-checked algebraic proofs in `lean/BinKoblitzVolcanoFloor.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, `>= 32` theorems).

---

## 2. Exact Mathematical Specification

### 2.1 Koblitz Curve Family & Trace/Conductor Recurrence
For odd extension degree `m`, the Koblitz crater curve over `F_{2^m} = F_2[z] / (f_m(z))` is:
$$E_a : y^2 + x y = x^3 + a x^2 + 1, \quad a \in \{0, 1\}, \quad \mu = (-1)^{1 - a} \in \{-1, +1\}.$$
The Frobenius trace `t_m` and conductor `v_m` satisfy the linear recurrences:
$$t_0 = 2, \; t_1 = \mu, \; t_{k+2} = \mu t_{k+1} - 2 t_k, \qquad v_0 = 0, \; v_1 = 1, \; v_{k+2} = \mu v_{k+1} - 2 v_k,$$
with exact quadratic-norm identity `t_m^2 + 7 v_m^2 = 4 * 2^m`, group order `N_m = 2^m + 1 - t_m`, and Frobenius discriminant `Delta_pi = t_m^2 - 4 * 2^m = -7 v_m^2`.

### 2.2 Fixed Field Polynomials and Parameters

| Curve | `m` | `a` | `f_m(z)` | Prime Subgroup `r_m` | Conductor `v_m` Factorization (small odd `ell`) |
|---|---:|---:|---|---|---|
| `K29` | 29 | 0 | `z^29 + z^2 + 1` | `16,067` | `8,641` (prime; 2 levels) |
| `K37` | 37 | 0 | `z^37 + z^6 + z^4 + z + 1` | `230,603,167` | `73 * 2,663` (4 levels) |
| `K41` | 41 | 0 | `z^41 + z^3 + 1` | `549,756,390,943` | `409 * 1,721` (4 levels) |
| `K51` | 51 | 0 | `z^51 + z^6 + z^3 + z + 1` | `17,192,986,687` | `271 * 120,871` (4 levels) |
| `ECC2K-130` | 131 | 0 | `z^131 + z^13 + z^2 + z + 1` | 130-bit prime | `263 * 146505763881528721` |
| `K-163` (`sect163k1`) | 163 | 1 | `z^163 + z^7 + z^6 + z^3 + 1` | 163-bit prime | `45,641 * 82,153 * ...` |
| `K-233` (`sect233k1`) | 233 | 0 | `z^233 + z^74 + 1` | 232-bit prime | `5,610,641 * 85,310,626,991 * 150,532,234,816,721,999` |
| `K-283` (`sect283k1`) | 283 | 0 | `z^283 + z^12 + z^7 + z^5 + 1` | 282-bit prime | `1,697 * ...` |

### 2.3 Exact Characteristic-2 Vélu Isogeny Formula
For any ordinary binary curve `E : y^2 + x y = x^3 + a x^2 + b` (`j(E) = 1 / b`) and any odd-degree `ell = 2 s + 1` rational kernel polynomial `h(X) = prod_{i=1}^s (X + x_i) = X^s + sigma_1 X^{s-1} + ... in F_{2^m}[X]`:
1. Normalized codomain curve `E' : y^2 + x y = x^3 + a x^2 + b'` has `b' = b + sigma_1 + sigma_1^2`, `j' = 1 / b'`.
2. Let `h_0, h_1, h_2, h_3` be the 0th through 3rd Hasse derivatives of `h` evaluated at `x` (`binom(k, r) mod 2 = 1 iff (k & r) == r`), and let `e_1 = h_1/h_0`, `e_2 = h_2/h_0`, `e_3 = h_3/h_0`, `p_3 = e_1^3 + e_1 e_2 + e_3`. Then the normalized isogeny `phi(x, y) = (X', Y')` is:
   $$X' = x + x e_1 + x^2 e_1^2, \qquad Y' = y + y(e_1 + x e_1^2) + x^2(e_1 + e_1^2) + x^3(e_1^2 + p_3).$$
3. Every constructed or verified map MUST pass:
   - `b_floor != 1` (strictly descending off the crater `j = 1`),
   - Exact group order `#E_floor(F_{2^m}) == #E_crater(F_{2^m})` verified on `256` random points,
   - `256 / 256` exact homomorphism checks `phi(P + Q) == phi(P) + phi(Q)` on random prime-order subgroup points `P, Q in E[r]`,
   - `256 / 256` exact two-sided dual composition checks `dual(phi)(phi(P)) == [ell] P` and `phi(dual(phi)(R)) == [ell] R`,
   - `64 / 64` planted-ECDLP round-trip scalar recoveries `[ell^{-1} mod r] dual(phi)(phi([k] G)) == [k] G`.

### 2.4 Minimum Non-Integer Endomorphism Degree Below the Crater
For an order `O_c = Z + c O_K` (`D_K = -7`, `omega = (1 + sqrt(-7))/2`) of odd conductor `c >= 1`, every non-integer endomorphism `alpha = a + b c omega` (`b != 0`) satisfies:
$$N(\alpha) = \frac{(2 a + b c)^2 + 7 b^2 c^2}{4} \ge \frac{1 + 7 c^2}{4} \ge c^2.$$
Equality `d_min(c) = (1 + 7 c^2) / 4` is achieved at `b = 1, a = -(c - 1)/2`. For `c = 1` (crater), `d_min(1) = 2` (`tau`); for every non-crater level (`c >= 73`), `d_min(c) >= 9,326` (reaching `5,039,666` on `K-283` and `3,645,426,536` on `K-163`), destroying all cheap native endomorphism-orbit quotients.

---

## 3. Experimental Arms, Controls, and Statistical Gates

### 3.1 Panel 1 Arms & Controls
- **A/A Calibration Control (strictly required before inferential release):**
  Two disjoint, matched-budget negation-quotiented Pollard rho streams (`A_1` vs `A_2`) on the crater `E_0` using independent frozen seeds (`SEEDS.json`) at `m = 29` (`16,384` solves/stream), `m = 37` (`8,192` solves/stream), and `m = 51` (`4,096` solves/stream).
  - **A/A Gate:** `|mean(A_1) / mean(A_2) - 1.0| <= 0.015` (within `±1.5%`) AND 99% bootstrap/normal CI of `log2(mean(A_1) / mean(A_2))` lies strictly inside `[-0.15, +0.15]` bits.
- **Negation-Quotiented Multi-Level Contrast (common native action across ALL levels):**
  Identical deterministic r-adding walk (`32` precomputed random-walk steps, canonical negation quotient `y_rep = min(y, y + x)`, distinguished points with exact `[x]P == Q` replay verification!) executed across all volcano levels:
  - `m = 29`: `L = 0 (f=1)` vs `L = 1 (f=8641)` (`4,096` verified solves/level).
  - `m = 37`: `L = 0 (f=1)`, `L = 1a (f=73)`, `L = 1b (f=2663)`, `L = 2 (f=194399)` (`2,048` verified solves/level).
  - `m = 41`: `L = 0 (f=1)`, `L = 1a (f=409)`, `L = 1b (f=1721)`, `L = 2 (f=703889)` (`256` verified solves/level + `4,194,304` DP-sampled steps/level comparing DP interval mean, variance, and Kolmogorov–Smirnov distance).
  - `m = 51`: `L = 0 (f=1)`, `L = 1a (f=271)`, `L = 1b (f=120871)`, `L = 2 (f=32756041, fresh Vélu floor excluding historical pilot b=675235026289400)` (`2,048` verified solves/level + `4,194,304` DP-sampled steps/level).
- **Crater `tau`-Quotient Control (positive baseline):**
  Canonical `tau`-orbit quotient (`min` over `{+- tau^k(P) : 0 <= k < m}`, orbit size `2 m`) at `L = 0` for `m in {29, 37, 41, 51}` (`4,096 / 2,048 / 256 / 2,048` verified solves), measuring exact step speedup vs negation-only rho (predicted `~sqrt(m)` over negation-rho, `~sqrt(2 m)` over unquotiented rho).
- **Index-Calculus Relation-Yield Parity (`m_ic = 2` and `m_ic = 3`):**
  Matched polynomial-basis factor base `V_d = span_{F_2}(1, z, ..., z^{d-1})` (`d in {11, 13, 14, 15}` for `m in {29, 37, 41, 51}`) across every volcano level: measure factor-base size `|F_B|` and exact `m_ic = 2` and `m_ic = 3` decomposition yields over `2,048` random prime-subgroup targets per level, plus orbit-compressed crater `tau`-factor-base size `|F_B| / (2 m)`.

### 3.2 Statistical Equivalence & Hypothesis Tests
- **Kruskal–Wallis `H` test** across all volcano levels at each `m in {29, 37, 41, 51}` (`H_0`: identical step distributions across levels).
- **Two One-Sided Tests (TOST)** for equivalence within `±3%` (`[0.97, 1.03]`, `alpha = 0.05`) comparing every non-crater level against `L = 0` at `m in {29, 37, 51}` (and DP interval mean equivalence within `±3%` at `m = 41, 51`).

### 3.3 Panel 2 Persisted Floor Maps & 5-Arm Cost Model
- Exact `BigInt` (`u64`-limb) Lucas trace/conductor computation and small odd prime factorization for `m in {29, 37, 41, 51, 131, 163, 233, 283}`.
- Live pure-Rust construction + two-sided verification for `m = 37 (ell=73)`, `m = 41 (ell=409)`, `m = 51 (ell=271, both upper and lower vertical edges)`, `ECC2K-130 (ell=263)`, and `K-163 (ell=45,641)`.
- Deterministic committed `K-283` (`sect283k1`, `ell = 1,697`) degree-848 forward + dual kernel polynomial certificate (`data/k283_1697_kernels.txt`, produced by reproducible `scripts/gen_k283_1697_kernels.c`), independently verified `100%` from first principles by the `#![forbid(unsafe_code)]` Rust binary and persisted into `results/koblitz_floor_maps.json`.
- Matched 5-arm cost accounting on `K-163` and `K-283`:
  1. `crater_tau_rho`: native `tau`-orbit quotient rho on `E_crater`,
  2. `crater_neg_rho`: native negation-only rho on `E_crater`,
  3. `floor_neg_rho`: native negation-only rho on `E_floor`,
  4. `transfer_to_floor_and_neg_rho`: forward `phi_ell` map-in + `floor_neg_rho` + dual recovery,
  5. `floor_to_crater_once_and_tau_rho`: one-time ascending `dual(phi_ell)` map to crater + `crater_tau_rho` + recovery (demonstrating that even for a floor-native challenge, ascending to the crater strictly dominates attacking on the floor!).

---

## 4. Decision Rules & Falsifiers

1. **`FALSIFIER-TRIGGERED`**: Triggered if ANY of the following occur:
   - Any Panel 1 A/A ratio deviates outside `[0.985, 1.015]` (`±1.5%`) or 99% CI leaves `[-0.15, +0.15]` bits;
   - Any Pollard rho solve fails exact `[x]P == Q` verification;
   - Any Panel 1 or Panel 2 Vélu isogeny fails `#E_floor == #E_crater`, `256/256` homomorphism, `256/256` two-sided dual composition, or `64/64` planted-scalar recovery;
   - `lean/BinKoblitzVolcanoFloor.lean` has `< 32` theorems, any `sorry`, or any non-standard axiom.
2. **`OPEN-VOLCANO-FLOOR-LEAD`**: Falsifier NOT triggered AND either (a) a non-crater level beats crater negation-rho by `> 3%` (`p < 0.01` after multiplicity correction) OR (b) any persisted `K-163` / `K-283` floor arm beats `crater_tau_rho` in charged `S`.
3. **`CLOSED-OBSTRUCTED-VOLCANO-FLOOR`**: Falsifier NOT triggered AND:
   - All Panel 1 A/A controls pass within `±1.5%`,
   - Every volcano level at `m in {29, 37, 51}` passes TOST equivalence within `±3%` of the crater (and `m = 41` DP interval parity within `±3%`), with no Kruskal–Wallis anomaly,
   - Crater `tau`-quotient achieves `~sqrt(m)` step speedup over negation-rho across all `m in {29, 37, 41, 51}`,
   - All persisted `m = 37, 41, 51, 131, 163, 283` vertical Vélu maps + duals verify `100.0%` and every floor arm loses strictly to `crater_tau_rho` in charged `S` (with `d_min(c) = (1 + 7 c^2)/4 >= c^2`),
   - Lean 4 verifies `>= 32` theorems (`0 sorry`).
   This closes BOTH open `revisit_when` items of `LEAD-STR-koblitz-volcano-descendants` cleanly as `closed_obstructed` (`transfers_to_prime_field_fp: false`).

---

## 5. Hygiene & Timing Constraints

- Rust crate `native/`: `#![forbid(unsafe_code)]`, zero external crate dependencies, `cargo test --release` `< 3 s`, `cargo clippy --all-targets -- -D warnings` 0 warnings.
- Lean 4 project `lean/`: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `< 5 s`, `0 sorry`.
- Full clean-tree `tools/benchrec.py` execution: `< 45 s` wall time (`< 25 s` target), `commit_dirty: false`.
- All empirical measurements tagged `[pcc:unverified]`; zero `PCC-*` IDs minted.
