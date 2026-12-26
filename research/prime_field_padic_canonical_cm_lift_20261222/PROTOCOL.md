# Protocol: PADIC-CANONICAL-CM-LIFT-20261222

**Experiment ID:** `PADIC-CANONICAL-CM-LIFT-20261222`
**YAML Spec:** `research/prime_field_padic_canonical_cm_lift_20261222/experiment.yaml` (`EXP-PRIMEIC-PADICCMLIFT-001`, `schema: crypto.experiment/v1`)
**Branch:** `research/prime-padic-canonical-cm-lift-20261222`
**Directory:** `research/prime_field_padic_canonical_cm_lift_20261222/`
**Status:** **FROZEN** prior to implementation and measurement.

## 1. Scientific Questions

Earlier study `CHAR0-XEDNI-HEIGHT-20261222` (PR `#3272`) tested generic 3D LLL congruence lifts of random curves (`height ~ p^{2/3}` `[pcc:unverified]`). Here we test whether **genuinely structured non-random algebraic lifts** on ordinary `E(F_p)` leak discrete-logarithm information or beat `O(1)`-memory `cyclefree_pollard_rho`:

1. **Question Q1 (`p`-adic Canonical Lift `E^can / (Z / p^3 Z)` & Blind Eigenlift Distinguisher):**
   - For ordinary prime-order `E / F_p` (`n = #E(F_p)` prime, `a_p = p + 1 - n != 0, +-1 mod p`, `j(E) != 0, 1728 mod p`), compute the **unique canonical `j`-invariant lift `j^can in Z / p^3 Z`** (`End(E^can) == End(E)`) via multivariate Newton iteration on the classical modular polynomial `Phi_5(J_i, J_{i+1}) == 0 (mod p^3)` around the split horizontal crater cycle (cross-checked against `Phi_2`/`Phi_3` on CM controls and mod-`p^2` `p`-division-polynomial `H_0(x) | psi_p(x)` divisibility).
   - Lift `G, Q in E(F_p)` to `E^can(Z / p^3 Z)` and evaluate the exact `p`-adic elliptic formal-group logarithm `psi(P_tilde) = (1/p) * log_F([n] P_tilde) in Z / p^2 Z`, where `log_F(X : Y : Z) = -X / Y (mod p^3)` is exact on `E_1(p Z / p^3 Z)` for `p >= 7`.
   - Does **any** blind coordinate-only canonical lift rule `L : E(F_p) -> E^can(Z / p^3 Z)` select or correlate with a coherent eigenlift so that `psi(L(Q)) * psi(L(G))^{-1} mod p` collides with `x mod p` above the uniform `1/p` `E^can[p](Z / p^2 Z)` torsor baseline?

2. **Question Q2 (Small-`|D|` CM Hilbert-Class Canonical `Q`-Lift, `|D| in {7, 8, 11, 19, 43}`, Curve Height `O(1)`):**
   - For ordinary `E / F_p` with small CM discriminant `-D` (`4 p = t^2 + D * v^2`, class number `h(-D) = 1`), `E` is the reduction mod `p` of a **fixed height-`O(1)` curve `E_D / Q`** (`j(E_D) in {-3375, 8000, -32768, -884736, -884736000}`), completely eliminating the `O(p^{2/3})` curve-coefficient height growth of generic LLL lifts.
   - Does lifting `(G, Q)` or decomposing blind combinations `[a]G + [b]Q` via `E_D(Q)` rational sections and minimal-height integral `x`-lifts on `E_D` escape quadratic canonical point-height growth or beat cold blind `cyclefree_pollard_rho` across `16–22` bits `[pcc:unverified]`?

## 2. Experimental Design

### 2.1 Part 1 — `p`-adic Canonical Lift & Eigenlift Distinguisher (`p in {101, 257, 509, 1009}`)
- **Primes:** `p in {101, 257, 509, 1009}`.
- **Ordinary curves:** `8` deterministically selected prime-order ordinary curves `E / F_p` per prime (`n = #E(F_p)` prime, `n != p`, `a_p != 0, +-1 mod p`, `j != 0, 1728`, non-ambiguous split `ell = 5` crater).
- **Controls (`100%` pass required):**
  1. `planted_eigenlift_oracle`: Verify both (i) true `n`-torsion canonical projection `P_tilde^can = [((p^2)^{-1} mod n) * p^2] P_tilde` satisfies `[n] P_tilde^can == O (mod p^3)`, `[x] G_tilde^can == Q_tilde^can (mod p^3)`, and `psi(G_tilde^can) == psi(Q_tilde^can) == 0 (mod p^2)` (`0/0` kernel vanishing), and (ii) planted coherent cyclic homomorphic lifts `(G_star, Q_star = [x] G_star)` recover `x == psi(Q_star) * psi(G_star)^{-1} (mod p^2)` on `100%` of trials (`200` trials per prime per stream).
  2. `anomalous_smart_satoh`: On anomalous prime-order curves `#E_anom(F_p) = p` (`a_p = 1`) at each `p in {101, 257, 509, 1009}`, verify arbitrary coordinate lifts on a non-canonical `Z / p^2 Z` Weierstrass lift recover `100%` of blind discrete logs `x mod p` in `O(log^3 p)` via `psi_Smart(Q_tilde) / psi_Smart(G_tilde) mod p`, whereas on `E_anom^can (mod p^2)` `[p] P_tilde == O (mod p^2)` vanishes identically.
  3. `exhaustive_torsor_bijection_p101`: At `p = 101`, verify across all `101` lifts `Q_tilde_k = Q_tilde_0 + k * T` (`k = 0..100`) that `{psi(Q_tilde_k) * psi(G_tilde)^{-1} mod 101}` hits every residue in `Z / 101 Z` exactly once.
- **Blind Coordinate-Only Canonical Lift Rules (`4` rules x `4` primes x `2` streams):**
  - `128` blind `(G, Q = [x]G)` instances per curve (`1,024` per `(p, rule)` in Stream A + `1,024` in independent Stream A' = `2,048` pooled blind trials per `(p, rule)` cell; `32,768` blind trials total):
  1. `y_hensel`: Minimal non-negative integer `X = x_0 in [0, p-1]` with `Y` Hensel-lifted to `E^can(Z / p^3 Z)`.
  2. `x_teichmuller`: Multiplicative Teichmüller lift `X = x_0^{p^2} mod p^3` (`X^p == X mod p^3`) with `Y` Hensel-lifted to `E^can(Z / p^3 Z)`.
  3. `phi2_isogeny`: Duplication/2-isogeny section compatibility lift adjusting `X = x_0 + p * d_1 (mod p^2)` via Newton step so `x([2] P_tilde) == x([2] P)^{p^2} (mod p^2)` (Teichmüller commutativity of the degree-4 duplication `x`-rational map; fallback to `x_teichmuller` if derivative vanishes mod `p`), then lifted to `E^can(Z / p^3 Z)`.
  4. `min_padic_val`: Lift `X = x_0 + p * k` (`k in [0, p-1]`) maximizing `v_p(Y(X) - y_0)` (zeroing the `p^1`-digit of `Y mod p^2`, or minimizing centered `|Y_1|` when `3 x_0^2 + a_0 == 0 mod p`), lifted to `E^can(Z / p^3 Z)`.
- **Measured Leakage Metrics:**
  - Valid ratio trials `N_valid` (`psi(L(G)) != 0 mod p`), exact `psi`-ratio collision count `C` (`psi(L(Q)) * psi(L(G))^{-1} == x mod p`), empirical collision rate `C / N_valid` vs uniform `1 / p`, Binomial `z`-score `sigma = (C - N_valid / p) / sqrt(N_valid * (1/p) * (1 - 1/p))`, and discrete mutual information excess `delta_mi_bits` (`I_plugin - I_shuffled`).

### 2.2 Part 2 — Small-`|D|` CM Hilbert-Class Canonical `Q`-Lift (`|D| in {7, 8, 11, 19, 43}`, `16–22` Bits)
- **Fixed `O(1)`-Height Positive-Rank CM `Q`-Models `E_D / Q`:**
  - `D = 7` (`j = -3375`): `y^2 = x^3 - 35 x + 98` (structural minimal ordinary cofactor `c_D = 4`, rational generator `(1, 8)`).
  - `D = 8` (`j = 8000`): `y^2 = x^3 - 30 x + 56` (structural minimal ordinary cofactor `c_D = 2`, rational generator `(-5, 9)`).
  - `D = 11` (`j = -32768`): `y^2 = x^3 - 264 x + 1694` (strict prime order `c_D = 1`, rational generator `(11, 11)`).
  - `D = 19` (`j = -884736`): `y^2 = x^3 - 152 x + 722` (strict prime order `c_D = 1`, rational generator `(7, 1)`).
  - `D = 43` (`j = -884736000`): `y^2 = x^3 - 13760 x + 621264` (strict prime order `c_D = 1`, rational generator `(41, 355)`).
- **Bit Ladder:** `b in {16, 18, 20, 22}` (`20` `(D, bits)` cells), using split primes `4 p = t^2 + D * v^2` with `p in [2^{b-1}, 2^b)` and prime subgroup order `n = #E_D(F_p) / c_D`.
- **Trials & Arms:** `8` blind targets `Q = [x]G` in Stream A + `8` in Stream A' (`16` pooled blind solves per cell, `320` CM DLP solves + `320` matched `cyclefree_pollard_rho` solves = `640` cold blind solves total):
  1. `cm_qlift_dlp`: Cold blind DLP solver on `E_D(F_p)[n]` seeding its factor base `FB` (`|FB| = max(6, round(n^{1/4}) + 2)`) with `E_D(Q)` small-height rational sections `x = u / v^2` (`|u| <= 64, 1 <= v <= 4`) completed by minimal-height integral `x`-lifts on `E_D`, building an open-addressed `2`-sum MITM table (`m = 4` `(2, 2)` split, `W = 16` Montgomery batching, **no miss-collision cache**) + mod-`n` Gaussian elimination. Also measures exact `E_D(Q)` Mordell-Weil point height `h(x([k] P_0))` (`k = 1..5`), projected required point height vs `log p`, and pure `E_D(Q)` box smoothness probability on `E_D(F_p)[n]`.
  2. `cyclefree_pollard_rho`: Matched `O(1)`-memory `W = 16` Montgomery-batched `32`-branch distinguished-point cycle-free Pollard rho on the exact same blind instances `(E_D, G, n, Q)`.
- **Charged Cost Model:** Exact `ops30 = fp_mul + fp_sqr + 30 * fp_inv` (plus mod-`n` LA mul/inv charged identically at `mul = 1, inv = 30`) and cold wall-clock `ns/solve`. `100%` of solves must verify `[x]G == Q`.

## 3. Pre-Registered Numeric Falsifier

The algebraic obstruction hypothesis is **falsified** (opening a structured lifting lead) if and only if **EITHER**:
1. **F1 (`p`-adic Canonical Eigenlift Leakage):** Any blind coordinate-only canonical-lift rule (`y_hensel`, `x_teichmuller`, `phi2_isogeny`, `min_padic_val`) achieves pooled `(Stream A + Stream A')` `psi`-ratio collision `z`-score **`> 3.0` sigma** above `1 / p` on ordinary `n != p` curves (at any prime `p in {101, 257, 509, 1009}` with directional replication `z > 1.5` in both streams, or pooled across all four primes `z_all > 3.0`); **OR**
2. **F2 (Small-`|D|` CM `Q`-Lift Sub-Rho Advantage):** On any `|D| in {7, 8, 11, 19, 43}` cell at **`20` or `22` bits**, `cm_qlift_dlp` beats `cyclefree_pollard_rho` in pooled `(Stream A + Stream A')` cold `mean_ops30` **AND** `mean_wall_ns` `[pcc:unverified]` with `100%` exact verified `[x]G == Q` `[pcc:unverified]`.

## 4. Formal Verification & Provenance Discipline
- Zero-dependency Rust crate in `native/` (`#![forbid(unsafe_code)]`, `cargo test --release`, `cargo clippy --all-targets -- -D warnings` with `0` warnings).
- Zero-dependency core Lean 4 package in `lean/` (`leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`, standard axioms only) proving the `Z / p^2 Z` `p`-torsion torsor bijection for `n != p` vs `n = p` invariance, `Hom(Z/nZ, Z/pZ) = 0` for coprime `(n, p)`, exact `O(1)` CM `Q`-model heights/cofactor parity, and quadratic canonical height box growth.
- All empirical claims and numbers in `.md` files and PR prose carry `[pcc:unverified]`; zero `PCC-*` IDs are minted.
- Closed `tools/benchrec.py` record and Otto certificate audit (`otto audit --reverify`, exit `0`).
