# PROTOCOL: CYCLIC-COVER-GENUS-SWEEP-20261222

**Experiment ID:** `CYCLIC-COVER-GENUS-SWEEP-20261222`
**Lead:** `LEAD-TRF-small-genus-cover-general`
**Branch:** `research/prime-cyclic-cover-sweep-20261222`
**Directory:** `research/prime_field_cyclic_cover_sweep_20261222/`
**Status:** Frozen prior to implementation and measurement.

## 1. Scientific Question

Earlier Prym/GHS sweeps focused primarily on degree-2 / `2`-torsion Kummer covers (`g <= 3` only for JV). `LEAD-TRF-small-genus-cover-general` asks whether higher-degree cyclic covers (`d in {3, 4, 5}`) or non-hyperelliptic `j = 0, 1728` / `3`-torsion / `5`-torsion ramified pullbacks over `F_{q^n}` (`n in {2, 3, 4, 5}`, `q` odd) produce any low-genus curve `C / F_q` beating Pollard rho's exponent `q^{n/2}` (`2 - 2/g < n/2`) with non-negligible curve density `[pcc:unverified]`.

## 2. Parameter Grid

- Cover degrees: `d in {2, 3, 4, 5}` (plus biquadratic `Z/2 x Z/2` profile comparison for `d = 4`).
- Extension degrees: `n in {2, 3, 4, 5}`.
- Odd base primes: `q in {7, 11, 13, 17, 19}` (all coprime to `d in {2, 3, 4, 5}`, so every cover is strictly tame).
- Special `j`-invariant families: `j = 0` (`Aut = mu_6` over `F_{q^n}` when `q^n = 1 mod 3`) and `j = 1728` (`Aut = mu_4` over `F_{q^n}` when `q^n = 1 mod 4`), enumerated across all twists.
- Ordinary non-special curves: exact enumeration over all short-Weierstrass `F_{q^n}` isomorphism classes (or all `(a, b)` with `Delta != 0, j notin {0, 1728}`) when `q^n <= 2500`, and deterministic seeded sampling (`SEEDS.json`, `N_sample = 512` distinct curves per cell) when `q^n > 2500`.

## 3. Measurements

### Part (a): Exact Tame Ramification Profiles
For each `d in {2, 3, 4, 5}` (cyclic `Z/dZ`) and `d = 4` biquadratic (`Z/2 x Z/2`), enumerate all valid tame Kummer ramification profiles `(m_1, ..., m_r)` with:
- `1 <= m_i <= d - 1`,
- `sum_i m_i = 0 (mod d)` (degree-0 divisor condition),
- `gcd(d, m_1, ..., m_r) = 1` (connectedness / irreducibility),
- ramification index `e_i = d / gcd(d, m_i)`,
- Riemann-Hurwitz contribution per branch point `d - d / e_i`,
- genus `g = 1 + (1/2) * sum_i (d - d / e_i)`.

Keep all profiles with `g <= 8`, canonicalized up to permutation and `u in (Z/dZ)^*` scaling.

### Part (b): Gaudry IC Exponent vs Rho & `F_{q^n}` Rationality Census
For every `(d, n, q)` in `{2, 3, 4, 5} x {2, 3, 4, 5} x {7, 11, 13, 17, 19}`:
- Compute `E_IC(g_min) = 2 - 2 / g_min` vs generic Pollard rho exponent `rho = n / 2`.
- Check the Kummer root-of-unity condition `mu_d subset F_{q^n}^*` (`d | (q^n - 1)`).
- Measure the exact or sampled fraction of ordinary non-special curves `E / F_{q^n}` admitting a minimal-genus `d`-cyclic cover:
  - `f_d_tors`: fraction with `d | #E(F_{q^n})` (necessary for a minimal `r = 2` cyclic cover `z^d = f` supported on two `F_{q^n}`-rational points with difference a nonzero `d`-torsion point),
  - `f_admissible`: fraction with BOTH `d | (q^n - 1)` AND `d | #E(F_{q^n})`,
  - `f_exponent_win`: `f_admissible` if `E_IC(g_min) < n / 2` else `0`.
- Separately enumerate all `j = 0` (`y^2 = x^3 + b`) and `j = 1728` (`y^2 = x^3 + ax`) twists over `F_{q^n}` and record `d | #E(F_{q^n})`.
- Also record the `F_q`-descent obstruction: whether a base curve `E / F_{q^n}` with Frobenius-twisted conjugate has `r = 2` branch points defined over `F_q` (necessary for direct `F_q`-descent of the minimal `r = 2` cover without Galois-closure genus blowup).

### Part (c): Explicit `d = 3` Cyclic Cover Construction, `L`-Polynomial Factorization & Cold `F_q` FPM
For `q in {7, 13, 19}` (all `q = 1 mod 3`, so `mu_3 subset F_q^*`) and an ordinary elliptic curve `E / F_q`:
1. **Genus-2 reference (trigonal superelliptic):** `C_2 : y^3 = (x - r_1)(x - r_2)(x - r_3)^2` over `F_q`. Point-count `N_1, N_2`, compute degree-4 `L`-polynomial `P_{C_2}(T)`, verify Weil bounds.
2. **Genus-3 cyclic `d = 3` cover of `E` (`r = 2`):** pick a non-2-torsion, non-3-torsion point `P_2 in E(F_q)`, let `ell(x, y) = 0` be the tangent line to `E` at `P_2` (`div(ell) = 2(P_2) + (P_1) - 3(O)` with `P_1 = -2 P_2`), define `C_3 : z^3 = ell(x, y)`. Count `N_1, N_2, N_3`, compute degree-6 `P_{C_3}(T)`, verify exact integer division `P_E(T) | P_{C_3}(T)` and Weil-bound compliance of the quotient `Q(T) = P_{C_3}(T) / P_E(T)`.
3. **Genus-4 cyclic `d = 3` cover of `E` (`r = 3`):** pick a secant line `ell(x, y) = 0` meeting `E` at 3 distinct `F_q`-rational points `P_1, P_2, P_3` (`div(ell) = (P_1) + (P_2) + (P_3) - 3(O)`), define `C_4 : z^3 = ell(x, y)`. Count `N_1, N_2, N_3, N_4`, compute degree-8 `P_{C_4}(T)`, verify exact integer division `P_E(T) | P_{C_4}(T)` and Weil-bound compliance.
4. **Cold `F_q` FPM vs `cyclefree_pollard_rho`:** for `q in {7, 11, 13, 17, 19, 31, 61, 103}` (`q = 1 mod 3` for `d = 3` covers; `q = 11, 17` as non-Kummer controls), measure cold `F_q` field multiplications (FPM) for:
   - `cyclefree_pollard_rho` (Brent cycle-free walk on `E(F_q)` solving a deterministic DLP instance `Q = k G`),
   - `d = 3` cyclic cover relation collection (evaluating `z^3 = ell(x, y)` and factoring/checking smoothness on a factor base of size `B = ceil(q^{1/3})` to collect `B + 1` relations).

## 4. Pre-Registered Falsifier

Either:
1. A non-`2`-torsion cyclic cover (`d in {3, 4, 5}`) achieves `2 - 2/g < n/2` on `>= 10%` of ordinary non-special curves at `n in {3, 4, 5}`, **OR**
2. Any constructed `d = 3` cyclic cover beats `cyclefree_pollard_rho` in cold `F_q` FPM at `q >= 13`.

Both conditions are evaluated verbatim against the raw JSON output without post-hoc modification. All empirical numbers remain tagged `[pcc:unverified]`.

## 5. Determinism & Tooling

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/`, passing `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proof in `lean/CyclicCoverGenus.lean` with `0 sorry` and standard axioms only.
- Fixed PRNG seed (`splitmix64`) declared in `SEEDS.json`.
- Closed `benchrec.py` record (`measured`, `commit_dirty: false`) and `otto audit --reverify` exit `0`.
- Build directories `native/target/` and `lean/.lake/` deleted immediately after verification.
