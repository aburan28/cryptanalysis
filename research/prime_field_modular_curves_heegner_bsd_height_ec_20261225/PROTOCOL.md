# Protocol: Prime-Field `E(F_p)` Modular Curves (`X_0(M) -> E`), Heegner Points, BSD Analytic Rank, & Canonical-Height Wall (`EXP-PBSD-001`)

- **Campaign Slug:** `PRIME-MODULAR-CURVES-HEEGNER-BSD-ANALYTIC-RANK-EC-20261225`
- **Experiment ID:** `EXP-PBSD-001`
- **Branch:** `research/prime-modular-curves-heegner-bsd-height-ec-20261225`
- **Directory:** `research/prime_field_modular_curves_heegner_bsd_height_ec_20261225`
- **Seeds File (immutable):** `SEEDS.json` (`prng_seed = "WAVE102C-EXP-PBSD-001-20261225"`)
- **Benchmarks Output:** `benchmarks/20261225-prime-modular-curves-heegner-bsd-height-ec/results.json`

## 1. Scientific Objective

Test and formally prove why characteristic-0 modular parameterizations (`phi_M : X_0(M_E) -> E`), Heegner-point rational lifts, and Birch and Swinnerton-Dyer (BSD) analytic-rank signals work with exact algebraic fidelity on low-conductor curves over `Q` yet fail unconditionally on cold prime-field `E(F_p)` ECDLP due to two independent mathematical walls:

1. **Cubic Conductor & Modular-Genus Wall (`Omega(p^3)`):** Any minimal centered integer lift `E_lift : y^2 = x^3 + A x + B` (`|A|, |B| <= p/2`) of a cold prime-order `E(F_p)` curve has discriminant `|Delta(E_lift)| = 16 |4 A^3 + 27 B^2| ~ p^3`, squarefree conductor proxy `rad(|Delta|) ~ p^3`, and modular curve genus `g(X_0(M)) ~ M / 12 = Omega(p^3)` — six times the Pollard rho exponent (`0.50`) in `log2(p)` (`768` bits vs `128` bits on `secp256k1`, a `+640`-bit exponential loss).
2. **Quadratic Canonical-Height Wall (`h_hat([k]P_0) = k^2 h_hat(P_0)`):** Even when the curve IS fixed to a tiny-conductor rank-`1` modular curve like Cremona `37a1` (`y^2 + y = x^3 - x`, `M = 37`, `P_0 = (0, 0)`, `h_hat(P_0) = 0.0511114`) reduced mod `p`, exact Extended Euclidean Algorithm (EEA) rational reconstruction (`|u|, |v| < sqrt(p/2)`) succeeds ONLY for tiny scalars `min(k, N - k) <= O(sqrt(log p))`, covering an exponentially vanishing fraction `O(sqrt(log p) / N)` of uniform scalars `k in [1, N - 1]` and yielding zero leakage (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits) on cold uniform targets.

## 2. Experimental Design (5 Panels)

### Panel 1A — Exact Modularity Theorem on `X_0(11)` (`11a1`)
- Compute the exact weight-`2` cusp-form `q`-expansion `f_{11}(q) = q * prod_{n>=1} (1 - q^n)^2 (1 - q^{11n})^2` up to `q^{211}` using exact integer arithmetic (`i64`).
- Count points directly on minimal long-Weierstrass `11a1 : y^2 + y = x^3 - x^2 - 10x - 20` (`Delta = -11^5`) over `F_ell` to obtain exact Frobenius traces `a_ell(11a1) = ell + 1 - #E_{11a1}(F_ell)`.
- Verify `100.0%` exact identity `c_ell(f_{11}) == a_ell(E_{11a1})` across all `45` good primes `ell in [2, 199] \ {11}` (and all `45` odd good primes `ell in [3, 211] \ {11}`), plus exact Hasse-Weil bound `|a_ell|^2 <= 4 * ell` and Hecke multiplicativity.

### Panel 1B — Live `O(1)` Tiny-`k` Rational Reconstruction on Rank-`1` `37a1`
- Reduce `37a1 : y^2 + y = x^3 - x` (`P_0 = (0, 0)`) modulo `24` prime-order primes across `12..22b` (`4` primes each at `12, 14, 16, 18, 20, 22` bits).
- For each prime and each tiny scalar `k in {2, 3, 4, 5, 6, 7, 8}` (`24 * 7 = 168` instances), form `Q = [k]P_0 mod p`, run exact EEA rational reconstruction on `x(Q) mod p` with bound `|u|, |v| < sqrt(p/2)`, lift `y(Q)` over `Q`, and recover `k` via exact `E_{37a1}(Q)` height-bounded lookup.
- Verify `168/168` (`100.0%`) exact scalar recovery, measure total EEA + `Q`-descent operations, and fit OLS slope of `log2(ops)` vs `log2(p)` (`<< 0.50`).

### Panel 2 — Live BSD Mestre–Nagao Rank Separation (`rank = 0, 1, 2`)
- Across `7` classical Cremona curves (`rank 0`: `11a1, 14a1, 15a1`; `rank 1`: `37a1, 43a1, 53a1`; `rank 2`: `389a1`), compute exact Frobenius traces `a_ell(E)` for all good primes `ell <= 500` and evaluate the exact Mestre–Nagao sum:
  `S(E, 500) = sum_{ell <= 500, ell good} (-a_ell(E) + 2) * ln(ell) / #E(F_ell)`.
- Verify `100.0%` strict monotonic rank separation: `S(rank 2) > min(S(rank 1)) > max(S(rank 0))`.

### Panel 3A — Cubic Discriminant, Conductor, & Modular-Genus Wall on Cold `E(F_p)`
- Across `28` cold random prime-order `E(F_p)` curves (`12..18b`, `4` curves per bit-length), construct minimal centered integer lifts `E_lift : y^2 = x^3 + A x + B` (`|A|, |B| <= p/2`).
- Compute exact `|Delta(E_lift)| = 16 |4 A^3 + 27 B^2|` in `u128`, exact squarefree radical `rad(|Delta|)` via exact integer factorization, and modular-curve genus proxy `g_proxy = rad(|Delta|) / 12`.
- Fit OLS exponents of `log2(|Delta|)` and `log2(rad(|Delta|))` vs `log2(p)`, and check whether any cold curve matches any of the `7` Cremona small-conductor `j`-invariants mod `p`.

### Panel 3B — Quadratic Canonical-Height Wall on Cold Uniform Scalars (`37a1 mod p` & Cold Curves)
- Compute exact arbitrary-precision (`BigInt`) rational coordinates of `[k]P_0` on `37a1(Q)` for `k = 1..20`, verifying `h(x([k]P_0)) = k^2 * h_hat(P_0) + O(1)` (`R^2 > 0.999` vs `k^2`).
- Reduce `37a1` modulo `28` prime-order primes (`12..18b`, `4` per bit-length) and test `28,000` cold uniform targets `Q = [k]P_0 mod p` (`1,000` per prime) plus `28,000` cold uniform targets across the `28` cold random curves from Panel 3A.
- Run exact EEA rational reconstruction (`|u|, |v| < sqrt(p/2)`) on every target: record exact cold lift rate (confirming `0/28` primes broken, `0` non-tiny solves beyond `k_max(p)`, and `0/28` cold random curves lifted), plus evaluate height-based predictors (EEA minimal `log2(max(|u|,|v|))` vs `k` parity/MSB) via ROC-AUC and Miller–Madow bias-corrected mutual information `MI_bc`.

### Panel 4 — E2E Head-to-Head Benchmark (`W = 16` Negation Pollard Rho vs Rational Lift & `X_0(M)` Floor)
- Run exact `W = 16` negation Pollard rho across all `28` cold prime-order curves (`4` cold targets per curve = `112` solves), verifying `[k_rec]G == Q` on `112/112` instances, recording group operations, OLS slope vs `log2(N)`, and peak `O(1)` walk-state memory.
- Compare directly against tiny-`k` rational lift (`168/168` tiny-`k`, `0/112` cold targets) and `X_0(M)` modular-genus floor (`Omega(p^3)`).

### Panel 5 — Pure Core Lean 4 Formalization (`lean/ModularCurvesHeegnerBsdHeightEcWall.lean`)
- Pure Core Lean 4 (`v4.34.1`, zero Mathlib, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`) with `>= 150` public constructive theorems proving:
  1. Mordell's Theorem for `secp256k1`'s integral equation: `forall x y : Int, y^2 != x^3 + 7` (`secp256k1_no_integer_points`);
  2. Quadratic canonical-height wall (`canonical_height_quadratic_wall`) and vanishing rational-lift window;
  3. Cubic discriminant / conductor / modular-genus `Omega(p^3)` blowup (`secp256k1` `768`-bit vs `128`-bit rho `+640`-bit wall);
  4. Hasse–Weil trace bound `|a_ell|^2 <= 4 * ell`, curve-only invariance of `a_ell(E)` & BSD rank, and `2^{128}` Pollard rho cold barrier.

## 3. Verification, Tooling, & Hygiene Rules
- Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`cargo clippy --all-targets -- -D warnings` `0` warnings, `timeout 15 cargo test --release`).
- Native benchmark runtime `< 3 s` (`benchrec` wall time `< 20 s` on a clean git tree, `commit_dirty: false`).
- Independent Otto certificate verification (`otto verify` + `otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`).
- Every empirical metric, ratio, slope, count, or timing claim tagged `[pcc:unverified]`; zero `PCC-*` IDs minted.
