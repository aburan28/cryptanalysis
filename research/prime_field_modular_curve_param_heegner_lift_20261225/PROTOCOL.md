# Protocol: PRIME-MODULAR-CURVE-PARAM-HEEGNER-LIFT-20261225

- **Study ID:** `EXP-PMCH-001`
- **Wave:** Wave 74D (`PRIME-MODULAR-CURVE-PARAM-HEEGNER-LIFT-20261225`)
- **Branch:** `research/prime-modular-curve-param-heegner-lift-20261225`
- **Directory:** `research/prime_field_modular_curve_param_heegner_lift_20261225/`
- **Benchmark Directory:** `benchmarks/20261225-prime-modular-curve-param-heegner-lift/`
- **Scope:** Public synthetic curves and classical small-conductor rational curves (`E/Q`, Cremona `11a1..53a1`; synthetic `12..20`-bit cold prime-order `E(F_p)` curves). Zero real-world targets.
- **PCC Standing:** Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Question

Do classical modular curves (`X_0(N_E)`, `X_0(ell)`, `X_1(ell)`), the Eichler–Shimura modular parameterization `Phi_E: X_0(N_E) -> E`, Heegner points `y_K = Phi_E(tau_D)`, or Serre's mod-`ell` `GL_2(F_ell)` Galois representation provide a characteristic-0 algebraic lift or modular correspondence for cold prime-order `E(F_p)` ECDLP whose height and evaluation complexity avoid the blowup of generic LLL `Xedni` lifting and beat `O(sqrt(p))` `<-1>`-Pollard rho?

We test this across three live positive controls (confirming every classical modular-curve mechanism works cleanly when its arithmetic preconditions hold), a comprehensive cold prime-order `E(F_p)` structural & E2E audit (`60` curves `12b..20b`, `48` E2E benchmarks `12b..18b`), and a zero-dependency core Lean 4 formalization (`>= 75` constructive `0-sorry` theorems).

## 2. Experimental Panels

### Panel 1 — Live Positive Control A: Small-Conductor Rational Modular Curves (`E/Q`) & Heegner Lifts
1. **Eight Classical Cremona Curves (`N_E in {11, 14, 15, 17, 19, 37, 43, 53}`):**
   - Minimal Weierstrass models `y^2 + a_1 x y + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6`:
     - `11a1`: `[0, -1, 1, -10, -20]`, `N_E = 11`, `Delta = -11^5`, rank `0`, `a_{11} = +1`.
     - `14a1`: `[1, 0, 1, 4, -6]`, `N_E = 14`, `Delta = -2^6 * 7^3`, rank `0`, `a_2 = -1, a_7 = +1`.
     - `15a1`: `[1, 1, 1, -10, -10]`, `N_E = 15`, `Delta = 3^4 * 5^4`, rank `0`, `a_3 = -1, a_5 = +1`.
     - `17a1`: `[1, -1, 1, -1, -14]`, `N_E = 17`, `Delta = -17^4`, rank `0`, `a_{17} = +1`.
     - `19a1`: `[0, 1, 1, -9, -15]`, `N_E = 19`, `Delta = -19^3`, rank `0`, `a_{19} = +1`.
     - `37a1`: `[0, 0, 1, -1, 0]`, `N_E = 37`, `Delta = 37`, rank `1`, `a_{37} = -1`, generator `P = (0, 0)`.
     - `43a1`: `[0, 1, 1, 0, 0]`, `N_E = 43`, `Delta = -43`, rank `1`, `a_{43} = -1`, generator `P = (0, 0)`.
     - `53a1`: `[1, -1, 1, 0, 0]`, `N_E = 53`, `Delta = -53`, rank `1`, `a_{53} = -1`, generator `P = (0, 0)`.
2. **Exact Frobenius Traces & Hecke `q`-Expansion Verification (`q <= 250`, `M = 600`):**
   - For every prime `q <= 250` (`53` primes, `424` curve-prime pairs), compute exact `#E(F_q)` and `a_q = q + 1 - #E(F_q)`.
   - Verify Hasse bound `|a_q| <= 2 sqrt(q)` (`100%` exact across all good primes), verify exact bad-reduction Euler factors `a_p in {-1, 0, +1}` for `p | N_E`, and build `f_E(q) = sum_{n=1}^{M} a_n q^n` (`M = 600`) via exact prime-power Hecke recurrence `a_{p^{k+1}} = a_p a_{p^k} - p a_{p^{k-1}}` (`p \nmid N_E`), `a_{p^k} = a_p^k` (`p | N_E`), and multiplicativity `a_{mn} = a_m a_n` (`gcd(m, n) = 1`).
   - Cross-check `f_E(q)` for `11a1`, `14a1`, `15a1` coefficient-by-coefficient (`n = 1..250`) against the exact Dedekind eta products `eta(tau)^2 eta(11 tau)^2`, `eta(tau) eta(2 tau) eta(7 tau) eta(14 tau)`, and `eta(tau) eta(3 tau) eta(5 tau) eta(15 tau)` (`0` discrepancies).
3. **Live Complex Modular Parameterization `Phi_E(tau_D)` & `O(1)` Char-0 Mordell–Weil Lift Recovery:**
   - On the three rank-1 curves `37a1`, `43a1`, `53a1`, construct the live Heegner point `tau_{-7} = (-b + i sqrt(7)) / (2 N_E)` satisfying `b^2 == -7 (mod 4 N_E)`, evaluate `z(tau_{-7}) = sum_{n=1}^{M} (a_n / n) exp(2 pi i n tau_{-7})` and verify the Atkin–Lehner identity `|z(tau_{-7}) - z(-1/(N_E tau_{-7}))| < 1e-10`.
   - Compute exact elliptic periods `(Omega_1, Omega_2)` via AGM and Weierstrass `(wp(z), wp'(z))` to map `z(tau_{-7})` onto `E(C)` and verify recovery of the exact rational generator `P = (0, 0) in E(Q)` (and `[2]P`) to `< 1e-8` Euclidean error.
   - Reduce `37a1`, `43a1`, `53a1` modulo synthetic primes `p` across `12b, 14b, 16b, 18b` (`12` planted curves, `3` per rung) with target `Q = [k]P mod p` for bounded char-0 height multiples `k in [3, 25]`; verify live `O(1)` char-0 Mordell–Weil / Heegner-generator DLP recovery (constant group ops independent of `p`, OLS slope `~ 0.00`) vs `O(sqrt(p))` `<-1>`-Pollard rho.

### Panel 2 — Live Positive Control B: Modular Curves `X_0(ell)` (`ell in {2, 3, 5}`) & Vélu Correspondences
1. **Exact Modular Polynomials & Hauptmoduls:**
   - Implement exact classical `Phi_2(X, Y)` (degree `3`, symmetric) and `Phi_3(X, Y)` (degree `4`, symmetric) over `F_p`, plus the exact genus-0 `X_0(5)` Fricke–Weber Hauptmodul `(j(tau), j(5 tau)) = ((t^2 + 10 t + 5)^3 / t, (t^2 + 250 t + 3125)^3 / t^5)` (`Phi_5(j(E), j(E')) = 0`).
2. **Live Vélu `ell`-Isogeny Verification (`ell in {2, 3, 5}`):**
   - Across `12` synthetic positive-control curves per `ell in {2, 3, 5}` (`36` curves total over `12b..16b` primes with `F_p`-rational `ell`-torsion), recover the exact `ell`-torsion kernel in `O(ell)` operations via division polynomial roots (`psi_2, psi_3, psi_5`), construct the live Kohel–Vélu `ell`-isogeny `phi : E -> E'`, and verify:
     - `100%` exact modular equation `Phi_ell(j(E), j(E')) = 0` (`Phi_2 = 0`, `Phi_3 = 0`, `X_0(5)` Hauptmodul witness `t in F_p^*`),
     - `100%` exact Tate isogeny theorem `#E'(F_p) = #E(F_p)`,
     - `100%` exact homomorphism `phi(P + Q) = phi(P) + phi(Q)` and kernel annihilation `phi(T) = O`.

### Panel 3 — Live Positive Control C: Serre's Mod-`ell` `GL_2(F_ell)` Galois Representation (`ell in {2, 3, 5}`)
1. **Live Eigenvalue-`1` / Smooth-Cofactor Pohlig–Hellman Control (`24` curves, `12b..18b`):**
   - For each `ell in {2, 3, 5}` (`12` curves with `ell | #E(F_p)`) plus `12` composite smooth-cofactor curves (`M = 2^a 3^b 5^c >= 30` dividing `#E(F_p)`), verify `chi_p(1) = 1 - a_p + p == 0 (mod ell)` iff `ell | #E(F_p)` (`100%`), run live Pohlig–Hellman + `<-1>`-rho vs unfactored `<-1>`-rho, and confirm `100%` exact DLP recovery with live speedup `>= ell^{1/2}` (and `>= M^{1/2}` on composite curves).
2. **Prime-Order Exclusion & Chebotarev / Sato–Tate Audit:**
   - Across all `60` cold prime-order `E(F_p)` curves (`12b..20b`, prime `N > ell`), verify `0/180` (`0%`) eigenvalue-`1` occurrences (`a_p != p + 1 mod ell` for every `ell in {2, 3, 5}`).
   - Measure empirical `(tr, det)` / splitting-type (`split`, `inert`, `ramified`) distributions of `X^2 - a_p X + p (mod ell)` on both unrestricted random `E/F_p` (`1,200` curves) and the `60` cold prime-order curves, comparing against exact `GL_2(F_ell)` conjugacy-class densities (and eigenvalue-`1`-excluded densities for prime order), plus Sato–Tate normalized trace moments `E[x^2] ~ 0.25`, `E[x^4] ~ 0.125` on Panel 1 non-CM curves (`q <= 250`).

### Panel 4 — Cold Prime-Order `E(F_p)` Structural Audit & End-to-End ECDLP Benchmarks
1. **Cold Cohort (`60` Prime-Order Ordinary Curves `E / F_p` across `12b, 14b, 16b, 18b, 20b`, `12` per rung):**
   - Deterministically sampled from `SEEDS.json` with uniformly pseudorandom `(A, B) in F_p^2` (`j != 0, 1728`, `N = #E(F_p)` prime, `N != p`).
2. **Minimal-Conductor / Minimal-Discriminant Lift Wall (`60` curves, `12b..20b`):**
   - On every cold curve, compute:
     - **Naive centered lift** `(A_0, B_0) in (-p/2, p/2)^2`: exact `|Delta_naive| = 16 |4 A_0^3 + 27 B_0^2|`, exact radical `rad(Delta_naive)` (by exact trial/Pollard-rho integer factorization), and modular-parameterization `q`-truncation floor `M_naive = ceil(sqrt(rad(Delta_naive)))`.
     - **Weighted 2D LLL short-box lift**: exact 2D LLL reduction on the weighted `(A, B)` congruence lattice + local box search over shifts, recording `|Delta_lll|` and `rad(Delta_lll)`.
     - **Exhaustive Global Minimum Isomorphic Lift (`min_{u in F_p^*}`) & Quadratic-Twist Minimum (`min_{d in F_p^*}`)**: scan ALL `d in 1..p-1` (`(A d^2 mod p, B d^3 mod p)` centered in `(-p/2, p/2)`) to obtain the exact global minimum `|Delta_min_iso|` (over QR `d = u^2`) and `|Delta_min_tw|` (over all twists `d`), exact radicals `rad(Delta_min_iso)`, `rad(Delta_min_tw)`, and modular-parameterization cost floor `M_min = ceil(sqrt(rad(Delta_min_iso)))`.
   - Fit OLS log-log slopes of `log_2(|Delta_naive|)`, `log_2(|Delta_lll|)`, `log_2(|Delta_min_iso|)`, `log_2(rad(Delta_naive))`, and `log_2(rad(Delta_min_iso))` vs `log_2(p)` with 95% confidence intervals.
3. **`X_0(ell)` Correspondence Nullity on Cold Prime-Order `E(F_p)` (`60` curves, `ell in {2, 3, 5}`):**
   - Verify `0/60` cold prime-order curves admit an `F_p`-rational `2`-isogeny (because `F_2^* = {1}` forces `2 | #E(F_p)`).
   - For every cold prime-order curve admitting an `F_p`-rational `3`-isogeny or `5`-isogeny (found via `F_p`-roots of `psi_3` and `X_0(5)` Hauptmodul / `psi_5` quadratic factors), construct the live symmetric Kohel–Vélu isogeny `phi : E -> E'`, verify `Phi_ell(j(E), j(E')) = 0`, `#E'(F_p) = N`, exact homomorphism, and push forward a factor base & relation matrix (`mod N`) across `phi`: verify exact **`rank_gain = 0 / total`** on `100%` of correspondences (because `gcd(ell, N) = 1` makes `phi` a group isomorphism on `E(F_p)`).
4. **End-to-End Live ECDLP Benchmarks (`48` cold prime-order curves `12b..18b` + `12` planted rational controls, `100%` exact recovery):**
   - On every curve, measure exact group ops (`gops`), field multiplications (`fmuls`), `ops30 = muls + sqrs + 30 * invs`, wall-clock `ns`, and verify `[k_rec]G == Q` across:
     1. `negation_pollard_rho_w16` (matched `<-1>`-quotiented cycle-free `W = 16` Pollard rho),
     2. `negation_pollard_rho_w16_aa` (independent-seed A/A control),
     3. `small_conductor_lift_control` (`12` planted `37a1, 43a1, 53a1` mod `p` controls, `12b..18b`, recovering `k` via live Heegner/Mordell–Weil char-0 lift in `O(1)` ops),
     4. `cold_modular_lift_search` (`48` cold curves, charging live minimal-conductor scan + modular `a_n` construction up to `min(sqrt(rad), cap)` + bounded char-0 lift probe before certified fallback),
     5. `x0_ell_correspondence_ic` (`48` cold curves, executing live `X_0(ell)` Vélu correspondence pushforward + factor-base index-calculus relation collection / linear algebra mod `N`).

### Panel 5 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization (`lean/ModularCurveHeegnerLift.lean`)
Zero external dependencies, `>= 75` constructive `0-sorry` theorems, no custom `axiom`, no `native_decide`, build `< 15 s`:
1. Exact Hecke algebra identities (`a_{p^{k+1}} = a_p a_{p^k} - p a_{p^{k-1}}`, bad-reduction `a_{p^k} = a_p^k`, multiplicativity, Eichler–Shimura Frobenius polynomial `t^2 - a_p t + p`).
2. Exact `GL_2(F_ell)` eigenvalue-`1` criterion (`ell | (p + 1 - a_p) <-> (1 - a_p + p) % ell == 0`), prime-order exclusion (`N` prime `> ell` -> `a_p != p + 1 mod ell` and `Hom(Z/NZ, Z/ell Z) = 0`), and `ell = 2` rational isogeny exclusion on odd-order curves.
3. Exact `X_0(ell)` isogeny isomorphism & zero rank-gain theorem (`gcd(ell, N) = 1` -> bijectivity on `Z/NZ`, exact preservation of linear relations mod `N`, `rank_gain = 0`).
4. Exact discriminant, conductor, modular-degree, and height-blowup lower-bound theorems (`|Delta(E_tilde)| = 16|4 A^3 + 27 B^2|`, non-zero integer reduction bound, Szpiro/Oesterlé modular-degree scaling `deg(Phi_E) >= c * N_E` -> `q`-expansion cost `>= sqrt(N_E) >= sqrt(p)` whenever `N_E >= p`, and quadratic Néron–Tate height growth `h_hat([k]P) = k^2 h_hat(P)`).

## 3. Invalidation & Stop Rules

- **Invalidation:** Any Cremona curve trace violating Hasse bound or eta-product parity; any Heegner point failing `< 1e-8` rational generator recovery; any `Phi_2` / `Phi_3` / `X_0(5)` or Tate order-preservation failure; any E2E solve failing `[k_rec]G == Q`; any `sorry`, `axiom`, or `native_decide` in Lean 4; `cargo test --release >= 2 s`, `benchrec` wall `>= 20 s`, or `lake build >= 15 s`.
- **Immutability:** `PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are frozen in Commit 1 and never modified afterward.
