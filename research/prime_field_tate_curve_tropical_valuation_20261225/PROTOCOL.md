# Protocol: Wave 78D — Singular Cubic Isomorphisms, `ell`-Adic Tate Curve Uniformization, and Prime-Field `E(F_p)` Tropical Valuation Collapse

- **Study ID:** `PRIME-TATE-CURVE-TROPICAL-VALUATION-COLLAPSE-20261225`
- **Spec ID:** `EXP-PTCTV-001`
- **Wave:** `78D`
- **Branch:** `research/prime-tate-curve-tropical-valuation-20261225`
- **Created:** `2026-12-25`
- **Status:** Preregistered before implementation (Commit 1 freeze).

## 1. Scientific Question

Why do singular cubic curves (`E_cusp(F_p)` and `E_node(F_p)`) and `ell`-adic Tate curves (`E_q(Q_ell)`) admit exact `O(1)` additive, `L_p[1/2]` multiplicative, or `O(1)` tropical valuation homomorphisms (`v_ell : E_q -> Z / n Z`), whereas good-reduction prime-order elliptic curves `E(F_p)` resist both tropical valuation extraction and tropicalized Semaev `S_3` pruning?

We audit four tightly coupled claims in a single deterministic, zero-dependency Rust + Core Lean 4 harness:

1. **Panel 1 — Live Positive Control A (Singular Cubic Reductions):**
   - **Panel 1A (Cuspidal Cubic `E_cusp : y^2 = x^3` over `F_p`, `12b..24b`):**
     Using exact chord-and-tangent nonsingular arithmetic on `E_cusp^{ns}(F_p)` across `21` primes (`3` per bit length in `{12, 14, 16, 18, 20, 22, 24}`), verify `phi(x, y) = x / y mod p` satisfies `phi(P + Q) == phi(P) + phi(Q) mod p` on `4,200` point pairs (`200` per prime), and benchmark live `O(1)` DLP recovery (`1` field division, `k = phi(Q) / phi(G) mod p`) against matched `W = 16` Pollard rho on `E_cusp(F_p)` (`4` targets/prime = `84` solves per arm, `100%` verified `[k_rec]G == Q`) `[pcc:unverified]`.
   - **Panel 1B (Split Nodal Cubic `E_node : y^2 = x^2 (x + s^2)` over `F_p`, `16b..30b`):**
     Across `16` primes (`2` per bit length in `{16, 18, 20, 22, 24, 26, 28, 30}`) each admitting a large prime subgroup `ell | (p - 1)` (`ell >= p / 6`), verify `psi(x, y) = (y + s x) / (y - s x) mod p` satisfies `psi(P + Q) == psi(P) * psi(Q) mod p` on `3,200` point pairs (`200` per prime), and benchmark live rational-reconstruction `F_p^*` index calculus (`node_fpstar_ic_control`, factor base `{-1, 2, 3, ..., p_B}` with Euclidean half-GCD `g^e == +- u / v mod p`, `|u|, |v| <= sqrt(p)`, exact Gaussian elimination mod `ell`, individual log descent) against matched `W = 16` Pollard rho on `E_node(F_p)[ell]` (`3` targets/prime = `48` verified solves per arm) `[pcc:unverified]`.

2. **Panel 2 — Live Positive Control B (Exact `ell`-Adic Tate Curve Uniformization & Tropical Component Homomorphism):**
   - Across `ell in {5, 7, 11, 13}` and `n in {2, 3, 4, 5}` (`16` Tate curves `E_q / Q_ell` with `q = c * ell^n`, `gcd(c, ell) = 1`, `ell`-adic precision `k = 2 n + 4 >= 2 n + 2`), compute exact finite Tate series modulo `ell^k`:
     - `s_3(q) = sum_{m >= 1} m^3 q^m / (1 - q^m)`,
     - `s_5(q) = sum_{m >= 1} m^5 q^m / (1 - q^m)`,
     - `a_4(q) = -5 s_3(q)`, `a_6(q) = -(5 s_3(q) + 7 s_5(q)) / 12`,
     - curve `E_q : Y^2 + X Y = X^3 + a_4(q) X + a_6(q)` and discriminant `Delta(E_q) == q * prod_{m >= 1} (1 - q^m)^{24} mod ell^k`.
   - Compute exact `ell`-adic Tate uniformization coordinates `Phi(u) = (X(u, q), Y(u, q))` and chord-and-tangent addition on `E_q(Q_ell)` to precision `k` digits.
   - Verify:
     1. `100%` exact curve equation satisfaction `Y^2 + X Y == X^3 + a_4 X + a_6 mod ell^k` across `320` points (`20` per curve) `[pcc:unverified]`.
     2. `100%` exact Tate multiplication-to-addition homomorphism `Phi(u_1 * u_2) == Phi(u_1) + Phi(u_2)` across `480` distinct pairs (`30` per curve) `[pcc:unverified]`.
     3. `100%` exact tropical component-group homomorphism `comp(P + Q) == comp(P) + comp(Q) mod n` and `comp(Phi(u)) == v_ell(u) mod n`, where `comp(X, Y)` is computed in `O(1)` solely from `(v_ell(X), v_ell(Y), v_ell(X + Y))` without knowing `u`, recovering `k mod n` in `O(1)` across `320` scalar-multiplication targets (`20` per curve) `[pcc:unverified]`.

3. **Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (`32` Prime-Order Curves, `12b..20b`):**
   - **Panel 3A (Good-Reduction Tropical Cycle Collapse `n = 0`):**
     Generate `32` cold prime-order elliptic curves `E(F_p) : y^2 = x^3 + a x + b` (`#E(F_p) = N` prime) across `b in {12, 14, 16, 18, 20}` (`8, 8, 6, 6, 4` curves respectively). Verify `Delta_p = -16(4 a^3 + 27 b^2) != 0 mod p`, hence `v_p(Delta(E)) == 0`, Kodaira type `I_0`, Néron component group `Phi_p = {0}` (tropical cycle length `n = 0`, `0` bits extracted) on `32 / 32` curves `[pcc:unverified]`.
   - **Panel 3B (Bad-Prime `ell | Delta(E_tilde)` CRT Decoupling Audit):**
     For each of the `32` cold curves `E(F_p)`, construct an explicit integer lift `E_tilde / Z : y^2 = x^3 + A x + B` with `A == a mod p`, `B == b mod p`, and a certified odd split-multiplicative bad prime `ell in {5, 7, 11, 13}` (`ell != p`) with exact `v_ell(Delta(E_tilde)) = n in {2, 3, 4}` (`v_ell(c_4) = 0`, tangent slope `3 r = 9 = 3^2` a quadratic residue mod `ell`), so `E_tilde / Q_ell` genuinely possesses a nontrivial Tate component group `Phi_ell \cong Z / n Z`.
     Across `320` random cold targets `(P, Q = [k]P)` per curve (`10,240` targets total), test TWO lift observables:
     1. Canonical integer lift `(x_Q, y_Q) in [0, p)^2` reduced mod `ell` (`x_Q mod ell`, `v_ell(x_Q - r)`) against `k mod n` and `LSB(k)`.
     2. Exact CRT curve-point lift `(X_Q, Y_Q) in E_tilde(Z / ell^k Z)` matching `(x_Q, y_Q) mod p` (smallest nonnegative lift `X_Q = x_Q + t p` lying on `E_tilde(Z / ell^k Z)`), evaluating its exact Tate component `comp_ell(X_Q, Y_Q) in Z / n Z` against `k mod n` and `LSB(k)`.
     Measure Miller–Madow bias-corrected mutual information `MI_bc`, binary `LSB(k)` `AUC`, and contingency/correlation `max |Z|` `[pcc:unverified]`.
   - **Panel 3C (Tropical Semaev `trop(S_3)` Triviality & Live E2E DLP Benchmarks, `12b..18b`):**
     Evaluate the exact `13`-monomial tropicalization `trop(S_3)(w_1, w_2, w_3)` on `10,000+` good-reduction integral triples across all `28` cold curves (`12b..18b`), verifying `100%` sit trivially at `(0, 0, 0)` with `>= 6` zero-valuation terms achieving the minimum `0` (`0.00%` tropical pruning).
     Run live E2E DLP solves on all `28` cold curves (`12b..18b`, `100%` verified `[k_rec]G == Q`):
     - Cold `E(F_p)` `W = 16` `<-1>`-Pollard rho (`4` targets/curve = `112` solves),
     - `tropical_filtered_s3_fp_ic` (`B = round(N^{1/3})`, tropical `S_3` pre-filter on every candidate + exact `S_3(x_1, x_2, x_R) == 0 mod p` verification + exact Gaussian elimination mod `N`, `2` targets/curve = `56` solves).
     Compare empirical OLS scaling slopes `alpha` (`log2(ops)` vs `log2(order)`) and wall time across all `4` live DLP arms (`cusp_o1_control`, `node_fpstar_ic_control`, cold `<-1>`-rho, and `tropical_filtered_s3_fp_ic`) `[pcc:unverified]`.

4. **Panel 4 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization:**
   - Single standalone Lean 4 library `lean/TateCurveTropicalValuation.lean` pinned to `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 80` constructive `0-sorry` theorems, zero `axiom` declarations, zero `native_decide`, standard axioms only (`propext`, `Quot.sound`, `Classical.choice` at most), `lake build < 15 s` `[pcc:unverified]`.
   - Formally proves:
     1. Exact cuspidal cubic chord-and-tangent homomorphism `(x_3/y_3) = (x_1/y_1) + (x_2/y_2)` (distinct-point addition, doubling, negation, and `O(1)` DLP formula) over any field of characteristic `!= 2, 3`.
     2. Exact split nodal cubic chord-and-tangent homomorphism `((y_3 + s x_3)/(y_3 - s x_3)) = ((y_1 + s x_1)/(y_1 - s x_1)) * ((y_2 + s x_2)/(y_2 - s x_2))` (distinct-point addition, doubling, negation, and `F_p^*` DLP reduction) over any field of characteristic `!= 2`.
     3. Discrete valuation & Tate curve component-group homomorphism `v_ell(u * w) = v_ell(u) + v_ell(w) mod n`, Tate `Y`-negation identity, exact `O(1)` component extraction branch inequalities, and `k mod n` recovery.
     4. Good-reduction tropical cycle collapse (`v_p(Delta) = 0 -> n = 0`, `Z / 1 Z` subsingleton triviality, zero information extraction).
     5. Exact CRT orthogonality (`gcd(p, m) = 1 -> Z / (p*m) Z \cong Z / p Z x Z / m Z`, uniform fiber multiplicity `1`, complete `mod p` / `mod ell` decoupling).
     6. Exact tropical Semaev `trop(S_3)` multi-minimum triviality (`>= 6` zero-valuation terms at `(0, 0, 0)`, `0` pruned integral triples).

## 2. Reproducibility, Determinism & Accounting Rules

- All PRNG seeds, curve parameters, bit-length ladders, and sample budgets are frozen in `SEEDS.json` in Commit 1 prior to any code implementation.
- Zero external Rust crates (`Cargo.toml` has empty `[dependencies]`, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` `0` warnings).
- Every DLP solver counts exact field operations (`ops30`: `1` mul/sqr = `1`, `1` add/sub = `0` or counted separately, `1` field inversion = `30` mul-equivalents) AND wall-clock nanoseconds, and verifies `[k_rec]G == Q` on `100%` of solves.
- Performance budgets: `cargo test --release < 2 s`, clean-tree `tools/benchrec.py < 20 s`, `lake build < 15 s`, `REPORT.{md,svg,pdf} < 64 KiB` each.
- Every empirical quantity carries `[pcc:unverified]`; zero `PCC-*` IDs are minted.
