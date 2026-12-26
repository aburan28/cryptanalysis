# Protocol: Level-3 (`3 | t_E`) Trace Anti-Isometry Gluing & Universal Monic Degree-3 Chebyshev–Kuhn Coset-Chain Genus-2 Descent Across `F_p`, `F_{q^2}`, and `F_{q^3}` (`EXT-LEVEL3-GLUING-KUHN-DESCENT-20261223`)

- **Experiment ID:** `EXT-LEVEL3-GLUING-KUHN-DESCENT-20261223`
- **Branch:** `research/ext-level3-gluing-kuhn-descent-20261223`
- **Study Directory:** `research/ext_level3_gluing_kuhn_descent_20261223/`
- **Atlas Leads Tested:** `LEAD-TRF-trace-level-gluing-and-kuhn-covers` and `LEAD-TRF-cover-catalog-jacobian-transfer`
- **Standing:** Public synthetic curves across `F_p` (`14..20` bits), `F_{q^2}` (`q in {43, 67, 103, 151, 211, 307}`), and `F_{q^3}` (`q in {17, 23, 31, 43, 59, 79}`). Every empirical number, ratio, slope, and timing carries `[pcc:unverified]`. Zero `PCC-*` claims are minted. For any `m >= 2` extension-field effect, `transfers_to_prime_field_fp: false`.

---

## 1. Scientific Questions & Exact Algebraic Model

This protocol executes a preregistered, 3-part investigation resolving both:
1. **`LEAD-TRF-cover-catalog-jacobian-transfer`:** Executable Jacobian pullback `phi^*`, general degree-2 Mumford Jacobian norm/pushforward `phi_*` (including irreducible degree-2 divisors over `K`), complementary Prym norm `phi_{pry,*}`, Kani–Rosen `(3,3)` orthogonality, and exact subgroup/order certificates across `K in {F_p, F_{q^2}, F_{q^3}}` (`char(K) > 3`).
2. **`LEAD-TRF-trace-level-gluing-and-kuhn-covers`:** Complete 3-stratum (`S1`, `S2`, `S3`) trace `3 | t_E` level-3 `(3,3)` and non-square `C_1` Ciani complement census across `F_{q^2}`, `F_{q^3}`, and `F_p`, paired with cold end-to-end ECDLP benchmarks comparing universal Chebyshev–Kuhn coset-chain Cantor Pure-IC + `1LP`/`2LP` signed gain-graph + `2`-core `col_G` (`0` extra Prym unknowns) against native Weil-descended `S_3` MITM (`m in {2, 3}`) / `m = 5` `(3+2)` MITM (`m = 1`), `(2,2)` HLP / Ciani `(2,2,2)` Pure-IC on Stratum `S3`, and `W = 16` batched `cyclefree_pollard_rho`.

### 1.1 Verified Universal Degree-3 Chebyshev–Kuhn Genus-2 Cover `C_{a,b}^{(3)} -> E_{a,b}`

Over any field `K` with `char(K) > 3` and any short-Weierstrass elliptic curve `E_{a,b} : y^2 = x^3 + a x + b` with `a != 0` (`j(E_{a,b}) != 0`) and `4 a^3 + 27 b^2 != 0` (`Delta(E_{a,b}) != 0`), define the universal monic degree-5 imaginary hyperelliptic genus-2 curve:
$$C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b) = U^5 + 21 a U^3 - 27 b U^2 + 108 a^2 U - 324 a b.$$
At the canonical `a = -3` specialization (`E_b : y^2 = x^3 - 3 x + b`, equivalent via `(X_E, Y_E) = (9 x, 27 y)` to `Y_E^2 = X_E^3 - 243 X_E + 729 b`), this is:
$$C_b^{(3)} : V^2 = (U^2 - 36)(U^3 - 27 U - 27 b) = U^5 - 63 U^3 - 27 b U^2 + 972 U + 972 b.$$

By two exact commutative-ring polynomial identities (formalized in `lean/Level3GluingKuhnDescent.lean`):
1. **Target Elliptic Cover `phi : C_{a,b}^{(3)} -> E_{a,b}` (`deg phi = 3`):**
   $$(U^3 + 36 a U + 216 b)^2 (U^3 + 9 a U - 27 b) = (U^3 - 108 b)^3 + 81 a (U^3 - 108 b)(U^2 + 12 a)^2 + 729 b (U^2 + 12 a)^3,$$
   so setting
   $$x(U) = \frac{U^3 - 108 b}{9(U^2 + 12 a)}, \qquad y(U, V) = \frac{(U^3 + 36 a U + 216 b) V}{27(U^2 + 12 a)^2}$$
   maps `C_{a,b}^{(3)}` onto `E_{a,b} : y^2 = x^3 + a x + b`, sending both `infty_C` and the degree-2 Weierstrass divisor `W_0 = div(U^2 + 12 a, 0)` to `O_E` (`phi^{-1}(O_E) = infty_C + W_0`).
2. **Complementary Prym Chebyshev Cover `phi_{pry} : C_{a,b}^{(3)} -> E'_{pry,a,b}` (`deg phi_{pry} = 3`):**
   $$(U^3 + 9 a U)^2 + 108 a^3 = (U^2 + 3 a)^2 (U^2 + 12 a),$$
   so setting
   $$W(U) = U^3 + 9 a U, \qquad Z(U, V) = (U^2 + 3 a) V$$
   (at `a = -3`: `W(U) = U^3 - 27 U`, `Z(U, V) = (U^2 - 9) V`) maps `C_{a,b}^{(3)}` onto the Prym elliptic curve
   $$E'_{pry,a,b} : Z^2 = (W^2 + 108 a^3)(W - 27 b),$$
   with `phi_{pry}^{-1}(O_{E'_{pry}}) = 3 \cdot infty_C`. Shifting `W = t + 9 b` puts `E'_{pry,a,b}` in short-Weierstrass form `Z^2 = t^3 + A' t + B'` with `A' = 27(4 a^3 - 9 b^2)`, `B' = -486 b (4 a^3 + 3 b^2)`, and discriminant identity
   $$4(A')^3 + 27(B')^2 = 19683 \cdot 16 \cdot a^3 (4 a^3 + 27 b^2)^2,$$
   guaranteeing smoothness of `E'_{pry,a,b}` and `C_{a,b}^{(3)}` for **100% of non-`j=0` smooth elliptic curves `E_{a,b}`** without requiring `3 | t_E` or any `F_{q^m}` Vélu walk.

---

## 2. Three-Part Experimental Design

### Part A — General Degree-2 Jacobian Norm `phi_*` & Subgroup Certificates (`LEAD-TRF-cover-catalog-jacobian-transfer`)
Over `K in {F_p, F_{q^2}, F_{q^3}}`:
1. **Pullback `phi^* : E_{a,b}(K) -> Jac(C_{a,b}^{(3)})(K)`:** For `P = (x_0, y_0) != O_E`, construct the cubic fiber polynomial `u_3(U) = U^3 - 9 x_0 U^2 - 108(a x_0 + b)` and `v_3(U) == 27 y_0 (U^2 + 12 a)^2 (U^3 + 36 a U + 216 b)^{-1} mod u_3(U)` (with exact `y_0 = 0` 2-torsion branch handling), Cantor-reduce `(u_3, v_3)`, and add the 2-torsion Weierstrass pole correction `W_0 = (U^2 + 12 a, 0)`.
2. **General Degree-2 Jacobian Pushforward / Norm `phi_* : Jac(C_{a,b}^{(3)})(K) -> E_{a,b}(K)` and `phi_{pry,*} : Jac(C_{a,b}^{(3)})(K) -> E'_{pry,a,b}(K)`:** For any reduced Mumford divisor `D = (u(U), v(U))` (`deg u <= 2`), evaluate `phi_*(D)` and `phi_{pry,*}(D)` directly over `K` across all divisor strata: `deg u = 0` (`O_E`), `deg u = 1`, `D = W_0` (`O_E`), `gcd(u, U^2 + 12 a) != 1`, ramified `disc(u) = 0`, split `u(U)`, and **irreducible quadratic `u(U)` over `K`** via Galois-conjugate chord addition in the quadratic `K`-algebra `A_u = K[T]/(u(T))`.
3. **Mandatory Verification Gates:**
   - **Homomorphism:** `phi_*(D_1 + D_2) == phi_*(D_1) +_E phi_*(D_2)` and `phi_{pry,*}(D_1 + D_2) == phi_{pry,*}(D_1) +_{E'_{pry}} phi_{pry,*}(D_2)` across **`3,840` random general degree-2 divisor pairs** (`>= 3,000` gate: `80` pairs per curve across all `48` stratified curves spanning `m in {1, 2, 3}`, explicitly auditing irreducible `u(U)` prevalence).
   - **Degree-3 Round-Trip & Kani–Rosen Orthogonality:** `phi_*(phi^*(P)) == [3]P`, `[3^{-1} mod r] phi_*(phi^*(P)) == P` on `<G>`, `phi_{pry,*}(phi^*(P)) == O_{E'_{pry}}`, and `phi_*(phi_{pry}^*(S)) == O_E` across **`2,400` subgroup/curve points** (`50` per curve across all `48` curves).
   - **Jacobian Order Decomposition & Subgroup Certificates:** Verify `#Jac(C_{a,b}^{(3)})(K) == #E_{a,b}(K) * #E'_{pry,a,b}(K)` via exact Weil–Newton–Girard `#C(K), #C(K_{quad})` `L`-polynomial checks on calibration cells (`p = 1009`, `F_{43^2}`, `F_{17^3}`), plus exact Hasse–Weil trace additivity `|K| + 1 - #C_{a,b}^{(3)}(K) == t(E_{a,b}) + t(E'_{pry,a,b})`, Jacobian exponent annihilation `[#E * #E'_pry] D == 0`, and prime-`r` subgroup certificates (`phi^*(G) != 0`, `[r] phi^*(G) == 0`) across all `48` curves.

### Part B — 3-Stratum `3 | t_E` Level-3 & Non-Square `C_1` Ciani Complement Census (`LEAD-TRF-trace-level-gluing-and-kuhn-covers`)
Across `16` sealed field levels (`256` deterministic ordinary `j != 0, 1728` curves scanned per level = `4,096` census curves, plus `3` certified large-prime-`r` stratum representatives `S1, S2, S3` per level = `48` certified curves):
- **Prime-field `F_p` (`m = 1`):** `14, 16, 18, 20` bits (`p in {16381, 65521, 262111, 1048573}`, `p == 1 mod 3`).
- **Quadratic extension `F_{q^2}` (`m = 2`):** `q in {43, 67, 103, 151, 211, 307}` (`6` base primes, `q^2 in [1,849 .. 94,249]`).
- **Cubic extension `F_{q^3}` (`m = 3`):** `q in {17, 23, 31, 43, 59, 79}` (`6` base primes, `q^3 in [4,913 .. 493,039]`).

Every curve passes programmatic ordinary non-special guards (`Delta != 0`, `j != 0, 1728`, `j not in F_q` for `m >= 2`, `t_E % char(K) != 0`, `r != char(K)`, `r > 3` prime, `gcd(3, r) = 1`) and is stratified by:
- **Stratum `S1`:** Fails the 2-torsion Ciani `(2,2,2)` / `(2,2)` square test (`0%` direct Ciani/2-torsion HLP applicability: `< 3` rational 2-torsion roots or non-square 2-torsion root difference `C_1`) **AND `3 | t_E`** (level-3 `(3,3)` Frobenius anti-isometry exists alongside universal `C_b^{(3)}`).
- **Stratum `S2`:** Fails the 2-torsion `C_1` square test **AND `3 \nmid t_E`** (`0%` direct Ciani applicability and `0` level-3 `(3,3)` twist anti-isometries, yet `100%` covered by universal Chebyshev–Kuhn `C_b^{(3)}`).
- **Stratum `S3`:** Matched `C_1`-square curves where Ciani `(2,2,2)` smooth plane-quartic Weil descent (`F_{q^3}`), conjugate `(2,2)` balanced `GhmDivisor` Weil descent (`F_{q^2}`), or 2-torsion `(2,2)` HLP gluing (`F_p`) applies directly alongside universal `C_{a,b}^{(3)}`.

### Part C — Cold End-to-End ECDLP Benchmark (`Stream A` + `Stream A'`, `100%` Verified `[k]P == Q`)
We implement and benchmark four cold zero-state arms (`OpCounters::ops30 = fp_mul + fr_mul + fp_sqr + 30 * (fp_inv + fr_inv)` over base-field `F_q` / `F_p` operations, plus wall-clock `ms`):
1. **`kuhn3_coset_2lp_2core`:** Universal Chebyshev–Kuhn coset-chain Cantor Pure-IC (`W = 128` batch-inverted `1`-inversion Harley degree-2 reduction + fallback full Cantor) with Prym/factor-base coset chain `D_{off}` (`phi_*(phi_{pry}^*(S)) = O_E` / `phi_*(D_{off})` known, **`0` extra Prym unknowns**), `0LP` + `1LP` partial collision table + `2LP` signed gain-graph cycle closing + streaming `2`-core `col_G` `SparseEchelon` over `Z/rZ`.
   - Factor-base abscissae: `U in F_q` for `m in {2, 3}`, `U in [0, B)` for `m = 1`, strictly enforcing **`2 |B U L| / sqrt(r) < 0.45`** (so both `|B U L| / sqrt(r) < 0.225 < 0.45` and `2 |B U L| / sqrt(r) < 0.45 < 1.0` hold in every cell!).
   - Every walk enforces a hard bounded iteration cap (`MAX_CANTOR_TRIALS_PER_SOLVE = 60_000_000` on end-to-end solve cells; on high-codimension `F_{q^3}` `q in {43, 59, 79}` and `F_p` `20b` cells where Clifford–Riemann–Roch predicts `> 10^8` trials per solve, all fast comparison arms execute full blind `[k]P == Q` solves while `kuhn3_coset_2lp_2core` executes a bounded `500,000`-trial smoothness-rate conservation audit, while running **100% full blind `[k]P == Q` end-to-end solves** across all `6` `F_{q^2}` primes `q in {43..307}`, `F_{q^3}` `q in {17, 23, 31}`, and `F_p` `14b, 16b, 18b` across `S1, S2, S3` and `Stream A, A'`).
2. **`native_mitm_ic`:** Native Weil-descended `S_3` `(2+1)` MITM over base-field `F_q`-abscissa points (`m in {2, 3}`, `2 |B_E| / sqrt(r) < 0.45`) and engineered `m = 5` `(3+2)` MITM (`m = 1`, `2 |B_E| / sqrt(r) < 0.45`), executed cold end-to-end across **all `48` curves (`S1, S2, S3` x `16` field levels)**.
3. **`glued_2torsion_ic` (Stratum `S3`):** Ciani `(2,2,2)` smooth plane-quartic Diem secant-line Pure-IC + `1LP`/`2LP` (`F_{q^3}`), conjugate `(2,2)` reciprocal-sextic `GhmDivisor` Weil-descent Pure-IC (`F_{q^2}`), and `(2,2)` HLP genus-2 Prym Pure-IC (`F_p`), strictly enforcing `2 |B U L| / sqrt(r) < 0.90` (`|B U L| / sqrt(r) < 0.45`), executed cold end-to-end across **all `16` Stratum `S3` curves**.
4. **`cyclefree_pollard_rho`:** `W = 16`-lane Montgomery-batched `32`-branch distinguished-point cycle-free Pollard `rho` (`MAX_RHO_STEPS = 4_000_000`), executed cold end-to-end across **all `48` curves**.

---

## 3. Controls, Pre-Registered Falsifier & Lean 4 Obligation

- **Controls:** (1) Planted positive control (`k_planted = 42 mod (r - 1) + 1`) verified across all 4 arms; (2) A/A independent stream replication (`Stream A` vs `Stream A'`); (3) Negative curve-guard & `GL_2(F_3)` / Prym odd-order rejection controls (`j in {0, 1728}`, `q == 2 mod 3` quadratic-conjugate `(3,3)` obstruction, `p == 2 mod 3` `3 | t_E` cofactor-3 law).
- **Pre-Registered Falsifier (would reopen sub-rho / non-descent Kuhn claims):** Either (i) over prime-field `F_p` (`m = 1`), `kuhn3_coset_2lp_2core` violates Clifford–Riemann–Roch `\widetilde{O}(p)` conservation by achieving empirical scaling slope `< 0.50` or beating `cyclefree_pollard_rho` at `18` bits, OR (ii) any `phi_*` homomorphism (`3,840` pairs), `phi_*(phi^*(P)) == [3]P` round-trip (`2,400` points), `#Jac == #E * #E'_pry` certificate, `2 |B U L| / sqrt(r)` bound, or blind `[k]P == Q` replay check fails.
- **Mechanism Confirmation (`MECHANISM-CONFIRMED-KUHN-TRANSFER-AND-CRR-CONSERVATION`):** `100%` `phi_*` homomorphism (`3,840 / 3,840`), `100%` `[3]P` round-trip (`2,400 / 2,400`), `100%` `#Jac == #E * #E'_pry` & subgroup certificates (`48 / 48`), `100%` `C_b^{(3)}` non-`j=0` coverage across `S1` and `S2` where Ciani fails (`0%` Ciani), `100%` blind `[k]P == Q` recovery across all executed solves, prime-field `m = 1` Kuhn confirms `\widetilde{O}(p)` Clifford–Riemann–Roch conservation (`ops30 >> cyclefree_pollard_rho`), and extension-field `m in {2, 3}` results confirm that without Weil subfield descent `C_b^{(3)} / F_{q^m}` loses to native Weil-descended `S_3` MITM, `S3` `(2,2)`/Ciani `(2,2,2)` Weil descent, and `cyclefree_pollard_rho` (`transfers_to_prime_field_fp: false`).
- **Lean 4 Obligation (`lean/Level3GluingKuhnDescent.lean`):** Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proving `>= 22` real theorems across all four formalization pillars (Chebyshev–Kuhn identities & Prym discriminant, `[3]_E` coprime bijection & Kani–Rosen orthogonality, `GL_2(Z/3Z)` trace anti-isometry laws, and Clifford–Riemann–Roch residual conservation + `2LP` cycle cancellation).
