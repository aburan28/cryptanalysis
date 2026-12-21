# Protocol: Torsor / Deck-Period Homomorphic Selectors on Prime-Order Curves (`TORSOR-DECK-20261220`)

- **Study ID:** `TORSOR-DECK-20261220`
- **Branch:** `research/prime-torsor-deck-period-20261220`
- **Origin:** `LEAD-EXO-torsor-deck-period` (`TORSOR-DECK`, registry `research/prime_field_open_leads_registry_20261217/EXPERIMENTS/TORSOR-DECK.md`).
- **Standing:** Public synthetic toy curves only (`p in {100003, 131071}` plus auxiliary `p = 100171` for `p = 1 mod 210`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is constructed).

## 1. Research question

For an ordinary prime-order elliptic curve `E/F_p` of prime group order `r` with `gcd(r, k) = 1` for `k in {2, 3, 5, 7}`, does any algebraic `k`-descent, torsor, or deck-period selector evaluated on rational affine coordinates `(x(P), y(P))` via `k`-division polynomials `psi_k` and `k`-th power residue characters `chi_k` act as a nontrivial homomorphism `E(F_p) -> Z/kZ` or exhibit non-uniform mutual information with `log_G(P) mod k`?

## 2. Analytical baseline (pre-derived before any measurement)

By Lagrange's theorem (formalized in `lean/TorsorDeck.lean`), if `G` is a finite abelian group of order `r` and `gcd(r, k) = 1`, then every group homomorphism `f : G -> Z/kZ` is identically zero: since `r * x = 0` in `G`, `r * f(x) = 0 (mod k)`, and multiplying by `r^-1 (mod k)` forces `f(x) = 0 (mod k)`. Consequently, no nontrivial `k`-torsor / deck-period homomorphism `E(F_p) -> Z/kZ` can exist when `gcd(r, k) = 1`, regardless of whether the selector is defined by `x`, `y`, `psi_k(x)`, or shifted `x - c`.

Conversely, when `k | #E(F_p)` and `p = 1 (mod k)` with a rational `k`-torsion point `T in E(F_p)[k]` of non-degenerate Tate pairing, the algebraic `k`-descent map `delta_k(P) = chi_k(f_{k, T}(P))` (where `f_{2, T}(P) = x(P) - x(T)`, `f_{3, T}(P) = L_T(x(P), y(P))` is the tangent line at `T`, and `f_{5, T}(P)` is the Miller function at `T`) is a genuine nontrivial group homomorphism `E(F_p) -> Z/kZ` with exact `0%` homomorphism violation away from its finite divisor support and maximal mutual information `log_2(k)` bits with `log_G(P) mod k`.

## 3. Experimental design

### 3.1 Curve panel (deterministic seeded scan in `SEEDS.json`)

1. **Primary prime-order panel (6 curves):**
   - `p = 100003` (`p - 1 = 2 * 3 * 16667`): first 3 ordinary curves `E: y^2 = x^3 + 3x + b` (`b >= 1`, `j != 0, 1728`, `r != p`) whose group order `r = #E(F_p)` is prime and `gcd(r, 210) = 1`.
   - `p = 131071` (`p - 1 = 2 * 3 * 5 * 17 * 257`): first 3 ordinary curves `E: y^2 = x^3 + 3x + b` (`b >= 1`, `j != 0, 1728`, `r != p`) whose group order `r = #E(F_p)` is prime and `gcd(r, 210) = 1`.
2. **Auxiliary `p = 1 (mod 210)` prime-order panel (2 curves):**
   - `p = 100171` (`p - 1 = 2 * 3^3 * 5 * 7 * 53`, so `2, 3, 5, 7 | (p - 1)` simultaneously): first 2 ordinary prime-order curves `y^2 = x^3 + 3x + b` (`j != 0, 1728`, `r != p`), ensuring true algebraic `k`-th power residue characters for all `k in {2, 3, 5, 7}` including `k = 7`.
3. **Planted `k`-torsion control panel (positive controls, `k | #E(F_p)`):**
   - `k = 2` on `p = 100003`: ordinary curve with rational 2-torsion point `T = (x_T, 0)` and cyclic even-order subgroup `<G>` where `delta_2(P) = chi_2(x(P) - x_T)` is nontrivial.
   - `k = 3` on `p = 100003`: ordinary curve with rational 3-torsion point `T = (x_T, y_T)` and cyclic subgroup `<G>` (`3 | ord(G)`) where `delta_3(P) = chi_3(L_T(x(P), y(P)))` is nontrivial.
   - `k = 5` on `p = 131071`: ordinary curve with rational 5-torsion point `T = (x_T, y_T)` and cyclic subgroup `<G>` (`5 | ord(G)`) where `delta_5(P) = chi_5(f_{5, T}(P))` is nontrivial.

### 3.2 Residue character `chi_k` and coordinate selectors

Let `g` be the smallest primitive root of `F_p^*`. For `z in F_p`:
- If `z == 0`, set `chi_k(0) = 0`.
- If `z != 0` and `k | (p - 1)`, `chi_k(z) in {0, ..., k - 1}` is the unique residue class satisfying `z^((p - 1) / k) = (g^((p - 1) / k))^(chi_k(z)) (mod p)` (exact algebraic `k`-th power residue character).
- If `z != 0` and `k` does not divide `p - 1`, `chi_k(z) = ind_g(z) mod k`, which generalizes the exact character uniformly to all `k in {2, 3, 5, 7}`.

On every curve and every `k in {2, 3, 5, 7}`, we evaluate four rational-coordinate selectors on `P = (x, y) in E(F_p) \ {O}`:
1. `chi_k(x)`
2. `chi_k(y)`
3. `chi_k(psi_k(x))` (with `psi_2(P) = 2y`, `psi_3(x) = 3x^4 + 6Ax^2 + 12Bx - A^2`, `psi_5(x)` degree 12, `psi_7(x)` degree 24)
4. `chi_k(x - c)` for a fixed deterministic nonzero shift `c in F_p^*` derived from `SEEDS.json`.

### 3.3 Metrics and permutation null

For each `(curve, k, selector)` cell:
- **Homomorphism violation rate `V_hom`:** over `M_pairs = 10,000` seeded random pairs `(P, Q)` on `<G> \ {O}` with `P + Q != O` (and avoiding divisor support on planted controls), fraction of pairs with `s(P + Q) != (s(P) + s(Q)) mod k`.
- **Mutual information `MI(s(P); log_G(P) mod k)` (bits):** computed from the `k x k` joint contingency table over `N_pts = 4,096` seeded points `P_i = [m_i]G`.
- **Permutation null:** `B_perm = 200` seeded random shuffles of the `log_G(P_i) mod k` labels, yielding `MI_null_mean`, `MI_null_95`, `MI_null_99`, and empirical `p`-value.

### 3.4 Controls and Otto harness

- **Uniform-random null baseline (Otto `baseline` arm):** uniform random map `E(F_p) -> Z/kZ` on the same curves and seeds.
- **Negative A/A control (Otto `aa` arm):** uniform random map on disjoint seeds (must stay within `+-50,000 ppm` of `baseline`).
- **Positive planted control (Otto `planted_control` arm):** algebraic `k`-descent maps `delta_2`, `delta_3`, `delta_5` on the `k | #E(F_p)` curves (must achieve exact `0%` violation, `>= 900,000 ppm` decrease vs `baseline`).
- **Unit-test cross-checks:** `psi_k(x(T)) == 0` checked on explicit `k`-torsion points for `k in {2, 3, 5, 7}`; `chi_k(a * b) == (chi_k(a) + chi_k(b)) mod k` checked when `k | (p - 1)` `[pcc:unverified]`.

## 4. Decision rule

- **Closure for tested selectors:** P1 (Lean 4 proof with `0 sorry` and standard axioms only), P2 (every prime-order cell has `V_hom >= 40%` and `MI < 0.05` bits, consistent with the permutation null), and P3 (every planted `k`-descent control has exact `0%` violation) all hold, and `otto audit` passes.
- **Open breakthrough lead (falsifier fired):** any coordinate selector on a prime-order curve with `gcd(r, k) = 1` achieves `V_hom < 5%` or `MI >= 0.05` bits with `log_G(P) mod k` (with non-constant output); stop and flag as an OPEN BREAKTHROUGH LEAD `[pcc:unverified]`.

## 5. Lean 4 obligation

`lean/TorsorDeck.lean` (zero dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only):
1. Prove that any additive homomorphism `f : Z/rZ -> Z/kZ` with `Nat.Coprime r k` is identically zero (`f x % k = 0` for all `x`) `[pcc:unverified]`.
2. Prove the abstract finite-order group version (`r`-torsion group `G` -> `Z/kZ` is identically zero when `Nat.Coprime r k`) `[pcc:unverified]`.
3. Prove the `k | r` planted-control converse: `x -> x % k` is a well-defined additive homomorphism `Z/rZ -> Z/kZ` `[pcc:unverified]`.
