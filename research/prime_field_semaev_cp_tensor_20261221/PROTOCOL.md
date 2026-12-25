# Protocol: Semaev Canonical-Polyadic Tensor Rank and Subproduct-Tree Multipoint Scaling (`SEMAEV-CP-TENSOR-20261221`)

- **Study ID:** `SEMAEV-CP-TENSOR-20261221` (`SEMAEV-CP-TENSOR-RANK`)
- **Branch:** `research/prime-semaev-cp-tensor-20261221`
- **Problem addressed:** `problems/prime-field-split-graph-ic-cost-per-relation-linear-in-order.md` (`ic:prime-split-graph-secant-lane1`), testing whether canonical-polyadic (CP) / symmetric tensor structure of prime-field Semaev summation polynomials `S_3, S_4` or subproduct-tree multipoint evaluation breaks the flat per-tuple enumeration floor (unblock criterion: log-log slope of charged field ops per signed tuple against factor-base size `B = 2d` at most `-1.5`, and charged ops per target below generic pair-table MITM, with exact bijection against exhaustive ground truth and `0` F4 matrices).
- **Standing:** Public synthetic toy prime-order curves only (`p in {1009, 4099, 16381}`). Every empirical figure and fitted exponent carries `[pcc:unverified]`. No `PCC-*` claim is minted.

## 1. Research questions

Fix an odd prime `p in {1009, 4099, 16381}` and an ordinary non-special prime-order short Weierstrass curve `E: y^2 = x^3 + A x + B_E` over `F_p` (`A != 0`, `B_E != 0`, `4 A^3 + 27 B_E^2 != 0 mod p`, `|E(F_p)| = r` prime). Let

- `S_3(x_1, x_2, x_R) = (x_1 - x_2)^2 x_R^2 - 2((x_1 + x_2)(x_1 x_2 + A) + 2 B_E) x_R + (x_1 x_2 - A)^2 - 4 B_E (x_1 + x_2)` (bidegree `(2, 2)` in `(x_1, x_2)`, `3 x 3` symmetric coefficient matrix `M_3(x_R)` for fixed `x_R`), and
- `S_4(x_1, x_2, x_3, x_R) = Res_z(S_3(x_1, x_2, z), S_3(x_3, x_R, z))` (exact `4 x 4` Sylvester determinant in `z`, tridegree `(4, 4, 4)` in `(x_1, x_2, x_3)`, `5 x 5 x 5` symmetric 3-tensor `T_4(x_R)` for fixed `x_R`).

### Part A: Tensor, flattening, and elementary-symmetric rank census

1. **Exact `M_3(x_R)` rank (`3 x 3`):** Compute the exact `F_p` RREF rank of `M_3(x_R)` across `100%` of rational non-identity curve abscissae `x_R in x(E(F_p) \ {O})` and across `100%` of twist abscissae `x_R in F_p \ x(E(F_p))`, verifying the closed-form determinant identity `det M_3(x_R) = 2(x_R^6 + 5 A x_R^4 + 20 B_E x_R^3 - 5 A^2 x_R^2 - 4 A B_E x_R - A^3 - 8 B_E^2)` (the primitive 4-division polynomial `psi_4(x_R) / psi_2(x_R)`).
2. **Exact `T_4(x_R)` flattening and elementary-symmetric rank (`5 x 5 x 5`):** Across `64` seeded rational non-identity targets `R = (x_R, y_R) in E(F_p) \ {O}` per `(p, curve_set)` (plus an exhaustive `F_p` abscissa sweep at `p = 1009`), construct `T_4(x_R)` explicitly from the `4 x 4` Sylvester resultant, verify full `S_3`-permutation symmetry across all `125` entries, verify `S_4(x(P_1), x(P_2), x(P_3), x(R)) == 0` on `100%` of planted curve triples `P_1 + P_2 + P_3 = R`, and measure:
   - exact `F_p` RREF rank of the `5 x 25` mode-1 flattening `F_1(T_4(x_R))` (a rigorous lower bound on both asymmetric CP rank and symmetric Waring/CP rank of `T_4(x_R)`),
   - exact expansion `S_4_tilde(e_1, e_2, e_3; x_R)` in the `35`-element elementary-symmetric basis `{e_1^a e_2^b e_3^c : a + b + c <= 4}`, recording nonzero basis support (`/ 35`), the `4 x 20` first-order apolarity / essential-variable rank in `(1, e_1, e_2, e_3)` (`/ 4`), and the `64 x 35` cross-target span rank (`/ 5`).

### Part B: Algebraic oracle per-tuple scaling vs `B` (`B in {8, 12, 16, 24, 32, 48}`)

For each prime `p in {1009, 4099, 16381}` and factor-base size `B = 2d in {8, 12, 16, 24, 32, 48}` (`18` primary cells, `8` seeded targets `R in E(F_p) \ {O}` per cell, plus A/A replicate cells), recover the exact set of signed distinct-abscissa decompositions `sum_{t=1}^m s_t P_{i_t} = R` (`1 <= i_1 < ... < i_m <= B`, `s_t in {-1, +1}`, covering `2^m * C(B, m)` candidate signed tuples) under uniform `CounterField` accounting (`charged_field_ops = field_adds + field_muls + field_inversions`):

1. **Arm 1 (`direct_semaev`):** Direct `S_3(v_1, v_2, x_R)` (`m = 2`, `O(B^2)`), direct `S_4(v_1, v_2, v_3, x_R)` Sylvester-Bezout evaluation (`m = 3`, `O(B^3)`), and shifted `S_4` evaluation (`m = 4`, `O(B^4)`).
2. **Arm 2 (`subproduct_semaev`):** Factored `M_3` / batch-shifted `x(R +- P_i)` query generation with Bostan-Lecerf-Schost transposed middle-product + Karatsuba binary subproduct-tree multipoint evaluation of `P_V(x)` (`O(B log^2 B)` for `m = 2`, prefix-restricted `O(B^2 log^2 B)` for `m = 3`, and pair-shifted prefix-restricted `O(B^3 log^2 B)` for `m = 4`).
3. **Arm 3 (`esym_quotient_horner`):** Elementary-symmetric `(e_1, e_2, e_3)` specialization `g_{i,j}(x_3) = S_4_tilde(s + x_3, p_{ij} + s x_3, p_{ij} x_3; x_R)` followed by factor-base quotient-ring Horner reduction `P_{V_{>j}}(x_3) mod g_{i,j}(x_3)` and Euclidean GCD root extraction (`O(B^3)` for `m = 3`, shifted `O(B^4)` for `m = 4`, `0` F4 matrices).
4. **Arm 4 (`pair_table_mitm`, non-IC generic reference):** Precomputed signed pair table `T_2` indexed by `x(s_1 P_i + s_2 P_j)` with Montgomery batch-inverted online shifts (`O(B)` online at `m = 3`, `O(B^2)` online at `m = 4`). Both online ops per target (excluding one-time table setup, matching PR `#2900`) and `B`-amortized ops (`online + setup / B`) are recorded. Reported strictly as a non-IC generic reference, never ranked as an algebraic solver.

## 2. Controls

- **Sylvester identity positive control:** `S_4(x(P_1), x(P_2), x(P_3), x(R)) == 0` checked on `100%` of sampled/planted curve triples `P_1 + P_2 + P_3 = R` (`>= 1,000` triples per prime), plus `4 x 4` Leibniz determinant vs Bezout expansion agreement on all `125` tensor entries.
- **Exhaustive ground-truth bijection control:** On every `(p, B, target)` instance across `m in {2, 3, 4}`, every active decoder's recovered signed-relation set must match exhaustive signed-tuple ground truth with `0` missing and `0` spurious relations, and `0` F4 matrices.
- **A/A control:** Independent curve/target seed streams (`curve_set = 1` and Otto seeds `101..108` vs `1..8`) verify noise-free deterministic operation counts and slope stability (`|delta_slope| <= 0.15`).

## 3. Decision rule

- **Obstruction confirmed for tested algebraic decoders:** `M_3(x_R)` has rank `3` and `T_4(x_R)` has flattening rank `5` on `100%` of rational non-identity curve targets; `subproduct_semaev` lowers per-tuple slope from `~ 0` to `~ -0.8` (`O(log^2 B / B)` saving on the final variable) but stays strictly above the `-1.5` unblock threshold and strictly above `pair_table_mitm` at `B >= 32`; all controls and `lean/SemaevSymmetry.lean` (`0 sorry`, standard axioms) pass.
- **Open breakthrough lead (falsifier fired):** Generic targets exhibit flattening rank `<= 2`, OR an algebraic `m = 3` / `m = 4` arm achieves per-tuple slope `<= -1.5` or beats `pair_table_mitm` in charged field ops at `B >= 32` with all controls passing `[pcc:unverified]`.

## 4. Core Lean 4 obligation (`lean/SemaevSymmetry.lean`)

Zero external dependencies (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only):
1. `S_3` is symmetric in all three arguments (`S_3 x1 x2 x3 = S_3 x2 x1 x3` and `S_3 x1 x2 x3 = S_3 x1 x3 x2`) and admits the exact elementary-symmetric representation `e_2^2 - 4 e_1 e_3 - 2 A e_2 - 4 B_E e_1 + A^2`.
2. `S_3` vanishes identically whenever `P_1 + P_2 + P_3 = O` (collinear points `y_i = m x_i + c` on `y^2 = x^3 + A x + B_E` with `x_1 + x_2 + x_3 = m^2`, proved in Vieta divisor form, distinct-abscissa `(x_1 - x_2)^2 S_3 = 0` / field cancellation form, and tangent doubling form) `[pcc:unverified]`.
3. `S_3(x_1, x_2, x_R)` equals the `3 x 3` bilinear expansion of `M_3(x_R)`, and `det M_3(x_R) = 2(x_R^6 + 5 A x_R^4 + 20 B_E x_R^3 - 5 A^2 x_R^2 - 4 A B_E x_R - A^3 - 8 B_E^2)`.
