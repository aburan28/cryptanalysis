/-
  Pole-Deficit Weighted Quasihomogeneous Elimination (`PPW-GBM`) and
  `(3, 2, 1)`-Weighted Cayley–Dixon Higher-Arity (`m >= 4`) Pure-IC:
  Ring-identity and arithmetic/recurrence sanity lemmas (`import Lean`, zero external dependencies).

  Scope note:
  - Lemmas 1–7 machine-check exact commutative-ring identities (`Lean.Grind.CommRing`)
    for `m = 4` target-point cancellation, `m = 4` and `m = 5` `v_0 | c_0(w)` boundary
    factorizations, `3 x 3` Cayley–Dixon determinant row-vanishing, trivariate linear
    maximal-ideal substitution, the `(X = 0, U = 0)` and `(X = 0, V = 0)` factorizations
    of the actual `RR-Padé-4` top monic divisor `K(z) = z^3 + (2V - U^2)z^2 + (V^2 - 2XU)z - X^2`
    used in the constructive regular-sequence proof of `dim A_3 = C(B - 2, 3)`, and the
    explicit `B = 6` top-form collapse `(U^2 - V = 0, -2 y_R X = 0, U^4 - 3 V U^2 + V^2 + 2 X U = 0)
    => U^4 = 0` (showing why the actual `RR-Padé-4` top forms avoid the `(1, 1, 1)` root of
    generic anchor counterexamples).
  - Lemmas 8–12 machine-check closed-form integer recurrence and divisibility properties
    (`omega` / `decide`) for the `(3, 2, 1)` weight sequence `(B - 4, B - 3, B - 2, B)`,
    unique `3`-divisibility among three consecutive integers, even-`B` `2`-divisibility,
    `6 | (B - 4)(B - 3)(B - 2)` (`C(B - 2, 3) = 4..816`), and the inequality `2 * W_max < Ordered Macaulay`
    for `even B >= 10`.
  - Audited via `tools/lean/AuditHeckeAxioms.lean` (`0` `sorry`, `0` user/trusted axioms;
    only Lean kernel axioms `[propext, Classical.choice, Quot.sound]` appear).
-/
import Lean

namespace PpwGbmDixonIc

section AlgebraicIdentities

variable {K : Type} [Lean.Grind.CommRing K]

/-- Lemma 1 (`m = 4` `z^0` Target-Point Cancellation):
    For `U_w(z) = -y_R * v_0 + u_1 * z + u_2 * z^2` and `V_w(z) = v_0 + z`,
    evaluating `U_w(0)^2 - f(x_R) * V_w(0)^2` on `y_R^2 = f(x_R)` vanishes
    identically, proving `z | (U_w(z)^2 - f(z + x_R) * V_w(z)^2)`. -/
theorem m4_witness_norm_vanishes_at_neg_target
    (yR f0 v0 : K)
    (h_curve : yR ^ 2 = f0) :
    (-yR * v0) ^ 2 - f0 * v0 ^ 2 = 0 := by
  grind

/-- Lemma 2 (`m = 4` Boundary Factor `v_0 | c_0(w)`):
    In `-z * N_tilde_w(z) = U_w(z)^2 - f(z + x_R) V_w(z)^2`, the `z^1` coefficient of
    `f(z + x_R) V_w(z)^2 - U_w(z)^2` equals `v0 * (a1 * v0 + 2 * yR^2 + 2 * yR * u1)`. -/
theorem m4_witness_norm_c0_divisible_by_v0
    (yR a1 u1 v0 : K) :
    (a1 * v0 ^ 2 + yR ^ 2 * (2 * v0)) - (-(2 * yR * v0 * u1))
      = v0 * (a1 * v0 + 2 * yR ^ 2 + 2 * yR * u1) := by
  grind

/-- Lemma 3 (`m = 5` Boundary Factor `v_0 | c_0(w)`):
    At `m = 5` (`S_6`), the `z^1` coefficient of `f(z + x_R) V_w(z)^2 - U_w(z)^2`
    equals `v0 * (a1 * v0 + 2 * yR^2 * v1 + 2 * yR * u1)`. -/
theorem m5_witness_norm_c0_divisible_by_v0
    (yR a1 u1 v0 v1 : K) :
    (a1 * v0 ^ 2 + yR ^ 2 * (2 * v0 * v1)) - (-(2 * yR * v0 * u1))
      = v0 * (a1 * v0 + 2 * yR ^ 2 * v1 + 2 * yR * u1) := by
  grind

/-- Determinant of a `3 x 3` matrix over `K`. -/
def det3
    (a11 a12 a13 a21 a22 a23 a31 a32 a33 : K) : K :=
  a11 * (a22 * a33 - a23 * a32)
  - a12 * (a21 * a33 - a23 * a31)
  + a13 * (a21 * a32 - a22 * a31)

/-- Lemma 4 (`3 x 3` Determinant Common-Root Row Annihilation):
    If `(g1_bb, g2_bb, g3_bb) = (0, 0, 0)`, then the `3 x 3` determinant vanishes. -/
theorem cayley_dixon_numerator_annihilates_common_root
    (g1_uv g2_uv g3_uv g1_bv g2_bv g3_bv g1_bb g2_bb g3_bb : K)
    (h1 : g1_bb = 0) (h2 : g2_bb = 0) (h3 : g3_bb = 0) :
    det3 g1_uv g2_uv g3_uv g1_bv g2_bv g3_bv g1_bb g2_bb g3_bb = 0 := by
  unfold det3
  grind

/-- Lemma 5 (Trivariate Linear Maximal-Ideal Substitution Identity):
    If `f - f_eval = c1 * (u1 - a1) + c0 * (v0 - a0) + c2 * (u2 - a2)` and
    `u1 - a1 = v0 - a0 = u2 - a2 = 0`, then `f = f_eval`. -/
theorem maximal_ideal_linear_short_circuit_refutation
    (f f_eval u1 v0 u2 a1 a0 a2 c1 c0 c2 : K)
    (h_decomp : f - f_eval = c1 * (u1 - a1) + c0 * (v0 - a0) + c2 * (u2 - a2))
    (hu1 : u1 - a1 = 0) (hv0 : v0 - a0 = 0) (hu2 : u2 - a2 = 0) :
    f = f_eval := by
  grind

/-- Lemma 6 (`RR-Padé-4` Top Monic Divisor Cascade Factorizations):
    For the top `(3, 2, 1; wt(z)=2)` divisor `K(z) = z^3 + (2V - U^2)z^2 + (V^2 - 2XU)z - X^2`:
    (a) at `X = 0, U = 0`, `K(z) = z * (z + V)^2`;
    (b) at `X = 0`, `K(z) = z * (z^2 + (2V - U^2)z + V^2)`;
    (c) at `X = 0, V = 0`, `z * K(z) = z^3 * (z - U^2)`. -/
theorem m4_top_divisor_cascade_factorizations
    (z V U : K) :
    (z ^ 3 + (2 * V - (0 : K) ^ 2) * z ^ 2 + (V ^ 2 - 2 * (0 : K) * (0 : K)) * z - (0 : K) ^ 2
      = z * (z + V) ^ 2)
    ∧ (z ^ 3 + (2 * V - U ^ 2) * z ^ 2 + (V ^ 2 - 2 * (0 : K) * U) * z - (0 : K) ^ 2
      = z * (z ^ 2 + (2 * V - U ^ 2) * z + V ^ 2))
    ∧ (z * (z ^ 3 + (2 * (0 : K) - U ^ 2) * z ^ 2 + ((0 : K) ^ 2 - 2 * (0 : K) * U) * z - (0 : K) ^ 2)
      = z ^ 3 * (z - U ^ 2)) := by
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- Lemma 7 (`B = 6` Actual `RR-Padé-4` Top Weighted Forms Force `U^4 = 0`):
    At `B = 6` (`h = 3`), dividing `P_top(z) = z^3(z + V)` by `H_top(z) = z K(z)` gives quotient
    `Q_top(z) = 1`, `R_{3,top} = U^2 - V`, `R_{2,top} = -V^2 + 2XU + V(U^2 - 2V)` after next step
    (specifically at `X = 0`, `z^3(z + V) = 1 * (z^4 + (2V - U^2)z^3 + V^2 z^2) + (U^2 - V)z^3 - V^2 z^2`),
    so `X = 0`, `U^2 - V = 0`, and `-V^2 = 0` force `U^4 = 0` (hence `U = V = X = 0` over any reduced ring),
    ruling out nontrivial weighted-projective roots at `B = 6`. -/
theorem m4_b6_top_forms_force_u4_zero
    (z X V U : K)
    (hX : X = 0)
    (hR3 : U ^ 2 - V = 0)
    (hR2 : 2 * X * U - V ^ 2 = 0) :
    (z ^ 3 * (z + V)
      = 1 * (z ^ 4 + (2 * V - U ^ 2) * z ^ 3 + (V ^ 2 - 2 * X * U) * z ^ 2 - X ^ 2 * z)
        + (U ^ 2 - V) * z ^ 3 + (2 * X * U - V ^ 2) * z ^ 2 + X ^ 2 * z)
    ∧ U ^ 4 = 0 := by
  refine ⟨?_, ?_⟩ <;> grind

end AlgebraicIdentities

section WeightedDegreeArithmeticSanity

/-- Lemma 8 (`m = 4` `(3, 2, 1)`-Weight Recurrence Arithmetic):
    Closed-form recurrence step count `steps = (halfB + 1) - 3` gives
    `(w_r3, w_r0_tilde, w_r2, w_r1) = (B - 4, B - 3, B - 2, B)` for all even `B >= 6`. -/
theorem m4_weighted_remainder_degree_bounds
    (halfB : Nat) (hB : halfB >= 3) :
    let B := 2 * halfB
    let steps := (halfB + 1) - 3
    let w_r3 := (halfB - 2) + steps
    let w_r2 := w_r3 + 2
    let w_r1 := w_r3 + 4
    let w_r0_raw := w_r3 + 3
    let w_r0_tilde := w_r0_raw - 2
    w_r3 = B - 4 ∧ w_r0_tilde = B - 3 ∧ w_r2 = B - 2 ∧ w_r1 = B := by
  omega

/-- Lemma 9 (Unique `3`-Divisibility Among `(B - 4, B - 3, B - 2)`):
    For every `B >= 6`, uniquely one integer in `(B - 4, B - 3, B - 2)` is divisible by `3`. -/
theorem pigeonhole_monic_u1_anchor_exists_unique
    (B : Nat) (hB : B >= 6) :
    ((B - 4) % 3 = 0 ∧ (B - 3) % 3 ≠ 0 ∧ (B - 2) % 3 ≠ 0)
    ∨ ((B - 4) % 3 ≠ 0 ∧ (B - 3) % 3 = 0 ∧ (B - 2) % 3 ≠ 0)
    ∨ ((B - 4) % 3 ≠ 0 ∧ (B - 3) % 3 ≠ 0 ∧ (B - 2) % 3 = 0) := by
  omega

/-- Lemma 10 (Even-`B` `2`-Divisibility of `B - 4` and `B - 2`):
    For every even `B = 2 * halfB >= 6`, `B - 4 >= 2` and both `B - 4` and `B - 2` are even. -/
theorem even_b_monic_v0_anchors
    (halfB : Nat) (hB : halfB >= 3) :
    let B := 2 * halfB
    (B - 4) >= 2 ∧ (B - 4) % 2 = 0 ∧ (B - 2) % 2 = 0 := by
  omega

private theorem prod_three_consecutive_mod_six (n : Nat) :
    n * (n + 1) * (n + 2) % 6 = 0 := by
  rw [Nat.mul_mod, Nat.mul_mod n (n + 1), Nat.add_mod n 1, Nat.add_mod n 2]
  have h : n % 6 = 0 ∨ n % 6 = 1 ∨ n % 6 = 2 ∨ n % 6 = 3 ∨ n % 6 = 4 ∨ n % 6 = 5 := by omega
  rcases h with h | h | h | h | h | h <;> simp [h]

/-- Lemma 11 (`6`-Divisibility & Binomial Values `(B - 4)(B - 3)(B - 2) / 6 = C(B - 2, 3)`):
    `6 | (B - 4)(B - 3)(B - 2)` for all `B >= 6`, evaluating to `4, 20, 56, 120, 220, 364, 816`
    at `B = 6, 8, 10, 12, 14, 16, 20`. -/
theorem weighted_bezout_binomial_quotient_dim
    (B : Nat) (_hB : B >= 6) :
    let n := B - 4
    n * (n + 1) * (n + 2) % 6 = 0
    ∧ (6 - 4) * (6 - 3) * (6 - 2) / 6 = 4
    ∧ (8 - 4) * (8 - 3) * (8 - 2) / 6 = 20
    ∧ (10 - 4) * (10 - 3) * (10 - 2) / 6 = 56
    ∧ (12 - 4) * (12 - 3) * (12 - 2) / 6 = 120
    ∧ (14 - 4) * (14 - 3) * (14 - 2) / 6 = 220
    ∧ (16 - 4) * (16 - 3) * (16 - 2) / 6 = 364
    ∧ (20 - 4) * (20 - 3) * (20 - 2) / 6 = 816 := by
  exact ⟨prod_three_consecutive_mod_six (B - 4),
    by decide, by decide, by decide, by decide, by decide, by decide, by decide⟩

/-- Lemma 12 (Empirical Regularity Fit `3*(B/2) - 3` and `4*(B/2) - 7` vs Ordered Macaulay Arithmetic
    for `even B >= 10`): -/
theorem ppw_gbm_regularity_strictly_below_ordered_macaulay
    (halfB : Nat) (hB : halfB >= 5) :
    let B := 2 * halfB
    let w4 := 3 * halfB - 3
    let w5 := 4 * halfB - 7
    2 * w4 < 3 * B + 5 ∧ 2 * w5 < 4 * B + 6 := by
  omega

end WeightedDegreeArithmeticSanity

end PpwGbmDixonIc
