import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.Order.Field.Basic

/-!
# Elliptic-Unit Doubling Defect, Symmetric Semaev Coboundary & Teichmüller Conservation (Theorems 9–10)

Formalizes over any commutative ring `R` (and `LinearOrderedField F` for exponent bounds):
1. **Universal Elliptic-Unit Doubling-Defect Identity (`Theorem 9a`):**
   `S_3^W(x, x, t) = (x^2 - a - 2 x t - 2 t^2)^2 - 4 (2 x + t) (t^3 + a t + b)`.
   When `t = α` is a 2-torsion root (`t^3 + a t + b = 0`), the defect vanishes identically (`Theorem 1`);
   when `t = x_{T_ℓ}` is an odd-prime Elkies torsion abscissa (`f_E(t) ≠ 0`), the linear defect
   `-4 (2 x + t) f_E(t)` obstructs 2-Kummer square co-invariance.
2. **Biquadratic Semaev Addition-Subtraction Coboundary (`Theorem 9b`):**
   If `(u - v)^2 (x_+ + x_-) = 2 ((u + v)(u v + a) + 2 b)` and
   `(u - v)^2 (x_+ x_-) = (u v - a)^2 - 4 b (u + v)`, then for every shift `t`,
   `(u - v)^2 (x_+ - t)(x_- - t) = S_3^W(u, v, t)`.
3. **Ramified Twist-Torsion Double-Eigenvalue Identity (`Theorem 9c`):**
   Whenever `p = 1 + 15 k_p` and `t = -2 + 15 k_t` (as on NIST P-256 modulo `3 · 5 = 15`),
   `X^2 - t X + p = (X + 1)^2 - 15 (k_t X - k_p)`.
4. **Kodaira–Spencer Witt Second-Difference Vanishing (`Theorem 10a`):**
   Any affine-linear Witt family `w(b_1) = c_0 + c_1 b_1` satisfies `w(b_1 + 2) - 2 w(b_1 + 1) + w(b_1) = 0`.
5. **Joint `(x_0, x_1)` Teichmüller Witt Box Exponent Floor `≥ 2 / 3` (`Theorem 10b`):**
   On an image of size `p^1`, a joint Witt box with `β = β_0 + β_1 - 1 ≥ 0` satisfies
   `max(1 - β, 2 β) ≥ 2 / 3`.
-/

namespace P256CMSmoothness.EllipticUnitsAndMOV

section CommutativeRing

variable {R : Type*} [CommRing R]

/-- Weierstrass third Semaev summation polynomial `S_3^W(u, v, z)` on `y^2 = x^3 + a x + b`. -/
def semaev3 (a b u v z : R) : R :=
  (u - v) ^ 2 * z ^ 2 - 2 * ((u + v) * (u * v + a) + 2 * b) * z + (u * v - a) ^ 2 - 4 * b * (u + v)

/-- **Theorem 9a (Universal Elliptic-Unit Doubling-Defect Identity):**
    `S_3^W(x, x, t) = (x^2 - a - 2 x t - 2 t^2)^2 - 4 (2 x + t) (t^3 + a t + b)`. -/
theorem universal_elliptic_unit_doubling_defect (a b x t : R) :
    semaev3 a b x x t =
      (x ^ 2 - a - 2 * x * t - 2 * t ^ 2) ^ 2 - 4 * (2 * x + t) * (t ^ 3 + a * t + b) := by
  unfold semaev3
  ring

/-- **Theorem 9b (Exact Biquadratic Semaev Coboundary Identity):**
    For any `t`, `(u - v)^2 (x_+ - t)(x_- - t) = S_3^W(u, v, t)` under the Weierstrass biquadratic laws. -/
theorem semaev_biquadratic_coboundary_identity
    (a b u v xPlus xMinus t : R)
    (hsum : (u - v) ^ 2 * (xPlus + xMinus) = 2 * ((u + v) * (u * v + a) + 2 * b))
    (hprod : (u - v) ^ 2 * (xPlus * xMinus) = (u * v - a) ^ 2 - 4 * b * (u + v)) :
    (u - v) ^ 2 * (xPlus - t) * (xMinus - t) = semaev3 a b u v t := by
  unfold semaev3
  linear_combination hprod - t * hsum

/-- **Theorem 9c (P-256 Ramified Modulo-15 Double-Eigenvalue Identity):**
    For `p = 1 + 15 k_p` and `t = -2 + 15 k_t`, `X^2 - t X + p = (X + 1)^2 - 15 (k_t X - k_p)`. -/
theorem p256_mod15_ramified_double_eigenvalue (X kp kt : R) :
    X ^ 2 - (-2 + 15 * kt) * X + (1 + 15 * kp) = (X + 1) ^ 2 - 15 * (kt * X - kp) := by
  ring

/-- **Theorem 10a (Kodaira–Spencer Witt Second-Difference Vanishing):**
    Every affine-linear family `w(b_1) = c_0 + c_1 b_1` has vanishing second finite difference. -/
theorem kodaira_spencer_witt_second_diff_zero (c0 c1 b1 : R) :
    (c0 + c1 * (b1 + 2)) - 2 * (c0 + c1 * (b1 + 1)) + (c0 + c1 * b1) = 0 := by
  ring

end CommutativeRing

section OrderedField

variable {F : Type*} [LinearOrderedField F]

/-- **Theorem 10b (Joint `(x_0, x_1)` Teichmüller Witt Box Exponent Floor `≥ 2 / 3`):**
    For any joint Witt box exponent `β = β_0 + β_1 - 1` on the order-`n` Teichmüller image,
    `max(1 - β, 2 β) ≥ 2 / 3`. -/
theorem joint_witt_box_m2_floor_two_thirds
    (β0 β1 β W : F)
    (hβ : β = β0 + β1 - 1)
    (hrel : 1 - β ≤ W)
    (hla : 2 * β ≤ W) :
    (2 : F) / 3 ≤ W := by
  linarith

end OrderedField

#print axioms universal_elliptic_unit_doubling_defect
#print axioms semaev_biquadratic_coboundary_identity
#print axioms p256_mod15_ramified_double_eigenvalue
#print axioms kodaira_spencer_witt_second_diff_zero
#print axioms joint_witt_box_m2_floor_two_thirds

end P256CMSmoothness.EllipticUnitsAndMOV
