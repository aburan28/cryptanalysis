import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-!
# Cubic 2-Torsion Algebra, 4-Division Norm & Prime-Order 2-Descent Triviality (Theorems 1–3)

Formalizes universally over any commutative ring `R` the exact algebraic identities governing
Semaev's Kummer quadratic `q_α(x) = (x^2 - a) - 2 x α - 2 α^2` inside the 2-torsion étale
algebra `A = R[α] / (α^3 + a α + b)` of a short Weierstrass curve `y^2 = x^3 + a x + b`:
1. **Universal Cubic Doubling-Square Identity (`Theorem 1`):**
   `q_α(x)^2 = (x^4 - 2 a x^2 - 8 b x + a^2) - 4 (x^3 + a x + b) α` in `A`.
2. **Exact Tangent-Slope Trace & 4-Division Norm (`Theorem 2`):**
   `Tr_{A/R}(q_α(x)) = 3 x^2 + a` and `Norm_{A/R}(q_α(x)) = ψ_4(x,y) / (4y)`.
3. **Explicit Prime-Order 2-Descent Square Identity (`Theorem 3`):**
   Whenever `[2]Q = P` on `E`, `(2 y_Q)^2 (x_P - α) = q_α(x_Q)^2` in `A`, proving that the
   cubic Schaefer / 2-descent map `P ↦ (x_P - α) mod (F_{p^3}^*)^2` is identically `+1`
   on prime-order curves such as NIST P-256 (`E(F_p) = 2 E(F_p)`).
-/

namespace P256CMSmoothness.CubicKummerDescent

section CommutativeRing

variable {R : Type*} [CommRing R]

/-- Elements `u_0 + u_1 α + u_2 α^2` of `R[α] / (α^3 + a α + b)` represented as `R × R × R`. -/
abbrev CubicAlg (R : Type*) := R × R × R

/-- Exact multiplication in `R[α] / (α^3 + a α + b)` (`α^3 = -a α - b`, `α^4 = -a α^2 - b α`). -/
def cubicMul (a b : R) (u v : CubicAlg R) : CubicAlg R :=
  let c0 := u.1 * v.1
  let c1 := u.1 * v.2.1 + u.2.1 * v.1
  let c2 := u.1 * v.2.2 + u.2.1 * v.2.1 + u.2.2 * v.1
  let c3 := u.2.1 * v.2.2 + u.2.2 * v.2.1
  let c4 := u.2.2 * v.2.2
  (c0 - b * c3, c1 - a * c3 - b * c4, c2 - a * c4)

/-- Semaev's Kummer quadratic `q_α(x) = (x - α)^2 - (3 α^2 + a) = (x^2 - a) - 2 x α - 2 α^2`. -/
def qAlpha (a x : R) : CubicAlg R :=
  (x ^ 2 - a, -(2 * x), -2)

/-- Algebra trace `Tr_{A/R}(m)` calculated from diagonal of multiplication by `m` on `{1, α, α^2}`. -/
def cubicTrace (a b : R) (m : CubicAlg R) : R :=
  let col0 := cubicMul a b m (1, 0, 0)
  let col1 := cubicMul a b m (0, 1, 0)
  let col2 := cubicMul a b m (0, 0, 1)
  col0.1 + col1.2.1 + col2.2.2

/-- Algebra norm `Norm_{A/R}(m) = det(M_m)` on basis `{1, α, α^2}` of `R[α] / (α^3 + a α + b)`. -/
def cubicNorm (a b : R) (m : CubicAlg R) : R :=
  let col0 := cubicMul a b m (1, 0, 0)
  let col1 := cubicMul a b m (0, 1, 0)
  let col2 := cubicMul a b m (0, 0, 1)
  col0.1 * (col1.2.1 * col2.2.2 - col2.2.1 * col1.2.2)
    - col1.1 * (col0.2.1 * col2.2.2 - col2.2.1 * col0.2.2)
    + col2.1 * (col0.2.1 * col1.2.2 - col1.2.1 * col0.2.2)

/-- **Theorem 1 (Universal Cubic Doubling-Square Identity):**
    In `R[α] / (α^3 + a α + b)`, `q_α(x)^2` has vanishing `α^2`-coefficient and equals
    `(x^4 - 2 a x^2 - 8 b x + a^2) - 4 (x^3 + a x + b) α = 4 f_E(x) (x([2]P) - α)`. -/
theorem universal_cubic_doubling_square_identity (a b x : R) :
    cubicMul a b (qAlpha a x) (qAlpha a x) =
      (x ^ 4 - 2 * a * x ^ 2 - 8 * b * x + a ^ 2, -4 * (x ^ 3 + a * x + b), 0) := by
  unfold cubicMul qAlpha
  ext <;> ring

/-- **Theorem 2a (Tangent-Slope Trace Identity):**
    `Tr_{A/R}(q_α(x)) = 3 x^2 + a = f_E'(x)`. -/
theorem cubic_kummer_trace_identity (a b x : R) :
    cubicTrace a b (qAlpha a x) = 3 * x ^ 2 + a := by
  unfold cubicTrace cubicMul qAlpha
  ring

/-- **Theorem 2b (Exact 4-Division Norm Identity):**
    `Norm_{A/R}(q_α(x)) = x^6 + 5 a x^4 + 20 b x^3 - 5 a^2 x^2 - 4 a b x - a^3 - 8 b^2 = ψ_4/(4y)`. -/
theorem cubic_kummer_4division_norm_identity (a b x : R) :
    cubicNorm a b (qAlpha a x) =
      x ^ 6 + 5 * a * x ^ 4 + 20 * b * x ^ 3 - 5 * a ^ 2 * x ^ 2 - 4 * a * b * x - a ^ 3 - 8 * b ^ 2 := by
  unfold cubicNorm cubicMul qAlpha
  ring

/-- **Theorem 2c (Squared 4-Division Polynomial Factorization):**
    `8 (x^3 + a x + b) Norm_{A/R}(q_α(x))` equals the monic-scaled 4-torsion polynomial `ψ_4^{(2)}(x)`. -/
theorem eight_fE_norm_equals_divpol4 (a b x : R) :
    8 * (x ^ 3 + a * x + b) * cubicNorm a b (qAlpha a x) =
      8 * x ^ 9 + 48 * a * x ^ 7 + 168 * b * x ^ 6 + 168 * a * b * x ^ 4
        + (-48 * a ^ 3 + 96 * b ^ 2) * x ^ 3 - 72 * a ^ 2 * b * x ^ 2
        + (-8 * a ^ 4 - 96 * a * b ^ 2) * x + (-8 * a ^ 3 * b - 64 * b ^ 3) := by
  rw [cubic_kummer_4division_norm_identity]
  ring

/-- **Theorem 3 (Explicit Prime-Order 2-Descent Triviality):**
    If `Q = (x_Q, y_Q)` lies on `y^2 = x^3 + a x + b` and `[2]Q = P` has abscissa `x_P`
    satisfying `4 y_Q^2 x_P = x_Q^4 - 2 a x_Q^2 - 8 b x_Q + a^2`, then in `R[α]/(α^3 + a α + b)`:
    `((2 y_Q)^2 * x_P, -(2 y_Q)^2, 0) = q_α(x_Q)^2`. -/
theorem prime_order_cubic_2descent_square_triviality
    (a b xQ yQ xP : R)
    (hcurve : yQ ^ 2 = xQ ^ 3 + a * xQ + b)
    (hdbl : 4 * yQ ^ 2 * xP = xQ ^ 4 - 2 * a * xQ ^ 2 - 8 * b * xQ + a ^ 2) :
    cubicMul a b (qAlpha a xQ) (qAlpha a xQ) =
      ((2 * yQ) ^ 2 * xP, -((2 * yQ) ^ 2), 0) := by
  rw [universal_cubic_doubling_square_identity]
  ext
  · dsimp; linear_combination -hdbl
  · dsimp; linear_combination 4 * hcurve
  · rfl

end CommutativeRing

#print axioms universal_cubic_doubling_square_identity
#print axioms cubic_kummer_trace_identity
#print axioms cubic_kummer_4division_norm_identity
#print axioms eight_fE_norm_equals_divpol4
#print axioms prime_order_cubic_2descent_square_triviality

end P256CMSmoothness.CubicKummerDescent
