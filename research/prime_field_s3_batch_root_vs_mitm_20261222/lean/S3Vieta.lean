/-
  S3Vieta.lean — Core Lean 4 (zero external dependencies, 0 sorry)
  Formalizes Semaev's third summation polynomial S_3(x_1, x_2, x_3) on a
  short Weierstrass curve y^2 = x^3 + a*x + b over Int (characteristic != 2,3
  cleared-denominator polynomial identities):
    - Total S_3-symmetry of S_3(x_1, x_2, x_3)
    - Quadratic decomposition S_3(x_1, x_2, x_3) = A*x_3^2 + B*x_3 + C
    - Discriminant identity B^2 - 4*A*C = 16*(x_1^3 + a*x_1 + b)*(x_2^3 + a*x_2 + b)
    - Cleared-denominator Vieta sum, difference, and product identities for x(P_1 ± P_2)
    - Exact root factorization identity
-/

namespace S3Vieta

/-- Semaev's third summation polynomial `S_3(x₁, x₂, x₃)` for `y² = x³ + a·x + b`. -/
def s3 (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) ^ 2 * x3 ^ 2
    - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
    + ((x1 * x2 - a) ^ 2 - 4 * b * (x1 + x2))

/-- Leading quadratic coefficient `A(x₁, x₂)` of `S_3(x₁, x₂, X)`. -/
def s3A (x1 x2 : Int) : Int :=
  (x1 - x2) ^ 2

/-- Linear quadratic coefficient `B(x₁, x₂)` of `S_3(x₁, x₂, X)`. -/
def s3B (a b x1 x2 : Int) : Int :=
  -2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)

/-- Constant quadratic coefficient `C(x₁, x₂)` of `S_3(x₁, x₂, X)`. -/
def s3C (a b x1 x2 : Int) : Int :=
  (x1 * x2 - a) ^ 2 - 4 * b * (x1 + x2)

/-- Cleared-denominator numerator of `x(P₁ + P₂)`:
    `(x₁ - x₂)² · x(P₁ + P₂) = (y₂ - y₁)² - (x₁ + x₂)·(x₁ - x₂)²`. -/
def xPlusNum (x1 y1 x2 y2 : Int) : Int :=
  (y2 - y1) ^ 2 - (x1 + x2) * (x1 - x2) ^ 2

/-- Cleared-denominator numerator of `x(P₁ - P₂)`:
    `(x₁ - x₂)² · x(P₁ - P₂) = (-y₂ - y₁)² - (x₁ + x₂)·(x₁ - x₂)²`. -/
def xMinusNum (x1 y1 x2 y2 : Int) : Int :=
  (-y2 - y1) ^ 2 - (x1 + x2) * (x1 - x2) ^ 2

/-- Quadratic decomposition of `S_3` in `x₃`. -/
theorem s3_quad_decomp (a b x1 x2 x3 : Int) :
    s3 a b x1 x2 x3 = s3A x1 x2 * x3 ^ 2 + s3B a b x1 x2 * x3 + s3C a b x1 x2 := by
  unfold s3 s3A s3B s3C
  grind

/-- Symmetry of `S_3` under swapping `x₁` and `x₂`. -/
theorem s3_symm_12 (a b x1 x2 x3 : Int) :
    s3 a b x1 x2 x3 = s3 a b x2 x1 x3 := by
  unfold s3
  grind

/-- Symmetry of `S_3` under swapping `x₂` and `x₃`. -/
theorem s3_symm_23 (a b x1 x2 x3 : Int) :
    s3 a b x1 x2 x3 = s3 a b x1 x3 x2 := by
  unfold s3
  grind

/-- Symmetry of `S_3` under swapping `x₁` and `x₃`. -/
theorem s3_symm_13 (a b x1 x2 x3 : Int) :
    s3 a b x1 x2 x3 = s3 a b x3 x2 x1 := by
  rw [s3_symm_12, s3_symm_23, s3_symm_12]

/-- Discriminant identity for `S_3(x₁, x₂, X)` viewed as a quadratic in `X`. -/
theorem s3_discriminant (a b x1 x2 : Int) :
    s3B a b x1 x2 ^ 2 - 4 * s3A x1 x2 * s3C a b x1 x2
      = 16 * (x1 ^ 3 + a * x1 + b) * (x2 ^ 3 + a * x2 + b) := by
  unfold s3A s3B s3C
  grind

/-- On-curve discriminant identity: `B² - 4AC = 16 · y₁² · y₂²`. -/
theorem s3_discriminant_on_curve (a b x1 y1 x2 y2 : Int)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b) :
    s3B a b x1 x2 ^ 2 - 4 * s3A x1 x2 * s3C a b x1 x2 = 16 * y1 ^ 2 * y2 ^ 2 := by
  rw [s3_discriminant, ← h1, ← h2]

/-- Cleared-denominator Vieta sum identity for `x(P₁ + P₂)` and `x(P₁ - P₂)`. -/
theorem s3_vieta_sum_cleared (a b x1 y1 x2 y2 : Int)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b) :
    xPlusNum x1 y1 x2 y2 + xMinusNum x1 y1 x2 y2 = - s3B a b x1 x2 := by
  unfold xPlusNum xMinusNum s3B
  have hsum : y1 ^ 2 + y2 ^ 2 = (x1 ^ 3 + a * x1 + b) + (x2 ^ 3 + a * x2 + b) := by
    rw [h1, h2]
  grind

/-- Cleared-denominator difference identity:
    `(x₁ - x₂)² · (x(P₁ + P₂) - x(P₁ - P₂)) = -4 · y₁ · y₂`. -/
theorem s3_vieta_diff_cleared (x1 y1 x2 y2 : Int) :
    xPlusNum x1 y1 x2 y2 - xMinusNum x1 y1 x2 y2 = -4 * y1 * y2 := by
  unfold xPlusNum xMinusNum
  grind

/-- Cleared-denominator Vieta product identity:
    `xPlusNum · xMinusNum = A(x₁, x₂) · C(x₁, x₂)`. -/
theorem s3_vieta_prod_cleared (a b x1 y1 x2 y2 : Int)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b) :
    xPlusNum x1 y1 x2 y2 * xMinusNum x1 y1 x2 y2 = s3A x1 x2 * s3C a b x1 x2 := by
  have hs := s3_vieta_sum_cleared a b x1 y1 x2 y2 h1 h2
  have hd := s3_vieta_diff_cleared x1 y1 x2 y2
  have hdisc := s3_discriminant_on_curve a b x1 y1 x2 y2 h1 h2
  grind

/-- Exact cleared-denominator factorization of `S_3(x₁, x₂, X)` over the curve:
    `A · S_3(x₁, x₂, x₃) = (A·x₃ - xPlusNum) · (A·x₃ - xMinusNum)`. -/
theorem s3_root_factorization (a b x1 y1 x2 y2 x3 : Int)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b) :
    s3A x1 x2 * s3 a b x1 x2 x3
      = (s3A x1 x2 * x3 - xPlusNum x1 y1 x2 y2)
        * (s3A x1 x2 * x3 - xMinusNum x1 y1 x2 y2) := by
  have hq := s3_quad_decomp a b x1 x2 x3
  have hs := s3_vieta_sum_cleared a b x1 y1 x2 y2 h1 h2
  have hp := s3_vieta_prod_cleared a b x1 y1 x2 y2 h1 h2
  rw [hq]
  grind

/-- Vanishing at `x(P₁ + P₂)` (cleared denominator): `S_3` vanishes when `A·x₃ = xPlusNum`. -/
theorem s3_vanishes_at_plus (a b x1 y1 x2 y2 x3 : Int)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b)
    (hA : s3A x1 x2 ≠ 0)
    (hx : s3A x1 x2 * x3 = xPlusNum x1 y1 x2 y2) :
    s3 a b x1 x2 x3 = 0 := by
  have hf := s3_root_factorization a b x1 y1 x2 y2 x3 h1 h2
  rw [hx] at hf
  have hz : s3A x1 x2 * s3 a b x1 x2 x3 = 0 := by grind
  exact (Int.mul_eq_zero.mp hz).resolve_left hA

/-- Vanishing at `x(P₁ - P₂)` (cleared denominator): `S_3` vanishes when `A·x₃ = xMinusNum`. -/
theorem s3_vanishes_at_minus (a b x1 y1 x2 y2 x3 : Int)
    (h1 : y1 ^ 2 = x1 ^ 3 + a * x1 + b)
    (h2 : y2 ^ 2 = x2 ^ 3 + a * x2 + b)
    (hA : s3A x1 x2 ≠ 0)
    (hx : s3A x1 x2 * x3 = xMinusNum x1 y1 x2 y2) :
    s3 a b x1 x2 x3 = 0 := by
  have hf := s3_root_factorization a b x1 y1 x2 y2 x3 h1 h2
  rw [hx] at hf
  have hz : s3A x1 x2 * s3 a b x1 x2 x3 = 0 := by grind
  exact (Int.mul_eq_zero.mp hz).resolve_left hA

#print axioms s3_quad_decomp
#print axioms s3_symm_12
#print axioms s3_symm_23
#print axioms s3_symm_13
#print axioms s3_discriminant
#print axioms s3_discriminant_on_curve
#print axioms s3_vieta_sum_cleared
#print axioms s3_vieta_diff_cleared
#print axioms s3_vieta_prod_cleared
#print axioms s3_root_factorization
#print axioms s3_vanishes_at_plus
#print axioms s3_vanishes_at_minus

end S3Vieta
