import Mathlib

namespace QuasilinearRelations

variable {R : Type*} [CommRing R]

 theorem s3_discriminant_factor (x₁ x₂ a b : R) :
    (-2 * ((x₁ + x₂) * (x₁ * x₂ + a) + 2 * b)) ^ 2 -
        4 * (x₁ - x₂) ^ 2 * ((x₁ * x₂ - a) ^ 2 - 4 * b * (x₁ + x₂)) =
      16 * (x₁ ^ 3 + a * x₁ + b) * (x₂ ^ 3 + a * x₂ + b) := by
  ring

theorem s3_on_curve_root (x₁ x₂ a b y₁ y₂ : R)
    (h₁ : y₁ ^ 2 = x₁ ^ 3 + a * x₁ + b)
    (h₂ : y₂ ^ 2 = x₂ ^ 3 + a * x₂ + b) :
    (4 * y₁ * y₂) ^ 2 =
      (-2 * ((x₁ + x₂) * (x₁ * x₂ + a) + 2 * b)) ^ 2 -
        4 * (x₁ - x₂) ^ 2 * ((x₁ * x₂ - a) ^ 2 - 4 * b * (x₁ + x₂)) := by
  rw [s3_discriminant_factor, ← h₁, ← h₂]
  ring

#print axioms s3_discriminant_factor
#print axioms s3_on_curve_root

end QuasilinearRelations
