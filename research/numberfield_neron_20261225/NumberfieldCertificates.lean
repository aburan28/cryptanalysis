import Mathlib

namespace NumberfieldNeron

private instance : Fact (Nat.Prime 131) := ⟨by decide⟩

/-- Node-centred torus coordinate for tangent slopes 10 and 47 over F_131. -/
def torus (t : ZMod 131) : ZMod 131 := (t - 10) / (t - 47)

/-- Inverse slope parametrization away from the identity torus element. -/
def inverseSlope (u : ZMod 131) : ZMod 131 := (10 - 47 * u) / (1 - u)

/-- Images of dP for d=0,...,12, in the order-13 torus subgroup. -/
def image : Fin 13 → ZMod 131 :=
  ![1, 113, 62, 63, 45, 107, 39, 84, 60, 99, 52, 112, 80]

/-- The two declared split-prime residue maps send sqrt(6641) to the stated roots. -/
theorem split_roots :
    (10 : ZMod 31)^2 = 6641 ∧ (22 : ZMod 131)^2 = 6641 := by decide

/-- The torus table is homomorphic on every ordered pair of section indices. -/
theorem homomorphism (i j : Fin 13) : image (i + j) = image i * image j := by
  fin_cases i <;> fin_cases j <;> decide

/-- The table is injective and its generator has exact order 13. -/
theorem exact_order (i : Fin 13) : image i = 1 ↔ i = 0 := by
  fin_cases i <;> decide

theorem generator_order : (113 : ZMod 131)^13 = 1 ∧ (113 : ZMod 131) ≠ 1 := by decide

/-- The inverse slope formula is dual to the torus coordinate away from u=1. -/
theorem inverse_roundtrip (u : ZMod 131) (hu : u ≠ 1) :
    torus (inverseSlope u) = u := by
  have h37 : (37 : ZMod 131) ≠ 0 := by decide
  have inv37 : (37 : ZMod 131)⁻¹ = 85 :=
    ZMod.inv_eq_of_mul_eq_one 131 37 85 (by decide)
  have inv_neg37 : (-37 : ZMod 131)⁻¹ = -85 := by rw [inv_neg, inv37]
  unfold torus inverseSlope
  field_simp [hu, h37]
  have numerator : 10 - 47 * u - 10 * (1 - u) = (-37 : ZMod 131) * u := by ring
  have denominator : 10 - 47 * u - 47 * (1 - u) = (-37 : ZMod 131) := by ring
  rw [numerator, denominator, div_eq_mul_inv, inv_neg37]
  have h3145 : (3145 : ZMod 131) = 1 := by decide
  linear_combination u * h3145

/-- Every nonidentity subgroup image has the certified inverse round trip. -/
theorem subgroup_roundtrips (i : Fin 13) :
    i = 0 ∨ torus (inverseSlope (image i)) = image i := by
  fin_cases i
  · exact Or.inl rfl
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))

end NumberfieldNeron

#print axioms NumberfieldNeron.split_roots
#print axioms NumberfieldNeron.homomorphism
#print axioms NumberfieldNeron.exact_order
#print axioms NumberfieldNeron.generator_order
#print axioms NumberfieldNeron.inverse_roundtrip
#print axioms NumberfieldNeron.subgroup_roundtrips
