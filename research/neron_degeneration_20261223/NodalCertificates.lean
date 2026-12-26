import Mathlib

namespace NeronDegeneration

private instance : Fact (Nat.Prime 11) := ⟨by decide⟩

/-- Node-centred torus coordinate on the frozen split nodal cubic over F_11. -/
def torus (t : ZMod 11) : ZMod 11 := (t - 1) / (t + 1)

/-- Inverse slope parametrization away from the identity torus element. -/
def inverseSlope (u : ZMod 11) : ZMod 11 := (1 - 10 * u) / (1 - u)

/-- Images of O,P,2P,3P,4P in the order-five torus subgroup. -/
def image : Fin 5 → ZMod 11 := ![1, 3, 9, 5, 4]

theorem source_images :
    torus 9 = 3 ∧ torus 7 = 9 ∧ torus 4 = 5 ∧ torus 2 = 4 := by
  have inv10 : (10 : ZMod 11)⁻¹ = 10 :=
    ZMod.inv_eq_of_mul_eq_one 11 10 10 (by decide)
  have inv8 : (8 : ZMod 11)⁻¹ = 7 :=
    ZMod.inv_eq_of_mul_eq_one 11 8 7 (by decide)
  have inv5 : (5 : ZMod 11)⁻¹ = 9 :=
    ZMod.inv_eq_of_mul_eq_one 11 5 9 (by decide)
  have inv3 : (3 : ZMod 11)⁻¹ = 4 :=
    ZMod.inv_eq_of_mul_eq_one 11 3 4 (by decide)
  norm_num [torus, div_eq_mul_inv, inv10, inv8, inv5, inv3] ; decide

theorem homomorphism (i j : Fin 5) : image (i + j) = image i * image j := by
  fin_cases i <;> fin_cases j <;> decide

theorem exact_order (i : Fin 5) : image i = 1 ↔ i = 0 := by
  fin_cases i <;> decide

theorem inverse_roundtrip (u : ZMod 11) (hu : u ≠ 1) :
    torus (inverseSlope u) = u := by
  have h2 : (2 : ZMod 11) ≠ 0 := by decide
  have inv2 : (2 : ZMod 11)⁻¹ = 6 :=
    ZMod.inv_eq_of_mul_eq_one 11 2 6 (by decide)
  have h11 : (11 : ZMod 11) = 0 := ZMod.natCast_self 11
  unfold torus inverseSlope
  field_simp [hu, h2]
  rw [show 1 - 10 * u + (1 - u) = (2 : ZMod 11) by
    linear_combination (-u) * h11]
  rw [div_eq_mul_inv, inv2]
  linear_combination (-5 * u) * h11

theorem subgroup_roundtrips (i : Fin 5) :
    i = 0 ∨ torus (inverseSlope (image i)) = image i := by
  fin_cases i
  · exact Or.inl rfl
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))
  · exact Or.inr (inverse_roundtrip _ (by decide))

end NeronDegeneration

#print axioms NeronDegeneration.source_images
#print axioms NeronDegeneration.homomorphism
#print axioms NeronDegeneration.exact_order
#print axioms NeronDegeneration.inverse_roundtrip
#print axioms NeronDegeneration.subgroup_roundtrips
