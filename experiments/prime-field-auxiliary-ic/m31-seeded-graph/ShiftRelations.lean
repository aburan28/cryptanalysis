import Mathlib

/-!
The group equations used by the grouped M31 factor base. These theorems
classify the pair sums algebraically. They do not prove that a Rust row was
constructed correctly or that a measured run is fast.
-/

namespace M31.ShiftRelations

variable {n : ℕ} {A : Type*} [AddCommGroup A] [Module (ZMod n) A]

/-- A translated base point gives a target-independent two-term row. -/
theorem seed_row (G P : A) (a : ZMod n) :
    P + (a • G - P) = a • G := by
  abel

/-- Opposite signs cancel the unknown seed point, leaving a known-log pair. -/
theorem opposite_pair (G P : A) (a b : ZMod n) :
    (a • G - P) - (b • G - P) = (a - b) • G := by
  rw [sub_smul]
  abel

/-- Same signs retain twice the unknown seed point. -/
theorem same_sign_pair (G P : A) (a b : ZMod n) :
    (a • G - P) + (b • G - P) = (a + b) • G - (P + P) := by
  rw [add_smul]
  abel

#print axioms seed_row
#print axioms opposite_pair
#print axioms same_sign_pair

end M31.ShiftRelations
