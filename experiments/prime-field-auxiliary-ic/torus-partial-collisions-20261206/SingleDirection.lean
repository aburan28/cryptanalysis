import Mathlib.Tactic

namespace PartialWalk

/-- A one-direction walk gives each fixed anchor a transverse invariant.
After all folded anchor coefficients cancel, the remaining public
coefficients lie in the known walk direction. Its group element was
nonzero, so its only vanishing combination is trivial. -/
theorem oneDirectionCannotRecover {K : Type*} [Field K] (α β a b d : K)
    (hInvariant : β * a - α * b = 0)
    (hGroup : a + b * d = 0)
    (hJump : α + β * d ≠ 0) : a = 0 ∧ b = 0 := by
  have hz : (α + β * d) * b = 0 := by
    linear_combination β * hGroup - hInvariant
  have hb := (mul_eq_zero.mp hz).resolve_left hJump
  exact ⟨by simpa [hb] using hGroup, hb⟩

end PartialWalk

#print axioms PartialWalk.oneDirectionCannotRecover
