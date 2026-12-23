namespace TropicalSemaev

open Lean.Grind

/-- Pointwise root preservation for the implemented shift construction.
    Every extra generator is assumed to be a multiple of the unshifted
    polynomial value `f`; this is the exact algebraic hypothesis used by
    the Rust construction. -/
theorem shift_system_root_preservation {R : Type u} [CommRing R]
    (f mz mw : R) (shifts : List R)
    (h : ∀ g ∈ shifts, ∃ q : R, g = q * f) :
    (∀ g ∈ f :: mz :: mw :: shifts, g = 0) ↔ f = 0 ∧ mz = 0 ∧ mw = 0 := by
  constructor
  · intro hall
    exact ⟨hall f (by simp), hall mz (by simp), hall mw (by simp)⟩
  · rintro ⟨hf, hmz, hmw⟩ g hg
    simp only [List.mem_cons] at hg
    rcases hg with rfl | rfl | rfl | hg
    · exact hf
    · exact hmz
    · exact hmw
    · obtain ⟨q, rfl⟩ := h g hg
      rw [hf]
      grind

#print axioms shift_system_root_preservation

end TropicalSemaev
