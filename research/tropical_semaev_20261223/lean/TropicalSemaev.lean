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

/-- The six shift exponents in `G_2`. -/
inductive ShiftNode where
  | N00 | N10 | N20 | N01 | N02 | N11
  deriving DecidableEq

open ShiftNode

def shiftPair : ShiftNode → Nat × Nat
  | N00 => (0, 0)
  | N10 => (1, 0)
  | N20 => (2, 0)
  | N01 => (0, 1)
  | N02 => (0, 2)
  | N11 => (1, 1)

def shiftOfPair : Nat × Nat → Option ShiftNode
  | (0, 0) => some N00
  | (1, 0) => some N10
  | (2, 0) => some N20
  | (0, 1) => some N01
  | (0, 2) => some N02
  | (1, 1) => some N11
  | _ => none

def shiftMidpoint (a c : ShiftNode) : Option ShiftNode :=
  let (x, y) := (shiftPair a, shiftPair c)
  shiftOfPair ((x.1 + y.1) / 2, (x.2 + y.2) / 2)

def HasMidpointHole (selected : ShiftNode → Bool) : Prop :=
  ∃ a c b, selected a = true ∧ selected c = true ∧
    shiftMidpoint a c = some b ∧ selected b = false

/-- Under the selector's proved axis-pair equalities and retained origin, every
    midpoint hole forces exactly the null selection. Changing targets cannot
    evade this finite structural conclusion. -/
theorem midpoint_hole_forces_null (selected : ShiftNode → Bool)
    (h00 : selected N00 = true)
    (hx : selected N10 = selected N20)
    (hy : selected N01 = selected N02)
    (hole : HasMidpointHole selected) :
    selected N00 = true ∧ selected N10 = true ∧ selected N20 = true ∧
      selected N01 = true ∧ selected N02 = true ∧ selected N11 = false := by
  rcases hole with ⟨a, c, b, ha, hc, hmid, hb⟩
  cases a <;> cases c <;> cases b <;>
    simp_all [shiftMidpoint, shiftPair, shiftOfPair]

#print axioms midpoint_hole_forces_null

end TropicalSemaev
