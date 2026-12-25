module

public import Mathlib.Tactic.Ring

/-! Exact diagonal shift in the free module with basis 1,T,T^2. -/
@[expose] public section
namespace GridBoundary

variable {R : Type} [CommRing R]
abbrev Triple (R : Type) := R × R × R

def root (u v r : R) (x : Triple R) : Triple R :=
  (r*x.2.2, x.1-v*x.2.2, x.2.1+u*x.2.2)
def pair (u v r : R) (x : Triple R) : Triple R :=
  (v*x.1+r*x.2.1, r*x.2.2-u*x.1, x.1)
def other (u v r : R) (x : Triple R) : Triple R :=
  (u*x.1-r*x.2.2, u*x.2.1-x.1+v*x.2.2, -x.2.1)
def scale (r : R) (x : Triple R) : Triple R :=
  (r*x.1, r*x.2.1, r*x.2.2)

/-- Multiplication by T after multiplication by T²-uT+v. -/
theorem root_pair (u v r : R) (x : Triple R) :
    root u v r (pair u v r x) = scale r x := by
  ext <;> simp only [root, pair, scale] <;> ring

/-- Division is on the coefficient triple before specialization. -/
theorem exact_shift (u v r : R) (hr : Function.Injective (fun a : R => r*a))
    (x q : Triple R) :
    root u v r (pair u v r x) = scale r q ↔ q = x := by
  rw [root_pair]
  constructor
  · intro he
    apply Prod.ext
    · exact hr (congrArg Prod.fst he.symm)
    · apply Prod.ext
      · exact hr (congrArg (fun t : Triple R => t.2.1) he.symm)
      · exact hr (congrArg (fun t : Triple R => t.2.2) he.symm)
  · rintro rfl
    rfl

/-- Reordering the factors in a diagonal walk needs no characteristic bound. -/
theorem commute (u v r : R) :
    Function.Commute (other u v r) (pair u v r) := by
  intro x
  ext <;> simp only [other, pair] <;> ring

#print axioms root_pair
#print axioms exact_shift
#print axioms commute
end GridBoundary
