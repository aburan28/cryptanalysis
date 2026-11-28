import Mathlib.Algebra.Group.Defs
import Mathlib.Tactic.Abel

/-! Soundness of the 3+1 witness orientation used by `full.rs`.
An exact x key supplies the separate premise that a matched point is either
the stored triple or its negation. This theorem covers the group-law and sign
reconstruction once that premise and the outer subtraction are established.
It does not model hash collisions, Rust indexing, cancellation filtering,
certificate verification, coverage, or elapsed time. -/

namespace ThreeOneWitness

variable {G : Type*} [AddCommGroup G]

def signed (negative : Bool) (point : G) : G :=
  if negative then -point else point

theorem reflect_three (p q r : G) (sj sk flip : Bool) :
    signed flip (p + signed sj q + signed sk r) =
      signed flip p + signed (sj.xor flip) q + signed (sk.xor flip) r := by
  cases sj <;> cases sk <;> cases flip <;> simp [signed, Bool.xor] <;> abel

theorem reconstruct (p q r outer residual target : G)
    (sj sk sl flip : Bool)
    (hres : residual = signed flip (p + signed sj q + signed sk r))
    (htarget : target = residual + signed sl outer) :
    target = signed flip p + signed (sj.xor flip) q +
      signed (sk.xor flip) r + signed sl outer := by
  calc
    target = residual + signed sl outer := htarget
    _ = signed flip (p + signed sj q + signed sk r) + signed sl outer := by rw [hres]
    _ = signed flip p + signed (sj.xor flip) q +
          signed (sk.xor flip) r + signed sl outer := by rw [reflect_three]

theorem x_orbit_witness (p q r outer residual target : G)
    (sj sk sl : Bool)
    (horbit : residual = p + signed sj q + signed sk r ∨
      residual = -(p + signed sj q + signed sk r))
    (htarget : target = residual + signed sl outer) :
    ∃ flip : Bool, target = signed flip p + signed (sj.xor flip) q +
      signed (sk.xor flip) r + signed sl outer := by
  rcases horbit with h | h
  · refine ⟨false, reconstruct p q r outer residual target sj sk sl false ?_ htarget⟩
    simpa [signed] using h
  · refine ⟨true, reconstruct p q r outer residual target sj sk sl true ?_ htarget⟩
    simpa [signed] using h

end ThreeOneWitness
