import Mathlib.Algebra.Module.NatInt
import Mathlib.Tactic.Ring

namespace Zhang.BinaryNet

/-- An odd natural annihilator kills every element of exponent two. -/
theorem odd_annihilator_exponent_two {G : Type*} [AddCommGroup G]
    (m : ℕ) (hm : Odd m) (x : G) (hx : x + x = 0)
    (hmx : (m : ℕ) • x = 0) : x = 0 := by
  obtain ⟨k, rfl⟩ := hm
  have htwo : (2 : ℕ) • x = 0 := by
    rw [two_nsmul]
    exact hx
  have hmul : ∀ k : ℕ, (2 * k : ℕ) • x = 0 := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [mul_add, mul_one, add_nsmul, ih, htwo, zero_add]
  have hdecomp : (2 * k + 1 : ℕ) • x = x := by
    rw [add_nsmul, hmul, one_nsmul, zero_add]
  rw [hdecomp] at hmx
  exact hmx

end Zhang.BinaryNet
