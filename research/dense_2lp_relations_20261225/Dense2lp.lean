import Mathlib.Tactic.Ring

variable {R : Type*} [CommRing R]

theorem dense2lp_even_cycle_cancel
    (r0 r1 r2 r3 h0 h1 h2 h3 : R)
    (e0 : r0 = h0 + h1)
    (e1 : r1 = h1 + h2)
    (e2 : r2 = h2 + h3)
    (e3 : r3 = h3 + h0) :
    r0 - r1 + r2 - r3 = 0 := by
  rw [e0, e1, e2, e3]
  ring

theorem dense2lp_odd_cycle_anchor
    (r0 r1 r2 h0 h1 h2 : R)
    (e0 : r0 = h0 + h1)
    (e1 : r1 = h1 + h2)
    (e2 : r2 = h2 + h0) :
    2 * h0 = r0 - r1 + r2 := by
  rw [e0, e1, e2]
  ring

#print axioms dense2lp_even_cycle_cancel
#print axioms dense2lp_odd_cycle_anchor
