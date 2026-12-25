import Std

/-- Rotate an index known to lie below `2 * m` into `0 .. m`. -/
def cyclicIndex (j m : Nat) : Nat :=
  if j >= m then j - m else j

/-- The guarded subtraction is exactly modular reduction on its domain. -/
theorem cyclic_index_eq_mod (j m : Nat) (_hm : 0 < m) (hj : j < 2 * m) :
    cyclicIndex j m = j % m := by
  by_cases h : j ≥ m
  · have hjm : j - m < m := by omega
    simp [cyclicIndex, h, Nat.mod_eq_sub_mod h, Nat.mod_eq_of_lt hjm]
  · have hjm : j < m := by omega
    simp [cyclicIndex, h, Nat.mod_eq_of_lt hjm]

/-- The representative block's bounds establish the guarded subtraction domain. -/
theorem block_index_lt_two_mul (repOff start i len m : Nat)
    (hoff : repOff < m) (hstart : start < m) (hi : i < len)
    (hlen : len ≤ m - start) : repOff + start + i < 2 * m := by
  omega

#print axioms cyclic_index_eq_mod
#print axioms block_index_lt_two_mul
