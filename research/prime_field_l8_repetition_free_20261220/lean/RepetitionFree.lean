/-!
# Repetition-Free Smooth Set Counting Bounds (`L8-REP-FREE-20261220`)

Core Lean 4 formalization (zero external dependencies, `0 sorry`, standard axioms only)
of the exact repeated-index `m`-tuple counting identities and upper bounds for `m = 3`
and `m = 4`:
- `m = 3`: `B^3 - B*(B-1)*(B-2) = 3*B^2 - 2*B <= 3*B^2`
- `m = 4`: `B^4 - B*(B-1)*(B-2)*(B-3) = 6*B^3 - 11*B^2 + 6*B <= 6*B^3`
-/

namespace RepetitionFree

/-- Exact identity for repeated-index 3-tuples over a factor base of size `B >= 2`. -/
theorem repeated_tuples_3_eq (B : Nat) (hB : 2 ≤ B) :
    B ^ 3 - B * (B - 1) * (B - 2) = 3 * B ^ 2 - 2 * B := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hB
  -- Replace B = 2 + k and verify by polynomial normalization in Nat
  have h1 : 2 + k - 1 = 1 + k := by omega
  have h2 : 2 + k - 2 = k := by omega
  rw [h1, h2]
  have h_lhs : (2 + k) ^ 3 = (2 + k) * (1 + k) * k + (3 * (2 + k) ^ 2 - 2 * (2 + k)) := by
    have h_sub : 2 * (2 + k) ≤ 3 * (2 + k) ^ 2 := by
      have : (2 + k) ^ 2 = (2 + k) * (2 + k) := by rw [Nat.pow_two]
      rw [this]
      have : 2 ≤ 3 * (2 + k) := by omega
      calc 2 * (2 + k) = (2 + k) * 2 := Nat.mul_comm _ _
        _ ≤ (2 + k) * (3 * (2 + k)) := Nat.mul_le_mul_left _ this
        _ = 3 * ((2 + k) * (2 + k)) := by
            rw [← Nat.mul_assoc, Nat.mul_comm (2 + k) 3, Nat.mul_assoc]
    have h_eq :
        (2 + k) ^ 3 + 2 * (2 + k) = (2 + k) * (1 + k) * k + 3 * (2 + k) ^ 2 := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      grind
    omega
  omega

/-- Upper bound on repeated-index 3-tuples: `B^3 - B*(B-1)*(B-2) <= 3*B^2` for all `B`. -/
theorem repeated_tuples_3_le (B : Nat) :
    B ^ 3 - B * (B - 1) * (B - 2) ≤ 3 * B ^ 2 := by
  by_cases hB : 2 ≤ B
  · rw [repeated_tuples_3_eq B hB]
    exact Nat.sub_le (3 * B ^ 2) (2 * B)
  · have : B = 0 ∨ B = 1 := by omega
    rcases this with rfl | rfl <;> decide

/-- Exact identity for repeated-index 4-tuples over a factor base of size `B >= 3`. -/
theorem repeated_tuples_4_eq (B : Nat) (hB : 3 ≤ B) :
    B ^ 4 - B * (B - 1) * (B - 2) * (B - 3) = 6 * B ^ 3 - 11 * B ^ 2 + 6 * B := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hB
  have h1 : 3 + k - 1 = 2 + k := by omega
  have h2 : 3 + k - 2 = 1 + k := by omega
  have h3 : 3 + k - 3 = k := by omega
  rw [h1, h2, h3]
  have h_sub : 11 * (3 + k) ^ 2 ≤ 6 * (3 + k) ^ 3 := by
    have h_pow3 : (3 + k) ^ 3 = (3 + k) ^ 2 * (3 + k) := by rw [Nat.pow_succ]
    rw [h_pow3]
    have h_cmp : 11 ≤ 6 * (3 + k) := by omega
    calc 11 * (3 + k) ^ 2 = (3 + k) ^ 2 * 11 := Nat.mul_comm _ _
      _ ≤ (3 + k) ^ 2 * (6 * (3 + k)) := Nat.mul_le_mul_left _ h_cmp
      _ = 6 * ((3 + k) ^ 2 * (3 + k)) := by
          rw [← Nat.mul_assoc, Nat.mul_comm ((3 + k) ^ 2) 6, Nat.mul_assoc]
  have h_eq :
      (3 + k) ^ 4 + 11 * (3 + k) ^ 2 =
        (3 + k) * (2 + k) * (1 + k) * k + 6 * (3 + k) ^ 3 + 6 * (3 + k) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    grind
  omega

/-- Upper bound on repeated-index 4-tuples: `B^4 - B*(B-1)*(B-2)*(B-3) <= 6*B^3` for all `B`. -/
theorem repeated_tuples_4_le (B : Nat) :
    B ^ 4 - B * (B - 1) * (B - 2) * (B - 3) ≤ 6 * B ^ 3 := by
  by_cases hB : 3 ≤ B
  · rw [repeated_tuples_4_eq B hB]
    -- Need 6*B^3 - 11*B^2 + 6*B <= 6*B^3, which follows from 6*B <= 11*B^2 for B >= 3.
    have h1 : 6 * B ≤ 11 * B ^ 2 := by
      have h_pow2 : B ^ 2 = B * B := by rw [Nat.pow_two]
      rw [h_pow2]
      have : 6 ≤ 11 * B := by omega
      calc 6 * B = B * 6 := Nat.mul_comm _ _
        _ ≤ B * (11 * B) := Nat.mul_le_mul_left _ this
        _ = 11 * (B * B) := by rw [← Nat.mul_assoc, Nat.mul_comm B 11, Nat.mul_assoc]
    have h2 : 11 * B ^ 2 ≤ 6 * B ^ 3 := by
      have h_pow3 : B ^ 3 = B ^ 2 * B := by rw [Nat.pow_succ]
      rw [h_pow3]
      have : 11 ≤ 6 * B := by omega
      calc 11 * B ^ 2 = B ^ 2 * 11 := Nat.mul_comm _ _
        _ ≤ B ^ 2 * (6 * B) := Nat.mul_le_mul_left _ this
        _ = 6 * (B ^ 2 * B) := by rw [← Nat.mul_assoc, Nat.mul_comm (B ^ 2) 6, Nat.mul_assoc]
    omega
  · have : B = 0 ∨ B = 1 ∨ B = 2 := by omega
    rcases this with rfl | rfl | rfl <;> decide

/-- General image cardinality bound: a subset of a finite list of repeated tuples has
    size at most the count of repeated tuples (`<= 3*B^2` for `m=3`, `<= 6*B^3` for `m=4`). -/
theorem smooth_diff_bound_3 (B diff_size repeated_count : Nat)
    (h_img : diff_size ≤ repeated_count)
    (h_rep : repeated_count ≤ B ^ 3 - B * (B - 1) * (B - 2)) :
    diff_size ≤ 3 * B ^ 2 :=
  Nat.le_trans h_img (Nat.le_trans h_rep (repeated_tuples_3_le B))

theorem smooth_diff_bound_4 (B diff_size repeated_count : Nat)
    (h_img : diff_size ≤ repeated_count)
    (h_rep : repeated_count ≤ B ^ 4 - B * (B - 1) * (B - 2) * (B - 3)) :
    diff_size ≤ 6 * B ^ 3 :=
  Nat.le_trans h_img (Nat.le_trans h_rep (repeated_tuples_4_le B))

#print axioms repeated_tuples_3_eq
#print axioms repeated_tuples_3_le
#print axioms repeated_tuples_4_eq
#print axioms repeated_tuples_4_le
#print axioms smooth_diff_bound_3
#print axioms smooth_diff_bound_4

end RepetitionFree
