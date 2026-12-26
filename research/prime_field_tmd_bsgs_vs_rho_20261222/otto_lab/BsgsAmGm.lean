/-
  BsgsAmGm.lean — Zero-dependency core Lean 4 (v4.34.1) formalization of the
  AM-GM optimality of balanced Baby-Step Giant-Step (BSGS).

  We avoid Mathlib/Real by stating exact scaled integer identities over `Nat`:
  for positive memory budget `M` and group order `n`, the total worst-case BSGS
  cost is `T(M) = M + n / M = (M^2 + n) / M`. Comparing `(T(M))^2` with the
  balanced floor `(2 * sqrt(n))^2 = 4 * n` clears denominators to the exact
  algebraic inequality:
      4 * M^2 * n ≤ (M^2 + n)^2
  with equality if and only if `M^2 = n`.

  No `sorry`, no custom axioms (standard axioms only).
-/

namespace BsgsAmGm

/-- Core polynomial identity: `(2*b + d)^2 = 4*b*(b + d) + d^2`. -/
private theorem sq_identity (b d : Nat) :
    ((b + d) + b) ^ 2 = 4 * (b + d) * b + d ^ 2 := by
  have h1 : (b + d) + b = 2 * b + d := by omega
  rw [h1]
  simp only [Nat.pow_two, Nat.add_mul, Nat.mul_add]
  have e1 : 2 * b * (2 * b) = 4 * (b * b) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm b 2 b, ← Nat.mul_assoc]
  have e2 : 2 * b * d = 2 * (b * d) := by
    rw [Nat.mul_assoc]
  have e3 : d * (2 * b) = 2 * (b * d) := by
    rw [Nat.mul_left_comm, Nat.mul_comm d b]
  have e4 : 4 * b * b = 4 * (b * b) := by
    rw [Nat.mul_assoc]
  have e5 : 4 * d * b = 4 * (b * d) := by
    rw [Nat.mul_assoc, Nat.mul_comm d b]
  rw [e1, e2, e3, e4, e5]
  omega

/-- Squared gap between BSGS cost `M + n/M` and the balanced floor `2 * sqrt(n)`,
    cleared of denominators: `(M^2 + n)^2 = 4 * M^2 * n + (M^2 - n)^2`. -/
theorem am_gm_gap_nat_le (M n : Nat) (h : n ≤ M * M) :
    (M * M + n) ^ 2 = 4 * (M * M) * n + (M * M - n) ^ 2 := by
  have hx : M * M = n + (M * M - n) := (Nat.add_sub_of_le h).symm
  rw [hx, Nat.add_sub_cancel_left]
  exact sq_identity n (M * M - n)

/-- Symmetric gap identity when `M^2 ≤ n`. -/
theorem am_gm_gap_nat_ge (M n : Nat) (h : M * M ≤ n) :
    (M * M + n) ^ 2 = 4 * (M * M) * n + (n - M * M) ^ 2 := by
  have hn : n = M * M + (n - M * M) := (Nat.add_sub_of_le h).symm
  rw [hn, Nat.add_comm (M * M) (M * M + (n - M * M)), Nat.mul_comm (4 * (M * M)) (M * M + (n - M * M))]
  have hc : 4 * (M * M) * (M * M + (n - M * M)) = 4 * (M * M + (n - M * M)) * (M * M) := by
    rw [Nat.mul_assoc, Nat.mul_comm (M * M), ← Nat.mul_assoc]
  rw [show (M * M + (n - M * M)) * (4 * (M * M)) = 4 * (M * M + (n - M * M)) * (M * M) from by
    rw [Nat.mul_comm, hc]]
  rw [Nat.add_sub_cancel_left]
  exact sq_identity (M * M) (n - M * M)

/-- AM-GM optimality of balanced BSGS (cleared of denominators):
    `(M + n/M)^2 ≥ 4 * n`, i.e., `4 * M^2 * n ≤ (M^2 + n)^2` for all `M, n : Nat`. -/
theorem am_gm_bsgs (M n : Nat) :
    4 * (M * M) * n ≤ (M * M + n) ^ 2 := by
  by_cases h : n ≤ M * M
  · rw [am_gm_gap_nat_le M n h]
    exact Nat.le_add_right _ _
  · have hle : M * M ≤ n := Nat.le_of_not_le h
    rw [am_gm_gap_nat_ge M n hle]
    exact Nat.le_add_right _ _

private theorem sq_eq_zero {d : Nat} (h : d ^ 2 = 0) : d = 0 := by
  cases d with
  | zero => rfl
  | succ k =>
    rw [Nat.pow_two] at h
    have : 0 < (k + 1) * (k + 1) := Nat.mul_pos (Nat.succ_pos k) (Nat.succ_pos k)
    omega

/-- Equality characterization for balanced BSGS:
    `(M^2 + n)^2 = 4 * M^2 * n ↔ M^2 = n`. -/
theorem am_gm_eq_iff (M n : Nat) :
    (M * M + n) ^ 2 = 4 * (M * M) * n ↔ M * M = n := by
  constructor
  · intro heq
    by_cases h : n ≤ M * M
    · have hgap := am_gm_gap_nat_le M n h
      have hsq : (M * M - n) ^ 2 = 0 := by omega
      have hd : M * M - n = 0 := sq_eq_zero hsq
      omega
    · have hle : M * M ≤ n := Nat.le_of_not_le h
      have hgap := am_gm_gap_nat_ge M n hle
      have hsq : (n - M * M) ^ 2 = 0 := by omega
      have hd : n - M * M = 0 := sq_eq_zero hsq
      omega
  · intro h
    have hgap := am_gm_gap_nat_le M (M * M) (Nat.le_refl _)
    simp only [Nat.sub_self, Nat.pow_two, Nat.zero_mul, Nat.add_zero] at hgap
    rw [← h]
    simpa [Nat.pow_two] using hgap

/-- Any imbalanced memory budget `M^2 ≠ n` pays strictly more than the balanced
    AM-GM optimum `2 * sqrt(n)`. -/
theorem imbalanced_strictly_worse (M n : Nat) (hne : M * M ≠ n) :
    4 * (M * M) * n < (M * M + n) ^ 2 := by
  have hle := am_gm_bsgs M n
  have hne_sq : (M * M + n) ^ 2 ≠ 4 * (M * M) * n := by
    intro heq
    exact hne ((am_gm_eq_iff M n).mp heq)
  omega

/-- Sub-quarter memory budget (`M ≤ sqrt(n)/4`, i.e., `16 * M^2 ≤ n` with `M > 0`)
    is strictly suboptimal compared to balanced BSGS. -/
theorem sub_quarter_strictly_suboptimal (M n : Nat) (hM : 0 < M) (hsub : 16 * (M * M) ≤ n) :
    4 * (M * M) * n < (M * M + n) ^ 2 := by
  have hpos : 0 < M * M := Nat.mul_pos hM hM
  have hne : M * M ≠ n := by omega
  exact imbalanced_strictly_worse M n hne

/-- Average-case BSGS tradeoff floor: `(M + n / (2M))^2 ≥ 2 * n`,
    cleared of denominators as `8 * M^2 * n ≤ (2 * M^2 + n)^2`. -/
theorem am_gm_bsgs_avg (M n : Nat) :
    8 * (M * M) * n ≤ (2 * (M * M) + n) ^ 2 := by
  have h : 4 * (2 * (M * M)) * n ≤ (2 * (M * M) + n) ^ 2 := by
    by_cases hle : n ≤ 2 * (M * M)
    · have ha : 2 * (M * M) = n + (2 * (M * M) - n) := (Nat.add_sub_of_le hle).symm
      rw [ha, sq_identity n (2 * (M * M) - n)]
      exact Nat.le_add_right _ _
    · have hge : 2 * (M * M) ≤ n := Nat.le_of_not_le hle
      have hb : n = 2 * (M * M) + (n - 2 * (M * M)) := (Nat.add_sub_of_le hge).symm
      rw [hb, Nat.add_comm (2 * (M * M)) (2 * (M * M) + (n - 2 * (M * M)))]
      have hc : 4 * (2 * (M * M)) * (2 * (M * M) + (n - 2 * (M * M))) =
          4 * (2 * (M * M) + (n - 2 * (M * M))) * (2 * (M * M)) := by
        rw [Nat.mul_assoc, Nat.mul_comm (2 * (M * M)), ← Nat.mul_assoc]
      rw [hc, sq_identity (2 * (M * M)) (n - 2 * (M * M))]
      exact Nat.le_add_right _ _
  have hcoeff : 8 * (M * M) * n = 4 * (2 * (M * M)) * n := by
    rw [← Nat.mul_assoc 4 2 (M * M)]
  rw [hcoeff]
  exact h

#print axioms am_gm_bsgs
#print axioms am_gm_eq_iff
#print axioms imbalanced_strictly_worse
#print axioms sub_quarter_strictly_suboptimal
#print axioms am_gm_bsgs_avg

end BsgsAmGm
