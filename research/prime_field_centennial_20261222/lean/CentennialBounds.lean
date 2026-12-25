/-
  CentennialBounds.lean — Core Lean 4 (v4.34.1, zero external dependencies)
  Unified lower-bound synthesis theorems for PRIME-FIELD-CENTENNIAL-20261222.
  Zero sorry, standard axioms only.
-/

namespace CentennialBounds

/-- Cross-multiplied strict rational inequality: a/b < c/d (for positive b, d). -/
def ratLt (a b c d : Nat) : Prop := a * d < c * b

/-- 1. Birthday/Pollard-rho exponent 1/2 is strictly below m=5 3-sum table build 3/5. -/
theorem rho_lt_m5_table : ratLt 1 2 3 5 := by
  unfold ratLt
  decide

/-- 2. m=5 3-sum table build exponent 3/5 is strictly below Ciani exponent 2/3. -/
theorem m5_table_lt_ciani : ratLt 3 5 2 3 := by
  unfold ratLt
  decide

/-- 3. Ciani exponent 2/3 is strictly below linear scan exponent 1/1. -/
theorem ciani_lt_linear : ratLt 2 3 1 1 := by
  unfold ratLt
  decide

/-- 4. Full strict exponent chain: 1/2 < 3/5 < 2/3 < 1. -/
theorem campaign_exponent_chain :
    ratLt 1 2 3 5 ∧ ratLt 3 5 2 3 ∧ ratLt 2 3 1 1 := by
  exact ⟨rho_lt_m5_table, m5_table_lt_ciani, ciani_lt_linear⟩

/-- 5. Transitivity witness: birthday/rho 1/2 < Ciani 2/3. -/
theorem rho_lt_ciani : ratLt 1 2 2 3 := by
  unfold ratLt
  decide

/-- 6. Transitivity witness: birthday/rho 1/2 < linear 1/1. -/
theorem rho_lt_linear : ratLt 1 2 1 1 := by
  unfold ratLt
  decide

/-- 7. secp256k1 k=2 W-threshold inequality:
    If r_num * a_k > r_den * a_1 and r_den >= r_num, then for any batch width W
    exceeding the inversion gap (r_num * a_k - r_den * a_1) * W > (r_den - r_num) * b,
    the candidate arm strictly costs more per expected solve than baseline:
    r_num * (a_k * W + b) > r_den * (a_1 * W + b). -/
theorem w_threshold_loss
    (r_num r_den a_1 a_k b W : Nat)
    (h_inv : r_num * a_k > r_den * a_1)
    (h_ratio : r_den ≥ r_num)
    (h_W : (r_num * a_k - r_den * a_1) * W > (r_den - r_num) * b) :
    r_num * (a_k * W + b) > r_den * (a_1 * W + b) := by
  have h1 : r_num * (a_k * W + b) = r_num * a_k * W + r_num * b := by
    rw [Nat.mul_add, Nat.mul_assoc]
  have h2 : r_den * (a_1 * W + b) = r_den * a_1 * W + r_den * b := by
    rw [Nat.mul_add, Nat.mul_assoc]
  rw [h1, h2]
  have h_diff_w : r_num * a_k * W = r_den * a_1 * W + (r_num * a_k - r_den * a_1) * W := by
    rw [← Nat.add_mul]
    congr 1
    exact (Nat.add_sub_of_le (Nat.le_of_lt h_inv)).symm
  have h_diff_b : r_den * b = r_num * b + (r_den - r_num) * b := by
    rw [← Nat.add_mul]
    congr 1
    exact (Nat.add_sub_of_le h_ratio).symm
  rw [h_diff_w, h_diff_b]
  omega

/-- Helper: square of any integer is nonnegative. -/
private theorem int_sq_nonneg (z : Int) : z * z ≥ 0 := by
  cases Int.le_total 0 z with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hn : -z ≥ 0 := by omega
    have heq : (-z) * (-z) = z * z := Int.neg_mul_neg z z
    rw [← heq]
    exact Int.mul_nonneg hn hn

/-- 8. Concrete secp256k1 instance at W = 256 (scaled ns/step from #3368, step ratio #3364):
    k=2 strictly loses to baseline at W=256. -/
theorem secp256k1_k2_loses_at_w256 :
    9149 * (10753 * 256 + 392000) > 10000 * (8160 * 256 + 392000) := by
  decide

/-- 9. Concrete secp256k1 instance at W = 16:
    k=2 strictly wins in the scaled model when inversion dominates. -/
theorem secp256k1_k2_wins_at_w16 :
    9149 * (10753 * 16 + 392000) < 10000 * (8160 * 16 + 392000) := by
  decide

/-- 10. Completing-the-square identity in Int:
    2 * (x^2 + y^2) = (x + y)^2 + (x - y)^2. -/
theorem completing_the_square (x y : Int) :
    2 * (x * x + y * y) = (x + y) * (x + y) + (x - y) * (x - y) := by
  have hl : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm y x]
    omega
  have hr : (x - y) * (x - y) = x * x - 2 * (x * y) + y * y := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm y x]
    omega
  rw [hl, hr]
  omega

/-- 11. Strict hybrid DP+IC penalty:
    For any split (x, y) and strictly positive factor-base lookup overhead c > 0,
    the imbalance-plus-overhead penalty (x - y)^2 + c is strictly positive. -/
theorem hybrid_penalty_strict (x y c : Int) (hc : c > 0) :
    (x - y) * (x - y) + c > 0 := by
  have hsq : (x - y) * (x - y) ≥ 0 := int_sq_nonneg (x - y)
  omega

/-- 12. AM-GM / Cauchy-Schwarz consequence of completing the square:
    (x + y)^2 >= 4 * x * y. -/
theorem sum_sq_ge_four_prod (x y : Int) :
    (x + y) * (x + y) ≥ 4 * (x * y) := by
  have hsq : (x - y) * (x - y) ≥ 0 := int_sq_nonneg (x - y)
  have hl : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm y x]
    omega
  have hr : (x - y) * (x - y) = x * x - 2 * (x * y) + y * y := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm y x]
    omega
  omega

end CentennialBounds
