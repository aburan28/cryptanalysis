/-
  Exact rational arithmetic proofs for the `(k - 2) / k` left-table exponent
  monotonicity governing `M6-4-2-VS-M5-3-2-CROSSOVER-20261222`:
    m5_asym_3_2 : k = 5  -> left exponent 3/5 = 0.600, right exponent 2/5 = 0.400
    m6_asym_4_2 : k = 6  -> left exponent 4/6 = 2/3 ≈ 0.667, right exponent 2/6 = 1/3
    m7_asym_5_2 : k = 7  -> left exponent 5/7 ≈ 0.714, right exponent 2/7 ≈ 0.286

  Zero external dependencies (core Lean 4 only), zero `sorry`, standard axioms only.
-/

namespace M6M5Crossover

/-- Cross-multiplied strict inequality representing `a / b < c / d` for `b, d > 0`. -/
abbrev RatLt (a b c d : Nat) : Prop :=
  a * d < c * b

/-- Cross-multiplied equality representing `a / b = c / d` for `b, d > 0`. -/
abbrev RatEq (a b c d : Nat) : Prop :=
  a * d = c * b

/-- Reduced fraction check for `m6_asym_4_2`: `(6 - 2) / 6 = 4 / 6 = 2 / 3`. -/
theorem m6_table_exp_reduced : RatEq (6 - 2) 6 2 3 := by
  decide

/-- Concrete chain: `3/5 < 2/3 < 5/7 < 1`. -/
theorem exp_m5_lt_m6 : RatLt 3 5 2 3 := by
  decide

theorem exp_m6_lt_m7 : RatLt 2 3 5 7 := by
  decide

theorem exp_m7_lt_one : RatLt 5 7 1 1 := by
  decide

theorem exp_m5_lt_m7 : RatLt 3 5 5 7 := by
  decide

/-- Full strict monotonicity chain: `3/5 < 2/3 < 5/7 < 1` in `(k - 2) / k` form. -/
theorem table_exp_chain :
    RatLt (5 - 2) 5 (6 - 2) 6 ∧
    RatLt (6 - 2) 6 (7 - 2) 7 ∧
    RatLt (7 - 2) 7 1 1 := by
  decide

/-- General monotonicity: for any `2 ≤ k1 < k2`, `(k1 - 2) / k1 < (k2 - 2) / k2`. -/
theorem table_exp_strict_mono (k1 k2 : Nat) (h1 : 2 ≤ k1) (hlt : k1 < k2) :
    RatLt (k1 - 2) k1 (k2 - 2) k2 := by
  have h2 : 2 ≤ k2 := Nat.le_trans h1 (Nat.le_of_lt hlt)
  dsimp [RatLt]
  rw [Nat.sub_mul, Nat.sub_mul]
  rw [Nat.mul_comm k2 k1]
  have hmul : 2 * k1 < 2 * k2 := Nat.mul_lt_mul_of_pos_left hlt (by decide)
  have hle1 : 2 * k1 ≤ k1 * k2 := by
    rw [Nat.mul_comm k1 k2]
    exact Nat.mul_le_mul_right k1 h2
  have hle2 : 2 * k2 ≤ k1 * k2 := Nat.mul_le_mul_right k2 h1
  omega

/-- Every `(k - 2, 2)` split with `k ≥ 2` satisfies `(k - 2) / k < 1`. -/
theorem table_exp_lt_one (k : Nat) (hk : 2 ≤ k) :
    RatLt (k - 2) k 1 1 := by
  dsimp [RatLt]
  omega

/-- Every `(k - 2, 2)` split with `k ≥ 5` has left-table exponent strictly above `1/2`
    (Pollard rho barrier). -/
theorem table_exp_gt_half (k : Nat) (hk : 5 ≤ k) :
    RatLt 1 2 (k - 2) k := by
  dsimp [RatLt]
  omega

/-- Exact complement identity: `(k - 2) / k + 2 / k = 1` (numerator sum `= k`). -/
theorem split_exp_sum_one (k : Nat) (hk : 2 ≤ k) :
    (k - 2) + 2 = k := by
  omega

/-- Right-list exponent `2 / k` strictly decreases as `k` grows: `2/7 < 2/6 < 2/5`. -/
theorem right_exp_strict_anti (k1 k2 : Nat) (hlt : k1 < k2) :
    RatLt 2 k2 2 k1 := by
  dsimp [RatLt]
  omega

/-- Exact rational gaps between consecutive tested exponents:
    `2/3 - 3/5 = 1/15`, `5/7 - 2/3 = 1/21`, and `5/7 - 3/5 = 4/35`. -/
theorem gap_m5_m6 : RatEq (2 * 5 - 3 * 3) (3 * 5) 1 15 := by
  decide

theorem gap_m6_m7 : RatEq (5 * 3 - 2 * 7) (7 * 3) 1 21 := by
  decide

theorem gap_m5_m7 : RatEq (5 * 5 - 3 * 7) (7 * 5) 4 35 := by
  decide

#print axioms table_exp_chain
#print axioms table_exp_strict_mono
#print axioms table_exp_gt_half
#print axioms right_exp_strict_anti

end M6M5Crossover
