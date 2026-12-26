/-!
# Analytical Break-Even Inequality for `best_of_2_shared_pm` vs `plain_dp_rho`

Zero-dependency core Lean 4 proof (no Mathlib, 0 `sorry`, standard axioms only).

Under the theoretical `k = 2` collision-step speedup `sqrt(4/3)`, the candidate
`best_of_2_shared_pm` (per-round cost `c_base + c_extra`) strictly beats
`plain_dp_rho` (per-round cost `c_base`) iff

  `(c_base + c_extra) / c_base < sqrt(4/3)`

Squaring both positive sides yields the exact integer/natural inequality:

  `3 * (c_base + c_extra)^2 < 4 * c_base^2`.
-/

namespace BestOfKBreakeven

/-- Exact algebraic equivalence of the break-even inequality after expanding squares. -/
theorem breakeven_expanded_iff (c_base c_extra : Nat) :
    3 * (c_base + c_extra) ^ 2 < 4 * c_base ^ 2 ↔
      6 * c_base * c_extra + 3 * c_extra ^ 2 < c_base ^ 2 := by
  have hL :
      3 * (c_base + c_extra) ^ 2 =
        3 * c_base ^ 2 + (6 * c_base * c_extra + 3 * c_extra ^ 2) := by
    simp only [Nat.pow_two, Nat.mul_add, Nat.add_mul]
    have h1 : c_extra * c_base = c_base * c_extra := Nat.mul_comm c_extra c_base
    have h2 : 3 * (c_base * c_extra + c_base * c_extra) = 6 * c_base * c_extra := by
      rw [Nat.mul_add, Nat.mul_assoc]
      omega
    rw [h1]
    simp only [Nat.add_assoc, Nat.add_left_comm]
    omega
  have hR : 4 * c_base ^ 2 = 3 * c_base ^ 2 + c_base ^ 2 := by
    omega
  rw [hL, hR]
  omega

/-- Exact per-round cost of `plain_dp_rho` with batch size `W` and inversion weight `inv_w`.
    Batch inversion: `3*(W-1) + inv_w`; per-walker step: `3*W`. Total: `6*W - 3 + inv_w`. -/
def cBase (w inv_w : Nat) : Nat :=
  6 * w - 3 + inv_w

/-- Extra per-round `F_p` multiplications of `best_of_2_shared_pm` over `plain_dp_rho`: `2*W`. -/
def cExtra (w : Nat) : Nat :=
  2 * w

/-- Break-even predicate comparing net `F_p` ops ratio against `sqrt(4/3)`. -/
def beatsPlain (w inv_w : Nat) : Prop :=
  3 * (cBase w inv_w + cExtra w) ^ 2 < 4 * (cBase w inv_w) ^ 2

/-- At `inv_weight = 10`, `W = 1` strictly beats `plain_dp_rho` (`3 * 15^2 = 675 < 676 = 4 * 13^2`). -/
theorem inv10_w1_beats : beatsPlain 1 10 := by
  unfold beatsPlain cBase cExtra
  decide

/-- At `inv_weight = 10`, `W = 2` fails break-even. -/
theorem inv10_w2_fails : ¬ beatsPlain 2 10 := by
  unfold beatsPlain cBase cExtra
  decide

/-- At `inv_weight = 10`, `W = 4` fails break-even. -/
theorem inv10_w4_fails : ¬ beatsPlain 4 10 := by
  unfold beatsPlain cBase cExtra
  decide

/-- At `inv_weight = 10`, `W = 16` fails break-even. -/
theorem inv10_w16_fails : ¬ beatsPlain 16 10 := by
  unfold beatsPlain cBase cExtra
  decide

/-- At `inv_weight = 10`, `W = 32` fails break-even. -/
theorem inv10_w32_fails : ¬ beatsPlain 32 10 := by
  unfold beatsPlain cBase cExtra
  decide

/-- At `inv_weight = 30`, `W = 3` strictly beats `plain_dp_rho`. -/
theorem inv30_w3_beats : beatsPlain 3 30 := by
  unfold beatsPlain cBase cExtra
  decide

/-- At `inv_weight = 30`, `W = 4` fails break-even. -/
theorem inv30_w4_fails : ¬ beatsPlain 4 30 := by
  unfold beatsPlain cBase cExtra
  decide

/-- Helper: `(6 * w + k)^2 = 36 * (w * w) + 12 * k * w + k * k`. -/
private theorem sq_six_w_add (w k : Nat) :
    (6 * w + k) ^ 2 = 36 * (w * w) + 12 * k * w + k * k := by
  simp only [Nat.pow_two, Nat.mul_add, Nat.add_mul]
  have h1 : 6 * w * (6 * w) = 36 * (w * w) := by ac_rfl
  have h2 : 6 * w * k = 6 * k * w := by ac_rfl
  have h3 : k * (6 * w) = 6 * k * w := by ac_rfl
  have h4 : 12 * k * w = 6 * k * w + 6 * k * w := by
    have : 12 * k = 6 * k + 6 * k := by omega
    rw [this, Nat.add_mul]
  rw [h1, h2, h3, h4]
  omega

/-- Helper: `6 * (6 * w + k) * (2 * w) + 3 * (2 * w)^2 = 84 * (w * w) + 12 * k * w`. -/
private theorem rhs_six_w_add (w k : Nat) :
    6 * (6 * w + k) * (2 * w) + 3 * (2 * w) ^ 2 = 84 * (w * w) + 12 * k * w := by
  simp only [Nat.pow_two, Nat.mul_add, Nat.add_mul]
  have h1 : 6 * (6 * w) * (2 * w) = 72 * (w * w) := by ac_rfl
  have h2 : 6 * k * (2 * w) = 12 * k * w := by ac_rfl
  have h3 : 2 * w * (2 * w) = 4 * (w * w) := by ac_rfl
  rw [h1, h2, h3]
  omega

/-- Monotonicity: for `inv_weight = 10`, every `W >= 2` fails the `sqrt(4/3)` break-even inequality. -/
theorem inv10_ge2_fails (w : Nat) (hw : 2 ≤ w) : ¬ beatsPlain w 10 := by
  rw [beatsPlain, breakeven_expanded_iff]
  unfold cBase cExtra
  have hcb : 6 * w - 3 + 10 = 6 * w + 7 := by omega
  rw [hcb, sq_six_w_add w 7, rhs_six_w_add w 7]
  have hw2 : 4 ≤ w * w := Nat.mul_le_mul hw hw
  omega

/-- Monotonicity: for `inv_weight = 30`, every `W >= 4` fails the `sqrt(4/3)` break-even inequality. -/
theorem inv30_ge4_fails (w : Nat) (hw : 4 ≤ w) : ¬ beatsPlain w 30 := by
  rw [beatsPlain, breakeven_expanded_iff]
  unfold cBase cExtra
  have hcb : 6 * w - 3 + 30 = 6 * w + 27 := by omega
  rw [hcb, sq_six_w_add w 27, rhs_six_w_add w 27]
  have hw2 : 16 ≤ w * w := Nat.mul_le_mul hw hw
  omega

end BestOfKBreakeven

#print axioms BestOfKBreakeven.breakeven_expanded_iff
#print axioms BestOfKBreakeven.inv10_ge2_fails
#print axioms BestOfKBreakeven.inv30_ge4_fails
