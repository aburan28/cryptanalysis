/-
  Zero-dependency core Lean 4 formalization for `GLV6-BESTOFK-256BIT-COST-20261222`.
  Proves exact algebraic properties and batch-width monotonicity of the break-even
  step ratio for `k`-candidate GLV-6 batched Montgomery inversion, using cross-multiplied
  exact `Nat` arithmetic (0 `sorry`, standard axioms only).
-/

namespace Glv6BestOfk256Bit

/-- Scaled per-step cost `W * (m_step + m_inv / W) = m_step * W + m_inv`. -/
def stepCostScaled (mStep mInv W : Nat) : Nat :=
  mStep * W + mInv

/-- Generalized `k`-candidate scaled per-step cost: `k * m_step * W + m_inv`. -/
def kStepCostScaled (k mStep mInv W : Nat) : Nat :=
  k * mStep * W + mInv

/-- Exact `Nat` cross-multiplication of the cost-ratio inequality:
    `costRatio(k, W1) < costRatio(k, W2)` iff
    `kCost(W1) * baseCost(W2) < kCost(W2) * baseCost(W1)`. -/
def costRatioLt (k mStep mInv W1 W2 : Nat) : Prop :=
  kStepCostScaled k mStep mInv W1 * stepCostScaled mStep mInv W2 <
    kStepCostScaled k mStep mInv W2 * stepCostScaled mStep mInv W1

/-- Exact algebraic identity: difference of cross-multiplied ratios equals
    `(k - 1) * m_step * m_inv * (W2 - W1)` when `k ≥ 1` and `W1 ≤ W2`. -/
theorem costRatio_cross_diff
    (k mStep mInv W1 W2 : Nat)
    (hk : 1 ≤ k) (hW : W1 ≤ W2) :
    kStepCostScaled k mStep mInv W2 * stepCostScaled mStep mInv W1 -
      kStepCostScaled k mStep mInv W1 * stepCostScaled mStep mInv W2 =
      (k - 1) * mStep * mInv * (W2 - W1) := by
  unfold kStepCostScaled stepCostScaled
  have hk' : k = (k - 1) + 1 := by omega
  have hW' : W2 = W1 + (W2 - W1) := by omega
  rw [hk', hW']
  simp only [Nat.add_sub_cancel, Nat.add_sub_cancel_left]
  simp only [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  omega

/-- Monotonicity theorem (main result):
    For any `k ≥ 2`, `m_step > 0`, `m_inv > 0`, and batch widths `W1 < W2`,
    the relative per-step cost ratio `(k * m_step + m_inv / W) / (m_step + m_inv / W)`
    is strictly increasing in `W`. Equivalently, the break-even step ratio
    `ratio_required(k, W) = (m_step + m_inv / W) / (k * m_step + m_inv / W)`
    is strictly decreasing (harder to beat) as batch width `W` grows. -/
theorem costRatio_strictly_increasing_in_W
    (k mStep mInv W1 W2 : Nat)
    (hk : 2 ≤ k) (hm : 0 < mStep) (hi : 0 < mInv) (hW : W1 < W2) :
    costRatioLt k mStep mInv W1 W2 := by
  unfold costRatioLt
  have hdiff := costRatio_cross_diff k mStep mInv W1 W2 (by omega) (by omega)
  have hpos : 0 < (k - 1) * mStep * mInv * (W2 - W1) := by
    have h1 : 0 < k - 1 := by omega
    have h2 : 0 < W2 - W1 := by omega
    exact Nat.mul_pos (Nat.mul_pos (Nat.mul_pos h1 hm) hi) h2
  omega

/-- Specialization to `k = 2` (best-of-2 GLV-6). -/
theorem costRatio_k2_strictly_increasing
    (mStep mInv W1 W2 : Nat)
    (hm : 0 < mStep) (hi : 0 < mInv) (hW : W1 < W2) :
    costRatioLt 2 mStep mInv W1 W2 :=
  costRatio_strictly_increasing_in_W 2 mStep mInv W1 W2 (by omega) hm hi hW

/-- Specialization to `k = 3` (best-of-3 GLV-6). -/
theorem costRatio_k3_strictly_increasing
    (mStep mInv W1 W2 : Nat)
    (hm : 0 < mStep) (hi : 0 < mInv) (hW : W1 < W2) :
    costRatioLt 3 mStep mInv W1 W2 :=
  costRatio_strictly_increasing_in_W 3 mStep mInv W1 W2 (by omega) hm hi hW

/-- Generalized affine-plus-overhead monotonicity for asymmetric arms like `k = 3` dual-`dx`,
    where `m_arm = m_base + δ` with `δ > 0`. -/
theorem asym_costRatio_strictly_increasing_in_W
    (mBase mArm mInv W1 W2 : Nat)
    (hgt : mBase < mArm) (hi : 0 < mInv) (hW : W1 < W2) :
    (mArm * W1 + mInv) * (mBase * W2 + mInv) <
      (mArm * W2 + mInv) * (mBase * W1 + mInv) := by
  have hdiff :
      (mArm * W2 + mInv) * (mBase * W1 + mInv) -
        (mArm * W1 + mInv) * (mBase * W2 + mInv) =
        (mArm - mBase) * mInv * (W2 - W1) := by
    have ha : mArm = mBase + (mArm - mBase) := by omega
    have hw : W2 = W1 + (W2 - W1) := by omega
    rw [ha, hw]
    simp only [Nat.add_sub_cancel_left]
    simp only [Nat.add_mul, Nat.mul_add, Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    omega
  have hpos : 0 < (mArm - mBase) * mInv * (W2 - W1) :=
    Nat.mul_pos (Nat.mul_pos (by omega) hi) (by omega)
  omega

/-- Exact per-step multiplication counts (scaled by `W`) for the four PR #3364 arms. -/
def mulCountScaled_glv6Only (W : Nat) : Nat := 3 * W + 3 * (W - 1)
def mulCountScaled_bestOf2Full (W : Nat) : Nat := 7 * W + 3 * (W - 1)
def mulCountScaled_bestOf2Fused1Mul (W : Nat) : Nat := 5 * W + 3 * (W - 1)
def mulCountScaled_bestOfkFused1MulK3 (W : Nat) : Nat := 7 * W + 3 * (2 * W - 1)

/-- Fused 1-mul `k = 2` saves exactly `2 * W` multiplications per batch vs `full`. -/
theorem fused_k2_saves_2W_muls (W : Nat) :
    mulCountScaled_bestOf2Full W - mulCountScaled_bestOf2Fused1Mul W = 2 * W := by
  unfold mulCountScaled_bestOf2Full mulCountScaled_bestOf2Fused1Mul
  omega

/-- Fused 1-mul `k = 2` is strictly cheaper in multiplications than `full` for all `W ≥ 1`. -/
theorem fused_k2_lt_full_muls (W : Nat) (hW : 1 ≤ W) :
    mulCountScaled_bestOf2Fused1Mul W < mulCountScaled_bestOf2Full W := by
  unfold mulCountScaled_bestOf2Full mulCountScaled_bestOf2Fused1Mul
  omega

/-- `k = 3` dual-`dx` costs strictly more multiplications than `k = 2` fused for all `W ≥ 1`. -/
theorem k3_gt_k2_fused_muls (W : Nat) (hW : 1 ≤ W) :
    mulCountScaled_bestOf2Fused1Mul W < mulCountScaled_bestOfkFused1MulK3 W := by
  unfold mulCountScaled_bestOf2Fused1Mul mulCountScaled_bestOfkFused1MulK3
  omega

/-- Batch-width monotonicity between the concrete protocol widths `16 < 64 < 256 < 1024`. -/
theorem protocol_widths_monotone_k2
    (mStep mInv : Nat) (hm : 0 < mStep) (hi : 0 < mInv) :
    costRatioLt 2 mStep mInv 16 64 ∧
      costRatioLt 2 mStep mInv 64 256 ∧
      costRatioLt 2 mStep mInv 256 1024 := by
  refine ⟨?_, ?_, ?_⟩
  · exact costRatio_k2_strictly_increasing mStep mInv 16 64 hm hi (by omega)
  · exact costRatio_k2_strictly_increasing mStep mInv 64 256 hm hi (by omega)
  · exact costRatio_k2_strictly_increasing mStep mInv 256 1024 hm hi (by omega)

/-- Break-even lower bound theorem: for any `k ≥ 2`, `costRatio(k, W) > 1` strictly. -/
theorem costRatio_gt_one
    (k mStep mInv W : Nat) (hk : 2 ≤ k) (hm : 0 < mStep) (hW : 0 < W) :
    stepCostScaled mStep mInv W < kStepCostScaled k mStep mInv W := by
  unfold stepCostScaled kStepCostScaled
  have h1 : mStep < k * mStep := by
    have : 1 * mStep < k * mStep := Nat.mul_lt_mul_of_pos_right (by omega) hm
    simpa using this
  have h2 : mStep * W < k * mStep * W := Nat.mul_lt_mul_of_pos_right h1 hW
  omega

#print axioms costRatio_cross_diff
#print axioms costRatio_strictly_increasing_in_W
#print axioms costRatio_k2_strictly_increasing
#print axioms costRatio_k3_strictly_increasing
#print axioms asym_costRatio_strictly_increasing_in_W
#print axioms fused_k2_saves_2W_muls
#print axioms fused_k2_lt_full_muls
#print axioms k3_gt_k2_fused_muls
#print axioms protocol_widths_monotone_k2
#print axioms costRatio_gt_one

end Glv6BestOfk256Bit
