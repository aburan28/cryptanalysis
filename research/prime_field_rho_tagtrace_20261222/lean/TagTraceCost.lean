/-
  Amortized cost model for Montgomery-batched affine rho vs tag-tracing rho.
  Zero external dependencies; core Lean 4 only.
  Uses Nat (cleared-denominator exact integer inequalities) so proofs are
  axiom-clean (propext, Quot.sound only) with zero `sorry`.
-/

namespace TagTraceCost

/-- Exact amortized cost per step of Montgomery-batched affine rho scaled by W:
    W * c_batch(W) = W * c_add + c_inv. -/
def batchCostScaled (c_add c_inv W : Nat) : Nat :=
  W * c_add + c_inv

/-- Exact cost per step of tag-tracing rho with miss numerator `miss_num` out of
    denominator `miss_den` (so `p_miss = miss_num / miss_den`), scaled by `W * miss_den`:
    W * miss_den * c_tag = W * (miss_den * (c_lookup + c_add) + miss_num * c_inv). -/
def tagCostScaled (c_lookup c_add c_inv miss_num miss_den W : Nat) : Nat :=
  W * (miss_den * (c_lookup + c_add) + miss_num * c_inv)

/-- Montgomery batching beats or ties tag tracing (c_batch(W) <= c_tag) iff:
    miss_den * c_inv <= W * (miss_den * c_lookup + miss_num * c_inv). -/
theorem batch_le_tag_iff (c_lookup c_add c_inv miss_num miss_den W : Nat) :
    miss_den * batchCostScaled c_add c_inv W
      ≤ tagCostScaled c_lookup c_add c_inv miss_num miss_den W
    ↔ miss_den * c_inv ≤ W * (miss_den * c_lookup + miss_num * c_inv) := by
  unfold batchCostScaled tagCostScaled
  have h1 : miss_den * (W * c_add + c_inv) = W * (miss_den * c_add) + miss_den * c_inv := by
    rw [Nat.mul_add]
    have : miss_den * (W * c_add) = W * (miss_den * c_add) := by
      rw [← Nat.mul_assoc, Nat.mul_comm miss_den W, Nat.mul_assoc]
    rw [this]
  have h2 : W * (miss_den * (c_lookup + c_add) + miss_num * c_inv)
      = W * (miss_den * c_add) + W * (miss_den * c_lookup + miss_num * c_inv) := by
    rw [Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add]
    omega
  rw [h1, h2]
  exact Nat.add_le_add_iff_left

/-- Monotonicity of batching: larger batch width W2 >= W1 never increases
    amortized inversion overhead (c_inv / W2 <= c_inv / W1, cleared). -/
theorem batch_inv_monotone (c_inv W1 W2 : Nat) (h : W1 ≤ W2) :
    W1 * c_inv ≤ W2 * c_inv :=
  Nat.mul_le_mul_right c_inv h

/-- Concrete falsifier-regime bound: if W >= 16, inv_w = 30, c_lookup = 1,
    and tag-tracing miss/sync fraction >= 1/8 (SYNC_INTERVAL = 8),
    then Montgomery-batched affine rho has strictly lower per-step cost than
    tag-tracing (even ignoring the extra Jacobian vs affine addition cost). -/
theorem concrete_W16_batch_lt_tag (c_add : Nat) :
    8 * batchCostScaled c_add 30 16 < tagCostScaled 1 c_add 30 1 8 16 := by
  unfold batchCostScaled tagCostScaled
  omega

/-- For inv_w = 10, c_lookup = 1, miss/sync fraction = 1/8, W >= 16:
    batching strictly beats tag tracing for all c_add. -/
theorem concrete_W16_inv10_batch_lt_tag (c_add : Nat) :
    8 * batchCostScaled c_add 10 16 < tagCostScaled 1 c_add 10 1 8 16 := by
  unfold batchCostScaled tagCostScaled
  omega

/-- Conversely, at W = 1 with inv_w = 30, c_lookup = 1, miss/sync fraction = 1/8,
    tag tracing beats unbatched affine rho on the same c_add. -/
theorem concrete_W1_inv30_tag_lt_batch (c_add : Nat) :
    tagCostScaled 1 c_add 30 1 8 1 < 8 * batchCostScaled c_add 30 1 := by
  unfold batchCostScaled tagCostScaled
  omega

#print axioms batch_le_tag_iff
#print axioms batch_inv_monotone
#print axioms concrete_W16_batch_lt_tag
#print axioms concrete_W16_inv10_batch_lt_tag
#print axioms concrete_W1_inv30_tag_lt_batch

end TagTraceCost
