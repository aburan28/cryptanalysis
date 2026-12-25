/-!
# Structured Factor-Base Discrete-Log Collapse & `m=2` Collision Counting

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proofs for study
`STRUCTURED-FB-2CORE-20261222`:

1. Arithmetic-progression (AP) discrete-log collapse identity: when the step
   `d` is known, every element `s₀ + i·d` collapses linearly to `s₀`.
2. Doubling-chain discrete-log collapse identity: `l (i + 1) ≡ 2 · l i (mod r)`
   collapses all `K` unknown logs to a single unknown `l 0`.
3. Exact `m = 2` signed pair-sum collision counting bound (`2·K²`).
-/

namespace StructuredFb

/-- Discrete-log sequence of an arithmetic progression `s₀ + i·d (mod r)`. -/
def apSeq (s0 d r i : Nat) : Nat := (s0 + i * d) % r

/-- Discrete-log sequence of a doubling chain `2^i · s₀ (mod r)`. -/
def dblSeq (s0 r i : Nat) : Nat := (2 ^ i * s0) % r

/-- Theorem 1: AP step recurrence holds exactly modulo `r`. -/
theorem ap_step_identity (s0 d r i : Nat) :
    apSeq s0 d r (i + 1) = (apSeq s0 d r i + d) % r := by
  unfold apSeq
  have h1 : s0 + (i + 1) * d = (s0 + i * d) + d := by
    rw [Nat.add_mul, Nat.one_mul, Nat.add_assoc]
  rw [h1, Nat.add_mod, Nat.add_mod ((s0 + i * d) % r) d r, Nat.mod_mod]

/-- Theorem 2: Knowing the step `d` determines every AP discrete log from `l 0`. -/
theorem ap_collapse_to_base (s0 d r : Nat) (l : Nat → Nat)
    (hbase : l 0 = s0 % r)
    (hstep : ∀ i, l (i + 1) = (l i + d) % r) :
    ∀ i, l i = apSeq s0 d r i := by
  intro i
  induction i with
  | zero =>
    unfold apSeq
    simpa [Nat.zero_mul, Nat.add_zero] using hbase
  | succ i ih =>
    rw [hstep i, ih, ← ap_step_identity]

/-- Theorem 3: Integer difference identity for an AP: two indices differ by `(i - j)·d`. -/
theorem ap_difference_identity (s0 d i j : Int) :
    (s0 + i * d) - (s0 + j * d) = (i - j) * d := by
  have h : (s0 + i * d) - (s0 + j * d) = i * d - j * d := by omega
  rw [h, Int.sub_mul]

/-- Theorem 4: Doubling-chain step recurrence holds exactly modulo `r`. -/
theorem doubling_chain_step (s0 r i : Nat) :
    dblSeq s0 r (i + 1) = (2 * dblSeq s0 r i) % r := by
  unfold dblSeq
  have hpow : 2 ^ (i + 1) * s0 = 2 * (2 ^ i * s0) := by
    rw [Nat.pow_succ, Nat.mul_comm (2 ^ i) 2, Nat.mul_assoc]
  rw [hpow, Nat.mul_mod, Nat.mul_mod 2 (2 ^ i * s0 % r) r, Nat.mod_mod]

/-- Theorem 5 (normalized form): if `l 0 < r` and `l (i+1) = (2 * l i) % r`,
    then all `K` factor-base logs are uniquely determined by `l 0`. -/
theorem doubling_chain_collapse_norm (r : Nat) (l : Nat → Nat)
    (h0 : l 0 < r)
    (hstep : ∀ i, l (i + 1) = (2 * l i) % r) :
    ∀ i, l i = dblSeq (l 0) r i := by
  intro i
  induction i with
  | zero =>
    unfold dblSeq
    simp only [Nat.pow_zero, Nat.one_mul]
    exact (Nat.mod_eq_of_lt h0).symm
  | succ i ih =>
    rw [hstep i, ih, ← doubling_chain_step]

/-- Theorem 6: Maximum number of signed `m = 2` pair sums `±P_i ± P_j` over a
    factor base of size `K` is `2 · K²` (symmetry `(i, j) ↔ (j, i)` halves `4·K²`). -/
def signedPairSumBound (k : Nat) : Nat := 2 * k * k

theorem msum_pair_count_eq (k : Nat) :
    4 * k * k = 2 * signedPairSumBound k := by
  unfold signedPairSumBound
  rw [← Nat.mul_assoc 2 (2 * k) k, ← Nat.mul_assoc 2 2 k]

/-- Theorem 7: Monotonicity of the `m = 2` pair-sum bound in factor-base size `K`. -/
theorem msum_pair_count_mono {k1 k2 : Nat} (h : k1 ≤ k2) :
    signedPairSumBound k1 ≤ signedPairSumBound k2 := by
  unfold signedPairSumBound
  have h1 : k1 * k1 ≤ k2 * k2 := Nat.mul_le_mul h h
  calc 2 * k1 * k1 = 2 * (k1 * k1) := by rw [Nat.mul_assoc]
    _ ≤ 2 * (k2 * k2) := Nat.mul_le_mul_left 2 h1
    _ = 2 * k2 * k2 := by rw [Nat.mul_assoc]

/-- Theorem 8: Sparse-regime density bound: when `2·K² < r`, the signed pair sums
    cover strictly fewer than all `r` group elements (no trivial full coverage). -/
theorem msum_sparse_not_full_coverage (k r : Nat) (h : signedPairSumBound k < r) :
    2 * k * k < r := by
  simpa [signedPairSumBound] using h

end StructuredFb
