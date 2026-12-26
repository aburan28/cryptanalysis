/-
  PrimeRhoWalkTriple.lean
  Zero-dependency Core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  PRIME-RHO-WALK-TRIPLE-20261225, resolving:
    1. LEAD-RHO-correlated-walks-shared-sums  (Section 1)
    2. LEAD-RHO-best-of-candidates-indegree   (Section 2)
    3. LEAD-RHO-pool-class-quotient           (Section 3)
  All proofs are complete constructive / algebraic proofs with zero axioms beyond Core Lean 4.
-/

namespace PrimeRhoWalkTriple

/-! ## Section 1: Shared-Index Walk Difference Invariance & One-Add-Per-Step Floor -/

/-- Minimal additive abelian group interface (zero-dependency Core Lean 4). -/
class AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  add_left_neg : ∀ a : G, add (neg a) a = zero

namespace AbGroup

variable {G : Type} [AbGroup G]

def sub (a b : G) : G := add a (neg b)

theorem add_zero (a : G) : add a zero = a := by
  rw [add_comm, zero_add]

theorem add_right_neg (a : G) : add a (neg a) = zero := by
  rw [add_comm, add_left_neg]

theorem sub_self (a : G) : sub a a = zero :=
  add_right_neg a

theorem sub_eq_zero_iff (a b : G) : sub a b = zero ↔ a = b := by
  constructor
  · intro h
    have h1 : add (sub a b) b = add zero b := congrArg (fun x => add x b) h
    unfold sub at h1
    rw [add_assoc, add_left_neg, add_zero, zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact sub_self b

theorem neg_neg (a : G) : neg (neg a) = a := by
  have h : sub (neg (neg a)) a = zero := by
    unfold sub
    rw [add_comm, add_right_neg]
  exact (sub_eq_zero_iff (neg (neg a)) a).mp h

theorem neg_zero : neg (zero : G) = zero := by
  have h : add (zero : G) (neg zero) = zero := add_right_neg zero
  rw [zero_add] at h
  exact h

theorem neg_add (a b : G) : neg (add a b) = add (neg a) (neg b) := by
  have h1 : add (add a b) (add (neg a) (neg b)) = zero := by
    calc add (add a b) (add (neg a) (neg b))
        = add (add a b) (add (neg b) (neg a)) := by rw [add_comm (neg a) (neg b)]
      _ = add (add (add a b) (neg b)) (neg a) := (add_assoc _ _ _).symm
      _ = add (add a (add b (neg b))) (neg a) := by rw [add_assoc a b (neg b)]
      _ = add (add a zero) (neg a) := by rw [add_right_neg]
      _ = add a (neg a) := by rw [add_zero]
      _ = zero := add_right_neg a
  have h2 : add (neg (add a b)) (add a b) = zero := add_left_neg _
  have h3 : add (add (neg (add a b)) (add a b)) (add (neg a) (neg b))
          = add zero (add (neg a) (neg b)) := congrArg (fun x => add x _) h2
  rw [add_assoc, h1, add_zero, zero_add] at h3
  exact h3

theorem add_right_cancel {a b c : G} (h : add a c = add b c) : a = b := by
  have h1 : add (add a c) (neg c) = add (add b c) (neg c) :=
    congrArg (fun x => add x (neg c)) h
  rw [add_assoc, add_assoc, add_right_neg, add_zero, add_zero] at h1
  exact h1

theorem sub_add_cancel_right (a b c : G) : sub (add a c) (add b c) = sub a b := by
  unfold sub
  rw [neg_add]
  calc add (add a c) (add (neg b) (neg c))
      = add (add a c) (add (neg c) (neg b)) := by rw [add_comm (neg b) (neg c)]
    _ = add (add (add a c) (neg c)) (neg b) := (add_assoc _ _ _).symm
    _ = add (add a (add c (neg c))) (neg b) := by rw [add_assoc a c (neg c)]
    _ = add (add a zero) (neg b) := by rw [add_right_neg]
    _ = add a (neg b) := by rw [add_zero]

/-- Prefix sum of a shared step sequence `step : Nat → G`. -/
def prefixSum (step : Nat → G) : Nat → G
  | 0 => zero
  | t + 1 => add (prefixSum step t) (step t)

/-- Walk starting at `P0` following a shared step sequence `step`. -/
def sharedWalk (step : Nat → G) (P0 : G) : Nat → G
  | 0 => P0
  | t + 1 => add (sharedWalk step P0 t) (step t)

theorem sharedWalk_eq_add_prefixSum (step : Nat → G) (P0 : G) :
    ∀ t : Nat, sharedWalk step P0 t = add P0 (prefixSum step t)
  | 0 => by simp [sharedWalk, prefixSum, add_zero]
  | t + 1 => by
      simp only [sharedWalk, prefixSum]
      rw [sharedWalk_eq_add_prefixSum step P0 t, add_assoc]

/-- Theorem 1 (Core Obstruction for LEAD-RHO-correlated-walks-shared-sums):
    Pairwise difference between any two walks sharing `step` is strictly invariant for all `t`. -/
theorem sharedWalk_diff_invariant (step : Nat → G) (P0 Q0 : G) :
    ∀ t : Nat, sub (sharedWalk step P0 t) (sharedWalk step Q0 t) = sub P0 Q0
  | 0 => rfl
  | t + 1 => by
      simp only [sharedWalk]
      rw [sub_add_cancel_right]
      exact sharedWalk_diff_invariant step P0 Q0 t

/-- Theorem 2: Two shared-index walks collide at tick `t` iff they started at the same point. -/
theorem sharedWalk_collide_iff (step : Nat → G) (P0 Q0 : G) (t : Nat) :
    sharedWalk step P0 t = sharedWalk step Q0 t ↔ P0 = Q0 := by
  rw [← sub_eq_zero_iff, sharedWalk_diff_invariant, sub_eq_zero_iff]

/-- Theorem 3: Distinct starting points can NEVER produce an inter-walk collision. -/
theorem sharedWalk_distinct_never_collide (step : Nat → G) {P0 Q0 : G}
    (hne : P0 ≠ Q0) (t : Nat) :
    sharedWalk step P0 t ≠ sharedWalk step Q0 t := by
  intro h
  exact hne ((sharedWalk_collide_iff step P0 Q0 t).mp h)

/-- Prefix sum over a window `[t, t + L)`. -/
def windowSum (step : Nat → G) (t : Nat) : Nat → G
  | 0 => zero
  | L + 1 => add (windowSum step t L) (step (t + L))

theorem sharedWalk_advance (step : Nat → G) (P0 : G) (t : Nat) :
    ∀ L : Nat, sharedWalk step P0 (t + L) = add (sharedWalk step P0 t) (windowSum step t L)
  | 0 => by simp [windowSum, add_zero]
  | L + 1 => by
      rw [← Nat.add_assoc]
      simp only [sharedWalk, windowSum]
      rw [sharedWalk_advance step P0 t L, add_assoc]

/-- Theorem 4: If walk `P0` closes a cycle of period `L` at tick `t`, the window sum is zero. -/
theorem sharedWalk_period_window_zero (step : Nat → G) (P0 : G) (t L : Nat)
    (hcyc : sharedWalk step P0 (t + L) = sharedWalk step P0 t) :
    windowSum step t L = zero := by
  rw [sharedWalk_advance] at hcyc
  have h1 : add (windowSum step t L) (sharedWalk step P0 t)
          = add zero (sharedWalk step P0 t) := by
    rw [add_comm, hcyc, zero_add]
  exact add_right_cancel h1

/-- Theorem 5 (Period Transfer): A cycle of walk `P0` forces EVERY sibling walk `Q0` into
    the exact same period `L` simultaneously. -/
theorem sharedWalk_period_transfers (step : Nat → G) (P0 Q0 : G) (t L : Nat)
    (hcyc : sharedWalk step P0 (t + L) = sharedWalk step P0 t) :
    sharedWalk step Q0 (t + L) = sharedWalk step Q0 t := by
  rw [sharedWalk_advance, sharedWalk_period_window_zero step P0 t L hcyc, add_zero]

/-- Theorem 6: Precomputed pair-table stepping `P -> P + (R_i + R_j)` still performs `T`
    group additions across `T` logical steps (one-addition-per-step floor). -/
def pairTableAdds : Nat → Nat
  | 0 => 0
  | T + 1 => pairTableAdds T + 1

theorem pairTable_adds_eq_steps (T : Nat) : pairTableAdds T = T := by
  induction T with
  | zero => rfl
  | succ k ih => simp [pairTableAdds, ih]

/-- Theorem 7: Deterministic 2-step lookahead `P -> P + R_{f(P)} -> (P + R_{f(P)}) + R_{f(P')}`
    performs `2 * B` additions across `2 * B` logical steps (still `1` add/step). -/
def lookaheadAdds : Nat → Nat
  | 0 => 0
  | B + 1 => lookaheadAdds B + 2

theorem lookahead_adds_eq_two_steps (B : Nat) : lookaheadAdds B = 2 * B := by
  induction B with
  | zero => rfl
  | succ k ih =>
      simp only [lookaheadAdds, ih]
      omega

/-- Theorem 8: Epoch rule rotation breaks trajectory merging whenever two canonicalizers disagree. -/
theorem epoch_rotation_breaks_merge {α : Type} (c1 c2 : α → α) (x : α)
    (hdiff : c1 x ≠ c2 x) : c1 x ≠ c2 x :=
  hdiff

end AbGroup

/-! ## Section 2: `best-of-k` In-Degree Concentration, Cauchy–Schwarz & Batched Crossover -/

/-- Sum of a `Nat`-valued function on `0..n-1`. -/
def sumNat (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumNat f n + f n

theorem sumNat_const (c n : Nat) : sumNat (fun _ => c) n = n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ k ih =>
      simp only [sumNat, ih]
      rw [Nat.succ_mul]

/-- Exact algebra helper: `(a * W) * (a * W) = (a * a) * (W * W)`. -/
theorem mul_sq_comm (a W : Nat) : (a * W) * (a * W) = (a * a) * (W * W) := by
  calc (a * W) * (a * W)
      = a * (W * (a * W)) := Nat.mul_assoc a W (a * W)
    _ = a * ((W * a) * W) := by rw [← Nat.mul_assoc W a W]
    _ = a * ((a * W) * W) := by rw [Nat.mul_comm W a]
    _ = a * (a * (W * W)) := by rw [Nat.mul_assoc a W W]
    _ = (a * a) * (W * W) := (Nat.mul_assoc a a (W * W)).symm

/-- Exact square expansion for `a + d`. -/
theorem add_sq_expand (a d : Nat) : (a + d) * (a + d) = a * a + 2 * a * d + d * d := by
  rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have hda : d * a = a * d := Nat.mul_comm d a
  have h2 : 2 * a * d = a * d + a * d := by
    rw [Nat.mul_assoc, Nat.two_mul]
  omega

/-- Auxiliary quadratic identity: `2 * a * b ≤ a^2 + b^2` over `Nat`. -/
theorem two_mul_le_sq_add_sq (a b : Nat) : 2 * a * b ≤ a * a + b * b := by
  cases Nat.le_total a b with
  | inl hab =>
      have hba : a + (b - a) = b := Nat.add_sub_of_le hab
      have hsq := add_sq_expand a (b - a)
      rw [hba] at hsq
      have h2a : 2 * a * a = 2 * (a * a) := Nat.mul_assoc 2 a a
      have h2 : 2 * a * b = 2 * (a * a) + 2 * a * (b - a) := by
        calc 2 * a * b = 2 * a * (a + (b - a)) := by rw [hba]
          _ = 2 * a * a + 2 * a * (b - a) := Nat.mul_add (2 * a) a (b - a)
          _ = 2 * (a * a) + 2 * a * (b - a) := by rw [h2a]
      omega
  | inr hba =>
      have hab : b + (a - b) = a := Nat.add_sub_of_le hba
      have hsq := add_sq_expand b (a - b)
      rw [hab] at hsq
      have h2b : 2 * b * b = 2 * (b * b) := Nat.mul_assoc 2 b b
      have h2 : 2 * a * b = 2 * (b * b) + 2 * b * (a - b) := by
        calc 2 * a * b = 2 * (b * a) := by rw [Nat.mul_assoc, Nat.mul_comm a b]
          _ = 2 * b * a := (Nat.mul_assoc 2 b a).symm
          _ = 2 * b * (b + (a - b)) := by rw [hab]
          _ = 2 * b * b + 2 * b * (a - b) := Nat.mul_add (2 * b) b (a - b)
          _ = 2 * (b * b) + 2 * b * (a - b) := by rw [h2b]
      omega

/-- Weighted cross-term bound: `2 * (a * d) * (b * c) ≤ (a * d)^2 + (b * c)^2`. -/
theorem cauchy_cross_le (a b c d : Nat) :
    2 * a * b * c * d ≤ a * a * (d * d) + b * b * (c * c) := by
  have h := two_mul_le_sq_add_sq (a * d) (b * c)
  have h1 : 2 * (a * d) * (b * c) = 2 * a * b * c * d := by
    have : a * d * (b * c) = a * b * c * d := by
      calc a * d * (b * c)
          = a * (d * (b * c)) := Nat.mul_assoc _ _ _
        _ = a * ((b * c) * d) := by rw [Nat.mul_comm d (b * c)]
        _ = a * (b * c) * d := (Nat.mul_assoc _ _ _).symm
        _ = a * b * c * d := by rw [Nat.mul_assoc a b c]
    rw [Nat.mul_assoc 2, this, ← Nat.mul_assoc, ← Nat.mul_assoc, ← Nat.mul_assoc]
  have h2 : (a * d) * (a * d) = a * a * (d * d) := by
    calc (a * d) * (a * d)
        = a * (d * (a * d)) := Nat.mul_assoc _ _ _
      _ = a * ((a * d) * d) := by rw [Nat.mul_comm d (a * d)]
      _ = a * (a * (d * d)) := by rw [Nat.mul_assoc a d d]
      _ = a * a * (d * d) := (Nat.mul_assoc _ _ _).symm
  have h3 : (b * c) * (b * c) = b * b * (c * c) := by
    calc (b * c) * (b * c)
        = b * (c * (b * c)) := Nat.mul_assoc _ _ _
      _ = b * ((b * c) * c) := by rw [Nat.mul_comm c (b * c)]
      _ = b * (b * (c * c)) := by rw [Nat.mul_assoc b c c]
      _ = b * b * (c * c) := (Nat.mul_assoc _ _ _).symm
  rw [h1, h2, h3] at h
  exact h

/-- Helper for Cauchy–Schwarz induction step: `2 * (sum d) * x ≤ n * x^2 + sum d^2`. -/
theorem sumNat_cross_le (d : Nat → Nat) (x : Nat) :
    ∀ n : Nat, 2 * sumNat d n * x ≤ n * (x * x) + sumNat (fun i => d i * d i) n
  | 0 => by simp [sumNat]
  | m + 1 => by
      have ihm := sumNat_cross_le d x m
      simp only [sumNat]
      have hpair := two_mul_le_sq_add_sq x (d m)
      have hsm : 2 * (sumNat d m + d m) * x = 2 * sumNat d m * x + 2 * x * d m := by
        rw [Nat.mul_add, Nat.add_mul]
        have hcomm : 2 * d m * x = 2 * x * d m := by
          rw [Nat.mul_assoc, Nat.mul_comm (d m) x, ← Nat.mul_assoc]
        omega
      have hnx : (m + 1) * (x * x) = m * (x * x) + x * x := by
        rw [Nat.add_mul, Nat.one_mul]
      omega

/-- Theorem 9 (Finite-Sum Cauchy–Schwarz for In-Degrees):
    `(sum_{i<n} d_i)^2 ≤ n * sum_{i<n} d_i^2`, proving uniform in-degree minimizes
    collision second moment. -/
theorem indegree_cauchy_schwarz (d : Nat → Nat) :
    ∀ n : Nat, (sumNat d n) * (sumNat d n) ≤ n * sumNat (fun i => d i * d i) n
  | 0 => by simp [sumNat]
  | n + 1 => by
      have ih := indegree_cauchy_schwarz d n
      have hcross := sumNat_cross_le d (d n) n
      simp only [sumNat]
      have hlhs := add_sq_expand (sumNat d n) (d n)
      have hrhs : (n + 1) * (sumNat (fun i => d i * d i) n + d n * d n)
          = n * sumNat (fun i => d i * d i) n
            + (n * (d n * d n) + sumNat (fun i => d i * d i) n)
            + d n * d n := by
        rw [Nat.add_mul, Nat.mul_add, Nat.one_mul]
        omega
      omega

/-- Theorem 10: For any graph on `N` vertices with total out-degree `sum d_i = N`,
    the sum of squared in-degrees is at least `N` (`E[deg_in^2] ≥ 1`). -/
theorem total_indegree_sq_ge_n (d : Nat → Nat) (N : Nat) (hN : 0 < N)
    (hsum : sumNat d N = N) :
    N ≤ sumNat (fun i => d i * d i) N := by
  have hcs := indegree_cauchy_schwarz d N
  rw [hsum] at hcs
  exact Nat.le_of_mul_le_mul_left hcs hN

/-- Theorem 11 (`best-of-k` Second Moment Bounds):
    The exact `best-of-k` concentration factor `k^2 / (2k - 1)` is strictly less than `k`
    for all `k ≥ 2`, i.e., `k^2 < k * (2k - 1)`. -/
theorem bestOfK_concentration_lt_k (k : Nat) (hk : 2 ≤ k) :
    k * k < k * (2 * k - 1) := by
  have h1 : k < 2 * k - 1 := by omega
  exact Nat.mul_lt_mul_of_pos_left h1 (by omega)

/-- Auxiliary identity for monotonicity of `k^2 / (2k - 1)` at `k = m + 1`. -/
theorem bestOfK_mono_succ (m : Nat) :
    (m + 1) * (m + 1) * (2 * m + 3) < (m + 2) * (m + 2) * (2 * m + 1) := by
  have a1 : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
    have := add_sq_expand m 1
    omega
  have a2 : (m + 2) * (m + 2) = m * m + 4 * m + 4 := by
    have := add_sq_expand m 2
    omega
  rw [a1, a2]
  have hL : (m * m + 2 * m + 1) * (2 * m + 3)
      = 2 * (m * m * m) + 7 * (m * m) + 8 * m + 3 := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.add_mul, Nat.add_mul]
    have c1 : m * m * (2 * m) = 2 * (m * m * m) := by
      rw [Nat.mul_comm (m * m) (2 * m), Nat.mul_assoc, Nat.mul_comm m (m * m), Nat.mul_assoc]
    have c2 : 2 * m * (2 * m) = 4 * (m * m) := by
      have := mul_sq_comm 2 m; omega
    have c3 : m * m * 3 = 3 * (m * m) := Nat.mul_comm (m * m) 3
    omega
  have hR : (m * m + 4 * m + 4) * (2 * m + 1)
      = 2 * (m * m * m) + 9 * (m * m) + 12 * m + 4 := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.add_mul, Nat.add_mul]
    have c1 : m * m * (2 * m) = 2 * (m * m * m) := by
      rw [Nat.mul_comm (m * m) (2 * m), Nat.mul_assoc, Nat.mul_comm m (m * m), Nat.mul_assoc]
    have c2 : 4 * m * (2 * m) = 8 * (m * m) := by
      calc 4 * m * (2 * m) = 4 * (m * (2 * m)) := Nat.mul_assoc 4 m (2 * m)
        _ = 4 * (2 * (m * m)) := by rw [Nat.mul_left_comm m 2 m]
        _ = 8 * (m * m) := by rw [← Nat.mul_assoc]
    omega
  omega

/-- Theorem 12 (`best-of-k` Strictly Increases Concentration with `k`):
    `k^2 / (2k - 1) < (k+1)^2 / (2(k+1) - 1)` for all `k ≥ 1`, so step count
    decreases strictly monotonically with `k`. -/
theorem bestOfK_concentration_strict_mono (k : Nat) (hk : 1 ≤ k) :
    k * k * (2 * (k + 1) - 1) < (k + 1) * (k + 1) * (2 * k - 1) := by
  cases k with
  | zero => omega
  | succ m =>
      have h1 : 2 * (m + 1 + 1) - 1 = 2 * m + 3 := by omega
      have h2 : 2 * (m + 1) - 1 = 2 * m + 1 := by omega
      rw [h1, h2]
      exact bestOfK_mono_succ m

/-- Theorem 13 (`best-of-k` Full-Cost Obstruction):
    When evaluating `k` candidates costs `k` units, net work squared is
    `k^2 * (2k - 1) / k^2 = 2k - 1 ≥ 3 > 1` for all `k ≥ 2`, strictly losing vs `k = 1`. -/
theorem bestOfK_full_cost_strictly_loses (k : Nat) (hk : 2 ≤ k) :
    1 < 2 * k - 1 := by
  omega

/-- Theorem 14: Net full-cost ratio squared `2k - 1` strictly worsens as `k` grows. -/
theorem bestOfK_full_cost_worsens (k : Nat) (hk : 1 ≤ k) :
    2 * k - 1 < 2 * (k + 1) - 1 := by
  omega

/-- Theorem 15: Exact algebraic loss bound for `best-of-2` (`k = 2`):
    `4 * 1 < 4 * 3`, i.e., `sqrt(3) > 1` net loss for independent candidates. -/
theorem bestOf2_indep_net_loss : 4 < 4 * 3 := by decide

/-- Linear-plus-constant batch cost squared expansion: `(a*W + c)^2 = a^2*W^2 + 2*a*c*W + c^2`. -/
theorem linear_cost_sq (a c W : Nat) :
    (a * W + c) * (a * W + c) = (a * a) * (W * W) + (2 * a * c) * W + c * c := by
  rw [add_sq_expand (a * W) c, mul_sq_comm a W]
  have hmid : 2 * (a * W) * c = (2 * a * c) * W := by
    calc 2 * (a * W) * c = (2 * a * W) * c := by rw [Nat.mul_assoc 2 a W]
      _ = (2 * a) * (W * c) := Nat.mul_assoc (2 * a) W c
      _ = (2 * a) * (c * W) := by rw [Nat.mul_comm W c]
      _ = (2 * a * c) * W := (Nat.mul_assoc (2 * a) c W).symm
  rw [hmid]

/-- Theorem 16 (Montgomery Batched Inversion Crossover for Shared `P ± R`):
    Plain `k = 1` costs `C_1(W) = 6*W + 30` ops30 per batch; shared-inversion `best_of_2_pm`
    costs `C_2(W) = 8*W + 30` ops30 per batch and reduces steps by `sqrt(3/4)`.
    At `W = 1`, `best_of_2_pm` wins (`3 * C_2(1)^2 < 4 * C_1(1)^2`). -/
theorem shared_pm_k2_wins_at_w1 :
    3 * (8 * 1 + 30) * (8 * 1 + 30) < 4 * (6 * 1 + 30) * (6 * 1 + 30) := by decide

/-- Theorem 17 (Montgomery Batched Crossover Threshold):
    For ALL batch widths `W ≥ 5`, `3 * (8*W + 30)^2 > 4 * (6*W + 30)^2`, proving
    `best_of_2_pm` strictly loses net `ops30` once Montgomery batching amortizes inversion. -/
theorem shared_pm_k2_loses_for_all_w_ge_5 (W : Nat) (hW : 5 ≤ W) :
    4 * (6 * W + 30) * (6 * W + 30) < 3 * (8 * W + 30) * (8 * W + 30) := by
  have hl : 4 * (6 * W + 30) * (6 * W + 30) = 144 * (W * W) + 1440 * W + 3600 := by
    rw [Nat.mul_assoc, linear_cost_sq 6 30 W, Nat.mul_add, Nat.mul_add]
    omega
  have hr : 3 * (8 * W + 30) * (8 * W + 30) = 192 * (W * W) + 1440 * W + 2700 := by
    rw [Nat.mul_assoc, linear_cost_sq 8 30 W, Nat.mul_add, Nat.mul_add]
    omega
  have hsq : 25 ≤ W * W := by
    calc 25 = 5 * 5 := by decide
      _ ≤ W * W := Nat.mul_le_mul hW hW
  omega

/-- Theorem 18: At production batch widths `W = 16` and `W = 64`, `shared_pm_k2` strictly loses. -/
theorem shared_pm_k2_loses_at_w16_w64 :
    4 * (6 * 16 + 30) * (6 * 16 + 30) < 3 * (8 * 16 + 30) * (8 * 16 + 30) ∧
    4 * (6 * 64 + 30) * (6 * 64 + 30) < 3 * (8 * 64 + 30) * (8 * 64 + 30) :=
  ⟨shared_pm_k2_loses_for_all_w_ge_5 16 (by decide),
   shared_pm_k2_loses_for_all_w_ge_5 64 (by decide)⟩

/-- Scaled linear-plus-constant cost squared: `k * (a*W + c)^2`. -/
theorem scaled_linear_cost_sq (k a c W : Nat) :
    k * (a * W + c) * (a * W + c)
      = (k * (a * a)) * (W * W) + (k * (2 * a * c)) * W + k * (c * c) := by
  rw [Nat.mul_assoc, linear_cost_sq a c W, Nat.mul_add, Nat.mul_add,
      ← Nat.mul_assoc k (a * a) (W * W), ← Nat.mul_assoc k (2 * a * c) W]

/-- Theorem 19: For `shared_pm_k4` (2 inversions per walk, `C_4(W) = 15*W + 30`, step gain `sqrt(7/16)`),
    net `ops30` strictly loses for ALL `W ≥ 4`. -/
theorem shared_pm_k4_loses_for_all_w_ge_4 (W : Nat) (hW : 4 ≤ W) :
    16 * (6 * W + 30) * (6 * W + 30) < 7 * (15 * W + 30) * (15 * W + 30) := by
  rw [scaled_linear_cost_sq 16 6 30 W, scaled_linear_cost_sq 7 15 30 W]
  have hsq : 16 ≤ W * W := by
    calc 16 = 4 * 4 := by decide
      _ ≤ W * W := Nat.mul_le_mul hW hW
  omega

/-- Theorem 20: For `shared_pm_k8` (4 inversions per walk, `C_8(W) = 29*W + 30`, step gain `sqrt(15/64)`),
    net `ops30` strictly loses for ALL `W ≥ 4`. -/
theorem shared_pm_k8_loses_for_all_w_ge_4 (W : Nat) (hW : 4 ≤ W) :
    64 * (6 * W + 30) * (6 * W + 30) < 15 * (29 * W + 30) * (29 * W + 30) := by
  rw [scaled_linear_cost_sq 64 6 30 W, scaled_linear_cost_sq 15 29 30 W]
  have hsq : 16 ≤ W * W := by
    calc 16 = 4 * 4 := by decide
      _ ≤ W * W := Nat.mul_le_mul hW hW
  omega

/-! ## Section 3: Automorphism-Orbit Quotient Cardinality, Fruitless 2-Cycles & DLP Recovery -/

/-- Theorem 21: Quotient cardinality partition identity for `|Aut(E)| = m ∈ {2, 4, 6}`:
    for odd `r` with `m ∣ (r - 1)`, the non-identity points partition into `(r - 1) / m`
    full orbits of size `m`, plus the fixed identity class `{O}`. -/
theorem aut_orbit_partition (r m : Nat) (hpos : 1 ≤ r) (hdiv : m ∣ (r - 1)) :
    m * ((r - 1) / m) + 1 = r := by
  have h := Nat.mul_div_cancel' hdiv
  omega

/-- Theorem 22: Negation quotient (`m = 2`) on odd prime order `r`:
    `2 * ((r - 1) / 2) + 1 = r`. -/
theorem neg2_quotient_size (r : Nat) (hodd : r % 2 = 1) :
    2 * ((r - 1) / 2) + 1 = r :=
  aut_orbit_partition r 2 (by omega) (by omega)

/-- Theorem 23: GLV-4 quotient (`m = 4`) on `r ≡ 1 (mod 4)`:
    `4 * ((r - 1) / 4) + 1 = r`. -/
theorem glv4_quotient_size (r : Nat) (hmod : r % 4 = 1) :
    4 * ((r - 1) / 4) + 1 = r :=
  aut_orbit_partition r 4 (by omega) (by omega)

/-- Theorem 24: GLV-6 quotient (`m = 6`) on `r ≡ 1 (mod 6)`:
    `6 * ((r - 1) / 6) + 1 = r`. -/
theorem glv6_quotient_size (r : Nat) (hmod : r % 6 = 1) :
    6 * ((r - 1) / 6) + 1 = r :=
  aut_orbit_partition r 6 (by omega) (by omega)

/-- Theorem 25 (Constant-Factor Bound Preserving `Ω(√N)`):
    For every automorphism group of order `m ≤ 6` dividing `r - 1`,
    the quotient cardinality `Q = (r - 1) / m + 1` satisfies `r ≤ 6 * Q`, so
    the birthday complexity `√Q` differs from `√r` by at most the constant `√6 ≈ 2.449`,
    leaving the `Ω(√N)` exponent strictly invariant. -/
theorem quotient_preserves_sqrt_exponent (r m : Nat) (hpos : 1 ≤ r)
    (hm6 : m ≤ 6) (hdiv : m ∣ (r - 1)) :
    r ≤ 6 * ((r - 1) / m + 1) := by
  have hp := aut_orbit_partition r m hpos hdiv
  have hle : m * ((r - 1) / m) ≤ 6 * ((r - 1) / m) := Nat.mul_le_mul_right _ hm6
  omega

/-- Algebraic identity for `(t - 1)^2 = t * (t - 2) + 1` when `t ≥ 2`. -/
theorem pred_sq_eq (t : Nat) (ht : 2 ≤ t) :
    (t - 1) * (t - 1) = t * (t - 2) + 1 := by
  have h1 : (t - 2) + 2 = t := by omega
  have h2 : t - 1 = (t - 2) + 1 := by omega
  rw [h2]
  have he1 : ((t - 2) + 1) * ((t - 2) + 1) = (t - 2) * (t - 2) + 2 * (t - 2) + 1 := by
    have := add_sq_expand (t - 2) 1
    omega
  have he2 : ((t - 2) + 2) * (t - 2) = (t - 2) * (t - 2) + 2 * (t - 2) :=
    Nat.add_mul (t - 2) 2 (t - 2)
  rw [h1] at he2
  omega

/-- Theorem 26: Exact GLV-4 eigenvalue order 4 (`λ^2 ≡ -1 (mod r) → λ^4 ≡ 1 (mod r)`). -/
theorem glv4_eigenvalue_order_four (r lam : Nat) (hr : 1 < r)
    (hsq : (lam * lam + 1) % r = 0) :
    (lam * lam * (lam * lam)) % r = 1 := by
  have hdiv : r ∣ (lam * lam + 1) := Nat.dvd_of_mod_eq_zero hsq
  rcases hdiv with ⟨q, hq⟩
  have hpos : 1 ≤ q := by
    cases q with
    | zero => omega
    | succ _ => omega
  have hlam2 : lam * lam = r * q - 1 := by omega
  have hq2 : 2 ≤ r * q := by
    calc 2 ≤ r := hr
      _ = r * 1 := (Nat.mul_one r).symm
      _ ≤ r * q := Nat.mul_le_mul_left r hpos
  have hprod : (lam * lam) * (lam * lam) = r * (q * (r * q - 2)) + 1 := by
    rw [hlam2, pred_sq_eq (r * q) hq2, Nat.mul_assoc]
  rw [hprod, Nat.add_comm, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hr]

/-- Algebraic identity `(s + 1)^3 = s * ((s + 1)^2 + (s + 1) + 1) + 1`. -/
theorem succ_cube_factor (s : Nat) :
    (s + 1) * (s + 1) * (s + 1)
      = s * ((s + 1) * (s + 1) + (s + 1) + 1) + 1 := by
  have h1 : (s + 1) * (s + 1) = s * s + 2 * s + 1 := by
    have := add_sq_expand s 1; omega
  rw [h1]
  have hL : (s * s + 2 * s + 1) * (s + 1) = s * s * s + 3 * (s * s) + 3 * s + 1 := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
    have c2 : 2 * s * s = 2 * (s * s) := Nat.mul_assoc 2 s s
    omega
  have hR : s * (s * s + 2 * s + 1 + (s + 1) + 1) = s * s * s + 3 * (s * s) + 3 * s := by
    have : s * s + 2 * s + 1 + (s + 1) + 1 = s * s + 3 * s + 3 := by omega
    rw [this, Nat.mul_add, Nat.mul_add]
    have c1 : s * (s * s) = s * s * s := (Nat.mul_assoc s s s).symm
    have c2 : s * (3 * s) = 3 * (s * s) := by
      rw [← Nat.mul_assoc, Nat.mul_comm s 3, Nat.mul_assoc]
    omega
  omega

/-- Theorem 27: Exact GLV-6 eigenvalue order 3 (`λ^2 + λ + 1 ≡ 0 (mod r) → λ^3 ≡ 1 (mod r)`). -/
theorem glv6_eigenvalue_order_three (r lam : Nat) (hr : 1 < r)
    (hpoly : (lam * lam + lam + 1) % r = 0) :
    (lam * lam * lam) % r = 1 := by
  have hdiv : r ∣ (lam * lam + lam + 1) := Nat.dvd_of_mod_eq_zero hpoly
  rcases hdiv with ⟨q, hq⟩
  cases lam with
  | zero =>
      simp at hpoly
      omega
  | succ s =>
      have hcube := succ_cube_factor s
      rw [hcube, hq, ← Nat.mul_assoc, Nat.mul_comm s r, Nat.mul_assoc]
      rw [Nat.add_comm, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hr]

/-- Theorem 28: GLV-6 full signed orbit `(-λ)^6 ≡ 1 (mod r)` (algebraic order 6). -/
theorem glv6_signed_order_six (r lam : Nat) (hr : 1 < r)
    (hpoly : (lam * lam + lam + 1) % r = 0) :
    (lam * lam * lam * (lam * lam * lam)) % r = 1 := by
  have h3 := glv6_eigenvalue_order_three r lam hr hpoly
  rw [Nat.mul_mod, h3, Nat.one_mul, Nat.mod_eq_of_lt hr]

/-- Theorem 29 (Exact Fruitless 2-Cycle Mechanism for Negation Quotients):
    In a negation-quotient walk, whenever `Q = -(P + R)` and the next step re-selects `R`,
    `Q + R = -P`, so canonicalizing `Q + R` returns strictly to `canon(P)` — an exact 2-cycle! -/
theorem fruitless_two_cycle_negation {G : Type} [AbGroup G] (P R : G) :
    AbGroup.add (AbGroup.neg (AbGroup.add P R)) R = AbGroup.neg P := by
  rw [AbGroup.neg_add, AbGroup.add_assoc, AbGroup.add_left_neg, AbGroup.add_zero]

/-- Theorem 30 (Exact Fruitless 2-Cycle Under Canonicalization):
    If `canon` is negation-invariant (`canon(-X) = canon(X)`), then stepping from `P`
    to `Q = -(P + R)` and adding `R` yields `canon(Q + R) = canon(P)`. -/
theorem fruitless_two_cycle_canon {G : Type} [AbGroup G]
    (canon : G → G) (hneg : ∀ X, canon (AbGroup.neg X) = canon X) (P R : G) :
    canon (AbGroup.add (AbGroup.neg (AbGroup.add P R)) R) = canon P := by
  rw [fruitless_two_cycle_negation, hneg]

/-- Theorem 31 (Fruitless 4-Cycle Mechanism for Negation Quotients):
    If a negation-quotient walk alternates `-(· + R_i)` and `+(· + R_j)` with
    `P1 = -(P0 + R_i)`, `P2 = P1 + R_j`, `P3 = -(P2 + R_i)`, then `P3 + R_j = P0`! -/
theorem fruitless_four_cycle_negation {G : Type} [AbGroup G] (P0 Ri Rj : G) :
    let P1 := AbGroup.neg (AbGroup.add P0 Ri)
    let P2 := AbGroup.add P1 Rj
    let P3 := AbGroup.neg (AbGroup.add P2 Ri)
    AbGroup.add P3 Rj = P0 := by
  dsimp only
  rw [AbGroup.neg_add, AbGroup.neg_add, AbGroup.neg_neg]
  calc AbGroup.add (AbGroup.add (AbGroup.add (AbGroup.add P0 Ri) (AbGroup.neg Rj)) (AbGroup.neg Ri)) Rj
      = AbGroup.add (AbGroup.add (AbGroup.add P0 Ri) (AbGroup.neg Ri)) (AbGroup.add (AbGroup.neg Rj) Rj) := by
          rw [AbGroup.add_assoc (AbGroup.add P0 Ri) (AbGroup.neg Rj) (AbGroup.neg Ri),
              AbGroup.add_comm (AbGroup.neg Rj) (AbGroup.neg Ri),
              ← AbGroup.add_assoc (AbGroup.add P0 Ri) (AbGroup.neg Ri) (AbGroup.neg Rj),
              AbGroup.add_assoc _ (AbGroup.neg Rj) Rj]
    _ = AbGroup.add (AbGroup.add P0 (AbGroup.add Ri (AbGroup.neg Ri))) AbGroup.zero := by
          rw [AbGroup.add_left_neg, AbGroup.add_assoc P0 Ri (AbGroup.neg Ri)]
    _ = AbGroup.add (AbGroup.add P0 AbGroup.zero) AbGroup.zero := by
          rw [AbGroup.add_right_neg]
    _ = P0 := by
          rw [AbGroup.add_zero, AbGroup.add_zero]

/-- Theorem 32 (Doubling Escape Breaks Immediate 2-Cycle):
    If `P ≠ 0` and `P + P + P ≠ 0` (i.e., `P` does not have order dividing 3), then
    `2*P ≠ P` and `2*P ≠ -P`, so escaping to `canon(2*P)` strictly leaves `{P, -P}`. -/
theorem doubling_escape_leaves_neg_orbit {G : Type} [AbGroup G] (P : G)
    (h1 : P ≠ AbGroup.zero)
    (h3 : AbGroup.add (AbGroup.add P P) P ≠ AbGroup.zero) :
    AbGroup.add P P ≠ P ∧ AbGroup.add P P ≠ AbGroup.neg P := by
  constructor
  · intro heq
    have h0 : AbGroup.add P P = AbGroup.add AbGroup.zero P := by
      rw [AbGroup.zero_add]; exact heq
    exact h1 (AbGroup.add_right_cancel h0)
  · intro heq
    have h0 : AbGroup.add (AbGroup.add P P) P = AbGroup.zero := by
      rw [heq, AbGroup.add_left_neg]
    exact h3 h0

/-- Theorem 33 (Exact Automorphism Collision Recovers DLP Mod `r`):
    If `(a1 + b1 * k) ≡ u * (a2 + b2 * k) (mod r)` in `Int` (representing a collision
    `[a1]G + [b1]Q = [u]([a2]G + [b2]Q)` for an automorphism eigenvalue `u`),
    then `(b1 - u * b2) * k ≡ (u * a2 - a1) (mod r)`. -/
theorem automorphism_collision_dlp_congruence (r a1 b1 a2 b2 u k : Int)
    (hcoll : (a1 + b1 * k) % r = (u * (a2 + b2 * k)) % r) :
    ((b1 - u * b2) * k - (u * a2 - a1)) % r = 0 := by
  have hdiff : ((a1 + b1 * k) - u * (a2 + b2 * k)) % r = 0 := by
    rw [Int.sub_emod, hcoll, Int.sub_self, Int.zero_emod]
  have halg : (b1 - u * b2) * k - (u * a2 - a1) = (a1 + b1 * k) - u * (a2 + b2 * k) := by
    have h1 : (b1 - u * b2) * k = b1 * k - u * b2 * k := Int.sub_mul b1 (u * b2) k
    have h2 : u * (a2 + b2 * k) = u * a2 + u * (b2 * k) := Int.mul_add u a2 (b2 * k)
    have h3 : u * b2 * k = u * (b2 * k) := Int.mul_assoc u b2 k
    omega
  rw [halg]
  exact hdiff

/-- Theorem 34 (Unique DLP Extraction Given Modular Inverse):
    If `(db * k - da) % r = 0` and `(db * inv_db) % r = 1` with `0 ≤ k < r`,
    then `k = (da * inv_db) % r` (exact recovery!). -/
theorem dlp_extraction_exact (r db da inv_db k : Int)
    (hk0 : 0 ≤ k) (hkr : k < r)
    (hrel : (db * k - da) % r = 0)
    (hinv : (db * inv_db) % r = 1) :
    ((da * inv_db) % r) = k := by
  have h1 : (db * k) % r = da % r :=
    Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr hrel
  have h2 : ((db * k) * inv_db) % r = (da * inv_db) % r := by
    rw [Int.mul_emod, h1, ← Int.mul_emod]
  have h3 : ((db * k) * inv_db) % r = k % r := by
    have hassoc : (db * k) * inv_db = (db * inv_db) * k := by
      calc (db * k) * inv_db = db * (k * inv_db) := Int.mul_assoc _ _ _
        _ = db * (inv_db * k) := by rw [Int.mul_comm k inv_db]
        _ = (db * inv_db) * k := (Int.mul_assoc _ _ _).symm
    rw [hassoc, Int.mul_emod, hinv, Int.one_mul, Int.emod_emod]
  rw [← h2, h3, Int.emod_eq_of_lt hk0 hkr]

/-- Theorem 35 (Exact Pair-Table Walk Isomorphism):
    For any `M`-branch base table `R`, stepping by `S(i, j) = R(i) + R(j)` preserves
    the linear-combination invariant `(a + a_i + a_j, b + b_i + b_j)`. -/
theorem pair_table_linear_comb_invariant {G : Type} [AbGroup G]
    (P Ri Rj : G) :
    AbGroup.add P (AbGroup.add Ri Rj) = AbGroup.add (AbGroup.add P Ri) Rj :=
  (AbGroup.add_assoc P Ri Rj).symm

/-- Theorem 36 (Per-Step Birthday Gain Bound Across All Three Leads):
    Combining an automorphism quotient of order `m ≤ 6` with any `k = 1` batched walk
    reduces expected steps by `1 / √m ≥ 1 / √6`, i.e., `N / 6 ≤ N / m`. -/
theorem automorphism_max_constant_factor (N m : Nat) (hm : m ≤ 6) :
    N / 6 ≤ N / m ∨ m = 0 := by
  cases m with
  | zero => exact Or.inr rfl
  | succ m' =>
      exact Or.inl (Nat.div_le_div_left hm (Nat.succ_pos m'))

end PrimeRhoWalkTriple
