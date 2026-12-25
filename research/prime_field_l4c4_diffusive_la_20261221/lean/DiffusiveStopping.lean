/-
  DiffusiveStopping.lean
  Core Lean 4 formalization (zero external dependencies, no Mathlib, 0 sorry) for
  L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221:

  (a) Finite-field linear subspace rank-increment drift identity:
      Out of q^B ambient vectors in F_q^B, a k-dimensional row span has q^k
      redundant vectors and q^B - q^k rank-incrementing vectors, giving strictly
      positive drift for 2 <= q and k < B, strict decay with k, and absorption at k = B.
  (b) Universal rank-dimension stopping floor tau >= B - 1 (and intermediate
      causal-slack lower bound (B - 1) - R(t0) <= tau - t0) for every sequential
      stopping schedule over single-row arrivals.
  (c) Bellman optimal-stopping / verification-batch threshold monotonicity in
      batch rank-check cost c_check.
-/

namespace DiffusiveStopping

/-! ## Part (a): Finite-Field Linear Subspace Rank-Increment Drift Identity -/

/-- Cardinality of the ambient vector space `F_q^B`. -/
def ambientCard (q B : Nat) : Nat := q ^ B

/-- Cardinality of a `k`-dimensional spanned linear subspace `W ⊆ F_q^B`. -/
def subspaceCard (q k : Nat) : Nat := q ^ k

/-- Number of non-redundant vectors `v ∈ F_q^B \ W` that increment rank `k -> k + 1`. -/
def nonRedundantCount (q B k : Nat) : Nat := q ^ B - q ^ k

theorem pow_pos_of_pos {q : Nat} (hq : 0 < q) : ∀ n : Nat, 0 < q ^ n
  | 0 => by simp [Nat.pow_zero]
  | n + 1 => by
      rw [Nat.pow_succ]
      exact Nat.mul_pos (pow_pos_of_pos hq n) hq

theorem pow_strict_step {q k : Nat} (hq : 2 ≤ q) : q ^ k < q ^ (k + 1) := by
  have hpos : 0 < q ^ k := pow_pos_of_pos (Nat.lt_of_lt_of_le (by decide : 0 < 2) hq) k
  have hmul : q ^ k * 2 ≤ q ^ k * q := Nat.mul_le_mul_left (q ^ k) hq
  rw [Nat.pow_succ]
  omega

theorem pow_le_pow_of_le {q : Nat} (hq : 1 ≤ q) {a b : Nat} (hab : a ≤ b) : q ^ a ≤ q ^ b := by
  induction hab with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
      have hpos : 0 < q ^ m := pow_pos_of_pos (Nat.lt_of_lt_of_le (by decide : 0 < 1) hq) m
      have hstep : q ^ m * 1 ≤ q ^ m * q := Nat.mul_le_mul_left (q ^ m) hq
      rw [Nat.pow_succ]
      omega

theorem pow_lt_pow_of_lt {q : Nat} (hq : 2 ≤ q) {k B : Nat} (hkB : k < B) : q ^ k < q ^ B := by
  have h1 : q ^ k < q ^ (k + 1) := pow_strict_step hq
  have h2 : q ^ (k + 1) ≤ q ^ B :=
    pow_le_pow_of_le (Nat.le_trans (by decide : 1 ≤ 2) hq) (Nat.succ_le_of_lt hkB)
  exact Nat.lt_of_lt_of_le h1 h2

/-- Exact partition of `F_q^B` into `q^k` redundant vectors and `q^B - q^k` rank-incrementing vectors. -/
theorem rank_increment_drift_partition {q B k : Nat} (hq : 2 ≤ q) (hkB : k ≤ B) :
    subspaceCard q k + nonRedundantCount q B k = ambientCard q B := by
  unfold subspaceCard nonRedundantCount ambientCard
  have hle : q ^ k ≤ q ^ B :=
    pow_le_pow_of_le (Nat.le_trans (by decide : 1 ≤ 2) hq) hkB
  omega

/-- Strictly positive rank-increment drift for `k < B` and absorbing zero drift at `k = B`. -/
theorem rank_increment_drift_positive_absorbing {q B k : Nat} (hq : 2 ≤ q) (hkB : k < B) :
    0 < nonRedundantCount q B k ∧ nonRedundantCount q B B = 0 := by
  unfold nonRedundantCount
  have hlt : q ^ k < q ^ B := pow_lt_pow_of_lt hq hkB
  constructor
  · omega
  · omega

/-- Quantitative lower bound `(q - 1) * q^k <= q^B - q^k` for `k < B`. -/
theorem rank_increment_drift_lower_bound {q B k : Nat} (hq : 2 ≤ q) (hkB : k < B) :
    (q - 1) * (q ^ k) ≤ nonRedundantCount q B k := by
  unfold nonRedundantCount
  have hle : q ^ (k + 1) ≤ q ^ B :=
    pow_le_pow_of_le (Nat.le_trans (by decide : 1 ≤ 2) hq) (Nat.succ_le_of_lt hkB)
  rw [Nat.pow_succ] at hle
  have hsub : (q - 1) * (q ^ k) + q ^ k = q * (q ^ k) := by
    have hq1 : (q - 1) + 1 = q := by omega
    calc
      (q - 1) * (q ^ k) + q ^ k = (q - 1) * (q ^ k) + 1 * (q ^ k) := by simp
      _ = ((q - 1) + 1) * (q ^ k) := by rw [← Nat.add_mul]
      _ = q * (q ^ k) := by rw [hq1]
  have hcomm : q * (q ^ k) = (q ^ k) * q := Nat.mul_comm q (q ^ k)
  omega

/-- Strict drift decay as rank grows: `k1 < k2 <= B` implies fewer rank-incrementing vectors. -/
theorem rank_increment_drift_strict_decay {q B k1 k2 : Nat}
    (hq : 2 ≤ q) (hk12 : k1 < k2) (hk2B : k2 ≤ B) :
    nonRedundantCount q B k2 < nonRedundantCount q B k1 := by
  unfold nonRedundantCount
  have h12 : q ^ k1 < q ^ k2 := pow_lt_pow_of_lt hq hk12
  have h2B : q ^ k2 ≤ q ^ B :=
    pow_le_pow_of_le (Nat.le_trans (by decide : 1 ≤ 2) hq) hk2B
  omega

/-! ## Part (b): Universal Rank-Dimension Stopping Floor `tau >= B - 1` -/

/-- Any sequential relation-collection trajectory starts at rank `0` and increments rank by at most `1` per row. -/
def ValidRankTrajectory (R : Nat → Nat) : Prop :=
  R 0 = 0 ∧ ∀ t : Nat, R (t + 1) ≤ R t + 1

theorem rank_le_steps {R : Nat → Nat} (hR : ValidRankTrajectory R) :
    ∀ t : Nat, R t ≤ t
  | 0 => by
      have h0 : R 0 = 0 := hR.1
      omega
  | t + 1 => by
      have ih : R t ≤ t := rank_le_steps hR t
      have hstep : R (t + 1) ≤ R t + 1 := hR.2 t
      omega

theorem rank_growth_bounded_interval {R : Nat → Nat} (hR : ValidRankTrajectory R)
    (t0 : Nat) : ∀ delta : Nat, R (t0 + delta) ≤ R t0 + delta
  | 0 => by simp
  | delta + 1 => by
      have ih : R (t0 + delta) ≤ R t0 + delta := rank_growth_bounded_interval hR t0 delta
      have hstep : R (t0 + delta + 1) ≤ R (t0 + delta) + 1 := hR.2 (t0 + delta)
      have hassoc : t0 + (delta + 1) = t0 + delta + 1 := by omega
      rw [hassoc]
      omega

/-- Exact lower bound `B - 1 <= tau` for every stopping schedule reaching homogeneous rank `B - 1`. -/
theorem stopping_time_lower_bound {R : Nat → Nat} (hR : ValidRankTrajectory R)
    (B tau : Nat) (hstop : B - 1 ≤ R tau) :
    B - 1 ≤ tau := by
  have hbound : R tau ≤ tau := rank_le_steps hR tau
  exact Nat.le_trans hstop hbound

/-- Causal-slack zero-overshoot bound: from verified rank `R t0` at step `t0`, at least `(B - 1) - R t0` more arrivals are required. -/
theorem causal_slack_zero_overshoot_bound {R : Nat → Nat} (hR : ValidRankTrajectory R)
    (B t0 tau : Nat) (hle : t0 ≤ tau) (hstop : B - 1 ≤ R tau) :
    (B - 1) - R t0 ≤ tau - t0 := by
  have hsplit : t0 + (tau - t0) = tau := by omega
  have hgrow : R (t0 + (tau - t0)) ≤ R t0 + (tau - t0) :=
    rank_growth_bounded_interval hR t0 (tau - t0)
  rw [hsplit] at hgrow
  omega

/-! ## Part (c): Bellman Optimal-Stopping / Batch-Cadence Monotonicity in `c_check` -/

/-- Bellman expected total cost for a verification cadence with `baseCost` query/overshoot work and `checks` batch rank checks. -/
def bellmanBatchCost (baseCost checks cCheck : Nat) : Nat :=
  baseCost + checks * cCheck

/-- Bellman value over two cadences is monotonically non-decreasing in verification cost `c_check`. -/
theorem bellman_value_monotone_in_check_cost
    (b1 n1 b2 n2 c1 c2 : Nat) (hc : c1 ≤ c2) :
    Nat.min (bellmanBatchCost b1 n1 c1) (bellmanBatchCost b2 n2 c1) ≤
    Nat.min (bellmanBatchCost b1 n1 c2) (bellmanBatchCost b2 n2 c2) := by
  unfold bellmanBatchCost
  simp only [Nat.min_def]
  have hm1 : n1 * c1 ≤ n1 * c2 := Nat.mul_le_mul_left n1 hc
  have hm2 : n2 * c1 ≤ n2 * c2 := Nat.mul_le_mul_left n2 hc
  split <;> split <;> omega

/-- Single-crossing comparative statics: if a coarser batch (`checksCoarse <= checksFine`) wins at `c1`, it wins for all `c2 >= c1`. -/
theorem bellman_single_crossing_preference
    (baseFine checksFine baseCoarse checksCoarse c1 c2 : Nat)
    (hchecks : checksCoarse ≤ checksFine)
    (hc : c1 ≤ c2)
    (hpref : bellmanBatchCost baseCoarse checksCoarse c1 ≤ bellmanBatchCost baseFine checksFine c1) :
    bellmanBatchCost baseCoarse checksCoarse c2 ≤ bellmanBatchCost baseFine checksFine c2 := by
  unfold bellmanBatchCost at *
  have hdiff : checksCoarse * (c2 - c1) ≤ checksFine * (c2 - c1) :=
    Nat.mul_le_mul_right (c2 - c1) hchecks
  have hexpCoarse : checksCoarse * c1 + checksCoarse * (c2 - c1) = checksCoarse * c2 := by
    rw [← Nat.mul_add]
    have hadd : c1 + (c2 - c1) = c2 := by omega
    rw [hadd]
  have hexpFine : checksFine * c1 + checksFine * (c2 - c1) = checksFine * c2 := by
    rw [← Nat.mul_add]
    have hadd : c1 + (c2 - c1) = c2 := by omega
    rw [hadd]
  omega

/-- Optimal batch cadence selector choosing between fine cadence `dFine` and coarse cadence `dCoarse` (`dFine <= dCoarse`). -/
def optBatchSize (dFine dCoarse baseFine checksFine baseCoarse checksCoarse cCheck : Nat) : Nat :=
  if bellmanBatchCost baseCoarse checksCoarse cCheck ≤ bellmanBatchCost baseFine checksFine cCheck then
    dCoarse
  else
    dFine

/-- Bellman optimal batch-cadence threshold `optBatchSize` is monotonically non-decreasing in verification batch cost `c_check`. -/
theorem bellman_optimal_threshold_monotone
    (dFine dCoarse baseFine checksFine baseCoarse checksCoarse c1 c2 : Nat)
    (hd : dFine ≤ dCoarse)
    (hchecks : checksCoarse ≤ checksFine)
    (hc : c1 ≤ c2) :
    optBatchSize dFine dCoarse baseFine checksFine baseCoarse checksCoarse c1 ≤
    optBatchSize dFine dCoarse baseFine checksFine baseCoarse checksCoarse c2 := by
  unfold optBatchSize
  by_cases h1 : bellmanBatchCost baseCoarse checksCoarse c1 ≤ bellmanBatchCost baseFine checksFine c1
  · have h2 : bellmanBatchCost baseCoarse checksCoarse c2 ≤ bellmanBatchCost baseFine checksFine c2 :=
      bellman_single_crossing_preference baseFine checksFine baseCoarse checksCoarse c1 c2 hchecks hc h1
    simp [h1, h2]
  · by_cases h2 : bellmanBatchCost baseCoarse checksCoarse c2 ≤ bellmanBatchCost baseFine checksFine c2
    · simp [h1, h2, hd]
    · simp [h1, h2]

end DiffusiveStopping

#print axioms DiffusiveStopping.rank_increment_drift_partition
#print axioms DiffusiveStopping.rank_increment_drift_positive_absorbing
#print axioms DiffusiveStopping.rank_increment_drift_lower_bound
#print axioms DiffusiveStopping.rank_increment_drift_strict_decay
#print axioms DiffusiveStopping.stopping_time_lower_bound
#print axioms DiffusiveStopping.causal_slack_zero_overshoot_bound
#print axioms DiffusiveStopping.bellman_value_monotone_in_check_cost
#print axioms DiffusiveStopping.bellman_single_crossing_preference
#print axioms DiffusiveStopping.bellman_optimal_threshold_monotone
