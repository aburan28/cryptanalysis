/-
  MultiTargetBatchIC.lean
  Zero-dependency core Lean 4 formalization of the exact multi-target amortized
  crossover inequalities comparing pure batch index calculus (`K * t_q + t_setup`)
  against independent single-target Pollard rho (`K * s`) and true shared-DP
  multi-target Pollard rho (`sqrt(K * n)`).
-/

namespace MultiTargetBatchIC

/-- Total cost of pure batch IC for `K` targets with one-time setup `t_setup`
    and per-target online query cost `t_q`. -/
def icTotal (tSetup tQuery K : Nat) : Nat :=
  K * tQuery + tSetup

/-- Total cost of `K` independent single-target Pollard rho solves. -/
def rhoIndTotal (s K : Nat) : Nat :=
  K * s

/-- Exact crossover vs independent rho: when `t_q < s`, pure batch IC strictly
    beats `K * s` iff `t_setup < K * (s - t_q)`. -/
theorem ic_beats_rho_ind_iff (tSetup tQuery s K : Nat) (h : tQuery < s) :
    icTotal tSetup tQuery K < rhoIndTotal s K ↔ tSetup < K * (s - tQuery) := by
  unfold icTotal rhoIndTotal
  have hmul : K * (s - tQuery) = K * s - K * tQuery := Nat.mul_sub_left_distrib K s tQuery
  have hle : K * tQuery ≤ K * s := Nat.mul_le_mul_left K (Nat.le_of_lt h)
  omega

/-- If `t_q ≥ s`, pure batch IC can NEVER beat independent rho for any `K`. -/
theorem ic_never_beats_rho_ind_of_ge (tSetup tQuery s K : Nat) (h : s ≤ tQuery) :
    rhoIndTotal s K ≤ icTotal tSetup tQuery K := by
  unfold icTotal rhoIndTotal
  have hle : K * s ≤ K * tQuery := Nat.mul_le_mul_left K h
  omega

/-- Monotonicity of the independent-rho advantage in `K`: once IC beats `K * s`,
    it beats `K' * s` for every `K' ≥ K` whenever `t_q ≤ s`. -/
theorem ic_beats_rho_ind_mono (tSetup tQuery s K K' : Nat)
    (hq : tQuery ≤ s) (hK : K ≤ K') (hwin : icTotal tSetup tQuery K < rhoIndTotal s K) :
    icTotal tSetup tQuery K' < rhoIndTotal s K' := by
  unfold icTotal rhoIndTotal at *
  have hdiff : K * (s - tQuery) ≤ K' * (s - tQuery) := Nat.mul_le_mul_right (s - tQuery) hK
  have h1 : K * (s - tQuery) = K * s - K * tQuery := Nat.mul_sub_left_distrib K s tQuery
  have h2 : K' * (s - tQuery) = K' * s - K' * tQuery := Nat.mul_sub_left_distrib K' s tQuery
  have hle1 : K * tQuery ≤ K * s := Nat.mul_le_mul_left K hq
  have hle2 : K' * tQuery ≤ K' * s := Nat.mul_le_mul_left K' hq
  omega

/-- Exact squared crossover vs true multi-target Pollard rho (`sqrt(K * n)`):
    `(K * t_q + t_setup)^2 < K * n` expands to the quadratic inequality
    `K^2 * t_q^2 + 2 * K * t_q * t_setup + t_setup^2 < K * n`. -/
theorem ic_beats_sqrt_kn_expand (tSetup tQuery K n : Nat) :
    (icTotal tSetup tQuery K) * (icTotal tSetup tQuery K) < K * n ↔
      K * K * tQuery * tQuery + 2 * K * tQuery * tSetup + tSetup * tSetup < K * n := by
  unfold icTotal
  have h1 : (K * tQuery) * (K * tQuery) = K * K * tQuery * tQuery := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  have h2 : (K * tQuery) * tSetup + tSetup * (K * tQuery) = 2 * K * tQuery * tSetup := by
    rw [Nat.mul_comm tSetup (K * tQuery), ← Nat.two_mul]
    simp only [Nat.mul_comm, Nat.mul_assoc]
  have hexp : (K * tQuery + tSetup) * (K * tQuery + tSetup) =
      K * K * tQuery * tQuery + 2 * K * tQuery * tSetup + tSetup * tSetup := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
    omega
  rw [hexp]

/-- Necessary upper bound on `K` for pure batch IC to beat `sqrt(K * n)`:
    if `(K * t_q + t_setup)^2 < K * n`, then `K * t_q^2 < n`. -/
theorem ic_beats_sqrt_kn_upper_bound (tSetup tQuery K n : Nat)
    (hwin : (icTotal tSetup tQuery K) * (icTotal tSetup tQuery K) < K * n) :
    K * (tQuery * tQuery) < n := by
  rw [ic_beats_sqrt_kn_expand] at hwin
  have h1 : K * (K * (tQuery * tQuery)) ≤
      K * K * tQuery * tQuery + 2 * K * tQuery * tSetup + tSetup * tSetup := by
    have : K * (K * (tQuery * tQuery)) = K * K * tQuery * tQuery := by
      simp only [Nat.mul_assoc]
    rw [this]
    omega
  have h2 : K * (K * (tQuery * tQuery)) < K * n := Nat.lt_of_le_of_lt h1 hwin
  exact Nat.lt_of_mul_lt_mul_left h2

/-- Necessary lower bound on `K` for pure batch IC to beat `sqrt(K * n)`:
    if `(K * t_q + t_setup)^2 < K * n`, then `t_setup^2 < K * n`. -/
theorem ic_beats_sqrt_kn_lower_bound (tSetup tQuery K n : Nat)
    (hwin : (icTotal tSetup tQuery K) * (icTotal tSetup tQuery K) < K * n) :
    tSetup * tSetup < K * n := by
  rw [ic_beats_sqrt_kn_expand] at hwin
  omega

/-- Combined finite window theorem: pure batch IC can beat `sqrt(K * n)` ONLY inside
    the bounded interval `t_setup^2 < K * n` and `K * t_q^2 < n`.
    In particular, whenever `t_setup * t_q ≥ n` (asymptotic barrier), NO `K` exists! -/
theorem ic_impossible_when_setup_times_query_ge_n (tSetup tQuery K n : Nat)
    (hprod : n ≤ tSetup * tQuery) :
    K * n ≤ (icTotal tSetup tQuery K) * (icTotal tSetup tQuery K) := by
  unfold icTotal
  have hmid : (K * tQuery) * tSetup + tSetup * (K * tQuery) = 2 * K * tQuery * tSetup := by
    rw [Nat.mul_comm tSetup (K * tQuery), ← Nat.two_mul]
    simp only [Nat.mul_comm, Nat.mul_assoc]
  have hge : 2 * K * tQuery * tSetup ≤
      (K * tQuery + tSetup) * (K * tQuery + tSetup) := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
    omega
  have hkn : K * n ≤ K * (tSetup * tQuery) := Nat.mul_le_mul_left K hprod
  have hcomm : K * (tSetup * tQuery) = K * tQuery * tSetup := by
    simp only [Nat.mul_left_comm, Nat.mul_comm]
  have h2 : K * tQuery * tSetup ≤ 2 * K * tQuery * tSetup := by
    rw [Nat.mul_assoc 2, Nat.two_mul, Nat.add_mul]
    omega
  omega

#print axioms ic_beats_rho_ind_iff
#print axioms ic_never_beats_rho_ind_of_ge
#print axioms ic_beats_rho_ind_mono
#print axioms ic_beats_sqrt_kn_expand
#print axioms ic_beats_sqrt_kn_upper_bound
#print axioms ic_beats_sqrt_kn_lower_bound
#print axioms ic_impossible_when_setup_times_query_ge_n

end MultiTargetBatchIC
