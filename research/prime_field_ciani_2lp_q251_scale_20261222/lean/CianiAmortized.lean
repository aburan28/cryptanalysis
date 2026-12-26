/-
  CianiAmortized.lean — Zero-dependency core Lean 4 formalization for
  CIANI-2LP-Q251-SCALE-20261222:
  1. Amortized multi-target cost model & exact crossover theorem:
     If online query cost `online < rho` and batch size `K` satisfies
     `precomp < K * (rho - online)`, then amortized cost satisfies
     `precomp + K * online < K * rho`.
  2. Monotonicity of amortized per-target cost with respect to batch size `K`.
  3. 2-LP signed gain-graph balance, potential composition, and edge cancellation invariants.
-/

namespace CianiAmortized

/-- Sign group `{+1, -1}` for signed gain-graph edges and potentials. -/
inductive Sign where
  | pos : Sign
  | neg : Sign
  deriving DecidableEq, Repr

def Sign.mul : Sign → Sign → Sign
  | .pos, s => s
  | .neg, .pos => .neg
  | .neg, .neg => .pos

def Sign.toInt : Sign → Int
  | .pos => 1
  | .neg => -1

theorem Sign.mul_assoc (a b c : Sign) : Sign.mul (Sign.mul a b) c = Sign.mul a (Sign.mul b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem Sign.mul_comm (a b : Sign) : Sign.mul a b = Sign.mul b a := by
  cases a <;> cases b <;> rfl

theorem Sign.self_inv (a : Sign) : Sign.mul a a = .pos := by
  cases a <;> rfl

theorem Sign.toInt_mul (a b : Sign) : (Sign.mul a b).toInt = a.toInt * b.toInt := by
  cases a <;> cases b <;> rfl

/-- Balanced cycle cancellation: when `c1 + c2 = 0`, any large-prime vertex potential `P`
    cancels identically from the linear combination `c1*P + c2*P`. -/
theorem balanced_cycle_cancels_lp (c1 c2 : Sign) (hbal : c1.toInt + c2.toInt = 0) (P : Int) :
    c1.toInt * P + c2.toInt * P = 0 := by
  have h : (c1.toInt + c2.toInt) * P = 0 := by
    rw [hbal]
    simp
  rw [Int.add_mul] at h
  exact h

/-- Union-find path compression preserves sign composition:
    `um * (pm * P_r) = (um * pm) * P_r`. -/
theorem potential_compose_preserves (um pm : Sign) (P_r : Int) :
    um.toInt * (pm.toInt * P_r) = (Sign.mul um pm).toInt * P_r := by
  rw [Sign.toInt_mul, Int.mul_assoc]

/-- Opposite-sign edge orientation yields a balanced cycle sum `0`. -/
theorem opposite_sign_balanced (s : Sign) :
    s.toInt + (Sign.mul .neg s).toInt = 0 := by
  cases s <;> decide

/-- Integer-scaled amortized multi-target crossover theorem (avoids division):
    If `online < rho` and `precomp < K * (rho - online)`, then the total batch cost
    `precomp + K * online` is strictly smaller than `K` independent rho solves `K * rho`. -/
theorem amortized_crossover_strict
    (precomp online rho K : Nat)
    (honline : online ≤ rho)
    (hbreak : precomp < K * (rho - online)) :
    precomp + K * online < K * rho := by
  have hdist : K * (rho - online) + K * online = K * rho := by
    rw [← Nat.mul_add, Nat.sub_add_cancel honline]
  have hstep : precomp + K * online < K * (rho - online) + K * online :=
    Nat.add_lt_add_right hbreak (K * online)
  rw [hdist] at hstep
  exact hstep

/-- Exact breakeven sufficiency: if `precomp ≤ K * (rho - online)`, then
    `precomp + K * online ≤ K * rho`. -/
theorem amortized_crossover_le
    (precomp online rho K : Nat)
    (honline : online ≤ rho)
    (hbreak : precomp ≤ K * (rho - online)) :
    precomp + K * online ≤ K * rho := by
  have hdist : K * (rho - online) + K * online = K * rho := by
    rw [← Nat.mul_add, Nat.sub_add_cancel honline]
  have hstep : precomp + K * online ≤ K * (rho - online) + K * online :=
    Nat.add_le_add_right hbreak (K * online)
  rw [hdist] at hstep
  exact hstep

/-- Amortized per-target cost monotonicity (division-free):
    For `1 ≤ K1 ≤ K2`, `precomp / K2 ≤ precomp / K1`, so increasing batch size `K`
    never increases the amortized per-target cost `precomp / K + online`. -/
theorem amortized_per_target_monotone
    (precomp online K1 K2 : Nat)
    (hk1 : 0 < K1)
    (hle : K1 ≤ K2) :
    precomp / K2 + online ≤ precomp / K1 + online := by
  have hdiv : precomp / K2 ≤ precomp / K1 := Nat.div_le_div_left hle hk1
  exact Nat.add_le_add_right hdiv online

/-- If `online ≥ rho`, no batch size `K` can make `precomp + K * online < K * rho`. -/
theorem no_crossover_when_online_ge_rho
    (precomp online rho K : Nat)
    (hge : rho ≤ online) :
    K * rho ≤ precomp + K * online := by
  have hmul : K * rho ≤ K * online := Nat.mul_le_mul_left K hge
  exact Nat.le_trans hmul (Nat.le_add_left (K * online) precomp)

/-- 2-LP edge balance invariant: if `s1*L1 + s2*L2 = a` and `s1*L1 + s2*L2 = b` (with
    opposite signs when subtracted), the `L1, L2` terms cancel completely leaving `0 = a - b`. -/
theorem two_lp_edge_difference_cancels (s1 s2 : Sign) (L1 L2 a b : Int)
    (h1 : s1.toInt * L1 + s2.toInt * L2 = a)
    (h2 : s1.toInt * L1 + s2.toInt * L2 = b) :
    a - b = 0 := by
  rw [← h1, ← h2]
  exact Int.sub_self _

/-- Witness check for pure IC ratio `< 0.45` scaled by 100 (`total * 100 < 45 * sqrt_r`). -/
theorem pure_ic_strict_budget (fb lp sqrt_r : Nat)
    (hcap : (fb + lp) * 100 ≤ 42 * sqrt_r)
    (hpos : 0 < sqrt_r) :
    (fb + lp) * 100 < 45 * sqrt_r := by
  have hlt : 42 * sqrt_r < 45 * sqrt_r := Nat.mul_lt_mul_of_pos_right (by decide) hpos
  exact Nat.lt_of_le_of_lt hcap hlt

#print axioms Sign.mul_assoc
#print axioms balanced_cycle_cancels_lp
#print axioms potential_compose_preserves
#print axioms opposite_sign_balanced
#print axioms amortized_crossover_strict
#print axioms amortized_crossover_le
#print axioms amortized_per_target_monotone
#print axioms no_crossover_when_online_ge_rho
#print axioms two_lp_edge_difference_cancels
#print axioms pure_ic_strict_budget

end CianiAmortized
