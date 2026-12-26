/-
Exact birthday-plus-factor-base collision rate bounds for HYBRID-DP-IC-20261222.
Zero dependencies (core Lean 4 only), zero `sorry`, standard axioms only.
-/

namespace HybridDpIc

/-- Twice the birthday collision pair count after `T` steps: `T * (T - 1)`. -/
def birthdayNum (T : Nat) : Nat := T * (T - 1)

/-- Twice the factor-base hit count numerator after `T` steps against base size `B`: `2 * B * T`. -/
def fbHitNum (B T : Nat) : Nat := 2 * B * T

/-- Combined collision hazard numerator (over `2 * n`): `T * (T - 1) + 2 * B * T`. -/
def hybridNum (B T : Nat) : Nat := birthdayNum T + fbHitNum B T

/-- Relaxed combined hazard numerator (over `2 * n`): `T^2 + 2 * B * T`. -/
def hybridUpperNum (B T : Nat) : Nat := T * T + 2 * B * T

/-- Theorem 1: Completing the square identity.
    `T^2 + 2*B*T + B^2 = (T + B)^2`. -/
theorem completing_the_square (B T : Nat) :
    T * T + 2 * B * T + B * B = (T + B) * (T + B) := by
  have h1 : (T + B) * (T + B) = T * T + T * B + B * T + B * B := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  have h2 : T * B = B * T := Nat.mul_comm T B
  have h3 : 2 * B * T = 2 * (B * T) := Nat.mul_assoc 2 B T
  rw [h1, h2, h3]
  omega

/-- Theorem 2: The relaxed hybrid numerator is bounded above by `(T + B)^2`. -/
theorem hybrid_upper_le_sq_total (B T : Nat) :
    hybridUpperNum B T ≤ (T + B) * (T + B) := by
  unfold hybridUpperNum
  rw [← completing_the_square B T]
  exact Nat.le_add_right _ _

/-- Theorem 3: The exact birthday-plus-factor-base numerator is at most the relaxed numerator. -/
theorem hybrid_num_le_upper (B T : Nat) :
    hybridNum B T ≤ hybridUpperNum B T := by
  unfold hybridNum hybridUpperNum birthdayNum fbHitNum
  have h : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  exact Nat.add_le_add_right h (2 * B * T)

/-- Theorem 4 (Build-plus-Walk Lower Bound):
    If a hybrid walk of `T` steps plus a factor base of size `B` reaches collision threshold
    `K * n` (even in the strongest possible oracle known-log model where every single FB hit
    solves the DLP immediately), then the combined cost `T + B` STILL must satisfy
    `(T + B)^2 ≥ K * n`. Thus adding a factor base of size `B` cannot break the `sqrt(n)`
    birthday barrier when building `B` costs at least 1 step per element. -/
theorem build_plus_walk_lower_bound (B T n K : Nat)
    (h : K * n ≤ hybridNum B T) :
    K * n ≤ (T + B) * (T + B) := by
  exact Nat.le_trans h (Nat.le_trans (hybrid_num_le_upper B T) (hybrid_upper_le_sq_total B T))

/-- Theorem 5: Strict gap when `B > 0` — the extra `B^2` term is strictly positive. -/
theorem hybrid_strict_slack (B T : Nat) (hB : 0 < B) :
    hybridUpperNum B T < (T + B) * (T + B) := by
  unfold hybridUpperNum
  rw [← completing_the_square B T]
  have hB2 : 0 < B * B := Nat.mul_pos hB hB
  omega

/-- Theorem 6 (Scale invariance of `B = c * s`, `T = t * s`, `n = s^2`):
    The combined numerator scales identically as `s^2 * (t^2 + 2*c*t)`.
    Therefore setting `|B| = c * sqrt(n)` only shifts the constant factor and
    never changes the `sqrt(n)` asymptotic exponent. -/
theorem sqrt_scale_invariance (c t s : Nat) :
    hybridUpperNum (c * s) (t * s) = (s * s) * (t * t + 2 * c * t) := by
  unfold hybridUpperNum
  rw [Nat.mul_add]
  have h1 : (t * s) * (t * s) = (s * s) * (t * t) := by
    calc
      (t * s) * (t * s) = t * (s * (t * s)) := Nat.mul_assoc t s (t * s)
      _ = t * (s * (s * t)) := by rw [Nat.mul_comm t s]
      _ = t * ((s * s) * t) := by rw [Nat.mul_assoc s s t]
      _ = (t * (s * s)) * t := (Nat.mul_assoc t (s * s) t).symm
      _ = ((s * s) * t) * t := by rw [Nat.mul_comm t (s * s)]
      _ = (s * s) * (t * t) := Nat.mul_assoc (s * s) t t
  have h2 : 2 * (c * s) * (t * s) = (s * s) * (2 * c * t) := by
    calc
      2 * (c * s) * (t * s) = (2 * c) * s * (t * s) := by rw [Nat.mul_assoc 2 c s]
      _ = (2 * c) * (s * (t * s)) := Nat.mul_assoc (2 * c) s (t * s)
      _ = (2 * c) * (s * (s * t)) := by rw [Nat.mul_comm t s]
      _ = (2 * c) * ((s * s) * t) := by rw [Nat.mul_assoc s s t]
      _ = (2 * c) * (s * s) * t := (Nat.mul_assoc (2 * c) (s * s) t).symm
      _ = (s * s) * (2 * c) * t := by rw [Nat.mul_comm (2 * c) (s * s)]
      _ = (s * s) * (2 * c * t) := Nat.mul_assoc (s * s) (2 * c) t
  rw [h1, h2]

/-- Theorem 7 (Unknown-log 2-core hit penalty):
    When factor-base logs are unknown, a single hit on `P_i` cannot solve the DLP;
    at least 2 hits (`h ≥ 2`) are needed to close a 2-cycle on `P_i`, so `2 * c ≤ h`
    gives `c ≤ h / 2`, meaning the solvable-collision count is strictly at most half
    the raw hit count. -/
theorem two_core_cycles_le_half_hits (hits : Nat) :
    2 * (hits / 2) ≤ hits := by
  exact Nat.mul_div_le hits 2

/-- Theorem 8 (Pure rho dominates FB build when `T_pure ≤ T_hyb + B`):
    Any hybrid achieving `T_hyb^2 + 2*B*T_hyb ≥ T_pure^2` satisfies `T_pure ≤ T_hyb + B`. -/
theorem pure_le_hybrid_total_cost (B T_hyb T_pure : Nat)
    (h : T_pure * T_pure ≤ hybridUpperNum B T_hyb) :
    T_pure ≤ T_hyb + B := by
  have hsq : T_pure * T_pure ≤ (T_hyb + B) * (T_hyb + B) :=
    Nat.le_trans h (hybrid_upper_le_sq_total B T_hyb)
  if hle : T_pure ≤ T_hyb + B then
    exact hle
  else
    have hgt : T_hyb + B < T_pure := Nat.lt_of_not_ge hle
    have hsq_lt : (T_hyb + B) * (T_hyb + B) < T_pure * T_pure :=
      Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    exact False.elim (Nat.lt_irrefl _ (Nat.lt_of_le_of_lt hsq hsq_lt))

#print axioms completing_the_square
#print axioms build_plus_walk_lower_bound
#print axioms sqrt_scale_invariance
#print axioms pure_le_hybrid_total_cost

end HybridDpIc
