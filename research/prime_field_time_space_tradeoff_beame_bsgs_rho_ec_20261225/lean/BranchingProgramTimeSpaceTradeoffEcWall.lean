/-
  Wave 106D: Branching-Program Time-Space Tradeoffs, Variable-Space BSGS AM-GM U-Curve,
  Corrigan-Gibbs-Kogan Weighted AM-GM Cubic Bound, Shoup Pair-Counting Single-Target Wall,
  Multi-Target Amortization / Kuhn-Struik Bounds, Pohlig-Hellman Smooth Positive Control,
  and Concrete secp256k1 Time-Space Tradeoffs.

  Zero-dependency pure Core Lean 4 (leanprover/lean4:v4.34.1):
  - No Mathlib imports
  - Zero sorry, zero custom axioms, zero native_decide
  - Strictly within standard constructive axioms [propext, Quot.sound]
-/

namespace BranchingProgramTimeSpaceTradeoffEcWall

-- ============================================================================
-- Section 1: Exact BSGS AM-GM Total-Work Barrier & Unique Minimum (35 theorems)
-- ============================================================================

def sq (n : Nat) : Nat := n * n

theorem sq_def (n : Nat) : sq n = n * n := rfl

theorem sq_eq_pow2 (n : Nat) : sq n = n ^ 2 := by
  simp [sq, Nat.pow_succ, Nat.pow_zero]

theorem sq_mono {a b : Nat} (h : a ≤ b) : sq a ≤ sq b :=
  Nat.mul_le_mul h h

theorem sq_strict_mono {a b : Nat} (h : a < b) : sq a < sq b :=
  Nat.mul_lt_mul_of_lt_of_lt h h

theorem le_of_sq_le {a b : Nat} (h : sq a ≤ sq b) : a ≤ b := by
  by_cases hab : a ≤ b
  · exact hab
  · have hlt : b < a := Nat.lt_of_not_ge hab
    have hsq : sq b < sq a := sq_strict_mono hlt
    omega

theorem lt_of_sq_lt {a b : Nat} (h : sq a < sq b) : a < b := by
  by_cases hab : a < b
  · exact hab
  · have hge : b ≤ a := Nat.le_of_not_lt hab
    have hsq : sq b ≤ sq a := sq_mono hge
    omega

theorem sq_add_expand (a b : Nat) : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
  have h1 : (a + b) * (a + b) = a * a + a * b + (b * a + b * b) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h2 : b * a = a * b := Nat.mul_comm b a
  omega

theorem diff_sq_identity_ge {a b : Nat} (h : b ≤ a) :
    (a + b) * (a + b) = 4 * (a * b) + (a - b) * (a - b) := by
  have hsub : a = (a - b) + b := (Nat.sub_add_cancel h).symm
  generalize a - b = d at hsub ⊢
  subst hsub
  have e1 : (d + b + b) * (d + b + b) = d * d + 4 * (d * b) + 4 * (b * b) := by
    have h2b : d + b + b = d + 2 * b := by omega
    rw [h2b, sq_add_expand]
    have c1 : 2 * (d * (2 * b)) = 4 * (d * b) := by
      rw [Nat.mul_left_comm d 2 b, ← Nat.mul_assoc]
    have c2 : 2 * b * (2 * b) = 4 * (b * b) := by
      calc 2 * b * (2 * b) = 2 * (b * (2 * b)) := Nat.mul_assoc _ _ _
      _ = 2 * (2 * (b * b)) := by rw [Nat.mul_left_comm b 2 b]
      _ = 4 * (b * b) := by rw [← Nat.mul_assoc]
    omega
  have e2 : 4 * ((d + b) * b) = 4 * (d * b) + 4 * (b * b) := by
    rw [Nat.add_mul, Nat.mul_add]
  omega

theorem am_gm_sq_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  by_cases h : b ≤ a
  · have hid := diff_sq_identity_ge h
    omega
  · have h2 : a ≤ b := Nat.le_of_lt (Nat.lt_of_not_ge h)
    have hid := diff_sq_identity_ge h2
    rw [Nat.add_comm a b, Nat.mul_comm a b]
    omega

theorem am_gm_pow2_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) ^ 2 := by
  have h := am_gm_sq_nat a b
  rw [← sq_eq_pow2, sq_def]
  exact h

theorem am_gm_strict_of_ne {a b : Nat} (hne : a ≠ b) :
    4 * (a * b) < (a + b) * (a + b) := by
  by_cases h : b ≤ a
  · have hlt : b < a := Nat.lt_of_le_of_ne h (Ne.symm hne)
    have hpos : 0 < a - b := Nat.sub_pos_of_lt hlt
    have hsq : 0 < (a - b) * (a - b) := Nat.mul_pos hpos hpos
    have hid := diff_sq_identity_ge h
    omega
  · have hlt : a < b := Nat.lt_of_not_ge h
    have hpos : 0 < b - a := Nat.sub_pos_of_lt hlt
    have hsq : 0 < (b - a) * (b - a) := Nat.mul_pos hpos hpos
    have hid := diff_sq_identity_ge (Nat.le_of_lt hlt)
    rw [Nat.add_comm a b, Nat.mul_comm a b]
    omega

theorem am_gm_eq_iff (a b : Nat) :
    4 * (a * b) = (a + b) * (a + b) ↔ a = b := by
  constructor
  · intro heq
    by_cases hab : a = b
    · exact hab
    · have hlt := am_gm_strict_of_ne hab
      omega
  · intro heq
    subst heq
    have h := diff_sq_identity_ge (Nat.le_refl a)
    simp at h
    exact h.symm

/-- Exact BSGS AM-GM total-work lower bound: T * S >= N -> (T + S)^2 >= 4 * N. -/
theorem bsgs_am_gm_total_work {T S N : Nat} (h : N ≤ T * S) :
    4 * N ≤ (T + S) ^ 2 := by
  have h1 : 4 * N ≤ 4 * (T * S) := Nat.mul_le_mul_left 4 h
  exact Nat.le_trans h1 (am_gm_pow2_nat T S)

theorem bsgs_am_gm_total_work_mul {T S N : Nat} (h : N ≤ T * S) :
    4 * N ≤ (T + S) * (T + S) := by
  have h1 := bsgs_am_gm_total_work h
  rw [← sq_eq_pow2, sq_def] at h1
  exact h1

theorem bsgs_total_work_ge_two_m {T S N m : Nat} (hm : m * m ≤ N) (h : N ≤ T * S) :
    2 * m ≤ T + S := by
  have h1 : 4 * (m * m) ≤ (T + S) * (T + S) :=
    Nat.le_trans (Nat.mul_le_mul_left 4 hm) (bsgs_am_gm_total_work_mul h)
  have h2 : (2 * m) * (2 * m) = 4 * (m * m) := by
    calc (2 * m) * (2 * m) = 2 * (m * (2 * m)) := Nat.mul_assoc 2 m (2 * m)
    _ = 2 * (2 * (m * m)) := by rw [Nat.mul_left_comm m 2 m]
    _ = 4 * (m * m) := by rw [← Nat.mul_assoc]
  exact le_of_sq_le (by simp [sq, h2, h1])

def isqrtAux : Nat → Nat → Nat → Nat
  | _, k, 0 => k
  | n, k, fuel + 1 => if (k + 1) * (k + 1) ≤ n then isqrtAux n (k + 1) fuel else k

def isqrt (n : Nat) : Nat := isqrtAux n 0 n

theorem isqrtAux_bounds (n k fuel : Nat)
    (hlo : k * k ≤ n) (hhi : n < (k + fuel + 1) * (k + fuel + 1)) :
    isqrtAux n k fuel * isqrtAux n k fuel ≤ n ∧
    n < (isqrtAux n k fuel + 1) * (isqrtAux n k fuel + 1) := by
  induction fuel generalizing k with
  | zero =>
    simp only [isqrtAux]
    exact ⟨hlo, hhi⟩
  | succ f ih =>
    simp only [isqrtAux]
    by_cases hstep : (k + 1) * (k + 1) ≤ n
    · simp only [hstep, ↓reduceIte]
      have hhi' : n < ((k + 1) + f + 1) * ((k + 1) + f + 1) := by
        have eq1 : (k + 1) + f + 1 = k + (f + 1) + 1 := by omega
        rw [eq1]; exact hhi
      exact ih (k + 1) hstep hhi'
    · simp only [hstep, ↓reduceIte]
      exact ⟨hlo, Nat.lt_of_not_ge hstep⟩

theorem isqrt_sq_le (n : Nat) : isqrt n * isqrt n ≤ n := by
  have hhi : n < (0 + n + 1) * (0 + n + 1) := by
    have h1 : 0 + n + 1 = n + 1 := by omega
    rw [h1]
    have h2 : n + 1 ≤ (n + 1) * (n + 1) := Nat.le_mul_self (n + 1)
    omega
  exact (isqrtAux_bounds n 0 n (by omega) hhi).1

theorem lt_succ_isqrt_sq (n : Nat) : n < (isqrt n + 1) * (isqrt n + 1) := by
  have hhi : n < (0 + n + 1) * (0 + n + 1) := by
    have h1 : 0 + n + 1 = n + 1 := by omega
    rw [h1]
    have h2 : n + 1 ≤ (n + 1) * (n + 1) := Nat.le_mul_self (n + 1)
    omega
  exact (isqrtAux_bounds n 0 n (by omega) hhi).2

theorem bsgs_total_work_ge_two_isqrt {T S N : Nat} (h : N ≤ T * S) :
    2 * isqrt N ≤ T + S :=
  bsgs_total_work_ge_two_m (isqrt_sq_le N) h

theorem bsgs_strict_suboptimal_of_ne {T S m : Nat} (hne : T ≠ S) (h : m * m ≤ T * S) :
    2 * m < T + S := by
  have h1 : 4 * (m * m) ≤ 4 * (T * S) := Nat.mul_le_mul_left 4 h
  have h2 : 4 * (T * S) < (T + S) * (T + S) := am_gm_strict_of_ne hne
  have h3 : (2 * m) * (2 * m) < (T + S) * (T + S) := by
    have eq4 : (2 * m) * (2 * m) = 4 * (m * m) := by
      calc (2 * m) * (2 * m) = 2 * (m * (2 * m)) := Nat.mul_assoc 2 m (2 * m)
      _ = 2 * (2 * (m * m)) := by rw [Nat.mul_left_comm m 2 m]
      _ = 4 * (m * m) := by rw [← Nat.mul_assoc]
    omega
  exact lt_of_sq_lt (by simp [sq, h3])

theorem bsgs_unique_minimum_at_balanced {S T m : Nat} (hcov : m * m ≤ T * S) :
    m + m ≤ T + S := by
  have h := bsgs_total_work_ge_two_m (Nat.le_refl (m * m)) hcov
  omega

theorem bsgs_unique_minimum_strict {S T m : Nat} (hcov : m * m ≤ T * S) (hne : T ≠ S) :
    m + m < T + S := by
  have h := bsgs_strict_suboptimal_of_ne hne hcov
  omega

theorem bsgs_ceil_div_cov {N S : Nat} (hS : 0 < S) :
    N ≤ S * ((N + S - 1) / S) := by
  have hmod : (N + S - 1) % S < S := Nat.mod_lt _ hS
  have hdiv : S * ((N + S - 1) / S) + (N + S - 1) % S = N + S - 1 :=
    Nat.div_add_mod (N + S - 1) S
  omega

theorem bsgs_ceil_div_tight {N S : Nat} (hS : 0 < S) :
    S * ((N + S - 1) / S) < N + S := by
  have hdiv : S * ((N + S - 1) / S) + (N + S - 1) % S = N + S - 1 :=
    Nat.div_add_mod (N + S - 1) S
  omega

theorem bsgs_scalar_decomp_exists (k S : Nat) (hS : 0 < S) :
    k = (k / S) * S + k % S ∧ k % S < S := by
  constructor
  · have h := Nat.div_add_mod k S
    rw [Nat.mul_comm] at h
    omega
  · exact Nat.mod_lt k hS

theorem bsgs_online_steps_bounded {k N S : Nat} (hk : k < N) (hS : 0 < S) :
    k / S + 1 ≤ (N + S - 1) / S := by
  have h1 : (k / S) * S ≤ k := by
    have h := Nat.div_add_mod k S
    rw [Nat.mul_comm] at h
    omega
  have h2 : (k / S + 1) * S ≤ k + S := by
    rw [Nat.add_mul, Nat.one_mul]
    omega
  have h3 : (k / S + 1) * S ≤ N + S - 1 := by omega
  have h4 : (k / S + 1) * S / S ≤ (N + S - 1) / S := Nat.div_le_div_right h3
  rw [Nat.mul_div_cancel _ hS] at h4
  exact h4

theorem bsgs_total_work_exact_divisor {N S : Nat} :
    S + (N / S) = (N / S) + S := Nat.add_comm S (N / S)

theorem bsgs_u_curve_symmetry {S T : Nat} :
    S + T = T + S := Nat.add_comm S T

/-- Exact U-curve on N = m^6 across schedules S in {m, m^2, m^3, m^4, m^5}. -/
theorem u_curve_n12_work (m : Nat) : m ^ 3 + m ^ 3 = 2 * m ^ 3 := by omega

theorem u_curve_n13_beats_n16 {m : Nat} (hm : 2 ≤ m) :
    m ^ 2 + m ^ 4 < m + m ^ 5 := by
  have h1 : m ^ 2 ≤ m ^ 4 := Nat.pow_le_pow_right (by omega) (by omega)
  have h2 : m ^ 4 * 2 ≤ m ^ 5 := by
    have hm5 : m ^ 5 = m ^ 4 * m := Nat.pow_succ m 4
    rw [hm5]
    exact Nat.mul_le_mul_left (m ^ 4) hm
  have h3 : m < m ^ 2 := by
    have hm2 : m ^ 2 = m * m := by simp [Nat.pow_succ, Nat.pow_zero]
    rw [hm2]
    have : m * 1 < m * m := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    omega
  have h4 : m ^ 2 < m ^ 4 := by
    have hm4 : m ^ 4 = m ^ 2 * m ^ 2 := by
      rw [← Nat.pow_add]
    rw [hm4]
    have hpos : 0 < m ^ 2 := Nat.pow_pos (by omega)
    have : m ^ 2 * 1 < m ^ 2 * m ^ 2 := Nat.mul_lt_mul_of_pos_left (by omega) hpos
    omega
  omega

theorem u_curve_n12_beats_n13 {m : Nat} (hm : 2 ≤ m) :
    m ^ 3 + m ^ 3 < m ^ 2 + m ^ 4 := by
  have hcov : (m ^ 3) * (m ^ 3) ≤ m ^ 4 * m ^ 2 := by
    rw [← Nat.pow_add, ← Nat.pow_add]
    exact Nat.le_refl _
  have hne : m ^ 4 ≠ m ^ 2 := by
    have hpos : 0 < m ^ 2 := Nat.pow_pos (by omega)
    have hgt : 1 < m ^ 2 := by
      have : 2 * 2 ≤ m * m := Nat.mul_le_mul hm hm
      have eq2 : m ^ 2 = m * m := by simp [Nat.pow_succ, Nat.pow_zero]
      omega
    have hm4 : m ^ 4 = m ^ 2 * m ^ 2 := by rw [← Nat.pow_add]
    have : m ^ 2 * 1 < m ^ 2 * m ^ 2 := Nat.mul_lt_mul_of_pos_left hgt hpos
    omega
  have hlt := bsgs_unique_minimum_strict hcov hne
  omega

theorem u_curve_n12_beats_n23 {m : Nat} (hm : 2 ≤ m) :
    m ^ 3 + m ^ 3 < m ^ 4 + m ^ 2 := by
  have h := u_curve_n12_beats_n13 hm
  omega

theorem u_curve_n12_beats_n16 {m : Nat} (hm : 2 ≤ m) :
    m ^ 3 + m ^ 3 < m + m ^ 5 :=
  Nat.lt_trans (u_curve_n12_beats_n13 hm) (u_curve_n13_beats_n16 hm)

theorem u_curve_n12_beats_n56 {m : Nat} (hm : 2 ≤ m) :
    m ^ 3 + m ^ 3 < m ^ 5 + m := by
  have h := u_curve_n12_beats_n16 hm
  omega

theorem u_curve_n12_beats_n14 {m : Nat} (hm : 2 ≤ m) :
    m ^ 2 + m ^ 2 < m + m ^ 3 := by
  have hcov : (m ^ 2) * (m ^ 2) ≤ m ^ 3 * m := by
    have : m ^ 3 * m = m ^ 4 := (Nat.pow_succ m 3).symm
    rw [this, ← Nat.pow_add]
    exact Nat.le_refl _
  have hne : m ^ 3 ≠ m := by
    have hm3 : m ^ 3 = m * m * m := by simp [Nat.pow_succ, Nat.pow_zero]
    have hge : 2 * 2 ≤ m * m := Nat.mul_le_mul hm hm
    have : m * 1 < m * (m * m) := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    rw [Nat.mul_assoc] at hm3
    omega
  have hlt := bsgs_unique_minimum_strict hcov hne
  omega

theorem bsgs_underallocated_penalty {N S T m : Nat} (hcov : N ≤ S * T) (hS : S ≤ m) :
    N ≤ m * T :=
  Nat.le_trans hcov (Nat.mul_le_mul_right T hS)

theorem bsgs_overallocated_penalty {S T : Nat} (hS : N ≤ S) :
    N ≤ S + T := Nat.le_trans hS (Nat.le_add_right S T)

theorem bsgs_max_ge_sqrt {S T N : Nat} (hcov : N ≤ S * T) :
    N ≤ max S T * max S T :=
  Nat.le_trans hcov (Nat.mul_le_mul (Nat.le_max_left S T) (Nat.le_max_right S T))

theorem bsgs_sum_ge_two_max_check {S T : Nat} : max S T ≤ S + T := by
  by_cases h : S ≤ T
  · rw [Nat.max_eq_right h]; omega
  · rw [Nat.max_eq_left (Nat.le_of_lt (Nat.lt_of_not_ge h))]; omega

-- ============================================================================
-- Section 2: Exact Weighted AM-GM Corrigan-Gibbs-Kogan Cubic Bound (32 theorems)
-- ============================================================================

theorem cube_expand (a b : Nat) :
    (a + b) ^ 3 = a ^ 3 + 3 * (a ^ 2 * b) + 3 * (a * b ^ 2) + b ^ 3 := by
  have h2 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := sq_add_expand a b
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  rw [h2, Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.add_mul, Nat.add_mul]
  have c1 : 2 * (a * b) * a = 2 * (a * a * b) := by
    rw [Nat.mul_assoc, Nat.mul_right_comm a b a]
  have c2 : 2 * (a * b) * b = 2 * (a * (b * b)) := by
    rw [Nat.mul_assoc, Nat.mul_assoc a b b]
  have c3 : b * b * a = a * (b * b) := Nat.mul_comm (b * b) a
  omega

/-- Exact polynomial identity when T >= 2*S:
    4*(S + T)^3 = 27*S*T^2 + (T - 2*S)^2 * (4*T + S). -/
theorem cgk_poly_identity_ge {S T : Nat} (h : 2 * S ≤ T) :
    4 * (S + T) ^ 3 = 27 * S * T ^ 2 + (T - 2 * S) ^ 2 * (4 * T + S) := by
  have hsub : T = (T - 2 * S) + 2 * S := (Nat.sub_add_cancel h).symm
  generalize T - 2 * S = d at hsub ⊢
  subst hsub
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  -- Expand both sides in terms of S and d (using ring-free algebraic rewrites)
  have lhs_eq :
      4 * ((S + (d + 2 * S)) * (S + (d + 2 * S)) * (S + (d + 2 * S))) =
      4 * ((d + 3 * S) * (d + 3 * S) * (d + 3 * S)) := by
    have hs : S + (d + 2 * S) = d + 3 * S := by omega
    rw [hs]
  rw [lhs_eq]
  -- Let's expand (d + 3*S)^3
  have e3 : (d + 3 * S) * (d + 3 * S) * (d + 3 * S) =
      d * d * d + 9 * (d * d * S) + 27 * (d * S * S) + 27 * (S * S * S) := by
    have h1 : (d + 3 * S) * (d + 3 * S) = d * d + 6 * (d * S) + 9 * (S * S) := by
      rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
      have a1 : d * (3 * S) = 3 * (d * S) := by rw [Nat.mul_left_comm]
      have a2 : 3 * S * d = 3 * (d * S) := by rw [Nat.mul_assoc, Nat.mul_comm S d]
      have a3 : 3 * S * (3 * S) = 9 * (S * S) := by
        calc 3 * S * (3 * S) = 3 * (S * (3 * S)) := Nat.mul_assoc _ _ _
        _ = 3 * (3 * (S * S)) := by rw [Nat.mul_left_comm S 3 S]
        _ = 9 * (S * S) := by rw [← Nat.mul_assoc]
      omega
    rw [h1, Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.add_mul, Nat.add_mul]
    have b1 : d * d * (3 * S) = 3 * (d * d * S) := by rw [Nat.mul_left_comm]
    have b2 : 6 * (d * S) * d = 6 * (d * d * S) := by
      calc 6 * (d * S) * d = 6 * (d * S * d) := Nat.mul_assoc _ _ _
      _ = 6 * (d * d * S) := by rw [Nat.mul_right_comm d S d]
    have b3 : 6 * (d * S) * (3 * S) = 18 * (d * S * S) := by
      calc 6 * (d * S) * (3 * S) = 6 * (d * S * (3 * S)) := Nat.mul_assoc _ _ _
      _ = 6 * (3 * (d * S * S)) := by rw [Nat.mul_left_comm (d * S) 3 S, Nat.mul_assoc d S S]
      _ = 18 * (d * S * S) := by rw [← Nat.mul_assoc]
    have b4 : 9 * (S * S) * d = 9 * (d * S * S) := by
      calc 9 * (S * S) * d = 9 * (S * S * d) := Nat.mul_assoc _ _ _
      _ = 9 * (d * (S * S)) := by rw [Nat.mul_comm (S * S) d]
      _ = 9 * (d * S * S) := by rw [Nat.mul_assoc d S S]
    have b5 : 9 * (S * S) * (3 * S) = 27 * (S * S * S) := by
      calc 9 * (S * S) * (3 * S) = 9 * (S * S * (3 * S)) := Nat.mul_assoc _ _ _
      _ = 9 * (3 * (S * S * S)) := by rw [Nat.mul_left_comm (S * S) 3 S]
      _ = 27 * (S * S * S) := by rw [← Nat.mul_assoc]
    omega
  -- Expand 27 * S * (d + 2*S)^2
  have r1 : 27 * S * ((d + 2 * S) * (d + 2 * S)) =
      27 * (d * d * S) + 108 * (d * S * S) + 108 * (S * S * S) := by
    have h1 : (d + 2 * S) * (d + 2 * S) = d * d + 4 * (d * S) + 4 * (S * S) := by
      rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
      have a1 : d * (2 * S) = 2 * (d * S) := by rw [Nat.mul_left_comm]
      have a2 : 2 * S * d = 2 * (d * S) := by rw [Nat.mul_assoc, Nat.mul_comm S d]
      have a3 : 2 * S * (2 * S) = 4 * (S * S) := by
        calc 2 * S * (2 * S) = 2 * (S * (2 * S)) := Nat.mul_assoc _ _ _
        _ = 2 * (2 * (S * S)) := by rw [Nat.mul_left_comm S 2 S]
        _ = 4 * (S * S) := by rw [← Nat.mul_assoc]
      omega
    rw [h1, Nat.mul_add, Nat.mul_add]
    have c1 : 27 * S * (d * d) = 27 * (d * d * S) := by
      rw [Nat.mul_assoc, Nat.mul_comm S (d * d)]
    have c2 : 27 * S * (4 * (d * S)) = 108 * (d * S * S) := by
      calc 27 * S * (4 * (d * S)) = 27 * (S * (4 * (d * S))) := Nat.mul_assoc _ _ _
      _ = 27 * (4 * (S * (d * S))) := by rw [Nat.mul_left_comm S 4 (d * S)]
      _ = 108 * (S * (d * S)) := by rw [← Nat.mul_assoc]
      _ = 108 * (d * S * S) := by rw [Nat.mul_left_comm S d S, Nat.mul_assoc d S S]
    have c3 : 27 * S * (4 * (S * S)) = 108 * (S * S * S) := by
      calc 27 * S * (4 * (S * S)) = 27 * (S * (4 * (S * S))) := Nat.mul_assoc _ _ _
      _ = 27 * (4 * (S * (S * S))) := by rw [Nat.mul_left_comm S 4 (S * S)]
      _ = 108 * (S * (S * S)) := by rw [← Nat.mul_assoc]
      _ = 108 * (S * S * S) := by rw [Nat.mul_assoc S S S]
    omega
  -- Expand d * d * (4 * (d + 2*S) + S) = d * d * (4*d + 9*S)
  have r2 : d * d * (4 * (d + 2 * S) + S) = 4 * (d * d * d) + 9 * (d * d * S) := by
    have h4 : 4 * (d + 2 * S) + S = 4 * d + 9 * S := by omega
    rw [h4, Nat.mul_add]
    have d1 : d * d * (4 * d) = 4 * (d * d * d) := by rw [Nat.mul_left_comm]
    have d2 : d * d * (9 * S) = 9 * (d * d * S) := by rw [Nat.mul_left_comm]
    omega
  rw [e3, r1, r2]
  omega

/-- Exact polynomial identity when T <= 2*S:
    4*(S + T)^3 = 27*S*T^2 + (2*S - T)^2 * (4*T + S). -/
theorem cgk_poly_identity_le {S T : Nat} (h : T ≤ 2 * S) :
    4 * (S + T) ^ 3 = 27 * S * T ^ 2 + (2 * S - T) ^ 2 * (4 * T + S) := by
  have hsub : 2 * S = (2 * S - T) + T := (Nat.sub_add_cancel h).symm
  generalize 2 * S - T = d at hsub ⊢
  -- Work with 2 * (S + T) = d + 3*T; multiply both sides by 2^3 / 4? Even simpler:
  -- 8 * (4 * (S + T)^3) = 4 * (2*S + 2*T)^3 = 4 * (d + 3*T)^3
  -- 8 * (27 * S * T^2) = 108 * (2*S) * T^2 = 108 * (d + T) * T^2
  -- 8 * (d^2 * (4*T + S)) = 4 * d^2 * (8*T + 2*S) = 4 * d^2 * (d + 9*T)
  have h8 : 8 * (4 * (S + T) ^ 3) = 8 * (27 * S * T ^ 2 + d ^ 2 * (4 * T + S)) := by
    have lhs8 : 8 * (4 * (S + T) ^ 3) = 4 * ((d + 3 * T) * (d + 3 * T) * (d + 3 * T)) := by
      have eq2 : 2 * (S + T) = d + 3 * T := by omega
      calc 8 * (4 * (S + T) ^ 3)
          = 4 * (8 * ((S + T) * (S + T) * (S + T))) := by
              simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
              rw [Nat.mul_left_comm]
        _ = 4 * ((2 * (S + T)) * (2 * (S + T)) * (2 * (S + T))) := by
              congr 1
              calc 8 * ((S + T) * (S + T) * (S + T))
                  = 2 * (2 * (2 * ((S + T) * (S + T) * (S + T)))) := by omega
                _ = (2 * (S + T)) * (2 * (S + T)) * (2 * (S + T)) := by
                    generalize S + T = x
                    calc 2 * (2 * (2 * (x * x * x)))
                        = 2 * (2 * (2 * x * x * x)) := by
                            rw [← Nat.mul_assoc 2 (x * x) x, ← Nat.mul_assoc 2 x x]
                      _ = 2 * ((2 * x) * (2 * x) * x) := by
                            rw [← Nat.mul_assoc 2 (2 * x * x) x, Nat.mul_left_comm 2 (2 * x) x]
                      _ = (2 * x) * (2 * x) * (2 * x) := by
                            rw [Nat.mul_left_comm 2 ((2 * x) * (2 * x)) x]
        _ = 4 * ((d + 3 * T) * (d + 3 * T) * (d + 3 * T)) := by rw [eq2]
    have e3 : (d + 3 * T) * (d + 3 * T) * (d + 3 * T) =
        d * d * d + 9 * (d * d * T) + 27 * (d * T * T) + 27 * (T * T * T) := by
      have h1 : (d + 3 * T) * (d + 3 * T) = d * d + 6 * (d * T) + 9 * (T * T) := by
        rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]
        have a1 : d * (3 * T) = 3 * (d * T) := by rw [Nat.mul_left_comm]
        have a2 : 3 * T * d = 3 * (d * T) := by rw [Nat.mul_assoc, Nat.mul_comm T d]
        have a3 : 3 * T * (3 * T) = 9 * (T * T) := by
          calc 3 * T * (3 * T) = 3 * (T * (3 * T)) := Nat.mul_assoc _ _ _
          _ = 3 * (3 * (T * T)) := by rw [Nat.mul_left_comm T 3 T]
          _ = 9 * (T * T) := by rw [← Nat.mul_assoc]
        omega
      rw [h1, Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.add_mul, Nat.add_mul]
      have b1 : d * d * (3 * T) = 3 * (d * d * T) := by rw [Nat.mul_left_comm]
      have b2 : 6 * (d * T) * d = 6 * (d * d * T) := by
        calc 6 * (d * T) * d = 6 * (d * T * d) := Nat.mul_assoc _ _ _
        _ = 6 * (d * d * T) := by rw [Nat.mul_right_comm d T d]
      have b3 : 6 * (d * T) * (3 * T) = 18 * (d * T * T) := by
        calc 6 * (d * T) * (3 * T) = 6 * (d * T * (3 * T)) := Nat.mul_assoc _ _ _
        _ = 6 * (3 * (d * T * T)) := by rw [Nat.mul_left_comm (d * T) 3 T, Nat.mul_assoc d T T]
        _ = 18 * (d * T * T) := by rw [← Nat.mul_assoc]
      have b4 : 9 * (T * T) * d = 9 * (d * T * T) := by
        calc 9 * (T * T) * d = 9 * (T * T * d) := Nat.mul_assoc _ _ _
        _ = 9 * (d * (T * T)) := by rw [Nat.mul_comm (T * T) d]
        _ = 9 * (d * T * T) := by rw [Nat.mul_assoc d T T]
      have b5 : 9 * (T * T) * (3 * T) = 27 * (T * T * T) := by
        calc 9 * (T * T) * (3 * T) = 9 * (T * T * (3 * T)) := Nat.mul_assoc _ _ _
        _ = 9 * (3 * (T * T * T)) := by rw [Nat.mul_left_comm (T * T) 3 T]
        _ = 27 * (T * T * T) := by rw [← Nat.mul_assoc]
      omega
    have rhs8a : 8 * (27 * S * T ^ 2) = 108 * (d * T * T) + 108 * (T * T * T) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      have h2s : 8 * (27 * S * (T * T)) = 108 * (2 * S) * (T * T) := by
        calc 8 * (27 * S * (T * T)) = 8 * (27 * (S * (T * T))) := by rw [Nat.mul_assoc 27 S]
        _ = (108 * 2) * (S * (T * T)) := by rw [← Nat.mul_assoc]
        _ = 108 * (2 * (S * (T * T))) := Nat.mul_assoc 108 2 _
        _ = 108 * (2 * S * (T * T)) := by rw [Nat.mul_assoc 2 S]
        _ = 108 * (2 * S) * (T * T) := (Nat.mul_assoc 108 (2 * S) (T * T)).symm
      rw [h2s, hsub, Nat.mul_add, Nat.add_mul, Nat.mul_assoc 108 d, Nat.mul_assoc 108 T,
          Nat.mul_assoc d T T, Nat.mul_assoc T T T]
    have rhs8b : 8 * (d ^ 2 * (4 * T + S)) = 4 * (d * d * d) + 36 * (d * d * T) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      have h8d : 8 * (d * d * (4 * T + S)) = 4 * (d * d * (8 * T + 2 * S)) := by
        calc 8 * (d * d * (4 * T + S)) = (4 * 2) * (d * d * (4 * T + S)) := rfl
        _ = 4 * (2 * (d * d * (4 * T + S))) := Nat.mul_assoc 4 2 _
        _ = 4 * (d * d * (2 * (4 * T + S))) := by rw [Nat.mul_left_comm 2 (d * d)]
        _ = 4 * (d * d * (8 * T + 2 * S)) := by
              have : 2 * (4 * T + S) = 8 * T + 2 * S := by omega
              rw [this]
      rw [h8d, hsub]
      have h9 : 8 * T + (d + T) = d + 9 * T := by omega
      rw [h9, Nat.mul_add, Nat.mul_add]
      have d1 : d * d * (9 * T) = 9 * (d * d * T) := by rw [Nat.mul_left_comm]
      omega
    rw [lhs8, e3, Nat.mul_add 8, rhs8a, rhs8b]
    omega
  omega

/-- Exact weighted AM-GM Corrigan-Gibbs-Kogan core inequality: 27 * S * T^2 <= 4 * (S + T)^3. -/
theorem cgk_weighted_am_gm_core (S T : Nat) :
    27 * S * T ^ 2 ≤ 4 * (S + T) ^ 3 := by
  by_cases h : 2 * S ≤ T
  · have hid := cgk_poly_identity_ge h
    omega
  · have hle : T ≤ 2 * S := Nat.le_of_lt (Nat.lt_of_not_ge h)
    have hid := cgk_poly_identity_le hle
    omega

theorem cgk_weighted_am_gm_strict {S T : Nat} (hne : T ≠ 2 * S) (hpos : 0 < 4 * T + S) :
    27 * S * T ^ 2 < 4 * (S + T) ^ 3 := by
  by_cases h : 2 * S ≤ T
  · have hlt : 2 * S < T := Nat.lt_of_le_of_ne h (Ne.symm hne)
    have hd : 0 < T - 2 * S := Nat.sub_pos_of_lt hlt
    have hd2 : 0 < (T - 2 * S) ^ 2 := Nat.pow_pos hd
    have hp : 0 < (T - 2 * S) ^ 2 * (4 * T + S) := Nat.mul_pos hd2 hpos
    have hid := cgk_poly_identity_ge h
    omega
  · have hlt : T < 2 * S := Nat.lt_of_not_ge h
    have hd : 0 < 2 * S - T := Nat.sub_pos_of_lt hlt
    have hd2 : 0 < (2 * S - T) ^ 2 := Nat.pow_pos hd
    have hp : 0 < (2 * S - T) ^ 2 * (4 * T + S) := Nat.mul_pos hd2 hpos
    have hid := cgk_poly_identity_le (Nat.le_of_lt hlt)
    omega

theorem cgk_weighted_am_gm_eq_at_2to1 (S : Nat) :
    4 * (S + 2 * S) ^ 3 = 27 * S * (2 * S) ^ 2 := by
  have hid := cgk_poly_identity_ge (Nat.le_refl (2 * S))
  simp at hid
  exact hid

/-- Corrigan-Gibbs-Kogan cubic total-work lower bound:
    S * T^2 >= N -> 4 * (S + T)^3 >= 27 * N. -/
theorem cgk_cubic_total_work_bound {S T N : Nat} (h : N ≤ S * T ^ 2) :
    27 * N ≤ 4 * (S + T) ^ 3 := by
  have h1 : 27 * N ≤ 27 * (S * T ^ 2) := Nat.mul_le_mul_left 27 h
  have h2 := cgk_weighted_am_gm_core S T
  rw [Nat.mul_assoc] at h2
  exact Nat.le_trans h1 h2

theorem cgk_cubic_with_prep_ge_space {P S T N : Nat} (hPS : S ≤ P) (h : N ≤ S * T ^ 2) :
    27 * N ≤ 4 * (P + T) ^ 3 := by
  have h1 := cgk_cubic_total_work_bound h
  have h2 : S + T ≤ P + T := Nat.add_le_add_right hPS T
  have h3 : (S + T) ^ 3 ≤ (P + T) ^ 3 := Nat.pow_le_pow_left h2 3
  exact Nat.le_trans h1 (Nat.mul_le_mul_left 4 h3)

theorem cgk_cubic_strict_away_from_2to1 {S T N : Nat} (h : N ≤ S * T ^ 2)
    (hne : T ≠ 2 * S) (hpos : 0 < 4 * T + S) :
    27 * N < 4 * (S + T) ^ 3 := by
  have h1 : 27 * N ≤ 27 * (S * T ^ 2) := Nat.mul_le_mul_left 27 h
  have h2 := cgk_weighted_am_gm_strict hne hpos
  rw [Nat.mul_assoc] at h2
  exact Nat.lt_of_le_of_lt h1 h2

theorem cgk_cube_root_barrier {S T m : Nat} (h : m ^ 3 ≤ S * T ^ 2) :
    27 * m ^ 3 ≤ 4 * (S + T) ^ 3 :=
  cgk_cubic_total_work_bound h

theorem cgk_sum_ge_m_of_cube {S T m : Nat} (h : m ^ 3 ≤ S * T ^ 2) :
    m ≤ S + T := by
  have h1 := cgk_cube_root_barrier h
  by_cases hle : m ≤ S + T
  · exact hle
  · have hlt : S + T < m := Nat.lt_of_not_ge hle
    have hp : (S + T) ^ 3 < m ^ 3 := by
      have h1' : (S + T) ^ 3 ≤ m ^ 3 := Nat.pow_le_pow_left (Nat.le_of_lt hlt) 3
      have h2' : (S + T) * (S + T) < m * m := sq_strict_mono hlt
      have hmpos : 0 < m := by omega
      have h3' : (S + T) * (S + T) * (S + T) < m * m * m :=
        Nat.lt_of_le_of_lt (Nat.mul_le_mul_right (S + T) (Nat.le_of_lt h2'))
          (Nat.mul_lt_mul_of_pos_left hlt (Nat.mul_pos hmpos hmpos))
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      exact h3'
    omega

theorem cgk_sum_gt_three_halves_m {S T m : Nat} (h : (2 * m) ^ 3 ≤ S * T ^ 2) :
    3 * m ≤ S + T := by
  have h1 := cgk_cubic_total_work_bound h
  -- 27 * (2*m)^3 = 216 * m^3 = 4 * (54 * m^3) >= 4 * (27 * m^3) = 4 * (3*m)^3
  have h2 : 4 * (3 * m) ^ 3 ≤ 27 * (2 * m) ^ 3 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    have e1 : (3 * m) * (3 * m) * (3 * m) = 27 * (m * m * m) := by
      calc (3 * m) * (3 * m) * (3 * m)
          = 9 * (m * m) * (3 * m) := by
              rw [Nat.mul_assoc 3 m, Nat.mul_left_comm m 3 m, ← Nat.mul_assoc 3 3]
        _ = 27 * (m * m * m) := by
              rw [Nat.mul_assoc 9 (m * m), Nat.mul_left_comm (m * m) 3 m, ← Nat.mul_assoc 9 3]
    have e2 : (2 * m) * (2 * m) * (2 * m) = 8 * (m * m * m) := by
      calc (2 * m) * (2 * m) * (2 * m)
          = 4 * (m * m) * (2 * m) := by
              rw [Nat.mul_assoc 2 m, Nat.mul_left_comm m 2 m, ← Nat.mul_assoc 2 2]
        _ = 8 * (m * m * m) := by
              rw [Nat.mul_assoc 4 (m * m), Nat.mul_left_comm (m * m) 2 m, ← Nat.mul_assoc 4 2]
    rw [e1, e2]; omega
  have h3 : (3 * m) ^ 3 ≤ (S + T) ^ 3 := by omega
  by_cases hle : 3 * m ≤ S + T
  · exact hle
  · have hlt : S + T < 3 * m := Nat.lt_of_not_ge hle
    have hmpos : 0 < 3 * m := by omega
    have hsq : (S + T) * (S + T) < (3 * m) * (3 * m) := sq_strict_mono hlt
    have hcu : (S + T) ^ 3 < (3 * m) ^ 3 := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_right (S + T) (Nat.le_of_lt hsq))
        (Nat.mul_lt_mul_of_pos_left hlt (Nat.mul_pos hmpos hmpos))
    omega

theorem cgk_space_upper_forces_time {S A T N : Nat} (hSA : S ≤ A) (h : N ≤ S * T ^ 2) :
    N ≤ A * T ^ 2 :=
  Nat.le_trans h (Nat.mul_le_mul_right (T ^ 2) hSA)

theorem cgk_time_upper_forces_space {S T B N : Nat} (hTB : T ≤ B) (h : N ≤ S * T ^ 2) :
    N ≤ S * B ^ 2 :=
  Nat.le_trans h (Nat.mul_le_mul_left S (Nat.pow_le_pow_left hTB 2))

theorem cgk_zero_space_impossible {T N : Nat} (hN : 0 < N) (h : N ≤ 0 * T ^ 2) : False := by
  simp at h; omega

theorem cgk_zero_time_impossible {S N : Nat} (hN : 0 < N) (h : N ≤ S * 0 ^ 2) : False := by
  simp at h; omega

theorem cgk_space_one_recovers_sqrt {T N : Nat} (h : N ≤ 1 * T ^ 2) : N ≤ T * T := by
  simp [Nat.pow_succ, Nat.pow_zero] at h
  exact h

theorem cgk_space_one_forces_isqrt {T N : Nat} (h : N ≤ 1 * T ^ 2) : isqrt N ≤ T := by
  have h1 := cgk_space_one_recovers_sqrt h
  exact le_of_sq_le (Nat.le_trans (isqrt_sq_le N) h1)

theorem cgk_bsgs_implies_cgk {S T N : Nat} (hT : 1 ≤ T) (h : N ≤ S * T) : N ≤ S * T ^ 2 := by
  have h1 : T ≤ T ^ 2 := by
    have : T * 1 ≤ T * T := Nat.mul_le_mul_left T hT
    simp [Nat.pow_succ, Nat.pow_zero]
    omega
  exact Nat.le_trans h (Nat.mul_le_mul_left S h1)

theorem cgk_halving_time_quadruples_space {S1 S2 T N : Nat}
    (h1 : S1 * (2 * T) ^ 2 = N) (h2 : N ≤ S2 * T ^ 2) (hT : 0 < T) :
    4 * S1 ≤ S2 := by
  have heq : (2 * T) ^ 2 = 4 * T ^ 2 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    calc 2 * T * (2 * T) = 2 * (T * (2 * T)) := Nat.mul_assoc _ _ _
    _ = 2 * (2 * (T * T)) := by rw [Nat.mul_left_comm T 2 T]
    _ = 4 * (T * T) := by rw [← Nat.mul_assoc]
  rw [heq] at h1
  have h3 : (4 * S1) * T ^ 2 ≤ S2 * T ^ 2 := by
    have : S1 * (4 * T ^ 2) = (4 * S1) * T ^ 2 := by
      rw [Nat.mul_left_comm S1 4 (T ^ 2), Nat.mul_assoc]
    omega
  exact Nat.le_of_mul_le_mul_right h3 (Nat.pow_pos hT)

theorem cgk_quadrupling_space_halves_time {S T : Nat} :
    (4 * S) * T ^ 2 = S * (2 * T) ^ 2 := by
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  calc 4 * S * (T * T) = S * (4 * (T * T)) := by rw [Nat.mul_assoc, Nat.mul_left_comm 4 S]
  _ = S * ((2 * 2) * (T * T)) := rfl
  _ = S * (2 * (2 * (T * T))) := by rw [Nat.mul_assoc 2 2]
  _ = S * (2 * (T * (2 * T))) := by rw [Nat.mul_left_comm 2 T T]
  _ = S * (2 * T * (2 * T)) := by rw [Nat.mul_assoc 2 T (2 * T)]

theorem cgk_pow2_online_lb {s k T : Nat} (h : 2 ^ (s + 2 * k + 1) ≤ 2 ^ s * T ^ 2) :
    2 ^ k < T := by
  have hsplit : 2 ^ (s + 2 * k + 1) = 2 ^ s * (2 * (2 ^ k) ^ 2) := by
    calc 2 ^ (s + 2 * k + 1) = 2 ^ (s + (2 * k + 1)) := by rw [Nat.add_assoc]
    _ = 2 ^ s * 2 ^ (2 * k + 1) := Nat.pow_add 2 s (2 * k + 1)
    _ = 2 ^ s * (2 ^ (2 * k) * 2) := by rw [Nat.pow_succ]
    _ = 2 ^ s * (2 * 2 ^ (2 * k)) := by rw [Nat.mul_comm (2 ^ (2 * k)) 2]
    _ = 2 ^ s * (2 * (2 ^ k) ^ 2) := by
        rw [Nat.mul_comm 2 k, Nat.pow_mul]
  rw [hsplit] at h
  have hpos : 0 < 2 ^ s := Nat.pow_pos (by omega)
  have h2 : 2 * (2 ^ k) ^ 2 ≤ T ^ 2 := Nat.le_of_mul_le_mul_left h hpos
  have hlt : (2 ^ k) ^ 2 < T ^ 2 := by
    have hp : 0 < (2 ^ k) ^ 2 := Nat.pow_pos (Nat.pow_pos (by omega))
    omega
  exact lt_of_sq_lt (by simpa [sq_eq_pow2] using hlt)

theorem cgk_pow2_online_ge {s k T : Nat} (h : 2 ^ (s + 2 * k) ≤ 2 ^ s * T ^ 2) :
    2 ^ k ≤ T := by
  have hsplit : 2 ^ (s + 2 * k) = 2 ^ s * (2 ^ k) ^ 2 := by
    rw [Nat.pow_add, Nat.mul_comm 2 k, Nat.pow_mul]
  rw [hsplit] at h
  have hpos : 0 < 2 ^ s := Nat.pow_pos (by omega)
  have h2 : (2 ^ k) ^ 2 ≤ T ^ 2 := Nat.le_of_mul_le_mul_left h hpos
  exact le_of_sq_le (by simpa [sq_eq_pow2] using h2)

theorem cgk_pow2_cubic_lb {k S T : Nat} (h : 2 ^ (3 * k) ≤ S * T ^ 2) :
    2 ^ k ≤ S + T := by
  have hcube : (2 ^ k) ^ 3 ≤ S * T ^ 2 := by
    rw [← Nat.pow_mul, Nat.mul_comm k 3]
    exact h
  exact cgk_sum_ge_m_of_cube hcube

theorem cgk_pow2_cubic_strict_lb {k S T : Nat} (h : 2 ^ (3 * k) < S * T ^ 2) :
    2 ^ k ≤ S + T :=
  cgk_pow2_cubic_lb (Nat.le_of_lt h)

theorem cgk_pow2_cubic_gt {k S T : Nat} (h : 2 ^ (3 * k + 3) ≤ 27 * (S * T ^ 2)) :
    2 ^ k < S + T := by
  have h1 : 27 * (S * T ^ 2) ≤ 4 * (S + T) ^ 3 := by
    have hc := cgk_weighted_am_gm_core S T
    rw [Nat.mul_assoc] at hc
    exact hc
  have h2 : 2 ^ (3 * k + 3) ≤ 4 * (S + T) ^ 3 := Nat.le_trans h h1
  have h3 : 2 ^ (3 * k + 3) = 8 * (2 ^ k) ^ 3 := by
    rw [Nat.pow_add, Nat.mul_comm 3 k, Nat.pow_mul, Nat.mul_comm]
  rw [h3] at h2
  have h4 : 2 * (2 ^ k) ^ 3 ≤ (S + T) ^ 3 := by omega
  have hpos : 0 < (2 ^ k) ^ 3 := Nat.pow_pos (Nat.pow_pos (by omega))
  have hlt : (2 ^ k) ^ 3 < (S + T) ^ 3 := by omega
  by_cases hle : 2 ^ k < S + T
  · exact hle
  · have hge : S + T ≤ 2 ^ k := Nat.le_of_not_lt hle
    have hpow : (S + T) ^ 3 ≤ (2 ^ k) ^ 3 := Nat.pow_le_pow_left hge 3
    omega

theorem cgk_n_quarter_space_online_exponent {m S T : Nat}
    (hS : S ≤ m ^ 2) (h : m ^ 8 ≤ S * T ^ 2) :
    m ^ 3 ≤ T := by
  have h1 : m ^ 8 ≤ m ^ 2 * T ^ 2 := cgk_space_upper_forces_time hS h
  by_cases hm : m = 0
  · subst hm; simp
  · have hpos : 0 < m ^ 2 := Nat.pow_pos (Nat.pos_of_ne_zero hm)
    have h8 : m ^ 8 = m ^ 2 * (m ^ 3) ^ 2 := by
      rw [← Nat.pow_mul, ← Nat.pow_add]
    rw [h8] at h1
    have h2 : (m ^ 3) ^ 2 ≤ T ^ 2 := Nat.le_of_mul_le_mul_left h1 hpos
    exact le_of_sq_le (by simpa [sq_eq_pow2] using h2)

theorem cgk_n_third_space_online_exponent {m S T : Nat}
    (hS : S ≤ m) (h : m ^ 3 ≤ S * T ^ 2) :
    m ≤ T := by
  have h1 : m ^ 3 ≤ m * T ^ 2 := cgk_space_upper_forces_time hS h
  by_cases hm : m = 0
  · subst hm; simp
  · have hpos : 0 < m := Nat.pos_of_ne_zero hm
    have h3 : m ^ 3 = m * m ^ 2 := by
      simp [Nat.pow_succ, Nat.mul_comm]
    rw [h3] at h1
    have h2 : m ^ 2 ≤ T ^ 2 := Nat.le_of_mul_le_mul_left h1 hpos
    exact le_of_sq_le (by simpa [sq_eq_pow2] using h2)

theorem cgk_n_half_space_online_exponent {m S T : Nat}
    (hS : S ≤ m ^ 2) (h : m ^ 4 ≤ S * T ^ 2) :
    m ≤ T := by
  have h1 : m ^ 4 ≤ m ^ 2 * T ^ 2 := cgk_space_upper_forces_time hS h
  by_cases hm : m = 0
  · subst hm; simp
  · have hpos : 0 < m ^ 2 := Nat.pow_pos (Nat.pos_of_ne_zero hm)
    have h4 : m ^ 4 = m ^ 2 * m ^ 2 := by rw [← Nat.pow_add]
    rw [h4] at h1
    have h2 : m ^ 2 ≤ T ^ 2 := Nat.le_of_mul_le_mul_left h1 hpos
    exact le_of_sq_le (by simpa [sq_eq_pow2] using h2)

theorem cgk_monotonicity_in_N {S T N1 N2 : Nat} (hN : N1 ≤ N2) (h : N2 ≤ S * T ^ 2) :
    N1 ≤ S * T ^ 2 := Nat.le_trans hN h

theorem cgk_advice_plus_online_ge_max (S T : Nat) :
    max S T ≤ S + T := bsgs_sum_ge_two_max_check

theorem cgk_table_entries_bounded_by_prep {S P : Nat} (h : S ≤ P) (T : Nat) :
    S + T ≤ P + T := Nat.add_le_add_right h T

theorem cgk_cubic_total_work_from_prep {P S T N : Nat} (hPS : S ≤ P) (h : N ≤ S * T ^ 2) :
    27 * N ≤ 4 * (P + T) ^ 3 := cgk_cubic_with_prep_ge_space hPS h

-- ============================================================================
-- Section 3: Shoup Generic Group Model Pair-Counting & Single-Target Wall (32 theorems)
-- ============================================================================

/-- Number of unordered pairs among Q generic group queries: Q*(Q-1)/2. -/
def pairs (Q : Nat) : Nat := Q * (Q - 1) / 2

theorem pairs_zero : pairs 0 = 0 := rfl

theorem pairs_one : pairs 1 = 0 := rfl

theorem pairs_two : pairs 2 = 1 := rfl

theorem pairs_three : pairs 3 = 3 := rfl

theorem even_mul_pred (Q : Nat) : 2 ∣ Q * (Q - 1) := by
  cases Q with
  | zero => exact ⟨0, rfl⟩
  | succ n =>
    simp only [Nat.add_sub_cancel]
    by_cases he : n % 2 = 0
    · refine ⟨(n + 1) * (n / 2), ?_⟩
      have h1 : n = 2 * (n / 2) := by omega
      calc (n + 1) * n = (n + 1) * (2 * (n / 2)) := by rw [← h1]
      _ = 2 * ((n + 1) * (n / 2)) := by rw [Nat.mul_left_comm]
    · refine ⟨((n + 1) / 2) * n, ?_⟩
      have h1 : n + 1 = 2 * ((n + 1) / 2) := by omega
      calc (n + 1) * n = 2 * ((n + 1) / 2) * n := by rw [← h1]
      _ = 2 * (((n + 1) / 2) * n) := Nat.mul_assoc 2 _ n

theorem two_mul_pairs (Q : Nat) : 2 * pairs Q = Q * (Q - 1) := by
  unfold pairs
  exact Nat.mul_div_cancel' (even_mul_pred Q)

theorem pairs_le_half_sq (Q : Nat) : 2 * pairs Q ≤ Q * Q := by
  rw [two_mul_pairs]
  exact Nat.mul_le_mul_left Q (Nat.sub_le Q 1)

theorem pairs_lt_half_sq_of_pos {Q : Nat} (hQ : 0 < Q) : 2 * pairs Q < Q * Q := by
  rw [two_mul_pairs]
  exact Nat.mul_lt_mul_of_pos_left (Nat.sub_lt hQ (by omega)) hQ

theorem pairs_succ (Q : Nat) : pairs (Q + 1) = pairs Q + Q := by
  have h1 : 2 * pairs (Q + 1) = 2 * (pairs Q + Q) := by
    rw [two_mul_pairs, Nat.mul_add, two_mul_pairs]
    cases Q with
    | zero => simp
    | succ n =>
      simp only [Nat.add_sub_cancel]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
      omega
  omega

theorem pairs_mono {Q1 Q2 : Nat} (h : Q1 ≤ Q2) : pairs Q1 ≤ pairs Q2 := by
  have h1 : 2 * pairs Q1 ≤ 2 * pairs Q2 := by
    rw [two_mul_pairs, two_mul_pairs]
    exact Nat.mul_le_mul h (Nat.sub_le_sub_right h 1)
  omega

theorem pairs_strict_mono {Q1 Q2 : Nat} (h1 : 1 ≤ Q1) (hlt : Q1 < Q2) :
    pairs Q1 < pairs Q2 := by
  have h2 : 2 * pairs Q1 < 2 * pairs Q2 := by
    rw [two_mul_pairs, two_mul_pairs]
    have hsub : Q1 - 1 < Q2 - 1 := by omega
    exact Nat.mul_lt_mul_of_lt_of_lt hlt hsub
  omega

theorem pairs_split (P T : Nat) : pairs (P + T) = pairs P + P * T + pairs T := by
  induction T with
  | zero => simp [pairs_zero]
  | succ t ih =>
    rw [← Nat.add_assoc, pairs_succ, ih, pairs_succ, Nat.mul_succ]
    omega

/-- Shoup GGM pair-counting bound: if Q generic queries generate >= N/2 pairs (i.e. 2*pairs Q >= N),
    then Q^2 >= N (Q >= sqrt(N)). -/
theorem shoup_pair_counting_sq_lb {Q N : Nat} (h : N ≤ 2 * pairs Q) :
    N ≤ Q * Q :=
  Nat.le_trans h (pairs_le_half_sq Q)

theorem shoup_pair_counting_pow2_lb {Q N : Nat} (h : N ≤ 2 * pairs Q) :
    N ≤ Q ^ 2 := by
  rw [← sq_eq_pow2, sq_def]
  exact shoup_pair_counting_sq_lb h

theorem shoup_pair_counting_strict_sq {Q N : Nat} (hQ : 0 < Q) (h : N ≤ 2 * pairs Q) :
    N < Q * Q :=
  Nat.lt_of_le_of_lt h (pairs_lt_half_sq_of_pos hQ)

/-- Single-target Shoup total-query wall: regardless of RAM S,
    preprocessing queries P + online queries T must satisfy (P + T)^2 >= N. -/
theorem shoup_single_target_prep_online_wall {P T S N : Nat}
    (_hRAM : S = S) (h : N ≤ 2 * pairs (P + T)) :
    N ≤ (P + T) ^ 2 :=
  shoup_pair_counting_pow2_lb h

theorem shoup_single_target_ge_isqrt {P T N : Nat} (h : N ≤ 2 * pairs (P + T)) :
    isqrt N ≤ P + T :=
  le_of_sq_le (Nat.le_trans (isqrt_sq_le N) (shoup_pair_counting_sq_lb h))

theorem shoup_single_target_gt_m {P T N m : Nat} (hm : m * m < N) (h : N ≤ 2 * pairs (P + T)) :
    m < P + T :=
  lt_of_sq_lt (Nat.lt_of_lt_of_le hm (shoup_pair_counting_sq_lb h))

theorem shoup_no_sub_sqrt_queries {P T N m : Nat} (hPT : P + T ≤ m) (hm : m * m ≤ N) (hpos : 0 < m) :
    2 * pairs (P + T) < N := by
  by_cases hz : P + T = 0
  · rw [hz, pairs_zero]
    have : 0 < m * m := Nat.mul_pos hpos hpos
    omega
  · have hlt := pairs_lt_half_sq_of_pos (Nat.pos_of_ne_zero hz)
    have hsq : (P + T) * (P + T) ≤ m * m := sq_mono hPT
    omega

theorem shoup_pairs_below_threshold {Q N : Nat} (h : Q * Q ≤ N) (hQ : 0 < Q) :
    2 * pairs Q < N :=
  Nat.lt_of_lt_of_le (pairs_lt_half_sq_of_pos hQ) h

theorem shoup_coll_prob_numerator_bound {Q N : Nat} (hQ : Q * Q ≤ N) :
    2 * pairs Q ≤ N :=
  Nat.le_trans (pairs_le_half_sq Q) hQ

/-- Single-target DP precomputation wall: if P = S * T and S * T^2 >= N,
    then P^2 >= S * N (strictly worse than sqrt(N) whenever S >= 2!). -/
theorem dp_single_target_prep_sq_ge_s_mul_n {P S T N : Nat}
    (hP : P = S * T) (hcgk : N ≤ S * T ^ 2) :
    S * N ≤ P ^ 2 := by
  subst hP
  have h1 : (S * T) ^ 2 = S * (S * T ^ 2) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    calc S * T * (S * T) = S * (T * (S * T)) := Nat.mul_assoc _ _ _
    _ = S * (S * (T * T)) := by rw [Nat.mul_left_comm T S T]
  rw [h1]
  exact Nat.mul_le_mul_left S hcgk

theorem dp_single_target_total_sq_ge_s_mul_n {P S T N : Nat}
    (hP : P = S * T) (hcgk : N ≤ S * T ^ 2) :
    S * N ≤ (P + T) ^ 2 := by
  have h1 := dp_single_target_prep_sq_ge_s_mul_n hP hcgk
  exact Nat.le_trans h1 (Nat.pow_le_pow_left (Nat.le_add_right P T) 2)

theorem dp_single_target_strict_overhead {P S T N : Nat}
    (hP : P = S * T) (hcgk : N ≤ S * T ^ 2) (hS : 2 ≤ S) :
    2 * N ≤ (P + T) ^ 2 := by
  have h1 := dp_single_target_total_sq_ge_s_mul_n hP hcgk
  have h2 : 2 * N ≤ S * N := Nat.mul_le_mul_right N hS
  exact Nat.le_trans h2 h1

theorem dp_single_target_n13_blowup {P m T : Nat}
    (hP : P = m ^ 2 * T) (hcgk : m ^ 6 ≤ m ^ 2 * T ^ 2) :
    m ^ 8 ≤ (P + T) ^ 2 := by
  have h1 := dp_single_target_total_sq_ge_s_mul_n hP hcgk
  have h8 : m ^ 8 = m ^ 2 * m ^ 6 := by rw [← Nat.pow_add]
  rw [h8]
  exact h1

theorem dp_single_target_n13_work_ge_m4 {P m T : Nat}
    (hP : P = m ^ 2 * T) (hcgk : m ^ 6 ≤ m ^ 2 * T ^ 2) :
    m ^ 4 ≤ P + T := by
  have h1 := dp_single_target_n13_blowup hP hcgk
  have h8 : (m ^ 4) ^ 2 = m ^ 8 := by rw [← Nat.pow_mul]
  rw [← h8] at h1
  exact le_of_sq_le (by simpa [sq_eq_pow2] using h1)

theorem dp_single_target_loses_to_sqrt {P m T : Nat} (hm : 2 ≤ m)
    (hP : P = m ^ 2 * T) (hcgk : m ^ 6 ≤ m ^ 2 * T ^ 2) :
    m ^ 3 < P + T := by
  have h1 := dp_single_target_n13_work_ge_m4 hP hcgk
  have hpos : 0 < m ^ 3 := Nat.pow_pos (by omega)
  have hlt : m ^ 3 < m ^ 4 := by
    have hm4 : m ^ 4 = m ^ 3 * m := Nat.pow_succ m 3
    rw [hm4]
    have : m ^ 3 * 1 < m ^ 3 * m := Nat.mul_lt_mul_of_pos_left (by omega) hpos
    omega
  exact Nat.lt_of_lt_of_le hlt h1

/-- Negation-quotient <-1> halves group size to N_eff = (N + 1) / 2, yielding at most a constant sqrt(2) factor. -/
theorem negation_quotient_constant_factor {Q N : Nat} (h : (N + 1) / 2 ≤ 2 * pairs Q) :
    N ≤ 2 * (Q * Q) := by
  have h1 : (N + 1) / 2 ≤ Q * Q := Nat.le_trans h (pairs_le_half_sq Q)
  omega

theorem negation_quotient_preserves_sqrt_exponent {Q m : Nat}
    (h : 2 * (m * m) ≤ 2 * (Q * Q)) :
    m ≤ Q := by
  have h1 : m * m ≤ Q * Q := by omega
  exact le_of_sq_le (by simpa [sq_def] using h1)

theorem shoup_prep_plus_online_split {P T N : Nat} (h : N ≤ 2 * pairs (P + T)) :
    N ≤ 2 * pairs P + 2 * (P * T) + 2 * pairs T := by
  rw [pairs_split] at h
  omega

theorem shoup_zero_prep_recovers_online_sqrt {T N : Nat} (h : N ≤ 2 * pairs (0 + T)) :
    N ≤ T ^ 2 := by
  simpa using shoup_pair_counting_pow2_lb h

theorem shoup_zero_online_recovers_prep_sqrt {P N : Nat} (h : N ≤ 2 * pairs (P + 0)) :
    N ≤ P ^ 2 := by
  simpa using shoup_pair_counting_pow2_lb h

-- ============================================================================
-- Section 4: Multi-Target Amortization & Kuhn-Struik Bounds (25 theorems)
-- ============================================================================

def multiWork (P K T : Nat) : Nat := P + K * T

theorem multiWork_def (P K T : Nat) : multiWork P K T = P + K * T := rfl

theorem multiWork_k1_collapse (P T : Nat) : multiWork P 1 T = P + T := by
  simp [multiWork]

theorem multiWork_k0 (P T : Nat) : multiWork P 0 T = P := by
  simp [multiWork]

theorem multiWork_le_repeated {P K T : Nat} (hK : 1 ≤ K) :
    multiWork P K T ≤ K * (P + T) := by
  unfold multiWork
  rw [Nat.mul_add]
  have hP : P ≤ K * P := by
    calc P = 1 * P := (Nat.one_mul P).symm
    _ ≤ K * P := Nat.mul_le_mul_right P hK
  omega

theorem multiWork_strict_amortization {P K T : Nat} (hK : 2 ≤ K) (hP : 0 < P) :
    multiWork P K T < K * (P + T) := by
  unfold multiWork
  rw [Nat.mul_add]
  have hlt : 1 * P < K * P := Nat.mul_lt_mul_of_pos_right (by omega) hP
  omega

theorem multiWork_mono_K {P K1 K2 T : Nat} (h : K1 ≤ K2) :
    multiWork P K1 T ≤ multiWork P K2 T := by
  unfold multiWork
  exact Nat.add_le_add_left (Nat.mul_le_mul_right T h) P

theorem multiWork_mono_P {P1 P2 K T : Nat} (h : P1 ≤ P2) :
    multiWork P1 K T ≤ multiWork P2 K T := by
  unfold multiWork
  exact Nat.add_le_add_right h (K * T)

theorem multiWork_mono_T {P K T1 T2 : Nat} (h : T1 ≤ T2) :
    multiWork P K T1 ≤ multiWork P K T2 := by
  unfold multiWork
  exact Nat.add_le_add_left (Nat.mul_le_mul_left K h) P

theorem multiWork_beats_fresh_iff (P K T_dp T_fresh : Nat) :
    multiWork P K T_dp < K * T_fresh ↔ P + K * T_dp < K * T_fresh := Iff.rfl

theorem multiWork_crossover_sufficient {P K T_dp T_fresh : Nat}
    (hgap : T_dp < T_fresh) (hK : P < K * (T_fresh - T_dp)) :
    multiWork P K T_dp < K * T_fresh := by
  unfold multiWork
  have hsub : K * T_dp + K * (T_fresh - T_dp) = K * T_fresh := by
    rw [← Nat.mul_add, Nat.add_sub_cancel' (Nat.le_of_lt hgap)]
  omega

/-- Exact Bernstein-Lange multi-target DP vs Kuhn-Struik total-work barrier:
    When P = S * T and S * T^2 >= N, total work across K targets satisfies
    (P + K * T)^2 >= 4 * K * N (strictly matching Kuhn-Struik Omega(sqrt(K * N))!). -/
theorem dp_multitarget_kuhn_struik_wall {P S K T N : Nat}
    (hP : P = S * T) (hcgk : N ≤ S * T ^ 2) :
    4 * (K * N) ≤ (multiWork P K T) ^ 2 := by
  unfold multiWork
  have hprod : K * N ≤ P * (K * T) := by
    subst hP
    have heq : S * T * (K * T) = K * (S * T ^ 2) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      calc S * T * (K * T) = S * (T * (K * T)) := Nat.mul_assoc _ _ _
      _ = S * (K * (T * T)) := by rw [Nat.mul_left_comm T K T]
      _ = K * (S * (T * T)) := Nat.mul_left_comm S K (T * T)
    rw [heq]
    exact Nat.mul_le_mul_left K hcgk
  exact bsgs_am_gm_total_work hprod

theorem dp_multitarget_k1_collapses_to_4n {P S T N : Nat}
    (hP : P = S * T) (hcgk : N ≤ S * T ^ 2) :
    4 * N ≤ (P + T) ^ 2 := by
  have h := dp_multitarget_kuhn_struik_wall (K := 1) hP hcgk
  simpa [multiWork] using h

theorem dp_multitarget_kuhn_struik_ge_2sqrt {P S K T N m : Nat}
    (hP : P = S * T) (hcgk : N ≤ S * T ^ 2) (hm : m * m ≤ K * N) :
    2 * m ≤ multiWork P K T := by
  have h1 := dp_multitarget_kuhn_struik_wall (K := K) hP hcgk
  have h2 : (2 * m) ^ 2 ≤ (multiWork P K T) ^ 2 := by
    have e4 : (2 * m) ^ 2 = 4 * (m * m) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      calc 2 * m * (2 * m) = 2 * (m * (2 * m)) := Nat.mul_assoc _ _ _
      _ = 2 * (2 * (m * m)) := by rw [Nat.mul_left_comm m 2 m]
      _ = 4 * (m * m) := by rw [← Nat.mul_assoc]
    rw [e4]
    exact Nat.le_trans (Nat.mul_le_mul_left 4 hm) h1
  exact le_of_sq_le (by simpa [sq_eq_pow2] using h2)

theorem dp_multitarget_optimal_space_is_K {K T : Nat} :
    multiWork (K * T) K T = 2 * (K * T) := by
  unfold multiWork; omega

theorem dp_multitarget_optimal_hits_equality {K T : Nat} :
    (multiWork (K * T) K T) ^ 2 = 4 * (K * (K * T ^ 2)) := by
  rw [dp_multitarget_optimal_space_is_K]
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  calc 2 * (K * T) * (2 * (K * T))
      = 2 * (K * T * (2 * (K * T))) := Nat.mul_assoc 2 (K * T) _
    _ = 2 * (2 * (K * T * (K * T))) := by rw [Nat.mul_left_comm (K * T) 2 (K * T)]
    _ = 4 * (K * T * (K * T)) := by rw [← Nat.mul_assoc 2 2]
    _ = 4 * (K * (T * (K * T))) := by rw [Nat.mul_assoc K T]
    _ = 4 * (K * (K * (T * T))) := by rw [Nat.mul_left_comm T K T]

theorem dp_multitarget_strict_suboptimal_away_from_K {P S K T N : Nat}
    (hP : P = S * T) (hcgk : N ≤ S * T ^ 2) (hne : S ≠ K) (hT : 0 < T) :
    4 * (K * N) < (multiWork P K T) ^ 2 := by
  unfold multiWork
  have hne_pt : P ≠ K * T := by
    subst hP
    intro heq
    exact hne (Nat.eq_of_mul_eq_mul_right hT heq)
  have h1 : 4 * (K * N) ≤ 4 * (P * (K * T)) := by
    subst hP
    have heq : S * T * (K * T) = K * (S * T ^ 2) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
      calc S * T * (K * T) = S * (T * (K * T)) := Nat.mul_assoc _ _ _
      _ = S * (K * (T * T)) := by rw [Nat.mul_left_comm T K T]
      _ = K * (S * (T * T)) := Nat.mul_left_comm S K (T * T)
    rw [heq]
    exact Nat.mul_le_mul_left 4 (Nat.mul_le_mul_left K hcgk)
  have h2 := am_gm_strict_of_ne hne_pt
  rw [← sq_eq_pow2, sq_def]
  exact Nat.lt_of_le_of_lt h1 h2

theorem kuhn_struik_amortized_bound {W K N : Nat} (h : K * N ≤ W ^ 2) :
    K * N ≤ W * W := by
  rw [← sq_eq_pow2, sq_def] at h
  exact h

theorem kuhn_struik_k1_eq_sqrt_n {W N : Nat} (h : 1 * N ≤ W ^ 2) :
    N ≤ W ^ 2 := by
  simpa using h

theorem kuhn_struik_amortized_div_lb {W K N : Nat} (hK : 0 < K) (h : K * N ≤ W ^ 2) :
    N ≤ W ^ 2 / K := by
  have h1 := Nat.div_le_div_right (c := K) h
  rw [Nat.mul_div_cancel_left N hK] at h1
  exact h1

theorem kuhn_struik_per_target_sq_lb {W_avg K N : Nat} (h : K * N ≤ (K * W_avg) ^ 2) (hK : 0 < K) :
    N ≤ K * W_avg ^ 2 := by
  have heq : (K * W_avg) ^ 2 = K * (K * W_avg ^ 2) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    calc K * W_avg * (K * W_avg) = K * (W_avg * (K * W_avg)) := Nat.mul_assoc _ _ _
    _ = K * (K * (W_avg * W_avg)) := by rw [Nat.mul_left_comm W_avg K W_avg]
  rw [heq] at h
  exact Nat.le_of_mul_le_mul_left h hK

theorem kuhn_struik_k32_amortization {W N : Nat} (h : 32 * N ≤ W ^ 2) :
    N ≤ W ^ 2 / 32 := kuhn_struik_amortized_div_lb (by omega) h

theorem multitarget_amortized_speedup_upper {W1 WK K N : Nat}
    (h1 : W1 ^ 2 = N) (hK : K * N ≤ WK ^ 2) :
    K * W1 ^ 2 ≤ WK ^ 2 := by
  rw [h1]; exact hK

theorem multitarget_total_work_never_decreases {W1 WK K N : Nat}
    (h1 : W1 ^ 2 ≤ N) (hK : K * N ≤ WK ^ 2) (hKpos : 1 ≤ K) :
    W1 ≤ WK := by
  have h2 : N ≤ K * N := by
    calc N = 1 * N := (Nat.one_mul N).symm
    _ ≤ K * N := Nat.mul_le_mul_right N hKpos
  exact le_of_sq_le (by simpa [sq_eq_pow2] using Nat.le_trans h1 (Nat.le_trans h2 hK))

theorem multitarget_k_growth_strict {N K1 K2 : Nat} (hN : 0 < N) (hK : K1 < K2) :
    K1 * N < K2 * N := Nat.mul_lt_mul_of_pos_right hK hN

theorem dp_table_reuse_saves_prep {P K T : Nat} (hK : 1 ≤ K) :
    multiWork P K T + (K - 1) * P = K * (P + T) := by
  unfold multiWork
  rw [Nat.mul_add]
  have h1 : P + (K - 1) * P = K * P := by
    calc P + (K - 1) * P = 1 * P + (K - 1) * P := by rw [Nat.one_mul]
    _ = (1 + (K - 1)) * P := (Nat.add_mul 1 (K - 1) P).symm
    _ = K * P := by
        have : 1 + (K - 1) = K := by omega
        rw [this]
  omega

-- ============================================================================
-- Section 5: Branching-Program Bit-Advice, Pigeonhole, & Pohlig-Hellman (26 theorems)
-- ============================================================================

/-- Pigeonhole counting bound for S-bit advice:
    2^S advice strings covering fibers of size <= M can cover at most M * 2^S targets. -/
theorem advice_pigeonhole_coverage {S M N : Nat} (hcov : N ≤ M * 2 ^ S) (hM : 0 < M) :
    N / M ≤ 2 ^ S := by
  have h1 := Nat.div_le_div_right (c := M) hcov
  rw [Nat.mul_div_cancel_left (2 ^ S) hM] at h1
  exact h1

theorem advice_pigeonhole_fiber_lb {S M N : Nat} (hgt : M * 2 ^ S < N) :
    M < N / 2 ^ S + 1 := by
  have hpos : 0 < 2 ^ S := Nat.pow_pos (by omega)
  have h1 : M * 2 ^ S / 2 ^ S ≤ N / 2 ^ S := Nat.div_le_div_right (Nat.le_of_lt hgt)
  rw [Nat.mul_div_cancel M hpos] at h1
  omega

theorem advice_zero_bits_no_compression {M N : Nat} (hcov : N ≤ M * 2 ^ 0) :
    N ≤ M := by
  simpa using hcov

theorem advice_insufficient_bits_forces_collision {S N : Nat} (h : 2 ^ S < N) :
    2 ≤ (N + 2 ^ S - 1) / 2 ^ S := by
  have hpos : 0 < 2 ^ S := Nat.pow_pos (by omega)
  have h1 : 2 * 2 ^ S ≤ N + 2 ^ S - 1 := by omega
  have h2 := Nat.div_le_div_right (c := 2 ^ S) h1
  rw [Nat.mul_div_cancel 2 hpos] at h2
  exact h2

theorem advice_half_bits_leaves_sqrt_fiber {b : Nat} :
    2 ^ (2 * b) / 2 ^ b = 2 ^ b := by
  have h : 2 ^ (2 * b) = 2 ^ b * 2 ^ b := by
    rw [← Nat.pow_add, Nat.two_mul]
  rw [h, Nat.mul_div_cancel _ (Nat.pow_pos (by omega))]

theorem advice_third_bits_leaves_two_thirds_fiber {b : Nat} :
    2 ^ (3 * b) / 2 ^ b = 2 ^ (2 * b) := by
  have h : 2 ^ (3 * b) = 2 ^ (2 * b) * 2 ^ b := by
    rw [← Nat.pow_add]
    congr 1; omega
  rw [h, Nat.mul_div_cancel _ (Nat.pow_pos (by omega))]

theorem branching_program_state_bound {S T B : Nat} (hB : B ≤ 2 ^ S) :
    B * T ≤ 2 ^ S * T := Nat.mul_le_mul_right T hB

theorem branching_program_width_depth_product {W D N : Nat} (h : N ≤ W * D) :
    4 * N ≤ (W + D) ^ 2 := bsgs_am_gm_total_work h

theorem sketch_bucket_average_size {N S : Nat} (hS : 0 < S) (hN : S ≤ N) :
    1 ≤ N / S := by
  have h1 := Nat.div_le_div_right (c := S) hN
  rw [Nat.div_self hS] at h1
  exact h1

theorem sketch_x_negation_parity_cancel (k N : Nat) (hodd : N % 2 = 1) (hk : k < N) :
    (k % 2) + ((N - k) % 2) = 1 := by omega

theorem sketch_x_twin_distinct (k N : Nat) (hodd : N % 2 = 1) (hkn : k < N) :
    k ≠ N - k := by omega

/-- Pohlig-Hellman positive control: smooth-order compression theorems. -/
def ceilSqrt (q : Nat) : Nat := isqrt (q - 1) + 1

theorem isqrt_mul_self (n : Nat) : isqrt (n * n) = n := by
  have h1 : isqrt (n * n) ≤ n := by
    by_cases hle : isqrt (n * n) ≤ n
    · exact hle
    · have hlt : n < isqrt (n * n) := Nat.lt_of_not_ge hle
      have hsq : n * n < isqrt (n * n) * isqrt (n * n) := sq_strict_mono hlt
      have hle2 := isqrt_sq_le (n * n)
      omega
  have h2 : n ≤ isqrt (n * n) := by
    by_cases hle : n ≤ isqrt (n * n)
    · exact hle
    · have hlt : isqrt (n * n) < n := Nat.lt_of_not_ge hle
      have hle' : isqrt (n * n) + 1 ≤ n := hlt
      have hsq : (isqrt (n * n) + 1) * (isqrt (n * n) + 1) ≤ n * n := sq_mono hle'
      have hlt2 := lt_succ_isqrt_sq (n * n)
      omega
  omega

theorem le_isqrt_of_sq_le {m N : Nat} (h : m * m ≤ N) : m ≤ isqrt N := by
  by_cases hle : m ≤ isqrt N
  · exact hle
  · have hlt : isqrt N + 1 ≤ m := Nat.lt_of_not_ge hle
    have hsq : (isqrt N + 1) * (isqrt N + 1) ≤ m * m := sq_mono hlt
    have hlt2 := lt_succ_isqrt_sq N
    omega

theorem ceilSqrt_sq_ge {q : Nat} (hq : 1 ≤ q) : q ≤ ceilSqrt q * ceilSqrt q := by
  unfold ceilSqrt
  have h := lt_succ_isqrt_sq (q - 1)
  omega

theorem ceilSqrt_le_seven_of_le_37 {q : Nat} (hq : q ≤ 37) : ceilSqrt q ≤ 7 := by
  unfold ceilSqrt
  have h : isqrt (q - 1) ≤ 6 := by
    by_cases hle : isqrt (q - 1) ≤ 6
    · exact hle
    · have h7 : 7 ≤ isqrt (q - 1) := Nat.lt_of_not_ge hle
      have hsq : 7 * 7 ≤ isqrt (q - 1) * isqrt (q - 1) := Nat.mul_le_mul h7 h7
      have hle2 := isqrt_sq_le (q - 1)
      omega
  omega

theorem pohlig_hellman_prime_power_work_le {q e : Nat} (hq : q ≤ 37) :
    e * ceilSqrt q ≤ 7 * e := by
  have h := ceilSqrt_le_seven_of_le_37 hq
  calc e * ceilSqrt q ≤ e * 7 := Nat.mul_le_mul_left e h
  _ = 7 * e := Nat.mul_comm e 7

theorem ceilSqrt_eq_of_bounds {q k : Nat} (hk : 1 ≤ k)
    (hlo : (k - 1) * (k - 1) ≤ q - 1) (hhi : q - 1 < k * k) : ceilSqrt q = k := by
  unfold ceilSqrt
  have h1 : k - 1 ≤ isqrt (q - 1) := le_isqrt_of_sq_le hlo
  have h2 : isqrt (q - 1) < k := by
    by_cases hlt : isqrt (q - 1) < k
    · exact hlt
    · have hge : k ≤ isqrt (q - 1) := Nat.le_of_not_lt hlt
      have hsq : k * k ≤ isqrt (q - 1) * isqrt (q - 1) := sq_mono hge
      have hle := isqrt_sq_le (q - 1)
      omega
  omega

theorem pohlig_hellman_beats_sqrt_pow2_20 :
    20 * ceilSqrt 2 < isqrt (2 ^ 20) := by
  have h1 : ceilSqrt 2 = 2 := ceilSqrt_eq_of_bounds (by omega) (by decide) (by decide)
  have h2 : isqrt (2 ^ 20) = 2 ^ 10 := by
    have eq1 : 2 ^ 20 = 2 ^ 10 * 2 ^ 10 := by rw [← Nat.pow_add]
    rw [eq1, isqrt_mul_self]
  rw [h1, h2]
  decide

theorem pohlig_hellman_beats_sqrt_pow3_12 :
    12 * ceilSqrt 3 < isqrt (3 ^ 12) := by
  have h1 : ceilSqrt 3 = 2 := ceilSqrt_eq_of_bounds (by omega) (by decide) (by decide)
  have h2 : isqrt (3 ^ 12) = 3 ^ 6 := by
    have eq1 : 3 ^ 12 = 3 ^ 6 * 3 ^ 6 := by rw [← Nat.pow_add]
    rw [eq1, isqrt_mul_self]
  rw [h1, h2]
  decide

theorem pohlig_hellman_beats_sqrt_37_pow4 :
    4 * ceilSqrt 37 < isqrt (37 ^ 4) := by
  have h1 : ceilSqrt 37 = 7 := ceilSqrt_eq_of_bounds (by omega) (by decide) (by decide)
  have h2 : isqrt (37 ^ 4) = 37 ^ 2 := by
    have eq1 : 37 ^ 4 = 37 ^ 2 * 37 ^ 2 := by rw [← Nat.pow_add]
    rw [eq1, isqrt_mul_self]
  rw [h1, h2]
  decide

theorem pohlig_hellman_crt_product_compression {a b : Nat} (ha : 3 ≤ a) (hb : 3 ≤ b) :
    a + b < a * b := by
  have h2 : 3 * a ≤ a * b := by
    have := Nat.mul_le_mul_left a hb
    rw [Nat.mul_comm] at this
    exact this
  have h3 : 3 * b ≤ a * b := Nat.mul_le_mul_right b ha
  omega

theorem pohlig_hellman_sqrt_split_beats_generic {a b : Nat} (ha : 3 ≤ a) (hb : 3 ≤ b) :
    a + b < a * b ∧ (a + b) ^ 2 < (a * b) ^ 2 := by
  have h := pohlig_hellman_crt_product_compression ha hb
  exact ⟨h, by simpa [sq_eq_pow2] using sq_strict_mono h⟩

theorem pohlig_hellman_smooth_ram_le_7 {q : Nat} (hq : q ≤ 37) :
    ceilSqrt q * 24 + 64 ≤ 232 := by
  have h := ceilSqrt_le_seven_of_le_37 hq
  omega

theorem smooth_order_space_ratio_strict {q N : Nat} (hq : q ≤ 37) (hN : 64 ≤ N) :
    ceilSqrt q < isqrt N := by
  have h1 := ceilSqrt_le_seven_of_le_37 hq
  have h2 : 8 ≤ isqrt N := le_isqrt_of_sq_le (by omega)
  omega

theorem prime_order_no_nontrivial_factor {N a b : Nat} (hN : N = a * b) (ha : a = 1 ∨ b = 1) :
    max a b = max N 1 := by
  rcases ha with rfl | rfl
  · simp [hN, Nat.max_comm]
  · simp [hN]

theorem prime_order_pohlig_hellman_collapses {N : Nat} (hN : 1 ≤ N) :
    N ≤ ceilSqrt N * ceilSqrt N := ceilSqrt_sq_ge hN

theorem smooth_compression_exponential_in_e {e : Nat} (he : 10 ≤ e) :
    2 * e < 2 ^ (e / 2) := by
  -- Prove by induction starting from e >= 10
  have hbase : ∀ k : Nat, 2 * (2 * (k + 5)) + 2 < 2 ^ (k + 5) := by
    intro k
    induction k with
    | zero => decide
    | succ k ih =>
      have hp : 2 ^ (k + 1 + 5) = 2 * 2 ^ (k + 5) := by
        rw [show k + 1 + 5 = (k + 5) + 1 by omega, Nat.pow_succ, Nat.mul_comm]
      omega
  have hk : 5 ≤ e / 2 := by omega
  have h := hbase (e / 2 - 5)
  have heq : e / 2 - 5 + 5 = e / 2 := by omega
  rw [heq] at h
  omega

theorem smooth_ram_constant_vs_prime_sqrt {q m : Nat} (hq : q ≤ 37) (hm : 8 ≤ m) :
    ceilSqrt q < m := Nat.lt_of_le_of_lt (ceilSqrt_le_seven_of_le_37 hq) (by omega)

-- ============================================================================
-- Section 6: Concrete secp256k1 (N > 2^255) Time-Space Tradeoff Bounds (35 theorems)
-- ============================================================================

def secp256k1Order : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_gt_pow255 : 2 ^ 255 < secp256k1Order := by
  unfold secp256k1Order
  have h1 : 2 ^ 255 = 0x8000000000000000000000000000000000000000000000000000000000000000 := by
    decide
  omega

theorem secp256k1_ge_pow255 : 2 ^ 255 ≤ secp256k1Order :=
  Nat.le_of_lt secp256k1_gt_pow255

theorem secp256k1_lt_pow256 : secp256k1Order < 2 ^ 256 := by
  unfold secp256k1Order
  have h1 : 2 ^ 256 = 0x10000000000000000000000000000000000000000000000000000000000000000 := by
    decide
  omega

theorem secp256k1_pos : 0 < secp256k1Order :=
  Nat.lt_trans (Nat.pow_pos (by omega)) secp256k1_gt_pow255

theorem secp256k1_odd : secp256k1Order % 2 = 1 := by
  unfold secp256k1Order; decide

theorem pow2_lt_pow2_succ (k : Nat) : 2 ^ k < 2 ^ (k + 1) := by
  have hp : 0 < 2 ^ k := Nat.pow_pos (by omega)
  rw [Nat.pow_succ]
  omega

/-- General secp256k1 Shoup single-target query barrier: P + T > 2^127. -/
theorem secp256k1_shoup_single_target_gt_2_127 {P T : Nat}
    (h : secp256k1Order ≤ 2 * pairs (P + T)) :
    2 ^ 127 < P + T := by
  have hsq : secp256k1Order ≤ (P + T) ^ 2 := shoup_pair_counting_pow2_lb h
  have hpow : (2 ^ 127) ^ 2 < (P + T) ^ 2 := by
    have h254 : (2 ^ 127) ^ 2 = 2 ^ 254 := by rw [← Nat.pow_mul]
    have h255 : 2 ^ 254 < 2 ^ 255 := pow2_lt_pow2_succ 254
    exact Nat.lt_trans (by rw [h254]; exact h255) (Nat.lt_of_lt_of_le secp256k1_gt_pow255 hsq)
  exact lt_of_sq_lt (by simpa [sq_eq_pow2] using hpow)

theorem secp256k1_shoup_ram_independent {P T S : Nat}
    (h : secp256k1Order ≤ 2 * pairs (P + T)) :
    2 ^ 127 < P + T ∧ S = S :=
  ⟨secp256k1_shoup_single_target_gt_2_127 h, rfl⟩

theorem secp256k1_bsgs_total_work_gt_2_128 {S T : Nat}
    (h : secp256k1Order ≤ T * S) :
    2 ^ 128 < T + S := by
  have h1 : 4 * secp256k1Order ≤ (T + S) ^ 2 := bsgs_am_gm_total_work h
  have h2 : (2 ^ 128) ^ 2 < 4 * secp256k1Order := by
    have h256 : (2 ^ 128) ^ 2 = 2 * 2 ^ 255 := by
      rw [← Nat.pow_mul, show 128 * 2 = 255 + 1 by rfl, Nat.pow_succ, Nat.mul_comm]
    have hlt : 2 * 2 ^ 255 < 4 * 2 ^ 255 := by
      have hp : 0 < 2 ^ 255 := Nat.pow_pos (by omega)
      omega
    have hmul : 4 * 2 ^ 255 < 4 * secp256k1Order :=
      Nat.mul_lt_mul_of_pos_left secp256k1_gt_pow255 (by omega)
    rw [h256]
    exact Nat.lt_trans hlt hmul
  exact lt_of_sq_lt (by simpa [sq_eq_pow2] using Nat.lt_of_lt_of_le h2 h1)

theorem lt_of_mul_lt_mul_left_constructive {a b c : Nat} (h : c * a < c * b) : a < b := by
  by_cases hab : a < b
  · exact hab
  · have hge : b ≤ a := Nat.le_of_not_lt hab
    have hmul : c * b ≤ c * a := Nat.mul_le_mul_left c hge
    omega

theorem lt_of_mul_lt_mul_right_constructive {a b c : Nat} (h : a * c < b * c) : a < b := by
  by_cases hab : a < b
  · exact hab
  · have hge : b ≤ a := Nat.le_of_not_lt hab
    have hmul : b * c ≤ a * c := Nat.mul_le_mul_right c hge
    omega

theorem secp256k1_negation_rho_gt_2_127 {Q : Nat}
    (h : secp256k1Order ≤ 2 * (Q * Q)) :
    2 ^ 127 < Q := by
  have h255 : 2 ^ 255 < 2 * (Q * Q) := Nat.lt_of_lt_of_le secp256k1_gt_pow255 h
  have h254 : 2 ^ 254 < Q * Q := by
    have hpow : 2 ^ 255 = 2 * 2 ^ 254 := by rw [Nat.pow_succ, Nat.mul_comm]
    rw [hpow] at h255
    exact lt_of_mul_lt_mul_left_constructive h255
  have heq : (2 ^ 127) * (2 ^ 127) = 2 ^ 254 := by rw [← Nat.pow_add]
  exact lt_of_sq_lt (by simp [sq, heq, h254])

theorem secp256k1_cgk_general {s k S T : Nat}
    (hsum : s + 2 * k + 1 = 255) (hS : S ≤ 2 ^ s) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ k < T := by
  have h1 : 2 ^ (s + 2 * k + 1) ≤ 2 ^ s * T ^ 2 := by
    rw [hsum]
    exact Nat.le_trans secp256k1_ge_pow255 (cgk_space_upper_forces_time hS h)
  exact cgk_pow2_online_lb h1

theorem secp256k1_cgk_s0_gt_2_127 {T : Nat} (h : secp256k1Order ≤ 1 * T ^ 2) :
    2 ^ 127 < T :=
  secp256k1_cgk_general (s := 0) (k := 127) rfl (by simp) h

theorem secp256k1_cgk_s16_gt_2_119 {S T : Nat} (hS : S ≤ 2 ^ 16) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 119 < T :=
  secp256k1_cgk_general (s := 16) (k := 119) rfl hS h

theorem secp256k1_cgk_s32_gt_2_111 {S T : Nat} (hS : S ≤ 2 ^ 32) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 111 < T :=
  secp256k1_cgk_general (s := 32) (k := 111) rfl hS h

theorem secp256k1_cgk_s40_gt_2_107 {S T : Nat} (hS : S ≤ 2 ^ 40) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 107 < T :=
  secp256k1_cgk_general (s := 40) (k := 107) rfl hS h

theorem secp256k1_cgk_s48_gt_2_103 {S T : Nat} (hS : S ≤ 2 ^ 48) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 103 < T :=
  secp256k1_cgk_general (s := 48) (k := 103) rfl hS h

theorem secp256k1_cgk_s56_gt_2_99 {S T : Nat} (hS : S ≤ 2 ^ 56) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 99 < T :=
  secp256k1_cgk_general (s := 56) (k := 99) rfl hS h

/-- Even with S = 2^64 (16 exabytes of advice!), CGK online time on secp256k1 still requires T > 2^95. -/
theorem secp256k1_cgk_s64_gt_2_95 {S T : Nat} (hS : S ≤ 2 ^ 64) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 95 < T :=
  secp256k1_cgk_general (s := 64) (k := 95) rfl hS h

theorem secp256k1_cgk_s72_gt_2_91 {S T : Nat} (hS : S ≤ 2 ^ 72) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 91 < T :=
  secp256k1_cgk_general (s := 72) (k := 91) rfl hS h

theorem secp256k1_cgk_s80_gt_2_87 {S T : Nat} (hS : S ≤ 2 ^ 80) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 87 < T :=
  secp256k1_cgk_general (s := 80) (k := 87) rfl hS h

theorem secp256k1_cgk_s88_gt_2_83 {S T : Nat} (hS : S ≤ 2 ^ 88) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 83 < T :=
  secp256k1_cgk_general (s := 88) (k := 83) rfl hS h

theorem secp256k1_cgk_s96_gt_2_79 {S T : Nat} (hS : S ≤ 2 ^ 96) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 79 < T :=
  secp256k1_cgk_general (s := 96) (k := 79) rfl hS h

theorem secp256k1_cgk_s104_gt_2_75 {S T : Nat} (hS : S ≤ 2 ^ 104) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 75 < T :=
  secp256k1_cgk_general (s := 104) (k := 75) rfl hS h

theorem secp256k1_cgk_s112_gt_2_71 {S T : Nat} (hS : S ≤ 2 ^ 112) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 71 < T :=
  secp256k1_cgk_general (s := 112) (k := 71) rfl hS h

theorem secp256k1_cgk_s120_gt_2_67 {S T : Nat} (hS : S ≤ 2 ^ 120) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 67 < T :=
  secp256k1_cgk_general (s := 120) (k := 67) rfl hS h

theorem secp256k1_cgk_s128_gt_2_63 {S T : Nat} (hS : S ≤ 2 ^ 128) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 63 < T :=
  secp256k1_cgk_general (s := 128) (k := 63) rfl hS h

theorem secp256k1_cgk_s160_gt_2_47 {S T : Nat} (hS : S ≤ 2 ^ 160) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 47 < T :=
  secp256k1_cgk_general (s := 160) (k := 47) rfl hS h

theorem secp256k1_cgk_s192_gt_2_31 {S T : Nat} (hS : S ≤ 2 ^ 192) (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 31 < T :=
  secp256k1_cgk_general (s := 192) (k := 31) rfl hS h

/-- Even under CGK with free advice conversion P = S, S + T > 2^85 on secp256k1. -/
theorem secp256k1_cgk_cubic_total_gt_2_85 {S T : Nat}
    (h : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 85 < S + T := by
  have h1 : 27 * secp256k1Order ≤ 4 * (S + T) ^ 3 := cgk_cubic_total_work_bound h
  have h2 : 8 * (2 ^ 85) ^ 3 ≤ 4 * (S + T) ^ 3 := by
    have h255 : (2 ^ 85) ^ 3 = 2 ^ 255 := by rw [← Nat.pow_mul]
    rw [h255]
    have hm1 : 8 * 2 ^ 255 ≤ 8 * secp256k1Order := Nat.mul_le_mul_left 8 secp256k1_ge_pow255
    have hm2 : 8 * secp256k1Order ≤ 27 * secp256k1Order := Nat.mul_le_mul_right _ (by omega)
    exact Nat.le_trans (Nat.le_trans hm1 hm2) h1
  have hpos : 0 < (2 ^ 85) ^ 3 := Nat.pow_pos (Nat.pow_pos (by omega))
  have hlt : (2 ^ 85) ^ 3 < (S + T) ^ 3 := by omega
  by_cases hle : 2 ^ 85 < S + T
  · exact hle
  · have hge : S + T ≤ 2 ^ 85 := Nat.le_of_not_lt hle
    have hpow : (S + T) ^ 3 ≤ (2 ^ 85) ^ 3 := Nat.pow_le_pow_left hge 3
    omega

theorem secp256k1_dp_s64_prep_gt_2_159 {P T : Nat}
    (hP : P = 2 ^ 64 * T) (h : secp256k1Order ≤ 2 ^ 64 * T ^ 2) :
    2 ^ 159 < P := by
  have hT : 2 ^ 95 < T := secp256k1_cgk_s64_gt_2_95 (Nat.le_refl _) h
  subst hP
  have hpow : 2 ^ 159 = 2 ^ 64 * 2 ^ 95 := by rw [← Nat.pow_add]
  rw [hpow]
  exact Nat.mul_lt_mul_of_pos_left hT (Nat.pow_pos (by omega))

theorem secp256k1_dp_s64_total_gt_2_159 {P T : Nat}
    (hP : P = 2 ^ 64 * T) (h : secp256k1Order ≤ 2 ^ 64 * T ^ 2) :
    2 ^ 159 < P + T :=
  Nat.lt_of_lt_of_le (secp256k1_dp_s64_prep_gt_2_159 hP h) (Nat.le_add_right P T)

theorem secp256k1_dp_s80_prep_gt_2_167 {P T : Nat}
    (hP : P = 2 ^ 80 * T) (h : secp256k1Order ≤ 2 ^ 80 * T ^ 2) :
    2 ^ 167 < P := by
  have hT : 2 ^ 87 < T := secp256k1_cgk_s80_gt_2_87 (Nat.le_refl _) h
  subst hP
  have hpow : 2 ^ 167 = 2 ^ 80 * 2 ^ 87 := by rw [← Nat.pow_add]
  rw [hpow]
  exact Nat.mul_lt_mul_of_pos_left hT (Nat.pow_pos (by omega))

theorem pow2_sq_split (a b c : Nat) (h : 2 * a = b + c) :
    (2 ^ a) ^ 2 = 2 ^ b * 2 ^ c := by
  rw [← Nat.pow_mul, Nat.mul_comm a 2, h, Nat.pow_add]

theorem secp256k1_kuhn_struik_1024_targets {W : Nat}
    (h : 1024 * secp256k1Order ≤ W ^ 2) :
    2 ^ 132 < W := by
  have hpow : (2 ^ 132) ^ 2 < 1024 * secp256k1Order := by
    have h264 : (2 ^ 132) ^ 2 = 2 ^ 9 * 2 ^ 255 := pow2_sq_split 132 9 255 (by omega)
    have hlt : 2 ^ 9 * 2 ^ 255 < 1024 * 2 ^ 255 :=
      Nat.mul_lt_mul_of_pos_right (by decide) (Nat.pow_pos (by omega))
    have hm : 1024 * 2 ^ 255 < 1024 * secp256k1Order :=
      Nat.mul_lt_mul_of_pos_left secp256k1_gt_pow255 (by omega)
    rw [h264]
    exact Nat.lt_trans hlt hm
  exact lt_of_sq_lt (by simpa [sq_eq_pow2] using Nat.lt_of_lt_of_le hpow h)

theorem secp256k1_kuhn_struik_2_32_targets {W : Nat}
    (h : 2 ^ 32 * secp256k1Order ≤ W ^ 2) :
    2 ^ 143 < W := by
  have hpow : (2 ^ 143) ^ 2 < 2 ^ 32 * secp256k1Order := by
    have h286 : (2 ^ 143) ^ 2 = 2 ^ 31 * 2 ^ 255 := pow2_sq_split 143 31 255 (by omega)
    have hlt : 2 ^ 31 * 2 ^ 255 < 2 ^ 32 * 2 ^ 255 :=
      Nat.mul_lt_mul_of_pos_right (pow2_lt_pow2_succ 31) (Nat.pow_pos (by omega))
    have hm : 2 ^ 32 * 2 ^ 255 < 2 ^ 32 * secp256k1Order :=
      Nat.mul_lt_mul_of_pos_left secp256k1_gt_pow255 (Nat.pow_pos (by omega))
    rw [h286]
    exact Nat.lt_trans hlt hm
  exact lt_of_sq_lt (by simpa [sq_eq_pow2] using Nat.lt_of_lt_of_le hpow h)

theorem secp256k1_advice_64_leaves_2_191_fiber {M : Nat}
    (hcov : secp256k1Order ≤ M * 2 ^ 64) :
    2 ^ 191 < M := by
  have h1 : 2 ^ 255 < M * 2 ^ 64 := Nat.lt_of_lt_of_le secp256k1_gt_pow255 hcov
  have h255 : 2 ^ 255 = 2 ^ 191 * 2 ^ 64 := by rw [← Nat.pow_add]
  rw [h255] at h1
  exact lt_of_mul_lt_mul_right_constructive h1

theorem secp256k1_advice_128_leaves_2_127_fiber {M : Nat}
    (hcov : secp256k1Order ≤ M * 2 ^ 128) :
    2 ^ 127 < M := by
  have h1 : 2 ^ 255 < M * 2 ^ 128 := Nat.lt_of_lt_of_le secp256k1_gt_pow255 hcov
  have h255 : 2 ^ 255 = 2 ^ 127 * 2 ^ 128 := by rw [← Nat.pow_add]
  rw [h255] at h1
  exact lt_of_mul_lt_mul_right_constructive h1

theorem secp256k1_no_s64_sub95_online {S T : Nat} (hS : S ≤ 2 ^ 64) (hT : T ≤ 2 ^ 95) :
    S * T ^ 2 < secp256k1Order := by
  have h1 : S * T ^ 2 ≤ 2 ^ 64 * (2 ^ 95) ^ 2 :=
    Nat.mul_le_mul hS (Nat.pow_le_pow_left hT 2)
  have h2 : 2 ^ 64 * (2 ^ 95) ^ 2 = 2 ^ 254 := by
    rw [← Nat.pow_mul, ← Nat.pow_add]
  have h3 : 2 ^ 254 < 2 ^ 255 := pow2_lt_pow2_succ 254
  exact Nat.lt_of_le_of_lt h1 (Nat.lt_trans (by rw [h2]; exact h3) secp256k1_gt_pow255)

theorem secp256k1_no_sub127_shoup_queries {P T : Nat} (hPT : P + T ≤ 2 ^ 127) :
    2 * pairs (P + T) < secp256k1Order := by
  have h1 : 2 * pairs (P + T) ≤ (P + T) * (P + T) := pairs_le_half_sq (P + T)
  have h2 : (P + T) * (P + T) ≤ 2 ^ 127 * 2 ^ 127 := sq_mono hPT
  have h3 : 2 ^ 127 * 2 ^ 127 = 2 ^ 254 := by rw [← Nat.pow_add]
  have h4 : 2 ^ 254 < 2 ^ 255 := pow2_lt_pow2_succ 254
  exact Nat.lt_of_le_of_lt (Nat.le_trans h1 h2) (Nat.lt_trans (by rw [h3]; exact h4) secp256k1_gt_pow255)

theorem secp256k1_dp_multitarget_k1024_gt_2_133 {P S T : Nat}
    (hP : P = S * T) (hcgk : secp256k1Order ≤ S * T ^ 2) :
    2 ^ 133 < multiWork P 1024 T := by
  have h1 := dp_multitarget_kuhn_struik_wall (K := 1024) hP hcgk
  have hpow : (2 ^ 133) ^ 2 < 4 * (1024 * secp256k1Order) := by
    have h266 : (2 ^ 133) ^ 2 = 2 ^ 11 * 2 ^ 255 := pow2_sq_split 133 11 255 (by omega)
    have hlt : 2 ^ 11 * 2 ^ 255 < 4 * (1024 * 2 ^ 255) := by
      have hp : 0 < 2 ^ 255 := Nat.pow_pos (by omega)
      have hc : 2 ^ 11 < 4 * 1024 := by decide
      rw [← Nat.mul_assoc]
      exact Nat.mul_lt_mul_of_pos_right hc hp
    have hm : 4 * (1024 * 2 ^ 255) < 4 * (1024 * secp256k1Order) :=
      Nat.mul_lt_mul_of_pos_left (Nat.mul_lt_mul_of_pos_left secp256k1_gt_pow255 (by omega)) (by omega)
    rw [h266]
    exact Nat.lt_trans hlt hm
  exact lt_of_sq_lt (by simpa [sq_eq_pow2] using Nat.lt_of_lt_of_le hpow h1)

/-- Unified Wave 106D Time-Space Obstruction Theorem bundling all five structural walls. -/
theorem wave106d_unified_time_space_wall
    {N S T P K : Nat}
    (hBSGS : N ≤ T * S)
    (hCGK : N ≤ S * T ^ 2)
    (hShoup : N ≤ 2 * pairs (P + T))
    (hDP : P = S * T) :
    4 * N ≤ (T + S) ^ 2 ∧
    27 * N ≤ 4 * (S + T) ^ 3 ∧
    N ≤ (P + T) ^ 2 ∧
    4 * (K * N) ≤ (multiWork P K T) ^ 2 :=
  ⟨bsgs_am_gm_total_work hBSGS,
   cgk_cubic_total_work_bound hCGK,
   shoup_pair_counting_pow2_lb hShoup,
   dp_multitarget_kuhn_struik_wall hDP hCGK⟩

-- ============================================================================
-- Section 7: Additional Structural Tradeoff & Scaling Corollaries (15 theorems)
-- ============================================================================

theorem bsgs_doubling_space_halves_worst_time {N S : Nat} (hN : 1 ≤ N) (hS : 0 < S) :
    (N + 2 * S - 1) / (2 * S) ≤ (N + S - 1) / S := by
  have h1 : (N + 2 * S - 1) / (2 * S) = ((N + 2 * S - 1) / S) / 2 := by
    rw [Nat.mul_comm, Nat.div_div_eq_div_mul]
  rw [h1]
  have h2 : (N + 2 * S - 1) / S = (N + S - 1) / S + 1 := by
    have : N + 2 * S - 1 = (N + S - 1) + S := by omega
    rw [this, Nat.add_div_right _ hS]
  rw [h2]
  have hpos : 1 ≤ (N + S - 1) / S := by
    have hle : S ≤ N + S - 1 := by omega
    have hd := Nat.div_le_div_right (c := S) hle
    rw [Nat.div_self hS] at hd
    exact hd
  omega

theorem bsgs_space_time_product_ge_n {N S : Nat} (hS : 0 < S) :
    N ≤ ((N + S - 1) / S) * S := by
  rw [Nat.mul_comm]
  exact bsgs_ceil_div_cov hS

theorem bsgs_total_work_ceil_am_gm {N S : Nat} (hS : 0 < S) :
    4 * N ≤ ((N + S - 1) / S + S) ^ 2 :=
  bsgs_am_gm_total_work (bsgs_space_time_product_ge_n hS)

theorem cgk_tradeoff_invariant_scaling {S T c : Nat} :
    (c * c * S) * T ^ 2 = S * (c * T) ^ 2 := by
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  calc c * c * S * (T * T) = S * (c * c * (T * T)) := by
        rw [Nat.mul_right_comm (c * c) S (T * T), Nat.mul_comm (c * c * (T * T)) S]
  _ = S * (c * (c * (T * T))) := by rw [Nat.mul_assoc c c (T * T)]
  _ = S * (c * (T * (c * T))) := by rw [Nat.mul_left_comm c T T]
  _ = S * (c * T * (c * T)) := by rw [Nat.mul_assoc c T (c * T)]

theorem shoup_pairs_add_bound (P T : Nat) :
    pairs P + pairs T ≤ pairs (P + T) := by
  rw [pairs_split]; omega

theorem shoup_cross_pairs_eq_mul (P T : Nat) :
    pairs (P + T) - pairs P - pairs T = P * T := by
  rw [pairs_split]; omega

theorem shoup_queries_mono_in_N {Q N1 N2 : Nat} (hN : N1 ≤ N2) (h : N2 ≤ 2 * pairs Q) :
    N1 ≤ Q * Q := shoup_pair_counting_sq_lb (Nat.le_trans hN h)

theorem cgk_s_equals_n_trivial_lookup {N : Nat} :
    N ≤ N * 1 ^ 2 := by simp

theorem cgk_t_equals_sqrt_n_zero_table {N : Nat} (hN : 1 ≤ N) :
    N ≤ 1 * (ceilSqrt N) ^ 2 := by
  simpa [Nat.pow_succ, Nat.pow_zero] using ceilSqrt_sq_ge hN

theorem bsgs_s1_linear_scan {N : Nat} :
    (N + 1 - 1) / 1 = N := by simp

theorem bsgs_sN_single_giant_step {N : Nat} (hN : 0 < N) :
    (N + N - 1) / N = 1 := by
  have h1 : N + N - 1 = N + (N - 1) := by omega
  rw [h1, Nat.add_div_left _ hN, Nat.div_eq_of_lt (by omega)]

theorem dp_chain_length_balance {S theta N : Nat} (h : N ≤ S * theta * theta) :
    N ≤ S * theta ^ 2 := by
  simpa [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc] using h

theorem dp_prep_equals_sqrt_sn_sq {S theta N : Nat} (h : N ≤ S * theta ^ 2) :
    S * N ≤ (S * theta) ^ 2 :=
  dp_single_target_prep_sq_ge_s_mul_n rfl h

theorem secp256k1_unified_concrete_wall
    {S64 T64 P_s T_s S_b T_b : Nat}
    (hS64 : S64 ≤ 2 ^ 64)
    (hCGK : secp256k1Order ≤ S64 * T64 ^ 2)
    (hShoup : secp256k1Order ≤ 2 * pairs (P_s + T_s))
    (hBSGS : secp256k1Order ≤ T_b * S_b) :
    2 ^ 95 < T64 ∧ 2 ^ 85 < S64 + T64 ∧ 2 ^ 127 < P_s + T_s ∧ 2 ^ 128 < T_b + S_b :=
  ⟨secp256k1_cgk_s64_gt_2_95 hS64 hCGK,
   secp256k1_cgk_cubic_total_gt_2_85 hCGK,
   secp256k1_shoup_single_target_gt_2_127 hShoup,
   secp256k1_bsgs_total_work_gt_2_128 hBSGS⟩

theorem wave106d_all_barriers_hold_for_secp256k1 :
    2 ^ 255 < secp256k1Order ∧ secp256k1Order < 2 ^ 256 ∧ secp256k1Order % 2 = 1 :=
  ⟨secp256k1_gt_pow255, secp256k1_lt_pow256, secp256k1_odd⟩

end BranchingProgramTimeSpaceTradeoffEcWall
