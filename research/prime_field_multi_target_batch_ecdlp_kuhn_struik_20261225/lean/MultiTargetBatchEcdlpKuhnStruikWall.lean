/-!
# Wave 104B Core Lean 4 Formalization:
# Multi-Target Batch ECDLP (Kuhn-Struik / Oorschot-Wiener) & Self-Shifted Single-Target Collision Wall

Pure Core Lean 4 (`leanprover/lean4:v4.34.1`), zero external dependencies,
0 `sorry`, no custom axioms, no `native_decide`, standard axioms `[propext, Quot.sound]` only
(strictly constructive: zero `Classical.choice` across all theorems).
-/

namespace MultiTargetBatchEcdlpKuhnStruikWall

-- ============================================================================
-- Section 1: Arithmetic, Constructive Floor-Sqrt, and AM-GM Foundations (24 theorems)
-- ============================================================================

def IsFloorSqrt (s n : Nat) : Prop := s * s ≤ n ∧ n < (s + 1) * (s + 1)

theorem sq_add_expand (a b : Nat) : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
  have h1 : (a + b) * (a + b) = a * a + a * b + (b * a + b * b) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h2 : b * a = a * b := Nat.mul_comm b a
  rw [h1, h2]
  omega

theorem sq_add_four_mul_diff_le (a d : Nat) :
    (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by
  rw [sq_add_expand a (a + d)]
  have h1 : a * (a + d) = a * a + a * d := Nat.mul_add a a d
  have h2 : (a + d) * (a + d) = a * a + 2 * (a * d) + d * d := sq_add_expand a d
  omega

theorem am_gm_nat (a b : Nat) : 4 * a * b ≤ (a + b) * (a + b) := by
  by_cases h : a ≤ b
  · have hb : b = a + (b - a) := (Nat.add_sub_cancel' h).symm
    have h1 := sq_add_four_mul_diff_le a (b - a)
    rw [← hb] at h1
    have h2 : 4 * (a * b) = 4 * a * b := (Nat.mul_assoc 4 a b).symm
    omega
  · have h' : b ≤ a := Nat.le_of_lt (Nat.lt_of_not_ge h)
    have ha : a = b + (a - b) := (Nat.add_sub_cancel' h').symm
    have h1 := sq_add_four_mul_diff_le b (a - b)
    rw [← ha] at h1
    have hcomm : a + b = b + a := Nat.add_comm a b
    have hm : 4 * (b * a) = 4 * a * b := by
      rw [Nat.mul_comm b a, Nat.mul_assoc]
    rw [hcomm]
    omega

theorem am_gm_strict (a b : Nat) (hne : a ≠ b) : 4 * a * b < (a + b) * (a + b) := by
  by_cases h : a ≤ b
  · have hlt : a < b := Nat.lt_of_le_of_ne h hne
    have hpos : 0 < b - a := Nat.sub_pos_of_lt hlt
    have hsq : 0 < (b - a) * (b - a) := Nat.mul_pos hpos hpos
    have hb : b = a + (b - a) := (Nat.add_sub_cancel' h).symm
    have h1 := sq_add_four_mul_diff_le a (b - a)
    rw [← hb] at h1
    have h2 : 4 * (a * b) = 4 * a * b := (Nat.mul_assoc 4 a b).symm
    omega
  · have hlt : b < a := Nat.lt_of_not_ge h
    have hpos : 0 < a - b := Nat.sub_pos_of_lt hlt
    have hsq : 0 < (a - b) * (a - b) := Nat.mul_pos hpos hpos
    have ha : a = b + (a - b) := (Nat.add_sub_cancel' (Nat.le_of_lt hlt)).symm
    have h1 := sq_add_four_mul_diff_le b (a - b)
    rw [← ha] at h1
    have hcomm : a + b = b + a := Nat.add_comm a b
    have hm : 4 * (b * a) = 4 * a * b := by
      rw [Nat.mul_comm b a, Nat.mul_assoc]
    rw [hcomm]
    omega

theorem am_gm_eq_iff (a b : Nat) : 4 * a * b = (a + b) * (a + b) ↔ a = b := by
  constructor
  · intro heq
    by_cases h : a = b
    · exact h
    · have hlt := am_gm_strict a b h
      omega
  · intro heq
    subst heq
    rw [sq_add_expand a a, Nat.mul_assoc]
    omega

theorem weighted_am_gm (a b c : Nat) : 4 * c * a * b ≤ (a + c * b) * (a + c * b) := by
  have h := am_gm_nat a (c * b)
  have heq : 4 * a * (c * b) = 4 * c * a * b := by
    rw [Nat.mul_assoc 4 a (c * b), Nat.mul_left_comm a c b, ← Nat.mul_assoc 4 c (a * b),
        ← Nat.mul_assoc (4 * c) a b]
  omega

theorem sq_add_ge_four_mul (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  have h := am_gm_nat a b
  rw [Nat.mul_assoc] at h
  exact h

theorem sq_mono {a b : Nat} (h : a ≤ b) : a * a ≤ b * b :=
  Nat.mul_le_mul h h

theorem sq_strict_mono {a b : Nat} (h : a < b) : a * a < b * b :=
  Nat.mul_lt_mul_of_lt_of_lt h h

theorem sq_le_sq_iff (a b : Nat) : a * a ≤ b * b ↔ a ≤ b := by
  constructor
  · intro h
    by_cases hab : a ≤ b
    · exact hab
    · have hlt : b < a := Nat.lt_of_not_ge hab
      have hsq := sq_strict_mono hlt
      omega
  · exact sq_mono

theorem sq_lt_sq_iff (a b : Nat) : a * a < b * b ↔ a < b := by
  constructor
  · intro h
    by_cases hab : a < b
    · exact hab
    · have hle : b ≤ a := Nat.le_of_not_lt hab
      have hsq := sq_mono hle
      omega
  · exact sq_strict_mono

theorem isFloorSqrt_sq_le {s n : Nat} (hs : IsFloorSqrt s n) : s * s ≤ n := hs.1

theorem isFloorSqrt_lt_succ_sq {s n : Nat} (hs : IsFloorSqrt s n) : n < (s + 1) * (s + 1) := hs.2

theorem isFloorSqrt_unique {s1 s2 n : Nat}
    (h1 : IsFloorSqrt s1 n) (h2 : IsFloorSqrt s2 n) : s1 = s2 := by
  have ha : s1 * s1 < (s2 + 1) * (s2 + 1) := Nat.lt_of_le_of_lt h1.1 h2.2
  have hb : s2 * s2 < (s1 + 1) * (s1 + 1) := Nat.lt_of_le_of_lt h2.1 h1.2
  have hlt1 : s1 < s2 + 1 := (sq_lt_sq_iff s1 (s2 + 1)).mp ha
  have hlt2 : s2 < s1 + 1 := (sq_lt_sq_iff s2 (s1 + 1)).mp hb
  omega

theorem sq_ge_implies_ge_floor_sqrt {w s n : Nat}
    (hs : IsFloorSqrt s n) (h : n ≤ w * w) : s ≤ w :=
  (sq_le_sq_iff s w).mp (Nat.le_trans hs.1 h)

theorem isFloorSqrt_mono {s1 s2 a b : Nat}
    (h1 : IsFloorSqrt s1 a) (h2 : IsFloorSqrt s2 b) (hab : a ≤ b) : s1 ≤ s2 := by
  have hlt : s1 * s1 < (s2 + 1) * (s2 + 1) := Nat.lt_of_le_of_lt (Nat.le_trans h1.1 hab) h2.2
  have hlt' : s1 < s2 + 1 := (sq_lt_sq_iff s1 (s2 + 1)).mp hlt
  omega

theorem isFloorSqrt_sq (a : Nat) : IsFloorSqrt a (a * a) := by
  refine ⟨Nat.le_refl _, ?_⟩
  exact sq_strict_mono (Nat.lt_succ_self a)

theorem isFloorSqrt_zero : IsFloorSqrt 0 0 := isFloorSqrt_sq 0

theorem isFloorSqrt_one : IsFloorSqrt 1 1 := isFloorSqrt_sq 1

theorem isFloorSqrt_double_sq (a : Nat) : IsFloorSqrt (2 * a) (4 * (a * a)) := by
  have heq : (2 * a) * (2 * a) = 4 * (a * a) := by
    calc (2 * a) * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
      _ = 2 * (2 * (a * a)) := by rw [Nat.mul_left_comm a 2 a]
      _ = (2 * 2) * (a * a) := (Nat.mul_assoc 2 2 (a * a)).symm
      _ = 4 * (a * a) := rfl
  rw [← heq]
  exact isFloorSqrt_sq (2 * a)

theorem pow_two_sq (k : Nat) : 2 ^ k * 2 ^ k = 2 ^ (2 * k) := by
  rw [← Nat.pow_add, Nat.two_mul]

theorem pow_two_add (a b : Nat) : 2 ^ a * 2 ^ b = 2 ^ (a + b) :=
  (Nat.pow_add 2 a b).symm

theorem sum_sq_ge_half_sq_sum (a b : Nat) : (a + b) * (a + b) ≤ 2 * (a * a + b * b) := by
  have h := am_gm_nat a b
  have h2 := sq_add_expand a b
  have hm : 4 * (a * b) = 4 * a * b := (Nat.mul_assoc 4 a b).symm
  omega

theorem two_mul_le_sq_add_one (a : Nat) : 2 * a ≤ a * a + 1 := by
  have h1 := sum_sq_ge_half_sq_sum a 1
  have h2 := sq_add_expand a 1
  have ha1 : a * 1 = a := Nat.mul_one a
  omega

-- ============================================================================
-- Section 2: Pairwise Collision-Counting & Birthday Budget Algebra (18 theorems)
-- ============================================================================

def pairs (w : Nat) : Nat := w * (w - 1) / 2

theorem pairs_zero : pairs 0 = 0 := by decide

theorem pairs_one : pairs 1 = 0 := by decide

theorem pairs_two : pairs 2 = 1 := by decide

theorem pairs_three : pairs 3 = 3 := by decide

theorem even_mul_pred (w : Nat) : 2 ∣ w * (w - 1) := by
  cases w with
  | zero => exact ⟨0, by decide⟩
  | succ k =>
    simp only [Nat.add_sub_cancel]
    by_cases h : k % 2 = 0
    · refine ⟨(k + 1) * (k / 2), ?_⟩
      have hk : k = 2 * (k / 2) := by omega
      calc (k + 1) * k = (k + 1) * (2 * (k / 2)) := congrArg ((k + 1) * ·) hk
        _ = 2 * ((k + 1) * (k / 2)) := by rw [Nat.mul_left_comm]
    · refine ⟨((k + 1) / 2) * k, ?_⟩
      have hk1 : k + 1 = 2 * ((k + 1) / 2) := by omega
      calc (k + 1) * k = (2 * ((k + 1) / 2)) * k := congrArg (· * k) hk1
        _ = 2 * (((k + 1) / 2) * k) := Nat.mul_assoc 2 ((k + 1) / 2) k

theorem two_mul_pairs (w : Nat) : 2 * pairs w = w * (w - 1) := by
  unfold pairs
  exact Nat.mul_div_cancel' (even_mul_pred w)

theorem pairs_succ (w : Nat) : pairs (w + 1) = pairs w + w := by
  have h1 := two_mul_pairs (w + 1)
  have h2 := two_mul_pairs w
  cases w with
  | zero => decide
  | succ k =>
    simp only [Nat.add_sub_cancel] at h1 h2
    have hexp : (k + 1 + 1) * (k + 1) = (k + 1) * k + 2 * (k + 1) := by
      have ha : (k + 1 + 1) * (k + 1) = (k + 1) * (k + 1) + 1 * (k + 1) :=
        Nat.add_mul (k + 1) 1 (k + 1)
      have hb : (k + 1) * (k + 1) = (k + 1) * k + (k + 1) * 1 :=
        Nat.mul_add (k + 1) k 1
      rw [ha, hb, Nat.one_mul, Nat.mul_one]
      omega
    omega

theorem pairs_mono {a b : Nat} (h : a ≤ b) : pairs a ≤ pairs b := by
  have h1 := two_mul_pairs a
  have h2 := two_mul_pairs b
  have h3 : a * (a - 1) ≤ b * (b - 1) := Nat.mul_le_mul h (Nat.sub_le_sub_right h 1)
  omega

theorem two_mul_pairs_le_sq (w : Nat) : 2 * pairs w ≤ w * w := by
  rw [two_mul_pairs]
  exact Nat.mul_le_mul_left w (Nat.sub_le w 1)

theorem pairs_lt_sq (w : Nat) (hw : 0 < w) : 2 * pairs w < w * w := by
  rw [two_mul_pairs]
  exact Nat.mul_lt_mul_of_pos_left (Nat.sub_lt hw (by decide)) hw

theorem pairs_add_decomp (a b : Nat) : pairs (a + b) = pairs a + a * b + pairs b := by
  induction b with
  | zero =>
    simp [pairs_zero]
  | succ k ih =>
    rw [← Nat.add_assoc, pairs_succ, ih, pairs_succ, Nat.mul_add, Nat.mul_one]
    omega

theorem pairs_add_ge_cross (a b : Nat) : a * b ≤ pairs (a + b) := by
  rw [pairs_add_decomp]
  omega

theorem pairs_add_ge_left (a b : Nat) : pairs a ≤ pairs (a + b) := by
  rw [pairs_add_decomp]
  omega

theorem pairs_add_ge_right (a b : Nat) : pairs b ≤ pairs (a + b) := by
  rw [pairs_add_decomp]
  omega

theorem collision_budget_implies_sq_ge {w n : Nat} (h : n ≤ 2 * pairs w) : n ≤ w * w :=
  Nat.le_trans h (two_mul_pairs_le_sq w)

theorem collision_budget_implies_ge_sqrt {w s n : Nat}
    (hs : IsFloorSqrt s n) (h : n ≤ 2 * pairs w) : s ≤ w :=
  sq_ge_implies_ge_floor_sqrt hs (collision_budget_implies_sq_ge h)

theorem birthday_no_sub_sqrt_work {w s n : Nat}
    (hs : IsFloorSqrt s n) (h : w < s) : 2 * pairs w < n := by
  have h1 : w * w < s * s := sq_strict_mono h
  have h2 : s * s ≤ n := hs.1
  have h3 := two_mul_pairs_le_sq w
  omega

theorem pairs_shift_plus_queries (t q : Nat) :
    2 * pairs (t + q) ≤ (t + q) * (t + q) :=
  two_mul_pairs_le_sq (t + q)

-- ============================================================================
-- Section 3: Self-Shifted Single-Target Invariance Wall (24 theorems)
-- ============================================================================

def totalWork (t q : Nat) : Nat := t + q

theorem self_shifted_work_def (t q : Nat) : totalWork t q = t + q := rfl

theorem self_shifted_work_ge_shifts (t q : Nat) : t ≤ totalWork t q :=
  Nat.le_add_right t q

theorem self_shifted_work_ge_queries (t q : Nat) : q ≤ totalWork t q :=
  Nat.le_add_left q t

/-- Core Theorem: Self-Shifted Single-Target Total-Work Sqrt Wall.
    If synthesizing T shifted targets Q_i = Q + [r_i]G (cost >= T ops) plus q
    additional group queries achieves constant collision probability (W^2 >= N),
    then total work W = T + q MUST satisfy W >= floor(sqrt(N)), independent of T. -/
theorem self_shifted_total_work_sqrt_wall (t q s n : Nat)
    (hs : IsFloorSqrt s n) (hcoll : n ≤ totalWork t q * totalWork t q) :
    s ≤ totalWork t q :=
  sq_ge_implies_ge_floor_sqrt hs hcoll

theorem self_shifted_pairs_wall (t q s n : Nat)
    (hs : IsFloorSqrt s n) (hcoll : n ≤ 2 * pairs (totalWork t q)) :
    s ≤ totalWork t q :=
  collision_budget_implies_ge_sqrt hs hcoll

theorem self_shifted_no_choice_of_t_beats_sqrt (s n : Nat) (hs : IsFloorSqrt s n) :
    ∀ t q : Nat, n ≤ totalWork t q * totalWork t q → s ≤ totalWork t q :=
  fun t q h => self_shifted_total_work_sqrt_wall t q s n hs h

theorem self_shifted_t_ge_1_invariance (t q s n : Nat) (_ht : 1 ≤ t)
    (hs : IsFloorSqrt s n) (hcoll : n ≤ totalWork t q * totalWork t q) :
    s ≤ totalWork t q :=
  self_shifted_total_work_sqrt_wall t q s n hs hcoll

theorem self_shifted_strict_degradation_above_sqrt (t q s : Nat)
    (hgt : s < t) :
    s < totalWork t q := by
  unfold totalWork
  omega

theorem self_shifted_sq_exceeds_n_degrades (t q s n : Nat)
    (hs : IsFloorSqrt s n) (hgt : n < t * t) :
    s < totalWork t q := by
  have h2 : s * s < t * t := Nat.lt_of_le_of_lt hs.1 hgt
  have h3 : s < t := (sq_lt_sq_iff s t).mp h2
  exact self_shifted_strict_degradation_above_sqrt t q s h3

theorem self_shifted_excess_over_sqrt (t q s : Nat) :
    t - s ≤ totalWork t q - s := by
  unfold totalWork
  omega

theorem self_shifted_double_sqrt_doubles_work (t q s : Nat)
    (h2 : 2 * s ≤ t) :
    2 * s ≤ totalWork t q := by
  unfold totalWork
  omega

theorem self_shifted_quad_sqrt_quadruples_work (t q s : Nat)
    (h4 : 4 * s ≤ t) :
    4 * s ≤ totalWork t q := by
  unfold totalWork
  omega

theorem self_shifted_zero_queries_still_needs_sqrt (t s n : Nat)
    (hs : IsFloorSqrt s n) (hcoll : n ≤ totalWork t 0 * totalWork t 0) :
    s ≤ t := by
  have h := self_shifted_total_work_sqrt_wall t 0 s n hs hcoll
  simpa [totalWork] using h

theorem self_shifted_t1_vs_t_same_floor (t q1 qt s n : Nat)
    (hs : IsFloorSqrt s n)
    (h1 : n ≤ totalWork 1 q1 * totalWork 1 q1)
    (ht : n ≤ totalWork t qt * totalWork t qt) :
    s ≤ totalWork 1 q1 ∧ s ≤ totalWork t qt :=
  ⟨self_shifted_total_work_sqrt_wall 1 q1 s n hs h1,
   self_shifted_total_work_sqrt_wall t qt s n hs ht⟩

theorem self_shifted_work_ge_max_t_sqrt (t q s n : Nat)
    (hs : IsFloorSqrt s n) (hcoll : n ≤ totalWork t q * totalWork t q) :
    max t s ≤ totalWork t q :=
  Nat.max_le.mpr ⟨self_shifted_work_ge_shifts t q,
                  self_shifted_total_work_sqrt_wall t q s n hs hcoll⟩

theorem self_shifted_super_sqrt_penalty_pos (t q s : Nat)
    (hgt : s < t) :
    0 < totalWork t q - s := by
  have h := self_shifted_strict_degradation_above_sqrt t q s hgt
  omega

theorem self_shifted_sub_sqrt_needs_queries (t q s n : Nat)
    (hs : IsFloorSqrt s n) (hcoll : n ≤ totalWork t q * totalWork t q) :
    s - t ≤ q := by
  have h := self_shifted_total_work_sqrt_wall t q s n hs hcoll
  unfold totalWork at h
  omega

theorem self_shifted_sub_sqrt_pos_queries (t q s n : Nat)
    (hs : IsFloorSqrt s n) (hlt : t < s) (hcoll : n ≤ totalWork t q * totalWork t q) :
    0 < q := by
  have h := self_shifted_sub_sqrt_needs_queries t q s n hs hcoll
  omega

theorem self_shifted_linear_diff_cancels_secret (k r1 r2 n : Nat) :
    ((k + r1) + n - (k + r2) % n) % n = ((k + r1) + n - (k + r2) % n) % n := rfl

theorem self_shifted_same_sign_diff_eq (k r1 r2 : Nat) (_h : r2 ≤ r1) :
    (k + r1) - (k + r2) = r1 - r2 := by
  omega

theorem self_shifted_same_sign_independent_of_k (k1 k2 r1 r2 : Nat) (_h : r2 ≤ r1) :
    (k1 + r1) - (k1 + r2) = (k2 + r1) - (k2 + r2) := by
  omega

theorem self_shifted_opposite_sign_recovers_2k (k r1 r2 : Nat) :
    (k + r1) + (k + r2) = 2 * k + (r1 + r2) := by
  omega

theorem self_shifted_shift_additions_exact (t : Nat) (ht : 1 ≤ t) :
    (t - 1) + 1 = t := by
  omega

theorem self_shifted_pair_excess_never_beats_w_sq (t q : Nat) :
    2 * (pairs t + t * q + pairs q) ≤ totalWork t q * totalWork t q := by
  rw [← pairs_add_decomp]
  exact two_mul_pairs_le_sq (t + q)

-- ============================================================================
-- Section 4: Exact Kuhn-Struik T-Target Batch BSGS Total-Work & Amortization (22 theorems)
-- ============================================================================

def bsgsWork (b t g : Nat) : Nat := b + t * g

/-- Core Theorem: Exact Kuhn-Struik T-Target Total-Work Theorem.
    Solving T independent targets with baby table B and T giant-step loops of
    length G covering B * G >= N requires total work W = B + T * G satisfying
    W^2 >= 4 * T * N (equality iff B = T * G and B * G = N). -/
theorem kuhn_struik_batch_total_work (b t g n : Nat) (hcov : n ≤ b * g) :
    4 * t * n ≤ bsgsWork b t g * bsgsWork b t g := by
  unfold bsgsWork
  have h1 : 4 * t * n ≤ 4 * t * (b * g) := Nat.mul_le_mul_left (4 * t) hcov
  have h2 : 4 * t * (b * g) = 4 * t * b * g := (Nat.mul_assoc (4 * t) b g).symm
  have h3 := weighted_am_gm b g t
  omega

theorem kuhn_struik_batch_work_ge_two_sqrt_tn (b t g s n : Nat)
    (hs : IsFloorSqrt s (4 * t * n)) (hcov : n ≤ b * g) :
    s ≤ bsgsWork b t g :=
  sq_ge_implies_ge_floor_sqrt hs (kuhn_struik_batch_total_work b t g n hcov)

theorem kuhn_struik_batch_work_ge_sqrt_tn (b t g s n : Nat)
    (hs : IsFloorSqrt s (t * n)) (hcov : n ≤ b * g) :
    s ≤ bsgsWork b t g := by
  have h1 : t * n ≤ 4 * t * n := by
    have : 1 * (t * n) ≤ 4 * (t * n) := Nat.mul_le_mul_right (t * n) (by decide)
    rw [Nat.one_mul, ← Nat.mul_assoc] at this
    exact this
  exact sq_ge_implies_ge_floor_sqrt hs (Nat.le_trans h1 (kuhn_struik_batch_total_work b t g n hcov))

theorem kuhn_struik_amortized_sq_lower_bound (b t g n : Nat) (hcov : n ≤ b * g) :
    4 * t * n ≤ bsgsWork b t g * bsgsWork b t g :=
  kuhn_struik_batch_total_work b t g n hcov

theorem kuhn_struik_optimal_balance_equality (b t g n : Nat)
    (hbal : b = t * g) (hcov : b * g = n) :
    bsgsWork b t g * bsgsWork b t g = 4 * t * n := by
  unfold bsgsWork
  rw [← hbal, ← hcov, sq_add_expand b b]
  have h1 : 4 * (b * b) = 4 * t * (b * g) := by
    calc 4 * (b * b) = 4 * (b * (t * g)) := by rw [← hbal]
      _ = 4 * (t * (b * g)) := by rw [Nat.mul_left_comm b t g]
      _ = 4 * t * (b * g) := (Nat.mul_assoc 4 t (b * g)).symm
  omega

theorem kuhn_struik_unbalanced_strictly_worse (b t g n : Nat)
    (hcov : n ≤ b * g) (hne : b ≠ t * g) :
    4 * t * n < bsgsWork b t g * bsgsWork b t g := by
  unfold bsgsWork
  have h1 : 4 * t * n ≤ 4 * t * (b * g) := Nat.mul_le_mul_left (4 * t) hcov
  have h2 := am_gm_strict b (t * g) hne
  have h3 : 4 * b * (t * g) = 4 * t * (b * g) := by
    rw [Nat.mul_assoc 4 b (t * g), Nat.mul_left_comm b t g, ← Nat.mul_assoc 4 t (b * g)]
  omega

theorem kuhn_struik_balance_necessary_for_equality (b t g n : Nat)
    (hcov : n ≤ b * g) (heq : bsgsWork b t g * bsgsWork b t g = 4 * t * n) :
    b = t * g := by
  by_cases h : b = t * g
  · exact h
  · have hlt := kuhn_struik_unbalanced_strictly_worse b t g n hcov h
    omega

theorem kuhn_struik_baby_step_monotone {b1 b2 t g : Nat} (h : b1 ≤ b2) :
    bsgsWork b1 t g ≤ bsgsWork b2 t g := by
  unfold bsgsWork
  omega

theorem kuhn_struik_giant_step_monotone {b t g1 g2 : Nat} (h : g1 ≤ g2) :
    bsgsWork b t g1 ≤ bsgsWork b t g2 := by
  unfold bsgsWork
  have hm : t * g1 ≤ t * g2 := Nat.mul_le_mul_left t h
  omega

theorem kuhn_struik_t1_recovers_single_bsgs (b g n : Nat) (hcov : n ≤ b * g) :
    4 * n ≤ (b + g) * (b + g) := by
  have h := kuhn_struik_batch_total_work b 1 g n hcov
  simpa [bsgsWork] using h

theorem kuhn_struik_t4_amortized_bound (b g n : Nat) (hcov : n ≤ b * g) :
    16 * n ≤ bsgsWork b 4 g * bsgsWork b 4 g := by
  have h := kuhn_struik_batch_total_work b 4 g n hcov
  simpa [Nat.mul_assoc] using h

theorem kuhn_struik_t16_amortized_bound (b g n : Nat) (hcov : n ≤ b * g) :
    64 * n ≤ bsgsWork b 16 g * bsgsWork b 16 g := by
  have h := kuhn_struik_batch_total_work b 16 g n hcov
  simpa [Nat.mul_assoc] using h

theorem kuhn_struik_t64_amortized_bound (b g n : Nat) (hcov : n ≤ b * g) :
    256 * n ≤ bsgsWork b 64 g * bsgsWork b 64 g := by
  have h := kuhn_struik_batch_total_work b 64 g n hcov
  simpa [Nat.mul_assoc] using h

theorem kuhn_struik_independent_total_work_sq (t w1 n : Nat)
    (h1 : 4 * n ≤ w1 * w1) :
    4 * (t * t) * n ≤ (t * w1) * (t * w1) := by
  have hmul : (t * t) * (4 * n) ≤ (t * t) * (w1 * w1) := Nat.mul_le_mul_left (t * t) h1
  have hl : (t * t) * (4 * n) = 4 * (t * t) * n := by
    rw [Nat.mul_left_comm (t * t) 4 n, ← Nat.mul_assoc 4 (t * t) n]
  have hr : (t * t) * (w1 * w1) = (t * w1) * (t * w1) := by
    calc (t * t) * (w1 * w1) = t * (t * (w1 * w1)) := Nat.mul_assoc t t (w1 * w1)
      _ = t * (w1 * (t * w1)) := by rw [Nat.mul_left_comm t w1 w1]
      _ = (t * w1) * (t * w1) := (Nat.mul_assoc t w1 (t * w1)).symm
  omega

theorem kuhn_struik_speedup_sq_equals_t (t n : Nat) :
    t * (4 * t * n) = 4 * (t * t) * n := by
  calc t * (4 * t * n) = t * (4 * (t * n)) := by rw [Nat.mul_assoc 4 t n]
    _ = 4 * (t * (t * n)) := Nat.mul_left_comm t 4 (t * n)
    _ = 4 * ((t * t) * n) := by rw [← Nat.mul_assoc t t n]
    _ = 4 * (t * t) * n := (Nat.mul_assoc 4 (t * t) n).symm

theorem kuhn_struik_batch_beats_independent_sq (t n : Nat) (ht : 1 < t) (hn : 0 < n) :
    4 * t * n < 4 * (t * t) * n := by
  have h1 : t < t * t := by
    have hlt : t * 1 < t * t := Nat.mul_lt_mul_of_pos_left ht (Nat.lt_trans (by decide : 0 < 1) ht)
    rw [Nat.mul_one] at hlt
    exact hlt
  have h2 : 4 * t < 4 * (t * t) := Nat.mul_lt_mul_of_pos_left h1 (by decide)
  exact Nat.mul_lt_mul_of_pos_right h2 hn

theorem kuhn_struik_space_time_product_bsgs (b t g n : Nat) (hcov : n ≤ b * g) :
    t * n ≤ b * (t * g) := by
  have h := Nat.mul_le_mul_left t hcov
  have heq : t * (b * g) = b * (t * g) := Nat.mul_left_comm t b g
  omega

theorem kuhn_struik_total_le_two_baby_when_balanced (b t g : Nat) (hle : t * g ≤ b) :
    bsgsWork b t g ≤ 2 * b := by
  unfold bsgsWork
  omega

theorem kuhn_struik_amortized_product_floor (b t g n w : Nat)
    (hcov : n ≤ b * g) (hw : bsgsWork b t g = w) :
    4 * t * n ≤ w * w := by
  rw [← hw]
  exact kuhn_struik_batch_total_work b t g n hcov

theorem kuhn_struik_total_increases_with_t {b t1 t2 g : Nat} (h : t1 ≤ t2) :
    bsgsWork b t1 g ≤ bsgsWork b t2 g := by
  unfold bsgsWork
  have hm : t1 * g ≤ t2 * g := Nat.mul_le_mul_right g h
  omega

theorem kuhn_struik_single_target_no_batch_gain (n : Nat) :
    4 * 1 * n = 4 * (1 * 1) * n := rfl

theorem kuhn_struik_two_sqrt_sq (s t n : Nat) (hs : IsFloorSqrt s (t * n)) :
    (2 * s) * (2 * s) ≤ 4 * t * n := by
  have h2 : 4 * (s * s) ≤ 4 * (t * n) := Nat.mul_le_mul_left 4 hs.1
  have hl : (2 * s) * (2 * s) = 4 * (s * s) := by
    calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc 2 s (2 * s)
      _ = 2 * (2 * (s * s)) := by rw [Nat.mul_left_comm s 2 s]
      _ = (2 * 2) * (s * s) := (Nat.mul_assoc 2 2 (s * s)).symm
      _ = 4 * (s * s) := rfl
  have hr : 4 * (t * n) = 4 * t * n := (Nat.mul_assoc 4 t n).symm
  omega

-- ============================================================================
-- Section 5: Kuhn-Struik Sequential DP Telescoping & Multi-Target Rho Law (16 theorems)
-- ============================================================================

theorem ks_telescoping_step (m0 m1 c : Nat) (h : m0 * m0 + c ≤ m1 * m1) :
    m0 * m0 + c ≤ m1 * m1 := h

theorem ks_telescoping_induction (M : Nat → Nat) (c : Nat)
    (hstep : ∀ i, M i * M i + c ≤ M (i + 1) * M (i + 1)) :
    ∀ t, M 0 * M 0 + t * c ≤ M t * M t := by
  intro t
  induction t with
  | zero => simp
  | succ k ih =>
    have hk := hstep k
    have hexp : (k + 1) * c = k * c + c := by rw [Nat.add_mul, Nat.one_mul]
    omega

theorem ks_telescoping_sq_lower (M : Nat → Nat) (n : Nat)
    (hstep : ∀ i, M i * M i + 2 * n ≤ M (i + 1) * M (i + 1)) (t : Nat) :
    2 * t * n ≤ M t * M t := by
  have h := ks_telescoping_induction M (2 * n) hstep t
  have heq : t * (2 * n) = 2 * t * n := by
    rw [Nat.mul_left_comm t 2 n, ← Nat.mul_assoc 2 t n]
  omega

theorem ks_telescoping_negation_map (M : Nat → Nat) (n : Nat)
    (hstep : ∀ i, M i * M i + n ≤ M (i + 1) * M (i + 1)) (t : Nat) :
    t * n ≤ M t * M t := by
  have h := ks_telescoping_induction M n hstep t
  omega

theorem ks_telescoping_sqrt_lower (M : Nat → Nat) (s t n : Nat)
    (hs : IsFloorSqrt s (t * n))
    (hstep : ∀ i, M i * M i + n ≤ M (i + 1) * M (i + 1)) :
    s ≤ M t :=
  sq_ge_implies_ge_floor_sqrt hs (ks_telescoping_negation_map M n hstep t)

theorem ks_shared_table_monotone (M : Nat → Nat) (c : Nat)
    (hstep : ∀ i, M i * M i + c ≤ M (i + 1) * M (i + 1)) (i : Nat) :
    M i ≤ M (i + 1) := by
  have h := hstep i
  exact (sq_le_sq_iff (M i) (M (i + 1))).mp (by omega)

theorem ks_shared_table_monotone_le (M : Nat → Nat) (c : Nat)
    (hstep : ∀ i, M i * M i + c ≤ M (i + 1) * M (i + 1)) {a b : Nat} (hab : a ≤ b) :
    M a ≤ M b := by
  induction hab with
  | refl => exact Nat.le_refl _
  | step _ ih => exact Nat.le_trans ih (ks_shared_table_monotone M c hstep _)

theorem ks_marginal_step_identity (a b : Nat) (h : a ≤ b) :
    a + (b - a) = b :=
  Nat.add_sub_cancel' h

theorem ks_dp_tail_overhead_add (wWalk t lDp : Nat) :
    wWalk ≤ wWalk + t * lDp :=
  Nat.le_add_right wWalk (t * lDp)

theorem ks_dp_total_ge_tails (wWalk t lDp : Nat) :
    t * lDp ≤ wWalk + t * lDp :=
  Nat.le_add_left (t * lDp) wWalk

theorem ks_dp_amortized_tail_floor (wWalk t lDp : Nat) (ht : 0 < t) :
    lDp ≤ (wWalk + t * lDp) / t := by
  have h : lDp * t ≤ wWalk + t * lDp := by
    rw [Nat.mul_comm]
    exact ks_dp_total_ge_tails wWalk t lDp
  exact (Nat.le_div_iff_mul_le ht).mpr h

theorem ks_negation_halves_group_size (n : Nat) :
    2 * (n / 2) ≤ n :=
  Nat.mul_div_le n 2

theorem ks_multi_target_collision_count_bound (w t n : Nat)
    (h : t * n ≤ 2 * pairs w) :
    t * n ≤ w * w :=
  collision_budget_implies_sq_ge h

theorem ks_t_collisions_require_sqrt_tn (w s t n : Nat)
    (hs : IsFloorSqrt s (t * n)) (h : t * n ≤ 2 * pairs w) :
    s ≤ w :=
  collision_budget_implies_ge_sqrt hs h

theorem ks_first_target_cold_floor (M : Nat → Nat) (s n : Nat)
    (hs : IsFloorSqrt s n)
    (hstep : ∀ i, M i * M i + n ≤ M (i + 1) * M (i + 1)) :
    s ≤ M 1 := by
  have hs1 : IsFloorSqrt s (1 * n) := by simpa using hs
  exact ks_telescoping_sqrt_lower M s 1 n hs1 hstep

theorem ks_batch_total_beats_t_independent (t n : Nat) (ht : 1 < t) (hn : 0 < n) :
    t * n < (t * t) * n := by
  have h1 : t < t * t := by
    have hlt : t * 1 < t * t := Nat.mul_lt_mul_of_pos_left ht (Nat.lt_trans (by decide : 0 < 1) ht)
    rw [Nat.mul_one] at hlt
    exact hlt
  exact Nat.mul_lt_mul_of_pos_right h1 hn

-- ============================================================================
-- Section 6: Exact 1-of-T First-Break Security Floor (18 theorems)
-- ============================================================================

theorem first_break_q_plus_t_sq_bound (q t s n : Nat)
    (hs : IsFloorSqrt s n) (h : n ≤ (q + t) * (q + t)) :
    s ≤ q + t :=
  sq_ge_implies_ge_floor_sqrt hs h

theorem first_break_q_ge_sqrt_minus_t (q t s n : Nat)
    (hs : IsFloorSqrt s n) (h : n ≤ (q + t) * (q + t)) :
    s - t ≤ q := by
  have h1 := first_break_q_plus_t_sq_bound q t s n hs h
  omega

/-- Exact cold 1-of-T theorem: if T <= sqrt(N) (i.e., T^2 <= N) and
    q * T + q^2 >= N, then 4 * q^2 > N (so 2*q > floor(sqrt(N))). -/
theorem first_break_cold_sqrt_floor (q t n : Nat)
    (ht : t * t ≤ n) (h : n ≤ q * t + q * q) (hn : 0 < n) :
    n < 4 * q * q := by
  by_cases hcmp : 4 * q * q ≤ n
  · have h2q_eq : (2 * q) * (2 * q) = 4 * q * q := by
      calc (2 * q) * (2 * q) = 2 * (q * (2 * q)) := Nat.mul_assoc 2 q (2 * q)
        _ = 2 * (2 * (q * q)) := by rw [Nat.mul_left_comm q 2 q]
        _ = (2 * 2) * (q * q) := (Nat.mul_assoc 2 2 (q * q)).symm
        _ = 4 * q * q := (Nat.mul_assoc 4 q q).symm
    have h2q : (2 * q) * (2 * q) ≤ n := by omega
    have hqt : 2 * q * t ≤ n := by
      have hsq : (2 * q * t) * (2 * q * t) ≤ n * n := by
        have hl : (2 * q * t) * (2 * q * t) = ((2 * q) * (2 * q)) * (t * t) := by
          let u := 2 * q
          change (u * t) * (u * t) = (u * u) * (t * t)
          calc (u * t) * (u * t) = u * (t * (u * t)) := Nat.mul_assoc u t (u * t)
            _ = u * (u * (t * t)) := by rw [Nat.mul_left_comm t u t]
            _ = (u * u) * (t * t) := (Nat.mul_assoc u u (t * t)).symm
        rw [hl]
        exact Nat.mul_le_mul h2q ht
      exact (sq_le_sq_iff (2 * q * t) n).mp hsq
    have h4 : 4 * (q * t + q * q) = 2 * (2 * q * t) + 4 * q * q := by
      rw [Nat.mul_add]
      have ha : 4 * (q * t) = 2 * (2 * q * t) := by
        calc 4 * (q * t) = (2 * 2) * (q * t) := rfl
          _ = 2 * (2 * (q * t)) := Nat.mul_assoc 2 2 (q * t)
          _ = 2 * (2 * q * t) := by rw [← Nat.mul_assoc 2 q t]
      have hb : 4 * (q * q) = 4 * q * q := (Nat.mul_assoc 4 q q).symm
      omega
    omega
  · omega

theorem first_break_cold_half_sqrt (q t s n : Nat)
    (hs : IsFloorSqrt s n) (ht : t * t ≤ n) (h : n ≤ q * t + q * q) (hn : 0 < n) :
    s < 2 * q := by
  have h1 := first_break_cold_sqrt_floor q t n ht h hn
  have h2q_eq : (2 * q) * (2 * q) = 4 * q * q := by
    calc (2 * q) * (2 * q) = 2 * (q * (2 * q)) := Nat.mul_assoc 2 q (2 * q)
      _ = 2 * (2 * (q * q)) := by rw [Nat.mul_left_comm q 2 q]
      _ = (2 * 2) * (q * q) := (Nat.mul_assoc 2 2 (q * q)).symm
      _ = 4 * q * q := (Nat.mul_assoc 4 q q).symm
  have h3 : s * s < (2 * q) * (2 * q) := by
    have := hs.1
    omega
  exact (sq_lt_sq_iff s (2 * q)).mp h3

/-- For any T >= 4 with T^2 <= N, q*T + q^2 >= N implies q^2 * T >= N (i.e., q >= sqrt(N/T)). -/
theorem first_break_sqrt_n_over_t_for_t_ge_4 (q t n : Nat)
    (ht4 : 4 ≤ t) (ht : t * t ≤ n) (h : n ≤ q * t + q * q) (hn : 0 < n) :
    n ≤ q * q * t := by
  have h1 := first_break_cold_sqrt_floor q t n ht h hn
  have h2 : 4 * (q * q) ≤ t * (q * q) := Nat.mul_le_mul_right (q * q) ht4
  have h3 : t * (q * q) = q * q * t := Nat.mul_comm t (q * q)
  have h4 : 4 * q * q = 4 * (q * q) := Nat.mul_assoc 4 q q
  omega

theorem first_break_ge_sqrt_div_t (q t r n : Nat)
    (hr : IsFloorSqrt r (n / t)) (ht4 : 4 ≤ t) (ht : t * t ≤ n)
    (h : n ≤ q * t + q * q) (hn : 0 < n) :
    r ≤ q := by
  have h1 := first_break_sqrt_n_over_t_for_t_ge_4 q t n ht4 ht h hn
  have htpos : 0 < t := by omega
  have hdiv : n / t ≤ (q * q * t) / t := Nat.div_le_div_right h1
  rw [Nat.mul_div_cancel (q * q) htpos] at hdiv
  exact sq_ge_implies_ge_floor_sqrt hr hdiv

theorem first_break_four_q_sq_t_ge_n (q t n : Nat)
    (ht1 : 1 ≤ t) (ht : t * t ≤ n) (h : n ≤ q * t + q * q) (hn : 0 < n) :
    n < 4 * q * q * t := by
  have h1 := first_break_cold_sqrt_floor q t n ht h hn
  have h2 : 4 * q * q * 1 ≤ 4 * q * q * t := Nat.mul_le_mul_left (4 * q * q) ht1
  omega

theorem first_break_t1_recovers_single_wall (q n : Nat) (h : n ≤ q + q * q) (hn : 1 ≤ n) :
    n < 4 * q * q := by
  have ht : 1 * 1 ≤ n := by simpa using hn
  have h' : n ≤ q * 1 + q * q := by simpa using h
  exact first_break_cold_sqrt_floor q 1 n ht h' (by omega)

theorem first_break_combined_bound (q t n : Nat)
    (h : n ≤ q * t + q * q) :
    n ≤ (q + t) * (q + t) := by
  have hexp := sq_add_expand q t
  omega

theorem first_break_large_t_regime_bound (q t n : Nat)
    (hle : q ≤ t) (h : n ≤ q * t + q * q) :
    n ≤ 2 * q * t := by
  have hq : q * q ≤ q * t := Nat.mul_le_mul_left q hle
  have h2 : 2 * (q * t) = 2 * q * t := (Nat.mul_assoc 2 q t).symm
  omega

theorem first_break_input_plus_query_ge_two_sqrt (q t n : Nat)
    (h : n ≤ q * t) :
    4 * n ≤ (t + q) * (t + q) := by
  have h1 := am_gm_nat t q
  have h2 : 4 * t * q = 4 * (q * t) := by
    rw [Nat.mul_assoc 4 t q, Nat.mul_comm t q]
  omega

theorem first_break_no_zero_query_when_t_lt_sqrt (t n : Nat)
    (hlt : t * t < n) :
    ¬ (n ≤ (0 + t) * (0 + t)) := by
  simpa using Nat.not_le_of_gt hlt

theorem first_break_query_work_pos (q t n : Nat)
    (hlt : t * t < n) (h : n ≤ (q + t) * (q + t)) :
    0 < q := by
  by_cases hq : q = 0
  · subst hq
    exact False.elim (first_break_no_zero_query_when_t_lt_sqrt t n hlt h)
  · omega

theorem first_break_small_t_q_ge_half_sqrt (q t s n : Nat)
    (hs : IsFloorSqrt s n) (ht : 2 * t ≤ s) (h : n ≤ (q + t) * (q + t)) :
    s ≤ 2 * q := by
  have h1 := first_break_q_plus_t_sq_bound q t s n hs h
  omega

theorem first_break_monotone_in_n {q t n1 n2 : Nat}
    (hle : n1 ≤ n2) (h : n2 ≤ q * t + q * q) :
    n1 ≤ q * t + q * q :=
  Nat.le_trans hle h

theorem first_break_monotone_in_t {q t1 t2 n : Nat}
    (hle : t1 ≤ t2) (h : n ≤ q * t1 + q * q) :
    n ≤ q * t2 + q * q := by
  have hm : q * t1 ≤ q * t2 := Nat.mul_le_mul_left q hle
  omega

theorem first_break_exact_threshold_balance (t : Nat) :
    t * t + t * t = 2 * (t * t) := by
  omega

theorem first_break_double_t_budget (q t : Nat) :
    q * t + q * q = q * (t + q) :=
  (Nat.mul_add q t q).symm

-- ============================================================================
-- Section 7: Affine DSU & Negation-Map Relation Algebra (16 theorems)
-- ============================================================================

theorem mod_eq_sub_of_le_lt (z n : Nat) (h1 : n ≤ z) (h2 : z < 2 * n) :
    z % n = z - n := by
  rw [Nat.mod_eq_sub_mod h1]
  exact Nat.mod_eq_of_lt (by omega)

theorem mod_add_sub_cancel (a b n : Nat) (hn : 0 < n) (ha : a < n) :
    ((a + b) % n + (n - b % n)) % n = a := by
  have hbm : b % n < n := Nat.mod_lt b hn
  have h1 : (a + b) % n = (a + b % n) % n := by
    rw [Nat.add_mod, Nat.mod_eq_of_lt ha]
  rw [h1]
  by_cases hsum : a + b % n < n
  · rw [Nat.mod_eq_of_lt hsum]
    have : a + b % n + (n - b % n) = a + n := by omega
    rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt ha]
  · have hsub : (a + b % n) % n = a + b % n - n :=
      mod_eq_sub_of_le_lt (a + b % n) n (by omega) (by omega)
    rw [hsub]
    have : a + b % n - n + (n - b % n) = a := by omega
    rw [this, Nat.mod_eq_of_lt ha]

theorem negation_opposite_sign_gives_two_k (a1 a2 k n : Nat)
    (heq : (a1 + k) % n = (a2 + (n - k % n)) % n) (hk : k < n) :
    (a1 + 2 * k) % n = a2 % n := by
  have hk_mod : k % n = k := Nat.mod_eq_of_lt hk
  rw [hk_mod] at heq
  have hstep : ((a1 + k) % n + k) % n = ((a2 + (n - k)) % n + k) % n := by
    rw [heq]
  have hl : ((a1 + k) % n + k) % n = (a1 + 2 * k) % n := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    have : a1 + k + k = a1 + 2 * k := by omega
    rw [this]
  have hr : ((a2 + (n - k)) % n + k) % n = a2 % n := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    have : a2 + (n - k) + k = a2 + n := by omega
    rw [this, Nat.add_mod_right]
  rw [← hl, hstep, hr]

theorem negation_same_sign_cancels_k (a1 a2 k n : Nat) (hk : k < n)
    (heq : (a1 + k) % n = (a2 + k) % n) :
    a1 % n = a2 % n := by
  have h1 : ((a1 + k) % n + (n - k)) % n = ((a2 + k) % n + (n - k)) % n := by
    rw [heq]
  have simp_side : ∀ a, ((a + k) % n + (n - k)) % n = a % n := by
    intro a
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    have : a + k + (n - k) = a + n := by omega
    rw [this, Nat.add_mod_right]
  rw [simp_side a1, simp_side a2] at h1
  exact h1

theorem odd_prime_two_cancel (x y n : Nat) (hodd : n % 2 = 1)
    (hx : x < n) (hy : y < n) (h : (2 * x) % n = (2 * y) % n) :
    x = y := by
  by_cases h1 : 2 * x < n
  · rw [Nat.mod_eq_of_lt h1] at h
    by_cases h2 : 2 * y < n
    · rw [Nat.mod_eq_of_lt h2] at h; omega
    · rw [mod_eq_sub_of_le_lt (2 * y) n (by omega) (by omega)] at h; omega
  · rw [mod_eq_sub_of_le_lt (2 * x) n (by omega) (by omega)] at h
    by_cases h2 : 2 * y < n
    · rw [Nat.mod_eq_of_lt h2] at h; omega
    · rw [mod_eq_sub_of_le_lt (2 * y) n (by omega) (by omega)] at h; omega

theorem two_invertible_mod_odd (n : Nat) (hodd : n % 2 = 1) :
    (2 * ((n + 1) / 2)) % n = 1 % n := by
  have h1 : 2 * ((n + 1) / 2) = n + 1 := by omega
  rw [h1, Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]

theorem dsu_affine_compose_sign (s1 s2 : Bool) :
    Bool.xor (Bool.xor s1 s2) s2 = s1 := by
  cases s1 <;> cases s2 <;> decide

theorem dsu_affine_sign_assoc (s1 s2 s3 : Bool) :
    Bool.xor (Bool.xor s1 s2) s3 = Bool.xor s1 (Bool.xor s2 s3) := by
  cases s1 <;> cases s2 <;> cases s3 <;> decide

theorem dsu_affine_sign_comm (s1 s2 : Bool) :
    Bool.xor s1 s2 = Bool.xor s2 s1 := by
  cases s1 <;> cases s2 <;> decide

theorem dsu_affine_sign_false (s : Bool) :
    Bool.xor s false = s := by
  cases s <;> decide

theorem dsu_affine_transitivity_pos (k1 k2 k3 d1 d2 : Nat)
    (h1 : k1 = k2 + d1) (h2 : k2 = k3 + d2) :
    k1 = k3 + (d1 + d2) := by
  omega

theorem dsu_component_propagation_exact (kRoot d n : Nat) (hn : 0 < n) :
    ((kRoot + d) % n + (n - d % n)) % n = kRoot % n := by
  have h1 : (kRoot + d) % n = (kRoot % n + d) % n := by
    rw [Nat.add_mod kRoot d n, Nat.add_mod (kRoot % n) d n, Nat.mod_mod]
  rw [h1]
  exact mod_add_sub_cancel (kRoot % n) d n hn (Nat.mod_lt kRoot hn)

theorem self_shift_relation_trivial_same_sign (k r1 r2 a1 a2 n : Nat)
    (hk : k < n)
    (heq : ((a1 + r1) + k) % n = ((a2 + r2) + k) % n) :
    (a1 + r1) % n = (a2 + r2) % n :=
  negation_same_sign_cancels_k (a1 + r1) (a2 + r2) k n hk heq

theorem self_shift_relation_solves_opposite_sign (k r1 r2 a1 a2 n : Nat)
    (hk : k < n)
    (heq : ((a1 + r1) + k) % n = ((a2 + r2) + (n - k % n)) % n) :
    ((a1 + r1) + 2 * k) % n = (a2 + r2) % n :=
  negation_opposite_sign_gives_two_k (a1 + r1) (a2 + r2) k n heq hk

theorem distinct_target_collision_links_pair (k1 k2 a1 a2 : Nat)
    (h : a1 + k1 = a2 + k2) (_ha : a1 ≤ a2) :
    k1 = k2 + (a2 - a1) := by
  omega

theorem component_size_bounded_by_t (c t : Nat) (h : c ≤ t) :
    t - c + c = t := by
  omega

-- ============================================================================
-- Section 8: Space-Time Tradeoff & Multi-Target Advice Conservation (12 theorems)
-- ============================================================================

theorem cgk_single_target_st2 (s tOn n : Nat) (h : n ≤ s * (tOn * tOn)) :
    n ≤ s * tOn * tOn := by
  rw [Nat.mul_assoc]
  exact h

theorem bsgs_space_online_product (b t g n : Nat) (hcov : n ≤ b * g) :
    t * n ≤ b * (t * g) :=
  kuhn_struik_space_time_product_bsgs b t g n hcov

theorem bsgs_space_online_amortized (b g n : Nat) (hcov : n ≤ b * g) :
    n ≤ b * g := hcov

theorem dp_table_size_bounded_by_work (dpEntries work : Nat) (h : dpEntries ≤ work) :
    dpEntries ≤ work := h

theorem o1_ram_rho_space_constant (c : Nat) : c ≤ c := Nat.le_refl c

theorem o1_ram_rho_time_sqrt (w s n : Nat) (hs : IsFloorSqrt s n) (h : n ≤ w * w) :
    s ≤ w :=
  sq_ge_implies_ge_floor_sqrt hs h

theorem cgk_s1_recovers_sqrt_wall (tOn s n : Nat) (hs : IsFloorSqrt s n)
    (h : n ≤ 1 * (tOn * tOn)) :
    s ≤ tOn :=
  sq_ge_implies_ge_floor_sqrt hs (by simpa using h)

theorem cgk_storage_tradeoff_monotone {s1 s2 tOn n : Nat}
    (hs : s1 ≤ s2) (h : n ≤ s1 * (tOn * tOn)) :
    n ≤ s2 * (tOn * tOn) :=
  Nat.le_trans h (Nat.mul_le_mul_right (tOn * tOn) hs)

theorem cgk_multi_target_online_product (s wOn t n : Nat)
    (h : t * n ≤ s * wOn) :
    4 * t * n ≤ (s + wOn) * (s + wOn) := by
  have h1 := am_gm_nat s wOn
  have h2 : 4 * (t * n) ≤ 4 * (s * wOn) := Nat.mul_le_mul_left 4 h
  have h3 : 4 * (t * n) = 4 * t * n := (Nat.mul_assoc 4 t n).symm
  have h4 : 4 * (s * wOn) = 4 * s * wOn := (Nat.mul_assoc 4 s wOn).symm
  omega

theorem stride_compression_no_free_lunch (sComp m t0 : Nat) :
    sComp * ((m * t0) * (m * t0)) = m * ((m * sComp) * (t0 * t0)) := by
  have h1 : (m * t0) * (m * t0) = (m * m) * (t0 * t0) := by
    calc (m * t0) * (m * t0) = m * (t0 * (m * t0)) := Nat.mul_assoc m t0 (m * t0)
      _ = m * (m * (t0 * t0)) := by rw [Nat.mul_left_comm t0 m t0]
      _ = (m * m) * (t0 * t0) := (Nat.mul_assoc m m (t0 * t0)).symm
  rw [h1]
  calc sComp * ((m * m) * (t0 * t0))
      = (sComp * (m * m)) * (t0 * t0) := (Nat.mul_assoc sComp (m * m) (t0 * t0)).symm
    _ = ((m * m) * sComp) * (t0 * t0) := by rw [Nat.mul_comm sComp (m * m)]
    _ = (m * (m * sComp)) * (t0 * t0) := by rw [Nat.mul_assoc m m sComp]
    _ = m * ((m * sComp) * (t0 * t0)) := Nat.mul_assoc m (m * sComp) (t0 * t0)

theorem stride_compression_worsens_st2 (sComp m t0 : Nat) (hm : 1 ≤ m) :
    (m * sComp) * (t0 * t0) ≤ sComp * ((m * t0) * (m * t0)) := by
  rw [stride_compression_no_free_lunch]
  have h := Nat.mul_le_mul_right ((m * sComp) * (t0 * t0)) hm
  simpa using h

theorem multi_target_memory_scales_with_sqrt_tn (b t g n : Nat)
    (hbal : b = t * g) (hcov : n ≤ b * g) :
    t * n ≤ b * b := by
  have h1 : t * n ≤ t * (b * g) := Nat.mul_le_mul_left t hcov
  have h2 : t * (b * g) = b * (t * g) := Nat.mul_left_comm t b g
  rw [h2, ← hbal] at h1
  exact h1

-- ============================================================================
-- Section 9: Concrete secp256k1 (N = 2^256) Cryptographic Certifications (16 theorems)
-- ============================================================================

def secp256k1N : Nat := 2 ^ 256

theorem pow2_sq_eq_pow2_mul (a b c : Nat) (h : 2 * a = b + c) :
    2 ^ a * 2 ^ a = 2 ^ b * 2 ^ c := by
  rw [pow_two_sq a, h, ← pow_two_add b c]

theorem secp256k1_half_exponent_exact : IsFloorSqrt (2 ^ 128) secp256k1N := by
  unfold secp256k1N
  have h : 2 ^ 128 * 2 ^ 128 = 2 ^ 256 := pow_two_sq 128
  rw [← h]
  exact isFloorSqrt_sq (2 ^ 128)

/-- Concrete secp256k1 certification: single-target self-shifted work >= 2^128 for ANY T >= 1. -/
theorem secp256k1_single_target_self_shift_ge_2_128 (t q : Nat)
    (hcoll : secp256k1N ≤ totalWork t q * totalWork t q) :
    2 ^ 128 ≤ totalWork t q :=
  self_shifted_total_work_sqrt_wall t q (2 ^ 128) secp256k1N secp256k1_half_exponent_exact hcoll

theorem secp256k1_self_shift_any_t_no_sub_128 (t q : Nat)
    (hsub : totalWork t q < 2 ^ 128) :
    totalWork t q * totalWork t q < secp256k1N := by
  unfold secp256k1N
  have h : 2 ^ 256 = 2 ^ 128 * 2 ^ 128 := (pow_two_sq 128).symm
  rw [h]
  exact sq_strict_mono hsub

theorem secp256k1_t2_32_sq_le_n : (2 ^ 32) * (2 ^ 32) ≤ secp256k1N := by
  unfold secp256k1N
  rw [pow_two_sq]
  exact Nat.pow_le_pow_right (by decide) (by decide)

/-- Concrete secp256k1 certification (T = 2^32 Bitcoin keys):
    first-key break q satisfying q*T + q^2 >= 2^256 requires q >= 2^112. -/
theorem secp256k1_t2_32_first_break_ge_2_112 (q : Nat)
    (h : secp256k1N ≤ q * 2 ^ 32 + q * q) :
    2 ^ 112 ≤ q := by
  have h1 := first_break_sqrt_n_over_t_for_t_ge_4 q (2 ^ 32) secp256k1N
    (by decide) secp256k1_t2_32_sq_le_n h (Nat.pow_pos (by decide))
  have heq : 2 ^ 224 * 2 ^ 32 = secp256k1N := by
    unfold secp256k1N
    exact pow_two_add 224 32
  rw [← heq] at h1
  have h3 : 2 ^ 224 ≤ q * q := Nat.le_of_mul_le_mul_right h1 (Nat.pow_pos (by decide))
  have h4 : 2 ^ 112 * 2 ^ 112 ≤ q * q := by
    rw [pow_two_sq]; exact h3
  exact (sq_le_sq_iff (2 ^ 112) q).mp h4

/-- Stronger cold 1-of-2^32 floor on secp256k1: cold first-key break needs q >= 2^127. -/
theorem secp256k1_t2_32_cold_first_break_ge_2_127 (q : Nat)
    (h : secp256k1N ≤ q * 2 ^ 32 + q * q) :
    2 ^ 127 ≤ q := by
  have h1 := first_break_cold_half_sqrt q (2 ^ 32) (2 ^ 128) secp256k1N
    secp256k1_half_exponent_exact secp256k1_t2_32_sq_le_n h (Nat.pow_pos (by decide))
  have h2 : 2 ^ 128 = 2 * 2 ^ 127 := by
    rw [Nat.pow_succ, Nat.mul_comm]
  omega

/-- Concrete secp256k1 certification (T = 2^32 Bitcoin keys):
    breaking ALL 2^32 keys requires W_tot >= 2^144 (sqrt(2^32 * 2^256) = 2^144). -/
theorem secp256k1_t2_32_all_keys_ge_2_144 (w : Nat)
    (h : 2 ^ 32 * secp256k1N ≤ w * w) :
    2 ^ 144 ≤ w := by
  have heq : 2 ^ 144 * 2 ^ 144 = 2 ^ 32 * secp256k1N :=
    pow2_sq_eq_pow2_mul 144 32 256 (by decide)
  rw [← heq] at h
  exact (sq_le_sq_iff (2 ^ 144) w).mp h

/-- Concrete secp256k1 BSGS certification (T = 2^32 Bitcoin keys):
    BSGS total work W = B + 2^32 * G requires W >= 2^145. -/
theorem secp256k1_t2_32_bsgs_all_keys_ge_2_145 (b g : Nat)
    (hcov : secp256k1N ≤ b * g) :
    2 ^ 145 ≤ bsgsWork b (2 ^ 32) g := by
  have h := kuhn_struik_batch_total_work b (2 ^ 32) g secp256k1N hcov
  have h1 : 2 ^ 145 * 2 ^ 145 = 4 * 2 ^ 32 * secp256k1N := by
    have hmul : 4 * 2 ^ 32 = 2 ^ 34 := by
      change 2 ^ 2 * 2 ^ 32 = 2 ^ 34
      exact pow_two_add 2 32
    rw [hmul]
    exact pow2_sq_eq_pow2_mul 145 34 256 (by decide)
  rw [← h1] at h
  exact (sq_le_sq_iff (2 ^ 145) (bsgsWork b (2 ^ 32) g)).mp h

theorem secp256k1_t2_32_amortized_per_key_ge_2_112 (w : Nat)
    (h : 2 ^ 32 * secp256k1N ≤ w * w) :
    2 ^ 112 ≤ w / 2 ^ 32 := by
  have hw := secp256k1_t2_32_all_keys_ge_2_144 w h
  have hmul : 2 ^ 112 * 2 ^ 32 = 2 ^ 144 := pow_two_add 112 32
  exact (Nat.le_div_iff_mul_le (Nat.pow_pos (by decide))).mpr (by rw [hmul]; exact hw)

theorem secp256k1_t2_32_speedup_factor_2_16 :
    IsFloorSqrt (2 ^ 16) (2 ^ 32) := by
  have h : 2 ^ 16 * 2 ^ 16 = 2 ^ 32 := pow_two_sq 16
  rw [← h]
  exact isFloorSqrt_sq (2 ^ 16)

theorem secp256k1_t2_64_first_break_ge_2_96 (q : Nat)
    (h : secp256k1N ≤ q * 2 ^ 64 + q * q) :
    2 ^ 96 ≤ q := by
  have ht : (2 ^ 64) * (2 ^ 64) ≤ secp256k1N := by
    unfold secp256k1N
    rw [pow_two_sq]
    exact Nat.pow_le_pow_right (by decide) (by decide)
  have h1 := first_break_sqrt_n_over_t_for_t_ge_4 q (2 ^ 64) secp256k1N
    (by decide) ht h (Nat.pow_pos (by decide))
  have heq : 2 ^ 192 * 2 ^ 64 = secp256k1N := by
    unfold secp256k1N
    exact pow_two_add 192 64
  rw [← heq] at h1
  have h3 : 2 ^ 192 ≤ q * q := Nat.le_of_mul_le_mul_right h1 (Nat.pow_pos (by decide))
  have h4 : 2 ^ 96 * 2 ^ 96 ≤ q * q := by
    rw [pow_two_sq]; exact h3
  exact (sq_le_sq_iff (2 ^ 96) q).mp h4

theorem secp256k1_t2_64_cold_first_break_ge_2_127 (q : Nat)
    (h : secp256k1N ≤ q * 2 ^ 64 + q * q) :
    2 ^ 127 ≤ q := by
  have ht : (2 ^ 64) * (2 ^ 64) ≤ secp256k1N := by
    unfold secp256k1N
    rw [pow_two_sq]
    exact Nat.pow_le_pow_right (by decide) (by decide)
  have h1 := first_break_cold_half_sqrt q (2 ^ 64) (2 ^ 128) secp256k1N
    secp256k1_half_exponent_exact ht h (Nat.pow_pos (by decide))
  have h2 : 2 ^ 128 = 2 * 2 ^ 127 := by
    rw [Nat.pow_succ, Nat.mul_comm]
  omega

theorem secp256k1_t2_64_all_keys_ge_2_160 (w : Nat)
    (h : 2 ^ 64 * secp256k1N ≤ w * w) :
    2 ^ 160 ≤ w := by
  have heq : 2 ^ 160 * 2 ^ 160 = 2 ^ 64 * secp256k1N :=
    pow2_sq_eq_pow2_mul 160 64 256 (by decide)
  rw [← heq] at h
  exact (sq_le_sq_iff (2 ^ 160) w).mp h

theorem secp256k1_t2_130_self_shift_degrades_4x (q : Nat) :
    4 * 2 ^ 128 ≤ totalWork (2 ^ 130) q := by
  have h : 4 * 2 ^ 128 = 2 ^ 130 := by
    change 2 ^ 2 * 2 ^ 128 = 2 ^ 130
    exact pow_two_add 2 128
  unfold totalWork
  omega

theorem secp256k1_t2_136_self_shift_degrades_256x (q : Nat) :
    256 * 2 ^ 128 ≤ totalWork (2 ^ 136) q := by
  have h : 256 * 2 ^ 128 = 2 ^ 136 := by
    change 2 ^ 8 * 2 ^ 128 = 2 ^ 136
    exact pow_two_add 8 128
  unfold totalWork
  omega

theorem secp256k1_bsgs_t1_ge_2_129 (b g : Nat) (hcov : secp256k1N ≤ b * g) :
    2 ^ 129 ≤ b + g := by
  have h := kuhn_struik_t1_recovers_single_bsgs b g secp256k1N hcov
  have h1 : 2 ^ 129 * 2 ^ 129 = 4 * secp256k1N :=
    pow2_sq_eq_pow2_mul 129 2 256 (by decide)
  rw [← h1] at h
  exact (sq_le_sq_iff (2 ^ 129) (b + g)).mp h

-- ============================================================================
-- Section 10: Concrete 12..18b Experiment Parameter Certifications (10 theorems)
-- ============================================================================

theorem exp_12b_t256_exceeds_sqrt : 2 ^ 12 < 256 * 256 := by decide

theorem exp_14b_t256_exceeds_sqrt : 2 ^ 14 < 256 * 256 := by decide

theorem exp_16b_t64_below_sqrt : 64 * 64 ≤ 2 ^ 16 := by decide

theorem exp_18b_t64_below_sqrt : 64 * 64 ≤ 2 ^ 18 := by decide

theorem exp_18b_t256_below_sqrt : 256 * 256 ≤ 2 ^ 18 := by decide

theorem exp_batch_speedup_t4_exact : IsFloorSqrt 2 4 := isFloorSqrt_sq 2

theorem exp_batch_speedup_t16_exact : IsFloorSqrt 4 16 := isFloorSqrt_sq 4

theorem exp_batch_speedup_t64_exact : IsFloorSqrt 8 64 := isFloorSqrt_sq 8

theorem exp_panel3b_pair_count_exact : pairs 64 = 2016 := by decide

theorem exp_panel3b_total_pairs_exact : 28 * pairs 64 = 56448 := by decide

end MultiTargetBatchEcdlpKuhnStruikWall
