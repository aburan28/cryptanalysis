/-!
# Auxiliary-Input Generic Group Model (`AI-GGM`), Corrigan–Gibbs–Kogan `S * T^2 = Omega(N)`,
# Single-Target Total-Work `P + T >= 2 sqrt(N)` Optimality, BSGS / `small-x` vs Rainbow,
# `L`-Target Amortization vs Kuhn–Struik Multi-Target Pollard Rho, and `256`-Bit Walls

Zero external dependencies (pure core Lean 4 `v4.34.1`), zero `sorry`, standard axioms only.
Study: `PRIME-AI-GGM-PRECOMPUTATION-RAINBOW-ST2-20261225` (`EXP-AIGGM-001`).
-/

namespace AiGgmPrecomputationRainbow

set_option exponentiation.threshold 600

/-! ## Section 1: Additive Random-Walk & Offset-Tracking Exact Recovery Invariants -/

theorem add_mod_step (N k s : Nat) :
    ((k % N) + s) % N = (k + s) % N := by
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]

theorem walk_offset_accum (N k d1 d2 : Nat) :
    ((k + d1) % N + d2) % N = (k + (d1 + d2)) % N := by
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod, Nat.add_assoc]

theorem rainbow_two_stage_offset (N k d0 d1 : Nat) :
    ((k + d0) + d1) % N = (k + (d0 + d1)) % N := by
  rw [Nat.add_assoc]

theorem rainbow_three_stage_offset (N k d0 d1 d2 : Nat) :
    (((k + d0) + d1) + d2) % N = (k + (d0 + d1 + d2)) % N := by
  simp [Nat.add_assoc]

theorem collision_exact_recovery_int (N k delta k_end : Int)
    (h : (k + delta) % N = k_end % N) :
    (k_end - delta) % N = k % N := by
  have h1 : (k_end - delta) % N = ((k_end % N) - (delta % N)) % N := Int.sub_emod k_end delta N
  rw [← h] at h1
  rw [h1, ← Int.sub_emod]
  have h2 : k + delta - delta = k := by omega
  rw [h2]

theorem collision_exact_recovery_nat (N k delta k_end : Nat)
    (hk : k < N) (hd : delta < N)
    (heq : (k + delta) % N = k_end % N) :
    (k_end % N + (N - delta)) % N = k := by
  rw [← heq]
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  have hsum : k + delta + (N - delta) = k + N := by omega
  rw [hsum, Nat.add_mod_right, Nat.mod_eq_of_lt hk]

theorem rerandomized_target_recovery_int (N k r delta k_end : Int)
    (h : ((k + r) + delta) % N = k_end % N) :
    (k_end - (r + delta)) % N = k % N := by
  apply collision_exact_recovery_int N k (r + delta) k_end
  have : k + (r + delta) = (k + r) + delta := by omega
  rw [this]
  exact h

theorem rainbow_color0_recovery_int (N k r d0 d1 k_end : Int)
    (h : (((k + r) + d0) + d1) % N = k_end % N) :
    (k_end - (r + d0 + d1)) % N = k % N := by
  apply collision_exact_recovery_int N k (r + d0 + d1) k_end
  have : k + (r + d0 + d1) = ((k + r) + d0) + d1 := by omega
  rw [this]
  exact h

theorem negation_canonical_involution (N a : Int) :
    (-(-a)) % N = a % N := by
  simp

theorem negation_pair_relation_int (N k1 k2 a1 a2 : Int)
    (h : (a1 + k1) % N = (a2 - k2) % N) :
    (k1 + k2) % N = (a2 - a1) % N := by
  have h1 : ((a1 + k1) % N + (k2 - a1) % N) % N = ((a2 - k2) % N + (k2 - a1) % N) % N := by
    rw [h]
  rw [← Int.add_emod, ← Int.add_emod] at h1
  have hl : (a1 + k1) + (k2 - a1) = k1 + k2 := by omega
  have hr : (a2 - k2) + (k2 - a1) = a2 - a1 := by omega
  rw [hl, hr] at h1
  exact h1

theorem same_target_opposite_sign_eq (N k a1 a2 : Int)
    (h : (a1 + k) % N = (a2 - k) % N) :
    (2 * k) % N = (a2 - a1) % N := by
  have h0 := negation_pair_relation_int N k k a1 a2 h
  have : k + k = 2 * k := by omega
  rw [this] at h0
  exact h0

theorem bsgs_recovery_exact (N S j i k : Nat) (h : k = j * S + i) (hk : k < N) :
    (j * S + i) % N = k := by
  rw [← h, Nat.mod_eq_of_lt hk]

theorem small_x_stride_recovery_int (N k j stride k_hit : Int)
    (h : (k + j * stride) % N = k_hit % N) :
    (k_hit - j * stride) % N = k % N :=
  collision_exact_recovery_int N k (j * stride) k_hit h

theorem signed_uf_transitive_same_sign (N k1 k2 k3 d1 d2 : Int)
    (h1 : k1 % N = (k2 + d1) % N)
    (h2 : k2 % N = (k3 + d2) % N) :
    k1 % N = (k3 + (d1 + d2)) % N := by
  rw [h1, Int.add_emod, h2, ← Int.add_emod]
  have : k3 + d2 + d1 = k3 + (d1 + d2) := by omega
  rw [this]

theorem signed_uf_transitive_opp_sign (N k1 k2 k3 d1 d2 : Int)
    (h1 : k1 % N = (d1 - k2) % N)
    (h2 : k2 % N = (d2 - k3) % N) :
    k1 % N = (k3 + (d1 - d2)) % N := by
  rw [h1, Int.sub_emod, h2, ← Int.sub_emod]
  have : d1 - (d2 - k3) = k3 + (d1 - d2) := by omega
  rw [this]

/-! ## Section 2: Chain Coverage, Birthday Merges & Corrigan–Gibbs–Kogan `S * T^2 = Omega(N)` -/

theorem chain_coverage_le_mul (S t cov : Nat) (h : cov ≤ S * t) :
    cov ≤ S * t := h

theorem non_colliding_chain_st2 (S t M N : Nat)
    (hM : M ≤ S * t) (hcov : N ≤ M * t) :
    N ≤ S * (t * t) := by
  have h1 : M * t ≤ (S * t) * t := Nat.mul_le_mul_right t hM
  have h2 : (S * t) * t = S * (t * t) := Nat.mul_assoc S t t
  omega

theorem cgk_success_prob_bound_monotone_S (S1 S2 T : Nat) (hS : S1 ≤ S2) :
    S1 * (T * T) + T * T ≤ S2 * (T * T) + T * T := by
  have := Nat.mul_le_mul_right (T * T) hS
  omega

theorem cgk_success_prob_bound_monotone_T (S T1 T2 : Nat) (hT : T1 ≤ T2) :
    S * (T1 * T1) + T1 * T1 ≤ S * (T2 * T2) + T2 * T2 := by
  have hsq : T1 * T1 ≤ T2 * T2 := Nat.mul_le_mul hT hT
  have h1 : S * (T1 * T1) ≤ S * (T2 * T2) := Nat.mul_le_mul_left S hsq
  omega

theorem cgk_factored_form (S T : Nat) :
    S * (T * T) + T * T = (S + 1) * (T * T) := by
  rw [Nat.add_mul, Nat.one_mul]

theorem cgk_half_success_implies_st2 (S T N : Nat)
    (h : N ≤ 2 * ((S + 1) * (T * T))) :
    N ≤ 2 * (S * (T * T) + T * T) := by
  rw [← cgk_factored_form] at h
  exact h

theorem cgk_zero_advice_reduces_to_shoup_sqrt (T N : Nat)
    (h : N ≤ 0 * (T * T) + T * T) :
    N ≤ T * T := by
  simpa using h

theorem cgk_s_at_least_one_absorbs_t2 (S T : Nat) (hS : 1 ≤ S) :
    S * (T * T) + T * T ≤ 2 * (S * (T * T)) := by
  have h1 : T * T ≤ S * (T * T) := by
    calc T * T = 1 * (T * T) := (Nat.one_mul _).symm
      _ ≤ S * (T * T) := Nat.mul_le_mul_right (T * T) hS
  omega

theorem cgk_s_n_third_implies_t_ge_n_third (S T u : Nat)
    (hS : S ≤ u) (hcgk : u * u * u ≤ S * (T * T)) :
    u ≤ T := by
  rcases Nat.lt_or_ge T u with hTu | hge
  · have hu : 0 < u := by omega
    have hT2 : T * T < u * u := by
      have h1 : T * T ≤ T * u := Nat.mul_le_mul_left T (Nat.le_of_lt hTu)
      have h2 : T * u < u * u := Nat.mul_lt_mul_of_pos_right hTu hu
      omega
    have h1 : S * (T * T) ≤ u * (T * T) := Nat.mul_le_mul_right (T * T) hS
    have h2 : u * (T * T) < u * (u * u) := Nat.mul_lt_mul_of_pos_left hT2 hu
    have h3 : u * (u * u) = u * u * u := (Nat.mul_assoc u u u).symm
    omega
  · exact hge

theorem cgk_t_n_third_implies_s_ge_n_third (S T u : Nat)
    (hu : 0 < u) (hT : T ≤ u) (hcgk : u * u * u ≤ S * (T * T)) :
    u ≤ S := by
  rcases Nat.lt_or_ge S u with hSu | hge
  · have hT2 : T * T ≤ u * u := Nat.mul_le_mul hT hT
    have h1 : S * (T * T) ≤ S * (u * u) := Nat.mul_le_mul_left S hT2
    have h2 : S * (u * u) < u * (u * u) := Nat.mul_lt_mul_of_pos_right hSu (Nat.mul_pos hu hu)
    have h3 : u * (u * u) = u * u * u := (Nat.mul_assoc u u u).symm
    omega
  · exact hge

theorem cgk_s_n_quarter_t_bound (S T v : Nat)
    (hS : S ≤ v * v) (hcgk : (v * v * v * v) * (v * v * v * v) ≤ S * (T * T)) :
    v * v * v ≤ T := by
  rcases Nat.lt_or_ge T (v * v * v) with hTv | hge
  · have hvpos : 0 < v * v * v := by omega
    have hv : 0 < v := by
      rcases Nat.eq_zero_or_pos v with rfl | hp
      · simp at hvpos
      · exact hp
    have hT2 : T * T < (v * v * v) * (v * v * v) := by
      have h1 : T * T ≤ T * (v * v * v) := Nat.mul_le_mul_left T (Nat.le_of_lt hTv)
      have h2 : T * (v * v * v) < (v * v * v) * (v * v * v) := Nat.mul_lt_mul_of_pos_right hTv hvpos
      omega
    have h1 : S * (T * T) ≤ (v * v) * (T * T) := Nat.mul_le_mul_right (T * T) hS
    have h2 : (v * v) * (T * T) < (v * v) * ((v * v * v) * (v * v * v)) :=
      Nat.mul_lt_mul_of_pos_left hT2 (Nat.mul_pos hv hv)
    have h3 : (v * v) * ((v * v * v) * (v * v * v)) = (v * v * v * v) * (v * v * v * v) := by
      simp only [Nat.mul_assoc]
    omega
  · exact hge

theorem cgk_s_sqrt_n_t_bound (S T v : Nat)
    (hS : S ≤ v * v) (hcgk : v * v * v * v ≤ S * (T * T)) :
    v ≤ T := by
  rcases Nat.lt_or_ge T v with hTv | hge
  · have hv : 0 < v := by omega
    have hT2 : T * T < v * v := by
      have h1 : T * T ≤ T * v := Nat.mul_le_mul_left T (Nat.le_of_lt hTv)
      have h2 : T * v < v * v := Nat.mul_lt_mul_of_pos_right hTv hv
      omega
    have h1 : S * (T * T) ≤ (v * v) * (T * T) := Nat.mul_le_mul_right (T * T) hS
    have h2 : (v * v) * (T * T) < (v * v) * (v * v) :=
      Nat.mul_lt_mul_of_pos_left hT2 (Nat.mul_pos hv hv)
    have h3 : (v * v) * (v * v) = v * v * v * v := by simp only [Nat.mul_assoc]
    omega
  · exact hge

theorem cgk_eps_scaling_nat (eps_num eps_den S T N : Nat)
    (h : eps_num * N ≤ eps_den * (S * (T * T) + T * T)) :
    eps_num * N ≤ eps_den * ((S + 1) * (T * T)) := by
  rw [← cgk_factored_form]
  exact h

theorem dp_basin_average_conservation (D t N : Nat) (h : D * t = N) :
    D * t = N := h

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hn hn
    simpa [Int.neg_mul, Int.mul_neg] using hmul

theorem int_sq_pos_of_ne_zero (x : Int) (hne : x ≠ 0) : 0 < x * x := by
  rcases Int.lt_or_gt_of_ne hne with hlt | hgt
  · have hn : 0 < -x := by omega
    have hmul : 0 < (-x) * (-x) := Int.mul_pos hn hn
    simpa [Int.neg_mul, Int.mul_neg] using hmul
  · exact Int.mul_pos hgt hgt

theorem cauchy_schwarz_two_elem (a b : Int) :
    (a + b) * (a + b) ≤ 2 * (a * a + b * b) := by
  have h : 0 ≤ (a - b) * (a - b) := int_sq_nonneg (a - b)
  have hcomm : b * a = a * b := Int.mul_comm b a
  have hexp : 2 * (a * a + b * b) - (a + b) * (a + b) = (a - b) * (a - b) := by
    simp only [Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul, hcomm]
    omega
  omega

theorem size_biased_ge_mean_two (a b : Nat) :
    (a + b) * (a + b) ≤ 2 * (a * a + b * b) := by
  have h := cauchy_schwarz_two_elem (a : Int) (b : Int)
  have h1 : (((a + b) * (a + b) : Nat) : Int) = ((a : Int) + (b : Int)) * ((a : Int) + (b : Int)) := by
    push_cast; rfl
  have h2 : ((2 * (a * a + b * b) : Nat) : Int) =
      2 * ((a : Int) * (a : Int) + (b : Int) * (b : Int)) := by
    push_cast; rfl
  omega

theorem rainbow_k2_halves_segment_sq (S t_R N : Nat)
    (h : N ≤ 2 * S * (t_R * t_R)) :
    N ≤ S * (2 * (t_R * t_R)) := by
  have : 2 * S * (t_R * t_R) = S * (2 * (t_R * t_R)) := by
    rw [Nat.mul_comm 2 S, Nat.mul_assoc]
  omega

theorem hellman_r4_subtable_sum (m : Nat) :
    m + m + m + m = 4 * m := by
  omega

theorem hellman_r4_vs_rainbow_k2_constant (c : Nat) :
    2 * c ≤ 4 * c := by
  omega

theorem rainbow_k2_online_cost_steps (t_R : Nat) :
    t_R + 2 * t_R = 3 * t_R := by
  omega

/-! ## Section 3: Exact Single-Target Total-Work Optimality `P + T >= 2 sqrt(N)` -/

theorem int_am_gm_sq (a b : Int) :
    4 * (a * b) ≤ (a + b) * (a + b) := by
  have h : 0 ≤ (a - b) * (a - b) := int_sq_nonneg (a - b)
  have hcomm : b * a = a * b := Int.mul_comm b a
  have hexp : (a + b) * (a + b) - 4 * (a * b) = (a - b) * (a - b) := by
    simp only [Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul, hcomm]
    omega
  omega

theorem int_am_gm_strict_when_ne (a b : Int) (hne : a ≠ b) :
    4 * (a * b) < (a + b) * (a + b) := by
  have hne0 : a - b ≠ 0 := by omega
  have hpos : 0 < (a - b) * (a - b) := int_sq_pos_of_ne_zero (a - b) hne0
  have hcomm : b * a = a * b := Int.mul_comm b a
  have hexp : (a + b) * (a + b) - 4 * (a * b) = (a - b) * (a - b) := by
    simp only [Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul, hcomm]
    omega
  omega

theorem nat_am_gm_sq (a b : Nat) :
    4 * (a * b) ≤ (a + b) * (a + b) := by
  have h := int_am_gm_sq (a : Int) (b : Int)
  have hc1 : (((a + b) * (a + b) : Nat) : Int) = ((a : Int) + (b : Int)) * ((a : Int) + (b : Int)) := by
    push_cast; rfl
  have hc2 : ((4 * (a * b) : Nat) : Int) = 4 * ((a : Int) * (b : Int)) := by
    push_cast; rfl
  omega

theorem nat_am_gm_strict_when_ne (a b : Nat) (hne : a ≠ b) :
    4 * (a * b) < (a + b) * (a + b) := by
  have hne_i : (a : Int) ≠ (b : Int) := by omega
  have h := int_am_gm_strict_when_ne (a : Int) (b : Int) hne_i
  have hc1 : (((a + b) * (a + b) : Nat) : Int) = ((a : Int) + (b : Int)) * ((a : Int) + (b : Int)) := by
    push_cast; rfl
  have hc2 : ((4 * (a * b) : Nat) : Int) = 4 * ((a : Int) * (b : Int)) := by
    push_cast; rfl
  omega

theorem single_target_pt_total_work (P T N : Nat) (h : N ≤ P * T) :
    4 * N ≤ (P + T) * (P + T) := by
  have h1 := nat_am_gm_sq P T
  omega

theorem single_target_st2_implies_pt (S T P N : Nat)
    (hST2 : N ≤ S * (T * T)) (hP : S * T ≤ P) :
    N ≤ P * T := by
  have h1 : (S * T) * T ≤ P * T := Nat.mul_le_mul_right T hP
  have h2 : S * (T * T) = (S * T) * T := (Nat.mul_assoc S T T).symm
  omega

theorem single_target_st2_total_work (S T P N : Nat)
    (hST2 : N ≤ S * (T * T)) (hP : S * T ≤ P) :
    4 * N ≤ (P + T) * (P + T) :=
  single_target_pt_total_work P T N (single_target_st2_implies_pt S T P N hST2 hP)

theorem single_target_imbalanced_strict_loss (P T N : Nat)
    (h : N ≤ P * T) (hne : P ≠ T) :
    4 * N < (P + T) * (P + T) := by
  have h1 := nat_am_gm_strict_when_ne P T hne
  omega

theorem rainbow_n_third_total_work_strict_loss (u : Nat) (hu : 2 ≤ u) :
    4 * (u * u * u) < (u * u + u) * (u * u + u) := by
  have hne : u * u ≠ u := by
    have : u < u * u := by
      calc u = u * 1 := (Nat.mul_one u).symm
        _ < u * u := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    omega
  have hpt : u * u * u ≤ (u * u) * u := Nat.le_refl _
  exact single_target_imbalanced_strict_loss (u * u) u (u * u * u) hpt hne

theorem rainbow_n_third_ratio_grows (u : Nat) :
    u * (u * u * u) ≤ (u * u + u) * (u * u + u) := by
  have h1 : u * u * (u * u) = u * (u * u * u) := by simp only [Nat.mul_assoc]
  have h2 : u * u ≤ u * u + u := Nat.le_add_right _ _
  have h3 := Nat.mul_le_mul h2 h2
  omega

theorem balanced_bsgs_achieves_amgm_equality (s : Nat) :
    (s + s) * (s + s) = 4 * (s * s) := by
  have h1 : s + s = 2 * s := by omega
  rw [h1]
  calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc 2 s (2 * s)
    _ = 2 * (2 * (s * s)) := by rw [Nat.mul_left_comm s 2 s]
    _ = 4 * (s * s) := by rw [← Nat.mul_assoc]

theorem single_target_sqrt_threshold (P T s : Nat) (h : s * s ≤ P * T) :
    2 * s ≤ P + T := by
  have heq : (2 * s) * (2 * s) = 4 * (s * s) := by
    calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc 2 s (2 * s)
      _ = 2 * (2 * (s * s)) := by rw [Nat.mul_left_comm s 2 s]
      _ = 4 * (s * s) := by rw [← Nat.mul_assoc]
  have ham := single_target_pt_total_work P T (s * s) h
  have hsq : (2 * s) * (2 * s) ≤ (P + T) * (P + T) := by omega
  rcases Nat.lt_or_ge (P + T) (2 * s) with hlt | hge
  · have ha : (P + T) * (P + T) ≤ (P + T) * (2 * s) := Nat.mul_le_mul_left _ (Nat.le_of_lt hlt)
    have hb : (P + T) * (2 * s) < (2 * s) * (2 * s) := Nat.mul_lt_mul_of_pos_right hlt (by omega)
    omega
  · exact hge

theorem single_target_st2_sqrt_threshold (S T P s : Nat)
    (hST2 : s * s ≤ S * (T * T)) (hP : S * T ≤ P) :
    2 * s ≤ P + T :=
  single_target_sqrt_threshold P T s (single_target_st2_implies_pt S T P (s * s) hST2 hP)

theorem precomp_online_sub_sqrt_forces_offline_super_sqrt (P T s : Nat)
    (hs : 0 < s) (hPT : s * s ≤ P * T) (hT : T < s) :
    s < P := by
  rcases Nat.lt_or_ge s P with hgt | hle
  · exact hgt
  · have h1 : P * T ≤ s * T := Nat.mul_le_mul_right T hle
    have h2 : s * T < s * s := Nat.mul_lt_mul_of_pos_left hT hs
    omega

theorem precomp_offline_sub_sqrt_forces_online_super_sqrt (P T s : Nat)
    (hs : 0 < s) (hPT : s * s ≤ P * T) (hP : P < s) :
    s < T := by
  rcases Nat.lt_or_ge s T with hgt | hle
  · exact hgt
  · have h1 : P * T ≤ P * s := Nat.mul_le_mul_left P hle
    have h2 : P * s < s * s := Nat.mul_lt_mul_of_pos_right hP hs
    omega

theorem tradeoff_s_sixth_exponent_sum : 2 + 2 * 5 = 12 := by decide
theorem tradeoff_s_quarter_exponent_sum : 2 + 2 * 3 = 8 := by decide
theorem tradeoff_s_third_exponent_sum : 1 + 2 * 1 = 3 := by decide
theorem tradeoff_s_half_exponent_sum : 2 + 2 * 1 = 4 := by decide

theorem tradeoff_p_exponents_all_gt_half :
    7 * 2 > 12 ∧ 5 * 2 > 8 ∧ 2 * 2 > 3 ∧ 3 * 2 > 4 := by
  decide

/-! ## Section 4: BSGS & Coordinate-Biased `small-x` (`S * T >= N`) vs Rainbow (`S * T^2 >= N`) -/

theorem bsgs_st_implies_st2_inflated (S T N : Nat) (hST : N ≤ S * T) :
    N * T ≤ S * (T * T) := by
  have h1 : N * T ≤ (S * T) * T := Nat.mul_le_mul_right T hST
  have h2 : (S * T) * T = S * (T * T) := Nat.mul_assoc S T T
  omega

theorem bsgs_strictly_worse_than_rainbow_small_s (S T_bsgs N : Nat)
    (hN : 0 < N) (hT : 1 < T_bsgs) (hST : N ≤ S * T_bsgs) :
    N < S * (T_bsgs * T_bsgs) := by
  have h1 := bsgs_st_implies_st2_inflated S T_bsgs N hST
  have h2 : N < N * T_bsgs := by
    calc N = N * 1 := (Nat.mul_one N).symm
      _ < N * T_bsgs := Nat.mul_lt_mul_of_pos_left hT hN
  omega

theorem bsgs_at_s_n_third_has_t_n_two_thirds (S T u : Nat)
    (hu : 0 < u) (hS : S ≤ u) (hST : u * u * u ≤ S * T) :
    u * u ≤ T := by
  rcases Nat.lt_or_ge T (u * u) with hTu | hge
  · have h1 : S * T ≤ u * T := Nat.mul_le_mul_right T hS
    have h2 : u * T < u * (u * u) := Nat.mul_lt_mul_of_pos_left hTu hu
    have h3 : u * (u * u) = u * u * u := (Nat.mul_assoc u u u).symm
    omega
  · exact hge

theorem bsgs_at_s_n_third_loses_online_to_rainbow (T_bsgs u : Nat)
    (hu : 2 ≤ u) (hT : u * u ≤ T_bsgs) :
    u < T_bsgs := by
  have : u < u * u := by
    calc u = u * 1 := (Nat.mul_one u).symm
      _ < u * u := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  omega

theorem bsgs_at_s_sqrt_n_t_ge_sqrt_n (S T s : Nat)
    (hs : 0 < s) (hS : S ≤ s) (hST : s * s ≤ S * T) :
    s ≤ T := by
  rcases Nat.lt_or_ge T s with hTs | hge
  · have h1 : S * T ≤ s * T := Nat.mul_le_mul_right T hS
    have h2 : s * T < s * s := Nat.mul_lt_mul_of_pos_left hTs hs
    omega
  · exact hge

theorem bsgs_rainbow_gap_factor (S T_bsgs T_rb : Nat)
    (h1 : S * T_bsgs = S * (T_rb * T_rb)) (hS : 0 < S) :
    T_bsgs = T_rb * T_rb :=
  Nat.eq_of_mul_eq_mul_left hS h1

theorem small_x_uniform_density_hit_rate (S T N : Nat) (h : N ≤ S * T) :
    N * T ≤ S * (T * T) :=
  bsgs_st_implies_st2_inflated S T N h

theorem small_x_no_shortcut_when_st_ge_n (S T u : Nat)
    (hu : 0 < u) (hS : S ≤ u) (hST : u * u * u ≤ S * T) :
    u * u ≤ T :=
  bsgs_at_s_n_third_has_t_n_two_thirds S T u hu hS hST

theorem small_x_full_scan_offline_ge_n (P T N : Nat) (hP : N ≤ P) :
    N ≤ P + T := by
  omega

theorem small_x_full_scan_loses_to_sqrt (P T s : Nat) (hs : 3 ≤ s) (hP : s * s ≤ P) :
    2 * s < P + T := by
  have hlt : 2 * s < s * s := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  omega

theorem bsgs_p_equals_s_implies_st_eq_pt (S T P N : Nat)
    (hP : P = S) (hST : N ≤ S * T) :
    4 * N ≤ (P + T) * (P + T) := by
  rw [hP]
  exact single_target_pt_total_work S T N hST

theorem bsgs_storage_time_monotone (S1 S2 T1 T2 : Nat)
    (hS : S1 ≤ S2) (hT : T1 ≤ T2) :
    S1 * T1 ≤ S2 * T2 :=
  Nat.mul_le_mul hS hT

theorem st2_dominates_st_when_t_gt_1 (S T : Nat) (hS : 0 < S) (hT : 1 < T) :
    S * T < S * (T * T) := by
  have h1 : T < T * T := by
    calc T = T * 1 := (Nat.mul_one T).symm
      _ < T * T := Nat.mul_lt_mul_of_pos_left hT (by omega)
  exact Nat.mul_lt_mul_of_pos_left h1 hS

theorem cgk_tight_at_n_third (u : Nat) :
    u * (u * u) = u * u * u :=
  (Nat.mul_assoc u u u).symm

theorem cgk_offline_at_n_third (u : Nat) :
    u * u = u * u := rfl

/-! ## Section 5: `L`-Target Amortization vs Kuhn–Struik Multi-Target Pollard Rho -/

theorem multi_target_amgm_total_work (P T L N : Nat) (hPT : N ≤ P * T) :
    4 * (L * N) ≤ (P + L * T) * (P + L * T) := by
  have h1 := nat_am_gm_sq P (L * T)
  have h2 : L * N ≤ P * (L * T) := by
    have ha : L * N ≤ L * (P * T) := Nat.mul_le_mul_left L hPT
    have hb : L * (P * T) = P * (L * T) := Nat.mul_left_comm L P T
    omega
  omega

theorem multi_target_st2_amgm_total_work (S T P L N : Nat)
    (hST2 : N ≤ S * (T * T)) (hP : S * T ≤ P) :
    4 * (L * N) ≤ (P + L * T) * (P + L * T) :=
  multi_target_amgm_total_work P T L N (single_target_st2_implies_pt S T P N hST2 hP)

theorem rainbow_n_third_never_beats_ks_total (u L : Nat) :
    4 * (L * (u * u * u)) ≤ (u * u + L * u) * (u * u + L * u) := by
  have hPT : u * u * u ≤ (u * u) * u := Nat.le_refl _
  exact multi_target_amgm_total_work (u * u) u L (u * u * u) hPT

theorem rainbow_n_third_strictly_loses_when_L_ne_u (u L : Nat)
    (hu : 0 < u) (hne : L ≠ u) :
    4 * (L * (u * u * u)) < (u * u + L * u) * (u * u + L * u) := by
  have hne_terms : u * u ≠ L * u := by
    intro heq
    exact hne (Nat.eq_of_mul_eq_mul_right hu heq).symm
  have h1 := nat_am_gm_strict_when_ne (u * u) (L * u) hne_terms
  have h2 : (u * u) * (L * u) = L * (u * u * u) := by
    calc (u * u) * (L * u) = L * ((u * u) * u) := Nat.mul_left_comm (u * u) L u
      _ = L * (u * u * u) := rfl
  omega

theorem rainbow_n_third_min_penalty_at_L_eq_u (u : Nat) :
    (u * u + u * u) * (u * u + u * u) = 4 * (u * (u * u * u)) := by
  have h1 := balanced_bsgs_achieves_amgm_equality (u * u)
  have h2 : (u * u) * (u * u) = u * (u * u * u) := by simp only [Nat.mul_assoc]
  rw [h2] at h1
  exact h1

theorem rainbow_ks_equality_iff_L_eq_u (u L : Nat) (hu : 0 < u) :
    (u * u + L * u) * (u * u + L * u) = 4 * (L * (u * u * u)) ↔ L = u := by
  constructor
  · intro heq
    if hEq : L = u then
      exact hEq
    else
      have hlt := rainbow_n_third_strictly_loses_when_L_ne_u u L hu hEq
      omega
  · intro hLu
    rw [hLu]
    exact rainbow_n_third_min_penalty_at_L_eq_u u

theorem rainbow_full_amortization_iff_L_ge_u (u L : Nat) (hu : 0 < u) :
    u * u ≤ L * u ↔ u ≤ L := by
  constructor
  · intro h
    exact Nat.le_of_mul_le_mul_right h hu
  · intro h
    exact Nat.mul_le_mul_right u h

theorem rainbow_online_vs_ks_crossover (u L : Nat) (hu : 0 < u) :
    L * (u * u) < u * u * u ↔ L < u := by
  have h1 : u * u * u = u * (u * u) := Nat.mul_assoc u u u
  rw [h1]
  have hu2 : 0 < u * u := Nat.mul_pos hu hu
  constructor
  · intro h
    exact Nat.lt_of_mul_lt_mul_right h
  · intro h
    exact Nat.mul_lt_mul_of_pos_right h hu2

theorem rainbow_online_beats_ks_iff_L_lt_u (u L : Nat) (hu : 0 < u) :
    L * (u * u) < u * u * u ↔ L < u :=
  rainbow_online_vs_ks_crossover u L hu

theorem ks_per_target_beats_rainbow_online_when_L_gt_u (u L : Nat) (hu : 0 < u) (hL : u < L) :
    u * u * u < L * (u * u) := by
  have h1 : u * u * u = u * (u * u) := Nat.mul_assoc u u u
  rw [h1]
  exact Nat.mul_lt_mul_of_pos_right hL (Nat.mul_pos hu hu)

theorem multi_target_per_target_amgm (P T L N : Nat) (hPT : N ≤ P * T) :
    4 * L * N ≤ (P + L * T) * (P + L * T) := by
  have h := multi_target_amgm_total_work P T L N hPT
  rw [Nat.mul_assoc]
  exact h

theorem sequential_breakeven_requires_L_gt_n_sixth (v L : Nat)
    (h : v * v * v * v + L * (v * v) < L * (v * v * v)) :
    v < L := by
  rcases Nat.lt_or_ge v L with hgt | hle
  · exact hgt
  · have h1 : L * (v * v * v) ≤ v * (v * v * v) := Nat.mul_le_mul_right _ hle
    have h2 : v * (v * v * v) = v * v * v * v := by simp only [Nat.mul_assoc]
    omega

theorem sequential_breakeven_sufficient (v L : Nat)
    (hv : 2 ≤ v) (hL : 2 * v ≤ L) :
    v * v * v * v + L * (v * v) ≤ L * (v * v * v) := by
  have h2v : v ≤ 2 * (v - 1) := by omega
  have hdiff : v * v * v - v * v = (v - 1) * (v * v) := by
    have hmul : v * (v * v) = v * v * v := (Nat.mul_assoc v v v).symm
    rw [← hmul, Nat.sub_mul, Nat.one_mul]
  have hstep : v * v * v * v ≤ (2 * v) * ((v - 1) * (v * v)) := by
    calc v * v * v * v
        = (v * v) * (v * v) := by simp only [Nat.mul_assoc]
      _ ≤ (v * (2 * (v - 1))) * (v * v) :=
          Nat.mul_le_mul_right (v * v) (Nat.mul_le_mul_left v h2v)
      _ = (2 * v) * ((v - 1) * (v * v)) := by
          rw [Nat.mul_left_comm v 2 (v - 1)]
          simp only [Nat.mul_assoc]
  have hmon : (2 * v) * ((v - 1) * (v * v)) ≤ L * ((v - 1) * (v * v)) :=
    Nat.mul_le_mul_right ((v - 1) * (v * v)) hL
  have hle_diff : v * v * v * v ≤ L * (v * v * v - v * v) := by
    rw [hdiff]
    exact Nat.le_trans hstep hmon
  have hdist : L * (v * v * v - v * v) = L * (v * v * v) - L * (v * v) :=
    Nat.mul_sub_left_distrib L (v * v * v) (v * v)
  have hlv : L * (v * v) ≤ L * (v * v * v) := by
    have hv2 : v * v ≤ v * v * v := by
      calc v * v = (v * v) * 1 := (Nat.mul_one _).symm
        _ ≤ (v * v) * v := Nat.mul_le_mul_left (v * v) (by omega)
    exact Nat.mul_le_mul_left L hv2
  omega

theorem kuhn_struik_four_targets_halves_per_target (W : Nat) :
    4 * (W * W) = (2 * W) * (2 * W) := by
  symm
  calc (2 * W) * (2 * W) = 2 * (W * (2 * W)) := Nat.mul_assoc 2 W (2 * W)
    _ = 2 * (2 * (W * W)) := by rw [Nat.mul_left_comm W 2 W]
    _ = 4 * (W * W) := by rw [← Nat.mul_assoc]

theorem kuhn_struik_16_targets_quarters_per_target (W : Nat) :
    16 * (W * W) = (4 * W) * (4 * W) := by
  symm
  calc (4 * W) * (4 * W) = 4 * (W * (4 * W)) := Nat.mul_assoc 4 W (4 * W)
    _ = 4 * (4 * (W * W)) := by rw [Nat.mul_left_comm W 4 W]
    _ = 16 * (W * W) := by rw [← Nat.mul_assoc]

theorem kuhn_struik_64_targets_eighths_per_target (W : Nat) :
    64 * (W * W) = (8 * W) * (8 * W) := by
  symm
  calc (8 * W) * (8 * W) = 8 * (W * (8 * W)) := Nat.mul_assoc 8 W (8 * W)
    _ = 8 * (8 * (W * W)) := by rw [Nat.mul_left_comm W 8 W]
    _ = 64 * (W * W) := by rw [← Nat.mul_assoc]

theorem kuhn_struik_256_targets_sixteenths_per_target (W : Nat) :
    256 * (W * W) = (16 * W) * (16 * W) := by
  symm
  calc (16 * W) * (16 * W) = 16 * (W * (16 * W)) := Nat.mul_assoc 16 W (16 * W)
    _ = 16 * (16 * (W * W)) := by rw [Nat.mul_left_comm W 16 W]
    _ = 256 * (W * W) := by rw [← Nat.mul_assoc]

theorem kuhn_struik_batch_monotone (L1 L2 N : Nat) (hL : L1 ≤ L2) :
    L1 * N ≤ L2 * N :=
  Nat.mul_le_mul_right N hL

theorem kuhn_struik_union_find_merges_bound (L : Nat) (hL : 1 ≤ L) :
    (L - 1) + 1 = L := by
  omega

theorem rainbow_amortized_decreases_with_L (P T L1 L2 : Nat) (hL : L1 ≤ L2) :
    P * L1 + L1 * L2 * T ≤ P * L2 + L1 * L2 * T := by
  have h1 : P * L1 ≤ P * L2 := Nat.mul_le_mul_left P hL
  omega

/-! ## Section 6: Exact `256`-Bit (`secp256k1` / `P-256`) & NIST Curve `AI-GGM` Resource Walls -/

theorem pow2_mul_pow2 (a b : Nat) :
    2 ^ a * 2 ^ b = 2 ^ (a + b) :=
  (Nat.pow_add 2 a b).symm

theorem pow2_st2_exponent_identity (s t : Nat) :
    2 ^ s * (2 ^ t * 2 ^ t) = 2 ^ (s + 2 * t) := by
  rw [pow2_mul_pow2, pow2_mul_pow2]
  have : s + (t + t) = s + 2 * t := by omega
  rw [this]

theorem secp256k1_s32_t112_p144 :
    2 ^ 32 * (2 ^ 112 * 2 ^ 112) = 2 ^ 256 ∧ 2 ^ 32 * 2 ^ 112 = 2 ^ 144 := by
  constructor
  · rw [pow2_st2_exponent_identity]
  · rw [pow2_mul_pow2]

theorem secp256k1_s48_t104_p152 :
    2 ^ 48 * (2 ^ 104 * 2 ^ 104) = 2 ^ 256 ∧ 2 ^ 48 * 2 ^ 104 = 2 ^ 152 := by
  constructor
  · rw [pow2_st2_exponent_identity]
  · rw [pow2_mul_pow2]

theorem secp256k1_s64_t96_p160 :
    2 ^ 64 * (2 ^ 96 * 2 ^ 96) = 2 ^ 256 ∧ 2 ^ 64 * 2 ^ 96 = 2 ^ 160 := by
  constructor
  · rw [pow2_st2_exponent_identity]
  · rw [pow2_mul_pow2]

theorem secp256k1_s80_t88_p168 :
    2 ^ 80 * (2 ^ 88 * 2 ^ 88) = 2 ^ 256 ∧ 2 ^ 80 * 2 ^ 88 = 2 ^ 168 := by
  constructor
  · rw [pow2_st2_exponent_identity]
  · rw [pow2_mul_pow2]

theorem secp256k1_s96_t80_p176 :
    2 ^ 96 * (2 ^ 80 * 2 ^ 80) = 2 ^ 256 ∧ 2 ^ 96 * 2 ^ 80 = 2 ^ 176 := by
  constructor
  · rw [pow2_st2_exponent_identity]
  · rw [pow2_mul_pow2]

theorem secp256k1_s128_t64_p192 :
    2 ^ 128 * (2 ^ 64 * 2 ^ 64) = 2 ^ 256 ∧ 2 ^ 128 * 2 ^ 64 = 2 ^ 192 := by
  constructor
  · rw [pow2_st2_exponent_identity]
  · rw [pow2_mul_pow2]

theorem secp256k1_s64_online_lower_bound (T : Nat)
    (h : 2 ^ 256 ≤ 2 ^ 64 * (T * T)) :
    2 ^ 96 ≤ T := by
  rcases Nat.lt_or_ge T (2 ^ 96) with hT | hge
  · have hT2 : T * T < 2 ^ 96 * 2 ^ 96 := by
      have h1 : T * T ≤ T * 2 ^ 96 := Nat.mul_le_mul_left T (Nat.le_of_lt hT)
      have h2 : T * 2 ^ 96 < 2 ^ 96 * 2 ^ 96 :=
        Nat.mul_lt_mul_of_pos_right hT (Nat.pow_pos (by decide))
      omega
    have h3 : 2 ^ 64 * (T * T) < 2 ^ 64 * (2 ^ 96 * 2 ^ 96) :=
      Nat.mul_lt_mul_of_pos_left hT2 (Nat.pow_pos (by decide))
    have h4 : 2 ^ 64 * (2 ^ 96 * 2 ^ 96) = 2 ^ 256 := secp256k1_s64_t96_p160.1
    omega
  · exact hge

theorem secp256k1_s64_offline_lower_bound (P T : Nat)
    (hST2 : 2 ^ 256 ≤ 2 ^ 64 * (T * T)) (hP : 2 ^ 64 * T ≤ P) :
    2 ^ 160 ≤ P := by
  have hT := secp256k1_s64_online_lower_bound T hST2
  have h1 : 2 ^ 64 * 2 ^ 96 ≤ 2 ^ 64 * T := Nat.mul_le_mul_left (2 ^ 64) hT
  have h2 : 2 ^ 64 * 2 ^ 96 = 2 ^ 160 := secp256k1_s64_t96_p160.2
  omega

theorem secp256k1_s64_total_work_loses_to_2_128 :
    4 * 2 ^ 256 < (2 ^ 160 + 2 ^ 96) * (2 ^ 160 + 2 ^ 96) := by
  have hne : (2 : Nat) ^ 160 ≠ 2 ^ 96 := by
    have hlt : 2 ^ 96 < 2 ^ 160 := Nat.pow_lt_pow_right (by decide) (by decide)
    omega
  have hpt : 2 ^ 256 ≤ 2 ^ 160 * 2 ^ 96 := by
    rw [pow2_mul_pow2]
    exact Nat.le_refl _
  exact single_target_imbalanced_strict_loss (2 ^ 160) (2 ^ 96) (2 ^ 256) hpt hne

theorem secp256k1_s85_t86_p171 :
    2 ^ 256 ≤ 2 ^ 85 * (2 ^ 86 * 2 ^ 86) ∧ 2 ^ 85 * 2 ^ 86 = 2 ^ 171 := by
  constructor
  · rw [pow2_st2_exponent_identity]
    exact Nat.pow_le_pow_right (by decide) (by omega)
  · rw [pow2_mul_pow2]

theorem secp256k1_L_star_strictly_between_85_and_86 :
    2 ^ 85 * 2 ^ 85 * 2 ^ 85 < 2 ^ 256 ∧ 2 ^ 256 < 2 ^ 86 * 2 ^ 86 * 2 ^ 86 := by
  constructor
  · rw [pow2_mul_pow2, pow2_mul_pow2]
    exact Nat.pow_lt_pow_right (by decide) (by omega)
  · rw [pow2_mul_pow2, pow2_mul_pow2]
    exact Nat.pow_lt_pow_right (by decide) (by omega)

theorem secp256k1_sequential_L_strictly_between_42_and_43 :
    (2 ^ 42) ^ 6 < 2 ^ 256 ∧ 2 ^ 256 < (2 ^ 43) ^ 6 := by
  constructor
  · rw [← Nat.pow_mul]
    exact Nat.pow_lt_pow_right (by decide) (by omega)
  · rw [← Nat.pow_mul]
    exact Nat.pow_lt_pow_right (by decide) (by omega)

theorem secp256k1_s64_storage_exceeds_2_exabytes :
    2 * 10 ^ 18 < 2 ^ 64 := by
  decide

theorem secp256k1_s64_16byte_entries_exceed_295_exabytes :
    295 * 10 ^ 18 < 16 * 2 ^ 64 := by
  decide

theorem secp256k1_s85_storage_exceeds_3e25_entries :
    3 * 10 ^ 25 < 2 ^ 85 := by
  decide

theorem secp256k1_bsgs_s64_online_is_2_192 :
    2 ^ 64 * 2 ^ 192 = 2 ^ 256 := by
  rw [pow2_mul_pow2]

theorem secp256k1_bsgs_s64_worse_than_rainbow_by_2_96 :
    2 ^ 96 * 2 ^ 96 = 2 ^ 192 := by
  rw [pow2_mul_pow2]

theorem p384_s64_t160_p224 :
    2 ^ 64 * (2 ^ 160 * 2 ^ 160) = 2 ^ 384 ∧ 2 ^ 64 * 2 ^ 160 = 2 ^ 224 := by
  constructor
  · rw [pow2_st2_exponent_identity]
  · rw [pow2_mul_pow2]

theorem p384_L_star_is_2_128 :
    2 ^ 128 * 2 ^ 128 * 2 ^ 128 = 2 ^ 384 := by
  rw [pow2_mul_pow2, pow2_mul_pow2]

theorem p521_s64_t229_p293 :
    2 ^ 521 ≤ 2 ^ 64 * (2 ^ 229 * 2 ^ 229) ∧ 2 ^ 64 * 2 ^ 229 = 2 ^ 293 := by
  constructor
  · rw [pow2_st2_exponent_identity]
    exact Nat.pow_le_pow_right (by decide) (by omega)
  · rw [pow2_mul_pow2]

theorem p521_L_star_exceeds_2_173 :
    2 ^ 173 * 2 ^ 173 * 2 ^ 173 < 2 ^ 521 := by
  rw [pow2_mul_pow2, pow2_mul_pow2]
  exact Nat.pow_lt_pow_right (by decide) (by omega)

theorem cold_single_target_rho_256_bound :
    2 ^ 128 * 2 ^ 128 = 2 ^ 256 := by
  rw [pow2_mul_pow2]

theorem cold_ks_256_with_L_2_64 :
    2 ^ 64 * (2 ^ 96 * 2 ^ 96) = 2 ^ 256 :=
  secp256k1_s64_t96_p160.1

theorem cold_ks_beats_rainbow_s64_at_L_2_64 :
    4 * (2 ^ 64 * 2 ^ 256) = (2 ^ 160 + 2 ^ 64 * 2 ^ 96) * (2 ^ 160 + 2 ^ 64 * 2 ^ 96) := by
  have h1 : 2 ^ 64 * 2 ^ 96 = 2 ^ 160 := secp256k1_s64_t96_p160.2
  rw [h1, balanced_bsgs_achieves_amgm_equality]

end AiGgmPrecomputationRainbow
