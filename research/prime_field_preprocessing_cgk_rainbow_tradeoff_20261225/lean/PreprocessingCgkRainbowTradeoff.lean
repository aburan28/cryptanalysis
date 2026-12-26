/-
  Wave 63B: Prime-Field E(F_p) Preprocessing / Auxiliary-Input Time-Space Tradeoffs
  (PRIME-PREPROCESSING-CGK-RAINBOW-TRADEOFF-20261225)

  Zero-dependency core Lean 4 (v4.34.1) constructive formalization proving:
  1. Exact AM-GM & quadratic conservation primitives.
  2. Exact Cold-Work AM-GM Conservation Theorem:
     P >= c1 * S * T  /\  S * T^2 >= c2 * N  ==>  (P + L * T)^2 >= 4 * c1 * c2 * L * N
     (attained uniquely at c1 * S = L, with strict imbalance penalty otherwise).
  3. Direct-Lookup vs DP-Walk Separation:
     S * T >= N  ==>  S * T^2 >= N^2 / S  (strictly > N whenever S < N).
  4. Oechslin Rainbow K-color column-slicing overhead & full K = t collapse to S * T >= N.
  5. Finite-chain generic-collision preprocessing bound (S chains of length <= T cover
     <= S * T distinct elements, yielding <= S * T^2 candidate collision pairs) and
     non-generic smoothness-span escape for F_p^*.
-/

namespace PreprocessingCgkRainbowTradeoff

-- ============================================================================
-- Section 1: Exact AM-GM & Quadratic Conservation Primitives
-- ============================================================================

theorem sq_def_nat (a : Nat) : a ^ 2 = a * a := by
  simp [Nat.pow_succ]

theorem add_sq_eq_four_mul_add_diff_sq (a d : Nat) :
    (a + (a + d)) * (a + (a + d)) = 4 * a * (a + d) + d * d := by
  have h1 : a + (a + d) = 2 * a + d := by omega
  rw [h1]
  have h2 : (2 * a + d) * (2 * a + d) =
      (2 * a) * (2 * a) + (2 * a) * d + d * (2 * a) + d * d := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  have h3 : (2 * a) * (2 * a) = 4 * a * a := by
    calc (2 * a) * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
      _ = 2 * (2 * (a * a)) := by rw [Nat.mul_left_comm a 2 a]
      _ = (2 * 2) * (a * a) := (Nat.mul_assoc 2 2 (a * a)).symm
      _ = 4 * (a * a) := rfl
      _ = 4 * a * a := (Nat.mul_assoc 4 a a).symm
  have h4 : (2 * a) * d + d * (2 * a) = 4 * a * d := by
    calc (2 * a) * d + d * (2 * a) = (2 * a) * d + (2 * a) * d := by rw [Nat.mul_comm d (2 * a)]
      _ = 2 * ((2 * a) * d) := (Nat.two_mul _).symm
      _ = (2 * 2) * a * d := by rw [← Nat.mul_assoc, ← Nat.mul_assoc]
      _ = 4 * a * d := rfl
  have h5 : 4 * a * (a + d) = 4 * a * a + 4 * a * d := Nat.mul_add (4 * a) a d
  omega

theorem am_gm_nat (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  rw [sq_def_nat]
  rcases Nat.le_total a b with h | h
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    rw [add_sq_eq_four_mul_add_diff_sq a d]
    exact Nat.le_add_right _ _
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    rw [Nat.add_comm (b + d) b, Nat.mul_comm (4 * (b + d)) b, ← Nat.mul_assoc,
        Nat.mul_comm b 4, add_sq_eq_four_mul_add_diff_sq b d]
    exact Nat.le_add_right _ _

theorem am_gm_strict_of_ne {a b : Nat} (hne : a ≠ b) : 4 * a * b < (a + b) ^ 2 := by
  rw [sq_def_nat]
  rcases Nat.lt_or_gt_of_ne hne with h | h
  · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt h
    have hbd : b = a + (d + 1) := by omega
    rw [hbd, add_sq_eq_four_mul_add_diff_sq a (d + 1)]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    omega
  · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt h
    have had : a = b + (d + 1) := by omega
    rw [had, Nat.add_comm (b + (d + 1)) b, Nat.mul_comm (4 * (b + (d + 1))) b,
        ← Nat.mul_assoc, Nat.mul_comm b 4, add_sq_eq_four_mul_add_diff_sq b (d + 1)]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    omega

theorem am_gm_eq_iff (a b : Nat) : 4 * a * b = (a + b) ^ 2 ↔ a = b := by
  constructor
  · intro heq
    by_cases h : a = b
    · exact h
    · have hlt := am_gm_strict_of_ne h
      omega
  · intro h
    subst h
    rw [sq_def_nat]
    have h0 := add_sq_eq_four_mul_add_diff_sq a 0
    simpa using h0.symm

theorem sq_mono_le {a b : Nat} (h : a ≤ b) : a ^ 2 ≤ b ^ 2 := by
  rw [sq_def_nat, sq_def_nat]
  exact Nat.mul_le_mul h h

theorem sq_mono_lt {a b : Nat} (h : a < b) : a ^ 2 < b ^ 2 := by
  rw [sq_def_nat, sq_def_nat]
  have h1 : a * a ≤ a * b := Nat.mul_le_mul_left a (Nat.le_of_lt h)
  have h2 : a * b < b * b := Nat.mul_lt_mul_of_pos_right h (Nat.lt_of_le_of_lt (Nat.zero_le a) h)
  exact Nat.lt_of_le_of_lt h1 h2

theorem sq_le_sq_iff (a b : Nat) : a ^ 2 ≤ b ^ 2 ↔ a ≤ b := by
  constructor
  · intro h
    by_cases hle : a ≤ b
    · exact hle
    · have hlt : b < a := Nat.lt_of_not_ge hle
      have hsq := sq_mono_lt hlt
      omega
  · exact sq_mono_le

theorem sq_lt_sq_iff (a b : Nat) : a ^ 2 < b ^ 2 ↔ a < b := by
  constructor
  · intro h
    by_cases hlt : a < b
    · exact hlt
    · have hle : b ≤ a := Nat.le_of_not_lt hlt
      have hsq := sq_mono_le hle
      omega
  · exact sq_mono_lt

theorem sum_ge_two_mul_of_sq_le_mul {w a b : Nat} (h : w ^ 2 ≤ a * b) : 2 * w ≤ a + b := by
  have h4 : (2 * w) ^ 2 ≤ 4 * a * b := by
    rw [sq_def_nat] at h ⊢
    have hrew : 2 * w * (2 * w) = 4 * (w * w) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm w 2 w, ← Nat.mul_assoc]
    rw [hrew, Nat.mul_assoc]
    exact Nat.mul_le_mul_left 4 h
  have ham := am_gm_nat a b
  exact (sq_le_sq_iff (2 * w) (a + b)).mp (Nat.le_trans h4 ham)

theorem sum_gt_two_mul_of_sq_le_mul_ne {w a b : Nat} (h : w ^ 2 ≤ a * b) (hne : a ≠ b) :
    2 * w < a + b := by
  have h4 : (2 * w) ^ 2 ≤ 4 * a * b := by
    rw [sq_def_nat] at h ⊢
    have hrew : 2 * w * (2 * w) = 4 * (w * w) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm w 2 w, ← Nat.mul_assoc]
    rw [hrew, Nat.mul_assoc]
    exact Nat.mul_le_mul_left 4 h
  have ham := am_gm_strict_of_ne hne
  exact (sq_lt_sq_iff (2 * w) (a + b)).mp (Nat.lt_of_le_of_lt h4 ham)

theorem sum_ge_two_mul_sqrt (a b : Nat) : 2 * Nat.sqrt (a * b) ≤ a + b := by
  apply sum_ge_two_mul_of_sq_le_mul
  rw [sq_def_nat]
  exact Nat.sqrt_le (a * b)

theorem weighted_am_gm_sq (c a b : Nat) : 4 * c * a * b ≤ (c * a + b) ^ 2 := by
  have h := am_gm_nat (c * a) b
  simpa [Nat.mul_assoc] using h

-- ============================================================================
-- Section 2: Corrigan-Gibbs-Kogan (S * T^2 >= c2 * N) & Cold-Work Conservation
-- ============================================================================

theorem cgk_build_online_product_lower {P S T N L c1 c2 : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2) :
    c1 * c2 * L * N ≤ P * (L * T) := by
  have h1 : (c1 * S * T) * (L * T) ≤ P * (L * T) := Nat.mul_le_mul_right (L * T) hP
  have h2 : (c1 * S * T) * (L * T) = c1 * L * (S * T ^ 2) := by
    rw [sq_def_nat]
    simp [Nat.mul_left_comm, Nat.mul_comm]
  have h3 : c1 * L * (c2 * N) ≤ c1 * L * (S * T ^ 2) := Nat.mul_le_mul_left (c1 * L) hCGK
  have h4 : c1 * L * (c2 * N) = c1 * c2 * L * N := by
    simp [Nat.mul_left_comm, Nat.mul_comm]
  omega

theorem cold_work_am_gm_conservation_sq {P S T N L c1 c2 : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2) :
    4 * c1 * c2 * L * N ≤ (P + L * T) ^ 2 := by
  have hprod := cgk_build_online_product_lower (L := L) hP hCGK
  have h4 : 4 * (c1 * c2 * L * N) ≤ 4 * (P * (L * T)) := Nat.mul_le_mul_left 4 hprod
  have ham := am_gm_nat P (L * T)
  have hrew1 : 4 * (c1 * c2 * L * N) = 4 * c1 * c2 * L * N := by simp [Nat.mul_assoc]
  have hrew2 : 4 * (P * (L * T)) = 4 * P * (L * T) := by simp [Nat.mul_assoc]
  rw [hrew1, hrew2] at h4
  exact Nat.le_trans h4 ham

theorem cold_work_am_gm_conservation_sqrt {P S T N L c1 c2 W : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2)
    (hW : W ^ 2 ≤ c1 * c2 * L * N) :
    2 * W ≤ P + L * T := by
  have hprod := cgk_build_online_product_lower (L := L) hP hCGK
  exact sum_ge_two_mul_of_sq_le_mul (Nat.le_trans hW hprod)

theorem cold_work_am_gm_nat_sqrt {P S T N L c1 c2 : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2) :
    2 * Nat.sqrt (c1 * c2 * L * N) ≤ P + L * T := by
  apply cold_work_am_gm_conservation_sqrt hP hCGK
  rw [sq_def_nat]
  exact Nat.sqrt_le (c1 * c2 * L * N)

theorem single_target_cold_work_sq {P S T N c1 c2 : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2) :
    4 * c1 * c2 * N ≤ (P + T) ^ 2 := by
  have h := cold_work_am_gm_conservation_sq (L := 1) hP hCGK
  simpa using h

theorem single_target_cold_work_sqrt {P S T N c1 c2 W : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2)
    (hW : W ^ 2 ≤ c1 * c2 * N) :
    2 * W ≤ P + T := by
  have h := cold_work_am_gm_conservation_sqrt (L := 1) hP hCGK (by simpa using hW)
  simpa using h

theorem single_target_no_sub_sqrt_cold_shortcut {P S T N c1 c2 W : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2)
    (hlt : P + T < 2 * W) :
    c1 * c2 * N < W ^ 2 := by
  by_cases h : W ^ 2 ≤ c1 * c2 * N
  · have hge := single_target_cold_work_sqrt hP hCGK h
    omega
  · exact Nat.lt_of_not_ge h

theorem multi_target_no_sub_kuhn_struik_shortcut {P S T N L c1 c2 W : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2)
    (hlt : P + L * T < 2 * W) :
    c1 * c2 * L * N < W ^ 2 := by
  by_cases h : W ^ 2 ≤ c1 * c2 * L * N
  · have hge := cold_work_am_gm_conservation_sqrt hP hCGK h
    omega
  · exact Nat.lt_of_not_ge h

theorem cold_work_balance_eq_iff {P S T L c1 : Nat}
    (hT : 0 < T) (hP : P = c1 * S * T) :
    P = L * T ↔ c1 * S = L := by
  rw [hP]
  constructor
  · intro heq
    exact Nat.eq_of_mul_eq_mul_right hT heq
  · intro heq
    rw [heq]

theorem optimal_memory_attains_am_gm {P S T N L c1 c2 : Nat}
    (hP : P = c1 * S * T) (hCGK : S * T ^ 2 = c2 * N) (hopt : c1 * S = L) :
    (P + L * T) ^ 2 = 4 * c1 * c2 * L * N := by
  have hPe : P = L * T := by rw [hP, hopt]
  have ham : 4 * P * (L * T) = (P + L * T) ^ 2 := (am_gm_eq_iff P (L * T)).mpr hPe
  rw [← ham, hP]
  have h1 : 4 * (c1 * S * T) * (L * T) = 4 * c1 * L * (S * T ^ 2) := by
    rw [sq_def_nat]
    simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  rw [h1, hCGK]
  simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]

theorem suboptimal_memory_strict_penalty {P S T N L c1 c2 : Nat}
    (hT : 0 < T) (hP : P = c1 * S * T) (hCGK : c2 * N ≤ S * T ^ 2)
    (hne : c1 * S ≠ L) :
    4 * c1 * c2 * L * N < (P + L * T) ^ 2 := by
  have hPne : P ≠ L * T := by
    intro heq
    exact hne ((cold_work_balance_eq_iff hT hP).mp heq)
  have hprod := cgk_build_online_product_lower (L := L) (Nat.le_of_eq hP.symm) hCGK
  have h4 : 4 * c1 * c2 * L * N ≤ 4 * P * (L * T) := by
    have := Nat.mul_le_mul_left 4 hprod
    simpa [Nat.mul_assoc] using this
  have hstrict := am_gm_strict_of_ne hPne
  exact Nat.lt_of_le_of_lt h4 hstrict

theorem suboptimal_memory_strict_sqrt_gap {P S T N L c1 c2 W : Nat}
    (hT : 0 < T) (hP : P = c1 * S * T) (hCGK : c2 * N ≤ S * T ^ 2)
    (hW : W ^ 2 ≤ c1 * c2 * L * N) (hne : c1 * S ≠ L) :
    2 * W < P + L * T := by
  have hPne : P ≠ L * T := by
    intro heq
    exact hne ((cold_work_balance_eq_iff hT hP).mp heq)
  have hprod := cgk_build_online_product_lower (L := L) (Nat.le_of_eq hP.symm) hCGK
  exact sum_gt_two_mul_of_sq_le_mul_ne (Nat.le_trans hW hprod) hPne

theorem online_speedup_requires_storage {S T N c2 : Nat}
    (hCGK : c2 * N ≤ S * T ^ 2) (hfast : T ^ 2 < c2 * N) :
    2 ≤ S := by
  by_cases hS : 2 ≤ S
  · exact hS
  · have hS1 : S ≤ 1 := Nat.le_of_lt_succ (Nat.lt_of_not_ge hS)
    have hmul : S * T ^ 2 ≤ 1 * T ^ 2 := Nat.mul_le_mul_right (T ^ 2) hS1
    simp at hmul
    omega

theorem online_speedup_requires_build_work {P S T N c1 c2 : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2)
    (hc1 : 0 < c1) (hT : 0 < T) (hfast : T ^ 2 < c2 * N) :
    c1 * T < P := by
  have hS2 : 2 ≤ S := online_speedup_requires_storage hCGK hfast
  have h1 : 1 < S := Nat.lt_of_lt_of_le (by decide) hS2
  have h2 : c1 * 1 < c1 * S := Nat.mul_lt_mul_of_pos_left h1 hc1
  simp at h2
  have h3 : c1 * T < c1 * S * T := Nat.mul_lt_mul_of_pos_right h2 hT
  exact Nat.lt_of_lt_of_le h3 hP

theorem online_speedup_forces_large_build {P S T N B c1 c2 : Nat}
    (hP : c1 * S * T ≤ P) (hCGK : c2 * N ≤ S * T ^ 2) (hTB : T ≤ B) :
    c1 * c2 * N ≤ P * B := by
  have h1 := cgk_build_online_product_lower (L := 1) hP hCGK
  simp at h1
  have h2 : P * T ≤ P * B := Nat.mul_le_mul_left P hTB
  exact Nat.le_trans h1 h2

theorem storage_lower_bound_from_online_cap {S T N B c2 : Nat}
    (hCGK : c2 * N ≤ S * T ^ 2) (hTB : T ≤ B) :
    c2 * N ≤ S * B ^ 2 := by
  have hsq : T ^ 2 ≤ B ^ 2 := sq_mono_le hTB
  exact Nat.le_trans hCGK (Nat.mul_le_mul_left S hsq)

theorem amortization_monotone_in_targets {P T L1 L2 : Nat} (hL : L1 ≤ L2) :
    P + L1 * T ≤ P + L2 * T := by
  exact Nat.add_le_add_left (Nat.mul_le_mul_right T hL) P

theorem negation_quotient_factor_two_cgk {N N_eff S T : Nat}
    (hquot : N ≤ 2 * N_eff + 1) (hCGK : N_eff ≤ S * T ^ 2) :
    N ≤ 2 * (S * T ^ 2) + 1 := by
  omega

-- ============================================================================
-- Section 3: Direct-Lookup vs DP-Walk Separation (S * T >= N => S * T^2 >= N^2/S)
-- ============================================================================

theorem direct_lookup_cgk_mul_lower {S T N : Nat} (hDL : N ≤ S * T) :
    N ^ 2 ≤ S * (S * T ^ 2) := by
  have hsq : N ^ 2 ≤ (S * T) ^ 2 := sq_mono_le hDL
  have hrew : (S * T) ^ 2 = S * (S * T ^ 2) := by
    rw [sq_def_nat, sq_def_nat]
    simp [Nat.mul_left_comm, Nat.mul_comm]
  rw [← hrew]
  exact hsq

theorem direct_lookup_strictly_worse_than_cgk_mul {S T N : Nat}
    (hS : 0 < S) (hSN : S < N) (hDL : N ≤ S * T) :
    S * N < S * (S * T ^ 2) := by
  have h1 : S * N < N * N := Nat.mul_lt_mul_of_pos_right hSN (Nat.lt_trans hS hSN)
  rw [← sq_def_nat] at h1
  exact Nat.lt_of_lt_of_le h1 (direct_lookup_cgk_mul_lower hDL)

theorem direct_lookup_strictly_worse_than_cgk {S T N : Nat}
    (hS : 0 < S) (hSN : S < N) (hDL : N ≤ S * T) :
    N < S * T ^ 2 := by
  have h := direct_lookup_strictly_worse_than_cgk_mul hS hSN hDL
  exact Nat.lt_of_mul_lt_mul_left h

theorem direct_lookup_factor_gap {S T N k : Nat}
    (hS : 0 < S) (hk : k * S ≤ N) (hDL : N ≤ S * T) :
    k * N ≤ S * T ^ 2 := by
  have h1 : S * (k * N) ≤ N * N := by
    have : S * (k * N) = (k * S) * N := by simp [Nat.mul_left_comm, Nat.mul_comm]
    rw [this]
    exact Nat.mul_le_mul_right N hk
  rw [← sq_def_nat] at h1
  have h2 : S * (k * N) ≤ S * (S * T ^ 2) := Nat.le_trans h1 (direct_lookup_cgk_mul_lower hDL)
  exact Nat.le_of_mul_le_mul_left h2 hS

theorem direct_lookup_strict_factor_gap {S T N k : Nat}
    (hk : k * S < N) (hDL : N ≤ S * T) :
    k * N < S * T ^ 2 := by
  have hNpos : 0 < N := Nat.lt_of_le_of_lt (Nat.zero_le (k * S)) hk
  have h1 : S * (k * N) < N * N := by
    have : S * (k * N) = (k * S) * N := by simp [Nat.mul_left_comm, Nat.mul_comm]
    rw [this]
    exact Nat.mul_lt_mul_of_pos_right hk hNpos
  rw [← sq_def_nat] at h1
  have h2 : S * (k * N) < S * (S * T ^ 2) := Nat.lt_of_lt_of_le h1 (direct_lookup_cgk_mul_lower hDL)
  exact Nat.lt_of_mul_lt_mul_left h2

theorem direct_lookup_double_gap {S T N : Nat}
    (hS : 0 < S) (h2S : 2 * S ≤ N) (hDL : N ≤ S * T) :
    2 * N ≤ S * T ^ 2 :=
  direct_lookup_factor_gap hS h2S hDL

theorem direct_lookup_online_exceeds_sqrt_if_small_mem {S T N B : Nat}
    (hSB : S ≤ B) (hBN : B ^ 2 < N) (hDL : N ≤ S * T) :
    B < T := by
  by_cases h : B < T
  · exact h
  · have hTB : T ≤ B := Nat.le_of_not_lt h
    have hmul : S * T ≤ B * B := Nat.mul_le_mul hSB hTB
    rw [← sq_def_nat] at hmul
    omega

theorem direct_lookup_needs_sqrt_mem_for_sqrt_time {S T N B : Nat}
    (hBN : B ^ 2 < N) (hTB : T ≤ B) (hDL : N ≤ S * T) :
    B < S := by
  by_cases h : B < S
  · exact h
  · have hSB : S ≤ B := Nat.le_of_not_lt h
    have hmul : S * T ≤ B * B := Nat.mul_le_mul hSB hTB
    rw [← sq_def_nat] at hmul
    omega

theorem dp_strictly_beats_direct_lookup_cgk {S T_dp T_dl N : Nat}
    (hS : 0 < S) (hSN : S < N) (hDP : S * T_dp ^ 2 ≤ N) (hDL : N ≤ S * T_dl) :
    S * T_dp ^ 2 < S * T_dl ^ 2 := by
  exact Nat.lt_of_le_of_lt hDP (direct_lookup_strictly_worse_than_cgk hS hSN hDL)

theorem dp_strictly_beats_direct_lookup_time {S T_dp T_dl N : Nat}
    (hS : 0 < S) (hSN : S < N) (hDP : S * T_dp ^ 2 ≤ N) (hDL : N ≤ S * T_dl) :
    T_dp < T_dl := by
  have h1 := dp_strictly_beats_direct_lookup_cgk hS hSN hDP hDL
  have h2 : T_dp ^ 2 < T_dl ^ 2 := Nat.lt_of_mul_lt_mul_left h1
  exact (sq_lt_sq_iff T_dp T_dl).mp h2

theorem dp_vs_direct_lookup_factor_separation {S T_dp T_dl N k : Nat}
    (hS : 0 < S) (hk : k ^ 2 * S ≤ N) (hDP : S * T_dp ^ 2 ≤ N) (hDL : N ≤ S * T_dl) :
    k * T_dp ≤ T_dl := by
  have hgap : k ^ 2 * N ≤ S * T_dl ^ 2 := direct_lookup_factor_gap hS hk hDL
  have h1 : k ^ 2 * (S * T_dp ^ 2) ≤ k ^ 2 * N := Nat.mul_le_mul_left (k ^ 2) hDP
  have h2 : S * (k * T_dp) ^ 2 ≤ S * T_dl ^ 2 := by
    have hrew : S * (k * T_dp) ^ 2 = k ^ 2 * (S * T_dp ^ 2) := by
      rw [sq_def_nat, sq_def_nat, sq_def_nat]
      simp [Nat.mul_left_comm, Nat.mul_comm]
    rw [hrew]
    exact Nat.le_trans h1 hgap
  have h3 : (k * T_dp) ^ 2 ≤ T_dl ^ 2 := Nat.le_of_mul_le_mul_left h2 hS
  exact (sq_le_sq_iff (k * T_dp) T_dl).mp h3

theorem direct_lookup_cold_work_linear_if_full_scan {P L T N : Nat} (hscan : N ≤ P) :
    N ≤ P + L * T :=
  Nat.le_trans hscan (Nat.le_add_right P (L * T))

theorem direct_lookup_needs_multistep_if_small_mem {S T N : Nat}
    (hSN : S < N) (hDL : N ≤ S * T) :
    1 < T := by
  by_cases h : 1 < T
  · exact h
  · have hT1 : T ≤ 1 := Nat.le_of_not_lt h
    have hmul : S * T ≤ S * 1 := Nat.mul_le_mul_left S hT1
    simp at hmul
    omega

-- ============================================================================
-- Section 4: Oechslin Rainbow Column-Slicing Overhead & Full-Rainbow Collapse
-- ============================================================================

def tri : Nat → Nat
  | 0 => 0
  | n + 1 => tri n + (n + 1)

theorem tri_eq (k : Nat) : 2 * tri k = k * (k + 1) := by
  induction k with
  | zero => rfl
  | succ n ih =>
    simp only [tri]
    rw [Nat.mul_add, ih, ← Nat.add_mul, Nat.mul_comm]

theorem tri_ge_one {k : Nat} (hk : 1 ≤ k) : 1 ≤ tri k := by
  have h := tri_eq k
  have h2 : 2 ≤ k * (k + 1) := by
    have h1 : 1 * 2 ≤ k * (k + 1) := Nat.mul_le_mul hk (Nat.add_le_add_right hk 1)
    simpa using h1
  omega

theorem tri_strict_gt_self {k : Nat} (hk : 2 ≤ k) : k < tri k := by
  have h := tri_eq k
  have h2 : 2 * k < k * (k + 1) := by
    have h3 : 2 < k + 1 := by omega
    have h4 : k * 2 < k * (k + 1) := Nat.mul_lt_mul_of_pos_left h3 (by omega)
    simpa [Nat.mul_comm] using h4
  omega

theorem tri_ge_self (k : Nat) : k ≤ tri k := by
  cases k with
  | zero => decide
  | succ n =>
    simp [tri]

theorem tri_mono {k1 k2 : Nat} (h : k1 ≤ k2) : tri k1 ≤ tri k2 := by
  have h1 := tri_eq k1
  have h2 := tri_eq k2
  have hmul : k1 * (k1 + 1) ≤ k2 * (k2 + 1) :=
    Nat.mul_le_mul h (Nat.add_le_add_right h 1)
  omega

theorem rainbow_k4_tri_eq_ten : tri 4 = 10 := rfl

theorem rainbow_slice_coverage_total (k s b : Nat) : k * (s * b) = s * (k * b) := by
  simp [Nat.mul_left_comm]

theorem rainbow_backward_pass_steps (k b : Nat) : 2 * (b * tri k) = k * (k + 1) * b := by
  have h1 : 2 * (b * tri k) = b * (2 * tri k) := by
    simp [Nat.mul_left_comm]
  rw [h1, tri_eq k, Nat.mul_comm]

theorem rainbow_backward_strictly_exceeds_single_chain {k b : Nat}
    (hk : 2 ≤ k) (hb : 0 < b) :
    k * b < b * tri k := by
  have hlt := tri_strict_gt_self hk
  have := Nat.mul_lt_mul_of_pos_left hlt hb
  simpa [Nat.mul_comm] using this

theorem rainbow_k_color_cgk_penalty {S T_dp T_rb k : Nat}
    (hpen : k * T_dp ≤ T_rb) :
    k ^ 2 * (S * T_dp ^ 2) ≤ S * T_rb ^ 2 := by
  have hsq : (k * T_dp) ^ 2 ≤ T_rb ^ 2 := sq_mono_le hpen
  have h1 : S * (k * T_dp) ^ 2 ≤ S * T_rb ^ 2 := Nat.mul_le_mul_left S hsq
  have hrew : S * (k * T_dp) ^ 2 = k ^ 2 * (S * T_dp ^ 2) := by
    rw [sq_def_nat, sq_def_nat, sq_def_nat]
    simp [Nat.mul_left_comm, Nat.mul_comm]
  rw [← hrew]
  exact h1

theorem rainbow_k4_sixteen_fold_cgk_bound {S T_dp T_rb : Nat}
    (hpen : 4 * T_dp ≤ T_rb) :
    16 * (S * T_dp ^ 2) ≤ S * T_rb ^ 2 := by
  have h := rainbow_k_color_cgk_penalty (S := S) (k := 4) hpen
  simpa [sq_def_nat] using h

theorem full_rainbow_per_step_collapse {S T_rf N : Nat}
    (hS : 0 < S) (hSN : S < N) (hcol : N ≤ S * T_rf) :
    N < S * T_rf ^ 2 :=
  direct_lookup_strictly_worse_than_cgk hS hSN hcol

-- ============================================================================
-- Section 5: Finite-Chain Generic-Collision Bound & Smoothness Escape
-- ============================================================================

def totalChainEntries {α : Type} : List (List α) → Nat
  | [] => 0
  | c :: cs => c.length + totalChainEntries cs

def dedupCount {α : Type} [DecidableEq α] : List α → Nat
  | [] => 0
  | x :: xs => if x ∈ xs then dedupCount xs else 1 + dedupCount xs

def flattenChains {α : Type} : List (List α) → List α
  | [] => []
  | c :: cs => c ++ flattenChains cs

theorem flattenChains_length {α : Type} (chains : List (List α)) :
    (flattenChains chains).length = totalChainEntries chains := by
  induction chains with
  | nil => rfl
  | cons c cs ih =>
    simp [flattenChains, totalChainEntries, List.length_append, ih]

theorem totalChainEntries_le_mul {α : Type} (chains : List (List α)) (S T : Nat)
    (hS : chains.length ≤ S) (hT : ∀ c ∈ chains, c.length ≤ T) :
    totalChainEntries chains ≤ S * T := by
  induction chains generalizing S with
  | nil =>
    simp [totalChainEntries]
  | cons c cs ih =>
    cases S with
    | zero =>
      simp at hS
    | succ S' =>
      simp only [List.length_cons] at hS
      have hS' : cs.length ≤ S' := Nat.le_of_succ_le_succ hS
      have hc : c.length ≤ T := hT c (List.mem_cons_self ..)
      have hcs : ∀ c' ∈ cs, c'.length ≤ T := fun c' hm => hT c' (List.mem_cons_of_mem c hm)
      have hrec := ih S' hS' hcs
      simp only [totalChainEntries, Nat.succ_mul]
      omega

theorem dedupCount_le_length {α : Type} [DecidableEq α] (xs : List α) :
    dedupCount xs ≤ xs.length := by
  induction xs with
  | nil => simp [dedupCount]
  | cons x xs ih =>
    simp only [dedupCount, List.length_cons]
    split
    · omega
    · omega

def distinctCoverage {α : Type} [DecidableEq α] (chains : List (List α)) : Nat :=
  dedupCount (flattenChains chains)

theorem chain_table_distinct_coverage_le {α : Type} [DecidableEq α]
    (chains : List (List α)) (S T : Nat)
    (hS : chains.length ≤ S) (hT : ∀ c ∈ chains, c.length ≤ T) :
    distinctCoverage chains ≤ S * T := by
  unfold distinctCoverage
  have h1 := dedupCount_le_length (flattenChains chains)
  rw [flattenChains_length] at h1
  exact Nat.le_trans h1 (totalChainEntries_le_mul chains S T hS hT)

theorem online_walk_table_pairs_le {α : Type} [DecidableEq α]
    (chains : List (List α)) (online : List α) (S T : Nat)
    (hS : chains.length ≤ S) (hT : ∀ c ∈ chains, c.length ≤ T)
    (hOn : online.length ≤ T) :
    online.length * distinctCoverage chains ≤ S * T ^ 2 := by
  have hcov := chain_table_distinct_coverage_le chains S T hS hT
  have hmul : online.length * distinctCoverage chains ≤ T * (S * T) :=
    Nat.mul_le_mul hOn hcov
  have hrew : T * (S * T) = S * T ^ 2 := by
    rw [sq_def_nat]
    simp [Nat.mul_left_comm]
  rw [← hrew]
  exact hmul

theorem generic_collision_requires_cgk {α : Type} [DecidableEq α]
    (chains : List (List α)) (online : List α) (S T N c2 : Nat)
    (hS : chains.length ≤ S) (hT : ∀ c ∈ chains, c.length ≤ T)
    (hOn : online.length ≤ T)
    (hHit : c2 * N ≤ online.length * distinctCoverage chains) :
    c2 * N ≤ S * T ^ 2 :=
  Nat.le_trans hHit (online_walk_table_pairs_le chains online S T hS hT hOn)

theorem sub_cgk_collision_deficit {α : Type} [DecidableEq α]
    (chains : List (List α)) (online : List α) (S T N : Nat)
    (hS : chains.length ≤ S) (hT : ∀ c ∈ chains, c.length ≤ T)
    (hOn : online.length ≤ T) (hSub : S * T ^ 2 < N) :
    online.length * distinctCoverage chains < N :=
  Nat.lt_of_le_of_lt (online_walk_table_pairs_le chains online S T hS hT hOn) hSub

theorem chain_table_cold_work_conservation {α : Type} [DecidableEq α]
    (chains : List (List α)) (online : List α) (P S T N L c1 c2 : Nat)
    (hS : chains.length ≤ S) (hT : ∀ c ∈ chains, c.length ≤ T)
    (hOn : online.length ≤ T) (hP : c1 * S * T ≤ P)
    (hHit : c2 * N ≤ online.length * distinctCoverage chains) :
    4 * c1 * c2 * L * N ≤ (P + L * T) ^ 2 := by
  have hCGK := generic_collision_requires_cgk chains online S T N c2 hS hT hOn hHit
  exact cold_work_am_gm_conservation_sq hP hCGK

theorem smooth_span_pow_gt_linear {S k : Nat} (hS : 2 ≤ S) (hk : 2 ≤ k) :
    S < S ^ k := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le hk
  have hbase : S * 1 < S * S := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  simp only [Nat.mul_one] at hbase
  have hpow : S ^ 2 ≤ S ^ (2 + m) := by
    rw [Nat.pow_add]
    have hpos : 1 ≤ S ^ m := Nat.one_le_pow m S (by omega)
    have := Nat.mul_le_mul_left (S ^ 2) hpos
    simpa using this
  rw [sq_def_nat] at hpow
  exact Nat.lt_of_lt_of_le hbase hpow

theorem smooth_span_beats_cgk_product {S T k : Nat} (hS : 0 < S) (hT : T ^ 2 < S ^ k) :
    S * T ^ 2 < S ^ (k + 1) := by
  have h1 : S * T ^ 2 < S * S ^ k := Nat.mul_lt_mul_of_pos_left hT hS
  have h2 : S * S ^ k = S ^ (k + 1) := by
    rw [Nat.pow_succ, Nat.mul_comm]
  rw [← h2]
  exact h1

theorem non_generic_smoothness_escape {S T N k : Nat}
    (hS : 0 < S) (hT : T ^ 2 < S ^ k) (hN : S ^ (k + 1) ≤ N) :
    S * T ^ 2 < N :=
  Nat.lt_of_lt_of_le (smooth_span_beats_cgk_product hS hT) hN

-- Verify all headline theorems depend strictly on standard Lean axioms only.
#print axioms cold_work_am_gm_conservation_sq
#print axioms optimal_memory_attains_am_gm
#print axioms suboptimal_memory_strict_penalty
#print axioms direct_lookup_strictly_worse_than_cgk
#print axioms dp_vs_direct_lookup_factor_separation
#print axioms rainbow_k_color_cgk_penalty
#print axioms chain_table_cold_work_conservation
#print axioms non_generic_smoothness_escape

end PreprocessingCgkRainbowTradeoff
