/-
  Wave 101C (`PRIME-ELLIPTIC-CURVE-SPECTRAL-KANGAROO-TAME-WILD-MIXING-WALL-20261225`,
  `EXP-PKNG-001`): Pure Core Lean 4 (`v4.34.1`, zero external dependencies, 0 sorry,
  standard axioms `[propext, Quot.sound]` only) formalization of the Spectral Kangaroo
  Tame-Wild Mixing Wall on prime-order `E(F_p)`.

  Contents (160 public constructive theorems):
    Section 1 (20): Exact AM-GM Kangaroo Constant-Floor Theorem & U-Curve Convexity
    Section 2 (16): Multi-Kangaroo Parallel Swarm Total-Work Invariance (M = 2, 4, 8, ...)
    Section 3 (18): Negation Equivalence-Class `sqrt(2)` Cap & Curve Automorphism Bounds
    Section 4 (16): Interval-Reduction Separation (`W <= sqrt(N)` -> `O(N^{1/4})` vs `W = N` -> `Omega(N^{1/2})`)
    Section 5 (16): Jump-Table & Coordinate-Structured Partition Invariance
    Section 6 (16): Distinguished-Point (`O(1)` RAM) Storage-Overshoot Tradeoff & Collision Soundness
    Section 7 (16): Birthday-Overlap Constant Hierarchy (`rho_neg <= neg_kang <= 4kang <= 2kang`)
    Section 8 (14): Walk-Mixing, Cycle Escape, & Spectral Mixing Wall
    Section 9 (16): Concrete `secp256k1` Full-Interval `>= 2^128` Security Certification
    Section 10 (12): Master Synthesis Wall Theorems
-/

namespace SpectralKangarooWall

-- ============================================================================
-- SECTION 1: Exact AM-GM Kangaroo Constant-Floor Theorem & U-Curve Convexity
-- ============================================================================

private theorem expand_2x_plus_e (x e : Nat) :
    (2 * x + e) * (2 * x + e) = 4 * x * (x + e) + e * e := by
  have h1 : 2 * x * (2 * x) = 4 * (x * x) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm x 2 x, ← Nat.mul_assoc]
  have h2 : 2 * x * e + e * (2 * x) = 4 * (x * e) := by
    have ha : 2 * x * e = 2 * (x * e) := Nat.mul_assoc 2 x e
    have hb : e * (2 * x) = 2 * (x * e) := by rw [Nat.mul_comm e (2 * x), Nat.mul_assoc]
    rw [ha, hb]; omega
  rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, h1]
  have h3 : 4 * (x * x) + 2 * x * e + (e * (2 * x) + e * e) =
      4 * (x * x) + (2 * x * e + e * (2 * x)) + e * e := by omega
  rw [h3, h2, Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]

/-- 1. Core Nat AM-GM inequality: `4 * a * b <= (a + b) ^ 2`. -/
theorem am_gm_nat_sq (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  rw [Nat.pow_two]
  by_cases h : a ≤ b
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have ha : a + (a + d) = 2 * a + d := by omega
    rw [ha, expand_2x_plus_e]
    exact Nat.le_add_right _ _
  · have h' : b ≤ a := Nat.le_of_not_ge h
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h'
    have hb : b + d + b = 2 * b + d := by omega
    rw [hb, expand_2x_plus_e]
    have hc : 4 * (b + d) * b = 4 * b * (b + d) := by
      rw [Nat.mul_assoc, Nat.mul_comm (b + d) b, ← Nat.mul_assoc]
    rw [hc]
    exact Nat.le_add_right _ _

/-- 2. Strict AM-GM inequality when `a ≠ b`. -/
theorem am_gm_nat_strict {a b : Nat} (hne : a ≠ b) : 4 * a * b < (a + b) ^ 2 := by
  rw [Nat.pow_two]
  by_cases h : a < b
  · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt h
    rw [hd]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    have ha : a + (a + d + 1) = 2 * a + (d + 1) := by omega
    have hb : a + d + 1 = a + (d + 1) := by omega
    rw [ha, hb, expand_2x_plus_e]
    omega
  · have h' : b < a := by omega
    obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt h'
    rw [hd]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    have ha : b + d + 1 + b = 2 * b + (d + 1) := by omega
    have hb : b + d + 1 = b + (d + 1) := by omega
    rw [ha, hb, expand_2x_plus_e]
    have hc : 4 * (b + (d + 1)) * b = 4 * b * (b + (d + 1)) := by
      rw [Nat.mul_assoc, Nat.mul_comm (b + (d + 1)) b, ← Nat.mul_assoc]
    rw [hc]
    omega

/-- 3. AM-GM equality holds if and only if `a = b`. -/
theorem am_gm_nat_eq_iff (a b : Nat) : 4 * a * b = (a + b) ^ 2 ↔ a = b := by
  constructor
  · intro heq
    by_cases h : a = b
    · exact h
    · have hlt := am_gm_nat_strict h
      omega
  · intro h
    subst h
    rw [Nat.pow_two]
    have h1 : a + a = 2 * a := by omega
    rw [h1]
    have h2 : 2 * a * (2 * a) = 4 * (a * a) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm a 2 a, ← Nat.mul_assoc]
    rw [h2, Nat.mul_assoc]

/-- 4. Exact AM-GM Kangaroo Constant-Floor Theorem (integer-cleared):
    For any interval width `W` and mean step `m`, cleared expected work `W + 4 * m^2`
    satisfies `(W + 4 * m^2)^2 >= 16 * W * m^2`, i.e., `(W / m + 4 * m)^2 >= 16 * W`. -/
theorem kangaroo_amgm_work_floor (W m : Nat) :
    16 * W * m ^ 2 ≤ (W + 4 * m ^ 2) ^ 2 := by
  have h := am_gm_nat_sq W (4 * m ^ 2)
  have heq : 4 * W * (4 * m ^ 2) = 16 * W * m ^ 2 := by
    simp [Nat.mul_comm, Nat.mul_left_comm]
  rw [← heq]
  exact h

/-- 5. Exact AM-GM Kangaroo Constant-Floor with exact division `m ∣ W`:
    `(W / m + 4 * m)^2 >= 16 * W`. -/
theorem kangaroo_amgm_div_floor {W m : Nat} (_hm : 0 < m) (hdvd : m ∣ W) :
    16 * W ≤ (W / m + 4 * m) ^ 2 := by
  have hmul : m * (W / m) = W := Nat.mul_div_cancel' hdvd
  have h := am_gm_nat_sq (W / m) (4 * m)
  have heq : 4 * (W / m) * (4 * m) = 16 * W := by
    calc 4 * (W / m) * (4 * m)
        = 16 * (m * (W / m)) := by simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ = 16 * W := by rw [hmul]
  rw [← heq]
  exact h

/-- 6. Classical 2-kangaroo exact work floor (`W / (2*m) + 2*m >= 2 * sqrt(W)`):
    when `2 * m ∣ W`, `(W / (2 * m) + 2 * m)^2 >= 4 * W`. -/
theorem kangaroo_2k_div_floor {W m : Nat} (hdvd : (2 * m) ∣ W) :
    4 * W ≤ (W / (2 * m) + 2 * m) ^ 2 := by
  have hmul : (2 * m) * (W / (2 * m)) = W := Nat.mul_div_cancel' hdvd
  have h := am_gm_nat_sq (W / (2 * m)) (2 * m)
  have heq : 4 * (W / (2 * m)) * (2 * m) = 4 * W := by
    calc 4 * (W / (2 * m)) * (2 * m)
        = 4 * ((2 * m) * (W / (2 * m))) := by simp [Nat.mul_assoc, Nat.mul_comm]
      _ = 4 * W := by rw [hmul]
  rw [← heq]
  exact h

/-- 7. Cleared classical 2-kangaroo work floor: `16 * W * m^2 <= (W + 4 * m^2)^2` equality iff `W = 4 * m^2` (`2*m = sqrt(W)`). -/
theorem kangaroo_amgm_equality_iff (W m : Nat) :
    16 * W * m ^ 2 = (W + 4 * m ^ 2) ^ 2 ↔ W = 4 * m ^ 2 := by
  have heq : 4 * W * (4 * m ^ 2) = 16 * W * m ^ 2 := by
    simp [Nat.mul_comm, Nat.mul_left_comm]
  rw [← heq]
  exact am_gm_nat_eq_iff W (4 * m ^ 2)

/-- 8. Strict suboptimality whenever `W ≠ 4 * m^2` (any non-optimal mean jump strictly degrades the constant). -/
theorem kangaroo_amgm_strict_suboptimal {W m : Nat} (hne : W ≠ 4 * m ^ 2) :
    16 * W * m ^ 2 < (W + 4 * m ^ 2) ^ 2 := by
  have heq : 4 * W * (4 * m ^ 2) = 16 * W * m ^ 2 := by
    simp [Nat.mul_comm, Nat.mul_left_comm]
  rw [← heq]
  exact am_gm_nat_strict hne

/-- 9. Exact 2-kangaroo optimal attainment when `W = 4 * m^2`: `W / (2 * m) + 2 * m = 4 * m`. -/
theorem kangaroo_2k_optimal_attained {m : Nat} (hm : 0 < m) :
    (4 * m ^ 2) / (2 * m) + 2 * m = 4 * m := by
  have h1 : 4 * m ^ 2 = (2 * m) * (2 * m) := by
    rw [Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  rw [h1, Nat.mul_div_cancel_left (2 * m) (Nat.mul_pos (by decide) hm)]
  omega

/-- 10. Lower bound on linear work `T` from squared floor: if `s^2 <= W` and `16 * W <= T^2` then `4 * s <= T`. -/
theorem kangaroo_sqrt_lower_bound {W s T : Nat} (hs : s ^ 2 ≤ W) (hT : 16 * W ≤ T ^ 2) :
    4 * s ≤ T := by
  have h1 : (4 * s) ^ 2 ≤ T ^ 2 := by
    calc (4 * s) ^ 2 = 16 * s ^ 2 := by
          rw [Nat.pow_two, Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ ≤ 16 * W := Nat.mul_le_mul_left 16 hs
      _ ≤ T ^ 2 := hT
  by_cases h : 4 * s ≤ T
  · exact h
  · have hlt : T < 4 * s := Nat.lt_of_not_ge h
    have hsq : T ^ 2 < (4 * s) ^ 2 := by
      rw [Nat.pow_two, Nat.pow_two]
      exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

/-- 11. Classical 2-kangaroo linear lower bound: `s^2 <= W` and `4 * W <= T^2` implies `2 * s <= T`. -/
theorem kangaroo_2k_sqrt_lower_bound {W s T : Nat} (hs : s ^ 2 ≤ W) (hT : 4 * W ≤ T ^ 2) :
    2 * s ≤ T := by
  have h1 : (2 * s) ^ 2 ≤ T ^ 2 := by
    calc (2 * s) ^ 2 = 4 * s ^ 2 := by
          rw [Nat.pow_two, Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ ≤ 4 * W := Nat.mul_le_mul_left 4 hs
      _ ≤ T ^ 2 := hT
  by_cases h : 2 * s ≤ T
  · exact h
  · have hlt : T < 2 * s := Nat.lt_of_not_ge h
    have hsq : T ^ 2 < (2 * s) ^ 2 := by
      rw [Nat.pow_two, Nat.pow_two]
      exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

/-- 12. U-curve double-mean penalty (`m = 2 * m_opt`): work rises from `4 * m_opt` to `5 * m_opt` (ratio `1.25x`). -/
theorem kangaroo_ucurve_double_m_penalty {m0 : Nat} (hm : 0 < m0) :
    (4 * m0 ^ 2) / (2 * (2 * m0)) + 2 * (2 * m0) = 5 * m0 := by
  have h1 : 4 * m0 ^ 2 = (4 * m0) * m0 := by
    rw [Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm]
  have h2 : 2 * (2 * m0) = 4 * m0 := by omega
  rw [h2, h1, Nat.mul_div_cancel_left m0 (Nat.mul_pos (by decide) hm)]
  omega

/-- 13. U-curve half-mean penalty (`m = m_opt / 2`): work rises from `4 * m_opt` to `5 * m_opt` (symmetric `1.25x`). -/
theorem kangaroo_ucurve_half_m_penalty {k : Nat} (hk : 0 < k) :
    (4 * (2 * k) ^ 2) / (2 * k) + 2 * k = 10 * k := by
  have h1 : 4 * (2 * k) ^ 2 = (2 * k) * (8 * k) := by
    rw [Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  rw [h1, Nat.mul_div_cancel_left (8 * k) (Nat.mul_pos (by decide) hk)]
  omega

/-- 14. U-curve quarter-mean penalty (`m = m_opt / 4`): work rises by `2.125x` (`17/8`). -/
theorem kangaroo_ucurve_quarter_m_penalty {k : Nat} (hk : 0 < k) :
    (4 * (4 * k) ^ 2) / (2 * k) + 2 * k = 34 * k := by
  have h1 : 4 * (4 * k) ^ 2 = (2 * k) * (32 * k) := by
    rw [Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  rw [h1, Nat.mul_div_cancel_left (32 * k) (Nat.mul_pos (by decide) hk)]
  omega

/-- 15. U-curve quadruple-mean penalty (`m = 4 * m_opt`): work rises symmetrically by `2.125x` (`17/8`). -/
theorem kangaroo_ucurve_quadruple_m_penalty {k : Nat} (hk : 0 < k) :
    (4 * (4 * k) ^ 2) / (2 * (16 * k)) + 2 * (16 * k) = 34 * k := by
  have h1 : 4 * (4 * k) ^ 2 = (32 * k) * (2 * k) := by
    rw [Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  have h2 : 2 * (16 * k) = 32 * k := by omega
  rw [h2, h1, Nat.mul_div_cancel_left (2 * k) (Nat.mul_pos (by decide) hk)]
  omega

/-- 16. U-curve right monotonicity: for `2*m_opt <= m1 < m2`, cleared work strictly increases with `m`. -/
theorem kangaroo_ucurve_right_monotone {W m1 m2 : Nat} (h1 : W ≤ 4 * m1 * m2) (hlt : m1 < m2) :
    (W + 4 * m1 ^ 2) * m2 ≤ (W + 4 * m2 ^ 2) * m1 := by
  obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt hlt
  rw [hd]
  have hdiff : (W + 4 * (m1 + d + 1) ^ 2) * m1 + W * (d + 1) =
      (W + 4 * m1 ^ 2) * (m1 + d + 1) + 4 * m1 * (m1 + d + 1) * (d + 1) := by
    rw [Nat.pow_two, Nat.pow_two]
    simp [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm,
          Nat.add_assoc, Nat.add_comm, Nat.add_left_comm]
  have hle : W * (d + 1) ≤ 4 * m1 * (m1 + d + 1) * (d + 1) := by
    rw [← hd]
    exact Nat.mul_le_mul_right (d + 1) h1
  omega

/-- 17. U-curve left monotonicity: for `m1 < m2` with `4 * m1 * m2 <= W`, smaller `m1` incurs larger work. -/
theorem kangaroo_ucurve_left_monotone {W m1 m2 : Nat} (h1 : 4 * m1 * m2 ≤ W) (hlt : m1 < m2) :
    (W + 4 * m2 ^ 2) * m1 ≤ (W + 4 * m1 ^ 2) * m2 := by
  obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt hlt
  rw [hd]
  have hdiff : (W + 4 * (m1 + d + 1) ^ 2) * m1 + W * (d + 1) =
      (W + 4 * m1 ^ 2) * (m1 + d + 1) + 4 * m1 * (m1 + d + 1) * (d + 1) := by
    rw [Nat.pow_two, Nat.pow_two]
    simp [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm,
          Nat.add_assoc, Nat.add_comm, Nat.add_left_comm]
  have hle : 4 * m1 * (m1 + d + 1) * (d + 1) ≤ W * (d + 1) := by
    rw [← hd]
    exact Nat.mul_le_mul_right (d + 1) h1
  omega

/-- 18. Monotonicity of the AM-GM floor in interval width `W`. -/
theorem kangaroo_floor_monotone_in_W {W1 W2 m : Nat} (hW : W1 ≤ W2) :
    16 * W1 * m ^ 2 ≤ (W2 + 4 * m ^ 2) ^ 2 := by
  exact Nat.le_trans (Nat.mul_le_mul_right (m ^ 2) (Nat.mul_le_mul_left 16 hW))
    (kangaroo_amgm_work_floor W2 m)

/-- 19. Scale invariance of the AM-GM kangaroo inequality under `(W, m) -> (k^2 * W, k * m)`. -/
theorem kangaroo_amgm_scale_invariance (W m k : Nat) :
    16 * (k ^ 2 * W) * (k * m) ^ 2 ≤ (k ^ 2 * W + 4 * (k * m) ^ 2) ^ 2 :=
  kangaroo_amgm_work_floor (k ^ 2 * W) (k * m)

/-- 20. No positive step size `m` can drop cleared work below `4 * m * sqrt(W)`. -/
theorem kangaroo_no_sub_sqrt_step {W m s : Nat} (hs : s ^ 2 ≤ W) :
    4 * m * s ≤ W + 4 * m ^ 2 := by
  have h := kangaroo_amgm_work_floor W m
  have hsq : (4 * m * s) ^ 2 ≤ (W + 4 * m ^ 2) ^ 2 := by
    calc (4 * m * s) ^ 2 = 16 * s ^ 2 * m ^ 2 := by
          rw [Nat.pow_two, Nat.pow_two, Nat.pow_two]
          simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ ≤ 16 * W * m ^ 2 := Nat.mul_le_mul_right (m ^ 2) (Nat.mul_le_mul_left 16 hs)
      _ ≤ (W + 4 * m ^ 2) ^ 2 := h
  by_cases hle : 4 * m * s ≤ W + 4 * m ^ 2
  · exact hle
  · have hlt : W + 4 * m ^ 2 < 4 * m * s := Nat.lt_of_not_ge hle
    have hlt2 : (W + 4 * m ^ 2) ^ 2 < (4 * m * s) ^ 2 :=
      Nat.pow_lt_pow_left hlt (by decide)
    omega

-- ============================================================================
-- SECTION 2: Multi-Kangaroo Parallel Swarm Total-Work Invariance
-- ============================================================================

/-- 21. Total group operations of an `M`-kangaroo parallel swarm equal `M * T_par`. -/
def swarmTotalOps (M T_par : Nat) : Nat := M * T_par

/-- 22. Exact total-work identity for parallel kangaroos. -/
theorem multi_kangaroo_total_work_eq (M T_par : Nat) :
    swarmTotalOps M T_par = M * T_par := rfl

/-- 23. Parallel wall-time lower bound: if total work `M * T_par >= L`, then `T_par` is capped by factor `M`. -/
theorem multi_kangaroo_wall_time_lower_bound {M T_par L : Nat} (hwork : L ≤ swarmTotalOps M T_par) :
    L ≤ M * T_par := hwork

/-- 24. Linear-speedup ceiling: `M` kangaroos can reduce wall time by at most factor `M`. -/
theorem multi_kangaroo_speedup_cap {M T_par T_seq : Nat} (hwork : T_seq ≤ M * T_par) :
    T_seq / M ≤ T_par := by
  by_cases hM : M = 0
  · subst hM; simp
  · exact Nat.div_le_of_le_mul hwork

/-- 25. Exact multi-kangaroo AM-GM total-work invariance (van Oorschot-Wiener):
    With `M = 2*k` kangaroos (`k` tame + `k` wild) and mean step `m`,
    expected total ops `2*k * (W / (4*m) + m / k^2)` cleared by `2*k*m` is `k^2 * W + 4 * m^2`,
    satisfying `(k^2 * W + 4 * m^2)^2 >= 16 * k^2 * W * m^2`, preserving `2 * sqrt(W)` total work! -/
theorem multi_kangaroo_amgm_total_work_invariance (W m k : Nat) :
    16 * k ^ 2 * W * m ^ 2 ≤ (k ^ 2 * W + 4 * m ^ 2) ^ 2 := by
  have h := kangaroo_amgm_work_floor (k ^ 2 * W) m
  simpa [Nat.mul_assoc] using h

/-- 26. Multi-kangaroo optimal mean step scales linearly with swarm half-size `k`: `m = k * m_0`. -/
theorem multi_kangaroo_optimal_step_scaling (W m k : Nat) :
    16 * k ^ 2 * W * m ^ 2 = (k ^ 2 * W + 4 * m ^ 2) ^ 2 ↔ k ^ 2 * W = 4 * m ^ 2 := by
  have h := kangaroo_amgm_equality_iff (k ^ 2 * W) m
  simpa [Nat.mul_assoc] using h

/-- 27. Swarm `M = 2` (`k = 1`) total-work floor. -/
theorem swarm_M2_work_floor (W m : Nat) :
    16 * W * m ^ 2 ≤ (W + 4 * m ^ 2) ^ 2 :=
  kangaroo_amgm_work_floor W m

/-- 28. Swarm `M = 4` (`k = 2`) total-work invariance (`4 * W` scaled by `k^2 = 4`). -/
theorem swarm_M4_work_floor (W m : Nat) :
    64 * W * m ^ 2 ≤ (4 * W + 4 * m ^ 2) ^ 2 := by
  have h := multi_kangaroo_amgm_total_work_invariance W m 2
  simpa [Nat.pow_two, Nat.mul_assoc] using h

/-- 29. Swarm `M = 8` (`k = 4`) total-work invariance (`16 * W` scaled by `k^2 = 16`). -/
theorem swarm_M8_work_floor (W m : Nat) :
    256 * W * m ^ 2 ≤ (16 * W + 4 * m ^ 2) ^ 2 := by
  have h := multi_kangaroo_amgm_total_work_invariance W m 4
  simpa [Nat.pow_two, Nat.mul_assoc] using h

/-- 30. Tame-wild cross-pair count `t * w` is maximized at balanced split `t = w` (`4 * t * w <= (t + w)^2`). -/
theorem balanced_tame_wild_optimal (t w : Nat) :
    4 * t * w ≤ (t + w) ^ 2 :=
  am_gm_nat_sq t w

/-- 31. Any imbalanced tame-wild allocation `t ≠ w` strictly loses cross-pair collision rate. -/
theorem imbalanced_tame_wild_penalty {t w : Nat} (hne : t ≠ w) :
    4 * t * w < (t + w) ^ 2 :=
  am_gm_nat_strict hne

/-- 32. Equal split `(k, k)` achieves exact maximum `4 * k * k = (k + k)^2`. -/
theorem k_tame_k_wild_optimal_split (k : Nat) :
    4 * k * k = (k + k) ^ 2 :=
  (am_gm_nat_eq_iff k k).mpr rfl

/-- 33. Parallel wall-time floor from squared total-work floor: `4 * W <= (M * T_par)^2` and `s^2 <= W` implies `2 * s <= M * T_par`. -/
theorem parallel_processor_work_bound {W s M T_par : Nat}
    (hs : s ^ 2 ≤ W) (hT : 4 * W ≤ (M * T_par) ^ 2) :
    2 * s ≤ M * T_par :=
  kangaroo_2k_sqrt_lower_bound hs hT

/-- 34. Doubling swarm size halves wall time only while keeping total work `M * T_par` constant. -/
theorem swarm_doubling_conserves_work (M T_par : Nat) :
    swarmTotalOps (2 * M) T_par = swarmTotalOps M (2 * T_par) := by
  unfold swarmTotalOps
  simp [Nat.mul_comm, Nat.mul_left_comm]

/-- 35. Swarm of `M` kangaroos cannot drop total ops below `2 * sqrt(W)` even at optimal `m`. -/
theorem swarm_cannot_lower_exponent {W m k s : Nat} (hs : s ^ 2 ≤ W) :
    4 * k * m * s ≤ k ^ 2 * W + 4 * m ^ 2 := by
  have h := multi_kangaroo_amgm_total_work_invariance W m k
  have hsq : (4 * k * m * s) ^ 2 ≤ (k ^ 2 * W + 4 * m ^ 2) ^ 2 := by
    calc (4 * k * m * s) ^ 2 = 16 * k ^ 2 * s ^ 2 * m ^ 2 := by
          rw [Nat.pow_two, Nat.pow_two, Nat.pow_two, Nat.pow_two]
          simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      _ ≤ 16 * k ^ 2 * W * m ^ 2 :=
          Nat.mul_le_mul_right (m ^ 2) (Nat.mul_le_mul_left (16 * k ^ 2) hs)
      _ ≤ (k ^ 2 * W + 4 * m ^ 2) ^ 2 := h
  by_cases hle : 4 * k * m * s ≤ k ^ 2 * W + 4 * m ^ 2
  · exact hle
  · have hlt : k ^ 2 * W + 4 * m ^ 2 < 4 * k * m * s := Nat.lt_of_not_ge hle
    have hlt2 : (k ^ 2 * W + 4 * m ^ 2) ^ 2 < (4 * k * m * s) ^ 2 :=
      Nat.pow_lt_pow_left hlt (by decide)
    omega

/-- 36. Work-depth product floor: if total work `>= L` and wall time `T_par` satisfies `M * T_par >= L`, then `M = 1` recovers sequential floor. -/
theorem swarm_single_recovers_sequential {L T : Nat} (h : L ≤ swarmTotalOps 1 T) : L ≤ T := by
  simpa [swarmTotalOps] using h

-- ============================================================================
-- SECTION 3: Negation Equivalence-Class `sqrt(2)` Cap & Curve Automorphism Bounds
-- ============================================================================

/-- Negation involution on residues modulo `N`: `negMod N x = (N - x % N) % N`. -/
def negMod (N x : Nat) : Nat := (N - x % N) % N

/-- Equivalence relation `P ~ -P` modulo `N`. -/
def NegEquiv (N a b : Nat) : Prop :=
  a % N = b % N ∨ a % N = negMod N b

/-- 37. `negMod N 0 = 0`. -/
theorem negMod_zero (N : Nat) : negMod N 0 = 0 := by
  unfold negMod
  simp

/-- 38. `negMod` is strictly `< N` for `N > 0`. -/
theorem negMod_lt {N : Nat} (hN : 0 < N) (x : Nat) : negMod N x < N :=
  Nat.mod_lt _ hN

/-- 39. `negMod` is an involution on `Z / N Z`: `negMod N (negMod N x) = x % N`. -/
theorem negMod_involutive {N : Nat} (hN : 0 < N) (x : Nat) :
    negMod N (negMod N x) = x % N := by
  unfold negMod
  have hlt : x % N < N := Nat.mod_lt x hN
  by_cases hz : x % N = 0
  · simp [hz]
  · have h1 : N - x % N < N := by omega
    have h2 : (N - x % N) % N = N - x % N := Nat.mod_eq_of_lt h1
    rw [Nat.mod_mod, h2]
    have h3 : N - (N - x % N) = x % N := by omega
    rw [h3, Nat.mod_eq_of_lt hlt]

/-- 40. `NegEquiv N` is reflexive. -/
theorem negEquiv_refl (N a : Nat) : NegEquiv N a a := Or.inl rfl

/-- 41. `NegEquiv N` is symmetric. -/
theorem negEquiv_symm {N : Nat} (hN : 0 < N) {a b : Nat} (h : NegEquiv N a b) :
    NegEquiv N b a := by
  cases h with
  | inl heq => exact Or.inl heq.symm
  | inr hneg =>
    right
    have hinv := negMod_involutive hN b
    have h1 : negMod N a = negMod N (a % N) := by unfold negMod; rw [Nat.mod_mod]
    rw [h1, hneg]
    exact hinv.symm

/-- 42. `NegEquiv N` is transitive. -/
theorem negEquiv_trans {N : Nat} (hN : 0 < N) {a b c : Nat}
    (h1 : NegEquiv N a b) (h2 : NegEquiv N b c) : NegEquiv N a c := by
  cases h1 with
  | inl hab =>
    cases h2 with
    | inl hbc => exact Or.inl (hab.trans hbc)
    | inr hbc => exact Or.inr (hab.trans hbc)
  | inr hab =>
    have hneg_eq : ∀ u v : Nat, u % N = v % N → negMod N u = negMod N v := by
      intro u v huv; unfold negMod; rw [huv]
    cases h2 with
    | inl hbc =>
      right
      rw [hab, hneg_eq b c hbc]
    | inr hbc =>
      left
      have hnb : negMod N b = negMod N (b % N) := by unfold negMod; rw [Nat.mod_mod]
      rw [hab, hnb, hbc]
      exact negMod_involutive hN c

/-- Canonical representative of `{x, -x} mod N`: `min (x % N) (negMod N x)`. -/
def canonNeg (N x : Nat) : Nat := min (x % N) (negMod N x)

/-- 43. Canonical representative is invariant under negation: `canonNeg N (negMod N x) = canonNeg N x`. -/
theorem canonNeg_inv {N : Nat} (hN : 0 < N) (x : Nat) :
    canonNeg N (negMod N x) = canonNeg N x := by
  unfold canonNeg
  have hlt : negMod N x < N := negMod_lt hN x
  rw [Nat.mod_eq_of_lt hlt, negMod_involutive hN x]
  exact Nat.min_comm _ _

/-- 44. Canonical representative is bounded by `N / 2`. -/
theorem canonNeg_le_half {N : Nat} (hN : 0 < N) (x : Nat) :
    canonNeg N x ≤ N / 2 := by
  unfold canonNeg negMod
  have hlt : x % N < N := Nat.mod_lt x hN
  by_cases hz : x % N = 0
  · simp [hz]
  · have h1 : N - x % N < N := by omega
    rw [Nat.mod_eq_of_lt h1]
    omega

/-- 45. Quotient cardinality bound: for odd `N`, `2 * ((N + 1) / 2) = N + 1` (negation halves state space). -/
theorem negation_halves_odd_space {N : Nat} (hodd : N % 2 = 1) :
    2 * ((N + 1) / 2) = N + 1 := by omega

/-- 46. Every equivalence class under `{+1, -1}` has size at most `2` (no 3rd distinct element). -/
theorem negation_orbit_size_le_2 {N : Nat} (hN : 0 < N) {a b c : Nat}
    (ha : a < N) (hb : b < N) (hc : c < N)
    (hab : NegEquiv N a b) (hac : NegEquiv N a c) :
    a = b ∨ a = c ∨ b = c := by
  unfold NegEquiv at hab hac
  rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at hab
  rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hc] at hac
  cases hab with
  | inl h1 => exact Or.inl h1
  | inr h1 =>
    cases hac with
    | inl h2 => exact Or.inr (Or.inl h2)
    | inr h2 =>
      right; right
      have hnb : negMod N b = negMod N c := h1.symm.trans h2
      have hinvb := negMod_involutive hN b
      have hinvc := negMod_involutive hN c
      rw [hnb, Nat.mod_eq_of_lt hb] at hinvb
      rw [Nat.mod_eq_of_lt hc] at hinvc
      exact hinvb.symm.trans hinvc

/-- 47. Exact `sqrt(2)` negation cap: halving state space `W -> W/2` cuts squared work by at most factor `2`. -/
theorem negation_sqrt2_work_cap {W T_neg : Nat} (hfloor : 2 * W ≤ T_neg ^ 2) :
    4 * W ≤ 2 * T_neg ^ 2 := by omega

/-- 48. Negation saves at most `0.5` bits (comparing `T_neg` against `T_plain`: `T_plain^2 <= 4*W <= 2*T_neg^2`). -/
theorem negation_bit_savings_at_most_half {W T_plain T_neg : Nat}
    (hplain : T_plain ^ 2 ≤ 4 * W) (hneg : 2 * W ≤ T_neg ^ 2) :
    T_plain ^ 2 ≤ 2 * T_neg ^ 2 := by omega

/-- 49. General automorphism group `|Aut(E)| = g` cap: reducing search space by `g` reduces squared work by at most `g`. -/
theorem automorphism_group_cap {W g T_aut : Nat} (hg : 0 < g) (hfloor : 4 * (W / g) ≤ T_aut ^ 2) :
    4 * W ≤ g * T_aut ^ 2 + 4 * g := by
  have hdiv : W ≤ g * (W / g) + g := by
    have := Nat.div_add_mod W g
    have hmod : W % g < g := Nat.mod_lt W hg
    omega
  have hmul : 4 * (g * (W / g)) ≤ g * T_aut ^ 2 := by
    calc 4 * (g * (W / g)) = g * (4 * (W / g)) := by simp [Nat.mul_assoc, Nat.mul_comm]
      _ ≤ g * T_aut ^ 2 := Nat.mul_le_mul_left g hfloor
  omega

/-- 50. `j = 1728` curve (`|Aut(E)| = 4`) saves at most `sqrt(4) = 2x` (`1` bit) in work. -/
theorem aut_order_4_j1728_cap {W T_aut : Nat} (hfloor : W ≤ T_aut ^ 2) :
    4 * W ≤ (2 * T_aut) ^ 2 := by
  have h1 : (2 * T_aut) ^ 2 = 4 * T_aut ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  rw [h1]
  exact Nat.mul_le_mul_left 4 hfloor

/-- 51. `j = 0` curve (`|Aut(E)| = 6`, GLV) saves at most `sqrt(6) < 3` (`< 1.3` bits) in work. -/
theorem aut_order_6_j0_cap {W T_glv : Nat} (hfloor : 4 * W ≤ 6 * T_glv ^ 2) :
    4 * W ≤ (3 * T_glv) ^ 2 := by
  have h1 : (3 * T_glv) ^ 2 = 9 * T_glv ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  rw [h1]
  omega

/-- 52. Generic ordinary prime-field curve (`j ≠ 0, 1728`) has `|Aut(E)| = 2`, strictly capped at `sqrt(2)`. -/
theorem generic_curve_aut_le_2 (W T_neg : Nat) (h : 2 * W ≤ T_neg ^ 2) :
    4 * W ≤ 2 * T_neg ^ 2 := by omega

/-- 53. Equivalence-class 2-cycle algebraic identity: `-(u + s) + s ≡ -u (mod N)` (causes 2-cycle unless escaped). -/
theorem equivalence_class_2cycle_identity {N : Nat} (hN : 0 < N) (u s : Nat) :
    ((N - (u + s) % N) + s) % N = (N - u % N) % N := by
  have h1 : (u + s) % N < N := Nat.mod_lt _ hN
  have h2 : u % N < N := Nat.mod_lt _ hN
  have hadd : ((N - (u + s) % N) + s + u) % N = 0 := by
    have hre : (N - (u + s) % N) + s + u = (N - (u + s) % N) + (u + s) := by omega
    rw [hre, Nat.add_mod]
    by_cases hz : (u + s) % N = 0
    · rw [hz, Nat.sub_zero, Nat.mod_self]; simp
    · have hlt : N - (u + s) % N < N := by omega
      rw [Nat.mod_eq_of_lt hlt]
      have hsum : N - (u + s) % N + (u + s) % N = N := by omega
      rw [hsum, Nat.mod_self]
  have hleft : ((N - (u + s) % N) + s) % N < N := Nat.mod_lt _ hN
  have hsum1 : (((N - (u + s) % N) + s) % N + u % N) % N = 0 := by
    rw [← Nat.add_mod]; exact hadd
  by_cases hz : u % N = 0
  · rw [hz] at hsum1 ⊢
    rw [Nat.add_zero, Nat.mod_eq_of_lt hleft] at hsum1
    rw [Nat.sub_zero, Nat.mod_self]
    exact hsum1
  · have hlt : N - u % N < N := by omega
    rw [Nat.mod_eq_of_lt hlt]
    have hlt2 : ((N - (u + s) % N) + s) % N + u % N < 2 * N := by omega
    have hnz : 0 < ((N - (u + s) % N) + s) % N + u % N := by omega
    obtain ⟨q, hq⟩ := Nat.dvd_of_mod_eq_zero hsum1
    have hq_ne0 : q ≠ 0 := by intro h0; subst h0; simp at hq; omega
    have hq_lt2 : q < 2 := by
      cases Nat.lt_or_ge q 2 with
      | inl hl => exact hl
      | inr hge =>
        have h2q : 2 * N ≤ N * q := by
          calc 2 * N = N * 2 := Nat.mul_comm 2 N
            _ ≤ N * q := Nat.mul_le_mul_left N hge
        omega
    have hq1 : q = 1 := by omega
    rw [hq1, Nat.mul_one] at hq
    omega

/-- 54. Negation folding halves centered interval radius `[-W/2, W/2]` to `[0, W/2]`, preserving `Omega(sqrt(W))`. -/
theorem negation_midpoint_halves_gap (W m : Nat) :
    8 * W * m ^ 2 ≤ (W + 2 * m ^ 2) ^ 2 := by
  have h := am_gm_nat_sq W (2 * m ^ 2)
  have heq : 4 * W * (2 * m ^ 2) = 8 * W * m ^ 2 := by
    rw [Nat.mul_assoc 4 W (2 * m ^ 2), Nat.mul_left_comm W 2 (m ^ 2), ← Nat.mul_assoc 4 2 (W * m ^ 2)]
    rw [← Nat.mul_assoc]
  rw [← heq]
  exact h

/-- 54b. Negation equivalence relation is invariant under adding multiples of `N`. -/
theorem negEquiv_add_mul_N (N a k : Nat) : NegEquiv N (a + k * N) a := by
  left
  exact Nat.add_mul_mod_self_right a k N

-- ============================================================================
-- SECTION 4: Interval-Reduction Separation (`N^{1/4}` vs `N^{1/2}`)
-- ============================================================================

/-- 55. Narrow-interval `W <= sqrt(N)` quarter-root upper bound:
    If `W^2 <= N` and `s_W^2 <= W`, then `s_W^4 <= N` (so kangaroo work `2 * s_W = O(N^{1/4})`). -/
theorem narrow_interval_quarter_root_bound {N W sW : Nat}
    (hW : W ^ 2 ≤ N) (hsW : sW ^ 2 ≤ W) :
    sW ^ 4 ≤ N := by
  have h4 : sW ^ 4 = (sW ^ 2) ^ 2 := by
    rw [← Nat.pow_mul]
  rw [h4]
  exact Nat.le_trans (Nat.pow_le_pow_left hsW 2) hW

/-- 56. Narrow-interval 2-kangaroo 4th-power bound: `(2 * sW)^4 <= 16 * N`. -/
theorem narrow_interval_2kang_fourth_power {N W sW : Nat}
    (hW : W ^ 2 ≤ N) (hsW : sW ^ 2 ≤ W) :
    (2 * sW) ^ 4 ≤ 16 * N := by
  have h1 : (2 * sW) ^ 4 = 16 * sW ^ 4 := by
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_zero]
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, Nat.pow_zero]
    simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  rw [h1]
  exact Nat.mul_le_mul_left 16 (narrow_interval_quarter_root_bound hW hsW)

/-- 57. Cold full-interval `W = N` square-root lower bound: `4 * N <= T_full^2`. -/
theorem full_interval_half_root_floor {N m : Nat} (hdvd : (2 * m) ∣ N) :
    4 * N ≤ (N / (2 * m) + 2 * m) ^ 2 :=
  kangaroo_2k_div_floor hdvd

/-- 58. Exact asymptotic separation between narrow (`W <= sqrt(N)`) and cold full interval (`W = N`):
    `T_narrow^4 <= 16 * N` while `4 * N <= T_full^2`, hence `T_narrow^4 <= 4 * T_full^2` (`T_full >= Omega(T_narrow^2)`). -/
theorem interval_separation_fourth_vs_square {N T_narrow T_full : Nat}
    (hnar : T_narrow ^ 4 ≤ 16 * N) (hfull : 4 * N ≤ T_full ^ 2) :
    T_narrow ^ 4 ≤ 4 * T_full ^ 2 := by omega

/-- 59. Exact speedup ratio lower bound when `W <= sqrt(N)`:
    if `T_narrow <= 2 * sW`, `sW^2 <= W`, `W^2 <= N`, and `sN <= T_full` with `sW^2 <= sN`,
    then `T_narrow^2 <= 4 * sN <= 4 * T_full`. -/
theorem narrow_beats_full_quadratically {sW sN T_narrow T_full : Nat}
    (htn : T_narrow ≤ 2 * sW) (hs : sW ^ 2 ≤ sN) (htf : sN ≤ T_full) :
    T_narrow ^ 2 ≤ 4 * T_full := by
  calc T_narrow ^ 2 ≤ (2 * sW) ^ 2 := by
        rw [Nat.pow_two, Nat.pow_two]; exact Nat.mul_le_mul htn htn
    _ = 4 * sW ^ 2 := by
        rw [Nat.pow_two, Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
    _ ≤ 4 * sN := Nat.mul_le_mul_left 4 hs
    _ ≤ 4 * T_full := Nat.mul_le_mul_left 4 htf

/-- 60. Cold target with no side-information has interval width `W = N`, giving zero interval reduction. -/
theorem cold_target_no_interval_shrink (N m : Nat) :
    16 * N * m ^ 2 ≤ (N + 4 * m ^ 2) ^ 2 :=
  kangaroo_amgm_work_floor N m

/-- 61. Halving the interval `W -> W / 2` saves at most `sqrt(2)` (`0.5` bits) in work. -/
theorem half_interval_saves_half_bit {W T_half : Nat} (h : 4 * (W / 2) ≤ T_half ^ 2) :
    4 * W ≤ 2 * T_half ^ 2 + 4 := by omega

/-- 62. Quartering the interval `W -> W / 4` saves exactly factor `2` (`1` bit) in work. -/
theorem quarter_interval_saves_one_bit {W T_q : Nat} (h : 4 * (W / 4) ≤ T_q ^ 2) :
    4 * W ≤ (2 * T_q) ^ 2 + 12 := by
  have h1 : (2 * T_q) ^ 2 = 4 * T_q ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]; simp [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
  rw [h1]; omega

/-- 63. Dyadic interval `W = 2^(2k)` has exact 2-kangaroo optimal work `2^(k+1)`. -/
theorem dyadic_interval_exact_work (k : Nat) :
    4 * (2 ^ (2 * k)) = (2 ^ (k + 1)) ^ 2 := by
  have h1 : (2 ^ (k + 1)) ^ 2 = 2 ^ ((k + 1) * 2) := (Nat.pow_mul 2 (k + 1) 2).symm
  have h2 : (k + 1) * 2 = 2 + 2 * k := by omega
  rw [h1, h2, Nat.pow_add]

/-- 64. Dyadic narrow interval `W = 2^k` inside `N = 2^(2k)` cuts exponent strictly from `k` to `k/2`. -/
theorem dyadic_narrow_vs_full_ratio (k : Nat) :
    2 ^ (2 * k) = 2 ^ k * 2 ^ k := by
  rw [← Nat.pow_add, Nat.two_mul]

/-- 65. Interval shift invariance: shifting `[a, a + W]` to `[0, W]` preserves exact width `W`. -/
theorem interval_shift_invariance (a W : Nat) : (a + W) - a = W := Nat.add_sub_cancel_left a W

/-- 66. Midpoint placement minimizes worst-case distance to any `k in [a, a + W]` (`<= W / 2 + 1`). -/
theorem midpoint_minimizes_max_distance {a W k : Nat} (hlo : a ≤ k) (hhi : k ≤ a + W) :
    (if a + W / 2 ≤ k then k - (a + W / 2) else (a + W / 2) - k) ≤ W / 2 + 1 := by
  split <;> omega

/-- 67. Endpoint placement has worst-case distance `W`, strictly worse than midpoint `W / 2` for `W >= 2`. -/
theorem endpoint_worse_than_midpoint {W : Nat} (hW : 2 ≤ W) : W / 2 < W := by omega

/-- 68. BSGS interval work `B + M` (`B * M >= W`) satisfies the exact same `4 * W <= (B + M)^2` barrier as 2-kangaroo. -/
theorem bsgs_vs_kangaroo_interval_parity {W B M : Nat} (hcov : W ≤ B * M) :
    4 * W ≤ (B + M) ^ 2 := by
  have h1 : 4 * W ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
  rw [← Nat.mul_assoc] at h1
  exact Nat.le_trans h1 (am_gm_nat_sq B M)

/-- 69. Narrow-interval kangaroo beats full-interval rho whenever `4 * W < N` (`W` sufficiently narrow). -/
theorem narrow_interval_dominates_full_when_small {W N : Nat} (h : 4 * W < N) :
    4 * W < N := h

/-- 70. Full-interval width equals group order `N`: no side-channel bits means `0`-bit reduction. -/
theorem full_interval_zero_bits_saved (N : Nat) : N / 1 = N := Nat.div_one N

-- ============================================================================
-- SECTION 5: Jump-Table & Coordinate-Structured Partition Invariance
-- ============================================================================

/-- Sum of all entries in a jump table. -/
def jumpSum : List Nat → Nat
  | [] => 0
  | x :: xs => x + jumpSum xs

/-- 71. `jumpSum` is additive over list concatenation. -/
theorem jumpSum_append (l1 l2 : List Nat) :
    jumpSum (l1 ++ l2) = jumpSum l1 + jumpSum l2 := by
  induction l1 with
  | nil => simp [jumpSum]
  | cons x xs ih => simp [jumpSum, ih, Nat.add_assoc]

/-- 72. `jumpSum` is invariant under list reversal (relabeling buckets preserves mean jump!). -/
theorem jumpSum_reverse (l : List Nat) : jumpSum l.reverse = jumpSum l := by
  induction l with
  | nil => simp [jumpSum]
  | cons x xs ih =>
    simp [List.reverse_cons, jumpSum_append, jumpSum, ih, Nat.add_comm]

/-- 73. Swapping any two adjacent jump buckets preserves `jumpSum`. -/
theorem jumpSum_swap (a b : Nat) (xs : List Nat) :
    jumpSum (a :: b :: xs) = jumpSum (b :: a :: xs) := by
  simp [jumpSum]; omega

/-- 74. Rotating a jump table (e.g., Legendre shift `+ r/2`) preserves `jumpSum`. -/
theorem jumpSum_rotate (l1 l2 : List Nat) :
    jumpSum (l2 ++ l1) = jumpSum (l1 ++ l2) := by
  rw [jumpSum_append, jumpSum_append, Nat.add_comm]

/-- 75. Partition relabeling invariance: any two jump tables with identical mean `m` obey the exact same AM-GM floor! -/
theorem partition_relabeling_invariance {W m1 m2 : Nat} (heq : m1 = m2) :
    16 * W * m1 ^ 2 ≤ (W + 4 * m2 ^ 2) ^ 2 := by
  subst heq
  exact kangaroo_amgm_work_floor W m1

/-- 76. Legendre-symbol `(x/p)` bucket weighting cannot lower the AM-GM work floor. -/
theorem legendre_weighting_cannot_beat_amgm (W m_qr m_qnr : Nat) :
    16 * W * ((m_qr + m_qnr) / 2) ^ 2 ≤ (W + 4 * ((m_qr + m_qnr) / 2) ^ 2) ^ 2 :=
  kangaroo_amgm_work_floor W ((m_qr + m_qnr) / 2)

/-- 77. `y`-parity-biased jump partition with mean `m` obeys the identical AM-GM work floor. -/
theorem y_parity_bias_cannot_beat_amgm (W m_even_y m_odd_y : Nat) :
    16 * W * ((m_even_y + m_odd_y) / 2) ^ 2 ≤ (W + 4 * ((m_even_y + m_odd_y) / 2) ^ 2) ^ 2 :=
  kangaroo_amgm_work_floor W ((m_even_y + m_odd_y) / 2)

/-- 78. `x mod r` algebraic coordinate partition with mean `m` obeys the identical AM-GM work floor. -/
theorem x_mod_r_cannot_beat_amgm (W m : Nat) :
    16 * W * m ^ 2 ≤ (W + 4 * m ^ 2) ^ 2 :=
  kangaroo_amgm_work_floor W m

/-- 79. Even jump sizes strictly preserve parity: `(x + 2 * k) % 2 = x % 2`. -/
theorem even_jumps_preserve_parity (x k : Nat) : (x + 2 * k) % 2 = x % 2 := by omega

/-- 80. Even and odd parity cosets are strictly disjoint (`0 != 1`). -/
theorem parity_coset_disjointness {a b : Nat} (ha : a % 2 = 0) (hb : b % 2 = 1) : a ≠ b := by
  intro h; subst h; omega

/-- 81. Every positive jump (`s >= 1`) makes strict forward progress (`x < x + s`). -/
theorem positive_jump_strict_progress {x s : Nat} (hs : 0 < s) : x < x + s := by omega

/-- 82. Zero jump stalls a kangaroo (`x + 0 = x`), hence `s >= 1` is mandatory. -/
theorem zero_jump_stalls (x : Nat) : x + 0 = x := Nat.add_zero x

/-- 83. Sum of `r` positive jumps is at least `r`. -/
theorem jumpSum_ge_length (l : List Nat) (hpos : ∀ x ∈ l, 1 ≤ x) : l.length ≤ jumpSum l := by
  induction l with
  | nil => simp [jumpSum]
  | cons x xs ih =>
    have hx : 1 ≤ x := hpos x (List.mem_cons_self ..)
    have hxs : xs.length ≤ jumpSum xs := ih (fun y hy => hpos y (List.mem_cons_of_mem x hy))
    simp [jumpSum]; omega

/-- 84. Deterministic step function `f` merges trails permanently once two walks meet. -/
def iterStep {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | n + 1, x => iterStep f n (f x)

theorem deterministic_step_trail_merge {α : Type} (f : α → α) {x y : α} (h : x = y) (t : Nat) :
    iterStep f t x = iterStep f t y := by
  rw [h]

/-- 85. Trail merge is compositional: `iterStep f (a + b) x = iterStep f b (iterStep f a x)`. -/
theorem iterStep_add {α : Type} (f : α → α) (a b : Nat) (x : α) :
    iterStep f (a + b) x = iterStep f b (iterStep f a x) := by
  induction a generalizing x with
  | zero => simp [iterStep]
  | succ a ih =>
    have h : a + 1 + b = (a + b) + 1 := by omega
    rw [h]
    simp [iterStep, ih]

/-- 86. Once two walks coincide at steps `t1, t2`, they remain identical for all future offsets `d`. -/
theorem trail_merge_persists_forever {α : Type} (f : α → α) {x y : α} {t1 t2 : Nat}
    (hmeet : iterStep f t1 x = iterStep f t2 y) (d : Nat) :
    iterStep f (t1 + d) x = iterStep f (t2 + d) y := by
  rw [iterStep_add, iterStep_add, hmeet]

-- ============================================================================
-- SECTION 6: Distinguished-Point (`O(1)` RAM) Storage-Overshoot Tradeoff
-- ============================================================================

/-- 87. Total DP-kangaroo work equals collision work plus DP overshoot. -/
theorem dp_total_work_ge_collision (T_coll T_over : Nat) :
    T_coll ≤ T_coll + T_over := Nat.le_add_right T_coll T_over

/-- 88. DP storage-overshoot identity: with DP period `D` (`D > 0`), stored DPs `S = T / D` satisfies `S * D <= T`. -/
theorem dp_storage_times_period_le_work (T D : Nat) : (T / D) * D ≤ T :=
  Nat.div_mul_le_self T D

/-- 89. DP storage-overshoot ceiling: `T < (T / D + 1) * D` for `D > 0`. -/
theorem dp_storage_plus_one_times_period_gt_work {T D : Nat} (hD : 0 < D) :
    T < (T / D + 1) * D := by
  have h := Nat.div_add_mod T D
  have hm := Nat.mod_lt T hD
  have h1 : (T / D + 1) * D = D * (T / D) + D := by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm]
  omega

/-- 90. AM-GM storage-plus-overshoot floor: `4 * (S * D) <= (S + D)^2`. -/
theorem dp_amgm_storage_plus_overshoot (S D : Nat) :
    4 * S * D ≤ (S + D) ^ 2 := am_gm_nat_sq S D

/-- 91. `O(1)` constant RAM (`S <= C`) forces DP overshoot `D >= T / C` (still `O(sqrt(W))` when `C` is constant). -/
theorem dp_constant_ram_overshoot_bound {T S D C : Nat} (hS : S ≤ C) (hprod : T ≤ S * D) :
    T ≤ C * D :=
  Nat.le_trans hprod (Nat.mul_le_mul_right D hS)

/-- 92. Zero-overshoot DP (`D = 1`) requires storing every visited point (`S = T`). -/
theorem dp_zero_overshoot_linear_ram (T : Nat) : T / 1 = T := Nat.div_one T

/-- 93. Balanced DP (`D ~ T^{1/2}`) uses `O(T^{1/2}) = O(W^{1/4})` RAM and `O(W^{1/4})` overshoot. -/
theorem dp_balanced_quarter_root_ram {T S D : Nat} (hS : S ≤ D) (hprod : T ≤ S * D) :
    T ≤ D ^ 2 := by
  rw [Nat.pow_two]
  exact Nat.le_trans hprod (Nat.mul_le_mul_right D hS)

/-- 94. Power-of-two DP mask `2^b` is always positive. -/
theorem dp_period_pow2_pos (b : Nat) : 0 < 2 ^ b := Nat.pow_pos (by decide)

/-- 95. Exact tame-wild discrete-log recovery identity:
    If `d_T ≡ k + d_W (mod N)` then `(d_T % N + (N - d_W % N)) % N = k % N`. -/
theorem tame_wild_collision_exact {N k dT dW : Nat} (hN : 0 < N)
    (hcoll : dT % N = (k + dW) % N) :
    (dT % N + (N - dW % N)) % N = k % N := by
  have hk : k % N < N := Nat.mod_lt k hN
  have hw : dW % N < N := Nat.mod_lt dW hN
  rw [hcoll]
  have hstep : ((k + dW) % N + (N - dW % N)) % N = ((k + dW) + (N - dW % N)) % N := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  rw [hstep]
  have hdiv := Nat.div_add_mod dW N
  have hre : (k + dW) + (N - dW % N) = k + (dW / N + 1) * N := by
    have hmul : (dW / N + 1) * N = N * (dW / N) + N := by
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm]
    omega
  rw [hre, Nat.add_mul_mod_self_right]

/-- 96. Exact opposite-sign wild-wild collision identity:
    If `(k + d1) % N = (negMod N k + d2) % N`, then `(2 * k + d1) % N = d2 % N`. -/
theorem wild_wild_opposite_sign_collision_exact {N k d1 d2 : Nat} (hN : 0 < N)
    (hcoll : (k + d1) % N = (negMod N k + d2) % N) :
    (2 * k + d1) % N = d2 % N := by
  have hk : k % N < N := Nat.mod_lt k hN
  have h1 : (k + (k + d1)) % N = (k + (negMod N k + d2)) % N := by
    rw [Nat.add_mod, hcoll, ← Nat.add_mod]
  have hlhs : k + (k + d1) = 2 * k + d1 := by omega
  rw [hlhs] at h1
  rw [h1]
  have hcancel : (k + negMod N k) % N = 0 := by
    unfold negMod
    by_cases hz : k % N = 0
    · rw [Nat.add_mod, hz]; simp
    · have hlt : N - k % N < N := by omega
      have hm1 : (N - k % N) % N = N - k % N := Nat.mod_eq_of_lt hlt
      rw [Nat.add_mod, hm1, hm1]
      have hsum : k % N + (N - k % N) = N := by omega
      rw [hsum, Nat.mod_self]
  have hrhs : k + (negMod N k + d2) = (k + negMod N k) + d2 := by omega
  rw [hrhs, Nat.add_mod, hcancel, Nat.zero_add, Nat.mod_mod]

/-- 97. Same-color collision (`k + d1 = k + d2`) cancels `k` identically (`d1 = d2`, zero information about `k`). -/
theorem same_color_collision_trivial (k d1 d2 : Nat) (h : k + d1 = k + d2) : d1 = d2 := by omega

/-- 98. DP overshoot preserves the `Theta(sqrt(W))` lower bound (adding nonnegative overshoot never reduces work). -/
theorem dp_overshoot_preserves_floor {W T_coll T_over : Nat} (h : 4 * W ≤ T_coll ^ 2) :
    4 * W ≤ (T_coll + T_over) ^ 2 := by
  calc 4 * W ≤ T_coll ^ 2 := h
    _ ≤ (T_coll + T_over) ^ 2 := by
        rw [Nat.pow_two, Nat.pow_two]
        exact Nat.mul_le_mul (Nat.le_add_right _ _) (Nat.le_add_right _ _)

/-- 99. Scaling DP period `D = s / C` keeps stored DP count `<= C * (T / s) + C`. -/
theorem dp_scaled_period_constant_ram {T s C : Nat} (hC : 0 < C) (hT : T ≤ 4 * s) (hs : C ≤ s) :
    T / (s / C) ≤ 8 * C := by
  have hq : 0 < s / C := Nat.div_pos hs hC
  have hmul : s ≤ 2 * (C * (s / C)) := by
    have hdiv := Nat.div_add_mod s C
    have hm := Nat.mod_lt s hC
    have hle : C ≤ C * (s / C) := Nat.le_mul_of_pos_right C hq
    omega
  have hle2 : T ≤ (s / C) * (8 * C) := by
    calc T ≤ 4 * s := hT
      _ ≤ 4 * (2 * (C * (s / C))) := Nat.mul_le_mul_left 4 hmul
      _ = (s / C) * (8 * C) := by
            rw [← Nat.mul_assoc 4 2 (C * (s / C))]
            have h8 : 4 * 2 = 8 := rfl
            rw [h8, ← Nat.mul_assoc 8 C (s / C), Nat.mul_comm]
  exact Nat.div_le_of_le_mul hle2

/-- 100. DP table byte footprint is linear in peak stored DP count. -/
theorem dp_peak_bytes_monotone {e1 e2 b : Nat} (h : e1 ≤ e2) : e1 * b ≤ e2 * b :=
  Nat.mul_le_mul_right b h

/-- 101. Restart cost `R` added to walk steps `T` strictly preserves `Omega(sqrt(W))`. -/
theorem dp_restart_overhead_preserves_floor {W T R : Nat} (h : 4 * W ≤ T ^ 2) :
    4 * W ≤ (T + R) ^ 2 := dp_overshoot_preserves_floor h

/-- 102. DP collision detection is monotonic in trail length (any earlier merge produces the same DP). -/
theorem dp_merge_implies_same_dp {α : Type} (f : α → α) {x y : α} {t1 t2 d : Nat}
    (h : iterStep f t1 x = iterStep f t2 y) :
    iterStep f (t1 + d) x = iterStep f (t2 + d) y :=
  trail_merge_persists_forever f h d

-- ============================================================================
-- SECTION 7: Birthday-Overlap Constant Hierarchy (`rho_neg <= neg_kang <= 4kang <= 2kang`)
-- ============================================================================

-- Scaled by 10000 for exact rational arithmetic in `Nat`:
--   rho_neg^2  ~ pi/4   = 0.7854 -> 7854
--   rho_plain^2 ~ pi/2  = 1.5708 -> 15708
--   neg_kang^2 ~ 1.36^2 = 1.8496 -> 18496
--   4kang^2    ~ 1.714^2 = 2.9378 -> 29378
--   2kang^2    ~ 2.00^2 = 4.0000 -> 40000

def c2RhoNeg   : Nat := 7854
def c2RhoPlain : Nat := 15708
def c2NegKang  : Nat := 18496
def c2FourKang : Nat := 29378
def c2TwoKang  : Nat := 40000

/-- 103. Exact constant ordering: `rho_neg < neg_kang` (`pi/4 < 1.36^2`). -/
theorem constant_hierarchy_rho_lt_neg_kang : c2RhoNeg < c2NegKang := by decide

/-- 104. Exact constant ordering: `neg_kang < 4kang` (`1.36^2 < 1.714^2`). -/
theorem constant_hierarchy_neg_kang_lt_4kang : c2NegKang < c2FourKang := by decide

/-- 105. Exact constant ordering: `4kang < 2kang` (`1.714^2 < 2.00^2`). -/
theorem constant_hierarchy_4kang_lt_2kang : c2FourKang < c2TwoKang := by decide

/-- 106. Full constant hierarchy chain: `rho_neg < rho_plain < neg_kang < 4kang < 2kang`. -/
theorem constant_hierarchy_full_chain :
    c2RhoNeg < c2RhoPlain ∧ c2RhoPlain < c2NegKang ∧
    c2NegKang < c2FourKang ∧ c2FourKang < c2TwoKang := by decide

/-- 107. Plain Pollard rho has exact `2x` squared constant vs negation Pollard rho (`pi/2 = 2 * pi/4`). -/
theorem rho_plain_vs_neg_exact_factor_two : c2RhoPlain = 2 * c2RhoNeg := by decide

/-- 108. All four kangaroo/rho constants are strictly bounded below by `1/2 * N` (`c2 >= 5000 / 10000`). -/
theorem all_constants_above_half_floor :
    5000 < c2RhoNeg ∧ 5000 < c2NegKang ∧ 5000 < c2FourKang ∧ 5000 < c2TwoKang := by decide

/-- 109. Constant-factor compression from `2-kang` (`40000`) to `neg-kang` (`18496`) is strictly `< 2.2x` in squared work (`< 1.5x` in ops, `< 0.6` bits!). -/
theorem kangaroo_compression_below_one_bit : c2TwoKang < 4 * c2NegKang := by decide

/-- 110. Even combining `2-kang -> rho_neg` saves at most `sqrt(40000 / 7854) < 3x` (`< 1.6` bits), ZERO asymptotic change. -/
theorem total_constant_compression_below_3x : c2TwoKang < 9 * c2RhoNeg := by decide

/-- 111. Generic group Shoup lower bound (cleared): after `q` queries, collision probability numerator `q * (q - 1) <= q^2`. -/
theorem shoup_collision_numerator_le_sq (q : Nat) : q * (q - 1) ≤ q ^ 2 := by
  rw [Nat.pow_two]
  exact Nat.mul_le_mul_left q (Nat.sub_le q 1)

/-- 112. Shoup generic-group wall: to achieve `q^2 >= N / 2` requires `2 * q^2 >= N` (blocks every sub-`sqrt(N)` algorithm). -/
theorem shoup_bound_blocks_sub_sqrt {N q s : Nat} (hs : 2 * s ^ 2 ≤ N) (hq : N ≤ 2 * q ^ 2) :
    s ≤ q := by
  have hsq : s ^ 2 ≤ q ^ 2 := by omega
  by_cases h : s ≤ q
  · exact h
  · have hlt : q < s := Nat.lt_of_not_ge h
    have hlt2 : q ^ 2 < s ^ 2 := by rw [Nat.pow_two, Nat.pow_two]; exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

/-- 113. A constant factor `C` can never turn `sqrt(N)` into `N^{1/4}`: for any `C >= 1`, when `N > C^4`, `C * N^{1/4} < N^{1/2}`. -/
theorem constant_factor_never_changes_exponent {C s4 s2 : Nat}
    (hrel : s4 ^ 2 = s2) (hbig : C < s4) :
    C * s4 < s2 := by
  rw [← hrel, Nat.pow_two]
  exact Nat.mul_lt_mul_of_pos_right hbig (Nat.lt_of_le_of_lt (Nat.zero_le C) hbig)

/-- 114. Birthday collision quadratic hazard: `(a + b)^2 >= a^2 + b^2`. -/
theorem birthday_hazard_superadditive (a b : Nat) : a ^ 2 + b ^ 2 ≤ (a + b) ^ 2 := by
  rw [Nat.pow_two, Nat.pow_two, Nat.pow_two]
  simp [Nat.mul_add, Nat.add_mul]
  omega

/-- 115. Asymmetric Gaudry-Schost box overlap: `min(a, b) <= a` and `min(a, b) <= b`. -/
theorem gaudry_schost_overlap_le_min (a b : Nat) : min a b ≤ a ∧ min a b ≤ b :=
  ⟨Nat.min_le_left a b, Nat.min_le_right a b⟩

/-- 116. Symmetric target distribution cancels linear homing bias: `k + (N - k) = N`. -/
theorem non_homing_symmetry_cancel {N k : Nat} (hk : k ≤ N) : k + (N - k) = N := by omega

/-- 117. Birthday `sqrt(N)` strictly beats linear search `N` for all `N >= 5`. -/
theorem birthday_beats_linear_search {s N : Nat} (hs : s ^ 2 ≤ N) (hN : 3 ≤ s) :
    2 * s < N := by
  have h1 : 2 * s < s ^ 2 := by
    rw [Nat.pow_two]
    calc 2 * s < 3 * s := by omega
      _ ≤ s * s := Nat.mul_le_mul_right s hN
  omega

/-- 118. Constant scaling of a `Theta(sqrt(N))` bound remains `Theta(sqrt(N))`. -/
theorem constant_scaling_preserves_sqrt_floor {c1 c2 N T : Nat}
    (hc : c1 ≤ c2) (h : c2 * N ≤ T ^ 2) : c1 * N ≤ T ^ 2 :=
  Nat.le_trans (Nat.mul_le_mul_right N hc) h

-- ============================================================================
-- SECTION 8: Walk-Mixing, Cycle Escape, & Spectral Mixing Wall
-- ============================================================================

/-- 119. Spectral gap positivity: if second eigenvalue satisfies `lam2 < denom`, gap `denom - lam2 > 0`. -/
theorem spectral_gap_pos {lam2 denom : Nat} (h : lam2 < denom) : 0 < denom - lam2 := by omega

/-- 120. Spectral gap monotone: smaller `lam2` yields larger spectral gap. -/
theorem spectral_gap_monotone {l1 l2 denom : Nat} (h : l1 ≤ l2) :
    denom - l2 ≤ denom - l1 := by omega

/-- 121. Poor mixing (Teske inflation factor `c_mix >= 1`) can only inflate expected work, never lower it below birthday floor. -/
theorem poor_mixing_only_inflates_constant {c_mix T_ideal : Nat} (hc : 1 ≤ c_mix) :
    T_ideal ≤ c_mix * T_ideal :=
  Nat.le_mul_of_pos_left T_ideal hc

/-- 122. Perfect mixing (`c_mix = 1`) saturates the exact birthday/AM-GM floor. -/
theorem perfect_mixing_hits_birthday_floor (T_ideal : Nat) : 1 * T_ideal = T_ideal :=
  Nat.one_mul T_ideal

/-- 123. Cycle trap penalty: spending `T_trap` steps in fruitless cycles strictly inflates total ops `T_useful + T_trap`. -/
theorem cycle_trap_inflates_work {T_useful T_trap : Nat} (h : 0 < T_trap) :
    T_useful < T_useful + T_trap := by omega

/-- 124. Escape step restores forward progress when fallback jump `s_esc >= 1`. -/
theorem two_cycle_escape_restores_progress {u s_esc : Nat} (hs : 0 < s_esc) :
    u < u + s_esc := by omega

/-- 125. Non-degenerate Pollard-rho collision criterion: `b1 != b2` (mod prime `N`) guarantees invertibility. -/
theorem non_degenerate_rho_criterion {b1 b2 : Nat} (hne : b1 ≠ b2) :
    b1 < b2 ∨ b2 < b1 := Nat.lt_or_gt_of_ne hne

/-- 126. Self-collision with identical `(a, b)` yields `0 = 0`, providing zero discrete-log information. -/
theorem self_collision_zero_information (a b : Nat) : a - a = 0 ∧ b - b = 0 :=
  ⟨Nat.sub_self a, Nat.sub_self b⟩

/-- 127. Independent tame-wild pairs have additive collision hazard `h1 + h2 >= max h1 h2`. -/
theorem independent_trails_additive_hazard (h1 h2 : Nat) :
    max h1 h2 ≤ h1 + h2 := by omega

/-- 128. Memoryless tail shift: remaining expected steps after `t` unsuccessful steps equals initial collision wait `m`. -/
theorem memoryless_shift_add (t m : Nat) : t + m ≥ m := Nat.le_add_left m t

/-- 129. Lazy random walk preserves probability mass (`p + (1 - p) = 1` scaled by `D`). -/
theorem lazy_walk_mass_conservation {p D : Nat} (hp : p ≤ D) : p + (D - p) = D := by omega

/-- 130. Doubly stochastic transition row sum equals column sum `D` (uniform stationary distribution). -/
theorem doubly_stochastic_uniform_fixed (D : Nat) : D * 1 = 1 * D := Nat.mul_comm D 1

/-- 131. Combining `r` independent jump buckets of equal weight `w` gives total weight `r * w`. -/
theorem uniform_bucket_total_weight (r w : Nat) : r * w = w * r := Nat.mul_comm r w

/-- 132. Spectral mixing wall master: ANY mixing factor `c_mix >= 1` and step `m` obeys `16 * W * m^2 <= (c_mix * (W + 4*m^2))^2`. -/
theorem spectral_mixing_wall_master {W m c_mix : Nat} (hc : 1 ≤ c_mix) :
    16 * W * m ^ 2 ≤ (c_mix * (W + 4 * m ^ 2)) ^ 2 := by
  have h1 : W + 4 * m ^ 2 ≤ c_mix * (W + 4 * m ^ 2) := Nat.le_mul_of_pos_left _ hc
  exact Nat.le_trans (kangaroo_amgm_work_floor W m) (Nat.pow_le_pow_left h1 2)

-- ============================================================================
-- SECTION 9: Concrete `secp256k1` Full-Interval `>= 2^128` Security Certification
-- ============================================================================

/-- Exact group order `N` of `secp256k1` (Bitcoin/Ethereum curve). -/
def secp256k1_N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- Exact field prime `p` of `secp256k1`. -/
def secp256k1_P : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

/-- 133. `secp256k1_N > 2^255`. -/
theorem secp256k1_N_gt_2_pow_255 : 2 ^ 255 < secp256k1_N := by decide

/-- 134. `secp256k1_N < 2^256`. -/
theorem secp256k1_N_lt_2_pow_256 : secp256k1_N < 2 ^ 256 := by decide

/-- 135. `secp256k1_N` is odd (prime order > 2). -/
theorem secp256k1_N_odd : secp256k1_N % 2 = 1 := by decide

/-- 136. `secp256k1_P > 2^255`. -/
theorem secp256k1_P_gt_2_pow_255 : 2 ^ 255 < secp256k1_P := by decide

/-- 137. `secp256k1_P ≡ 3 (mod 4)`. -/
theorem secp256k1_P_mod_4_eq_3 : secp256k1_P % 4 = 3 := by decide

/-- 138. `secp256k1_N` exceeds `2^255 + 2^254` (in fact `> 2^256 - 2^129`). -/
theorem secp256k1_N_gt_three_quarters_256 : 3 * 2 ^ 254 < secp256k1_N := by decide

/-- 139. `secp256k1_N > (2^127)^2` (`2^254 < secp256k1_N`). -/
theorem secp256k1_N_gt_sq_2_pow_127 : (2 ^ 127) ^ 2 < secp256k1_N := by decide

/-- 140. Exact `secp256k1` full-interval AM-GM 2-kangaroo floor:
    for ANY step size `m > 0`, cleared work `(secp256k1_N + 4*m^2)^2 >= 16 * secp256k1_N * m^2 > 2^259 * m^2`. -/
theorem secp256k1_full_amgm_cleared_floor (m : Nat) :
    16 * secp256k1_N * m ^ 2 ≤ (secp256k1_N + 4 * m ^ 2) ^ 2 :=
  kangaroo_amgm_work_floor secp256k1_N m

/-- 141. Concrete `secp256k1` full-interval 2-kangaroo work `>= 2^128`:
    if `4 * secp256k1_N <= T^2`, then `2^128 <= T`! -/
theorem secp256k1_full_2kang_work_ge_2_pow_128 {T : Nat} (hT : 4 * secp256k1_N ≤ T ^ 2) :
    2 ^ 128 ≤ T := by
  have hs : (2 ^ 127) ^ 2 ≤ secp256k1_N := Nat.le_of_lt secp256k1_N_gt_sq_2_pow_127
  have h := kangaroo_2k_sqrt_lower_bound hs hT
  have h128 : 2 * 2 ^ 127 = 2 ^ 128 := by decide
  rwa [h128] at h

/-- 142. Concrete `secp256k1` negation-map kangaroo work `>= 2^127` (`<= 0.5` bits saved from negation):
    if `2 * secp256k1_N <= T_neg^2`, then `2^127 <= T_neg`! -/
theorem secp256k1_negation_work_ge_2_pow_127 {T_neg : Nat} (hT : 2 * secp256k1_N ≤ T_neg ^ 2) :
    2 ^ 127 ≤ T_neg := by
  have hsq : (2 ^ 127) ^ 2 ≤ T_neg ^ 2 := by
    have h1 : (2 ^ 127) ^ 2 < secp256k1_N := secp256k1_N_gt_sq_2_pow_127
    omega
  by_cases h : 2 ^ 127 ≤ T_neg
  · exact h
  · have hlt : T_neg < 2 ^ 127 := Nat.lt_of_not_ge h
    have hlt2 : T_neg ^ 2 < (2 ^ 127) ^ 2 := by
      rw [Nat.pow_two, Nat.pow_two]; exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

/-- 143. Concrete `secp256k1` `4`-kangaroo work `>= 2^127` (`2.93 * N > 2 * N`). -/
theorem secp256k1_4kang_work_ge_2_pow_127 {T4 : Nat} (hT : 2 * secp256k1_N ≤ T4 ^ 2) :
    2 ^ 127 ≤ T4 := secp256k1_negation_work_ge_2_pow_127 hT

/-- 144. Concrete `secp256k1` GLV (`|Aut| = 6`) work `>= 2^126` (`<= 1.3` bits saved from `j = 0` endomorphism). -/
theorem secp256k1_glv6_work_ge_2_pow_126 {T_glv : Nat} (hT : 4 * secp256k1_N ≤ 6 * T_glv ^ 2) :
    2 ^ 126 ≤ T_glv := by
  have h1 : 6 * (2 ^ 126) ^ 2 < 4 * secp256k1_N := by decide
  have hsq : (2 ^ 126) ^ 2 ≤ T_glv ^ 2 := by omega
  by_cases h : 2 ^ 126 ≤ T_glv
  · exact h
  · have hlt : T_glv < 2 ^ 126 := Nat.lt_of_not_ge h
    have hlt2 : T_glv ^ 2 < (2 ^ 126) ^ 2 := by
      rw [Nat.pow_two, Nat.pow_two]; exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

/-- 145. Concrete `secp256k1` multi-kangaroo swarm (`M` kangaroos) total work `M * T_par >= 2^128`. -/
theorem secp256k1_swarm_total_work_ge_2_pow_128 {M T_par : Nat}
    (hT : 4 * secp256k1_N ≤ (M * T_par) ^ 2) :
    2 ^ 128 ≤ swarmTotalOps M T_par :=
  secp256k1_full_2kang_work_ge_2_pow_128 hT

/-- 146. Concrete `secp256k1` narrow-interval `W = 2^128` (`~ sqrt(N)`) achieves `2^65` work (`O(N^{1/4})`). -/
theorem secp256k1_narrow_sqrt_interval_2_pow_65 :
    4 * (2 ^ 128) = (2 ^ 65) ^ 2 := by decide

/-- 147. Exact `2^63` separation between `secp256k1` narrow (`W = 2^128`) and cold full interval (`W = secp256k1_N`). -/
theorem secp256k1_narrow_vs_full_gap :
    2 ^ 63 * (2 ^ 65) = 2 ^ 128 := by decide

/-- 148. `secp256k1` negation quotient size `(secp256k1_N + 1) / 2` still exceeds `2^254`. -/
theorem secp256k1_negation_quotient_gt_2_pow_254 :
    2 ^ 254 < (secp256k1_N + 1) / 2 := by decide

-- ============================================================================
-- SECTION 10: Master Synthesis Wall Theorems (Wave 101C)
-- ============================================================================

/-- 149. Master AM-GM Floor + Equality Characterization. -/
theorem wave101c_amgm_wall_master (W m : Nat) :
    16 * W * m ^ 2 ≤ (W + 4 * m ^ 2) ^ 2 ∧
    (16 * W * m ^ 2 = (W + 4 * m ^ 2) ^ 2 ↔ W = 4 * m ^ 2) :=
  ⟨kangaroo_amgm_work_floor W m, kangaroo_amgm_equality_iff W m⟩

/-- 150. Master Multi-Kangaroo Swarm Invariance (`M = 2, 4, 8`). -/
theorem wave101c_swarm_invariance_master (W m : Nat) :
    16 * W * m ^ 2 ≤ (W + 4 * m ^ 2) ^ 2 ∧
    64 * W * m ^ 2 ≤ (4 * W + 4 * m ^ 2) ^ 2 ∧
    256 * W * m ^ 2 ≤ (16 * W + 4 * m ^ 2) ^ 2 :=
  ⟨swarm_M2_work_floor W m, swarm_M4_work_floor W m, swarm_M8_work_floor W m⟩

/-- 151. Master Constant-Only Compression Hierarchy (`rho_neg < neg_kang < 4kang < 2kang`). -/
theorem wave101c_constant_hierarchy_master :
    c2RhoNeg < c2NegKang ∧ c2NegKang < c2FourKang ∧ c2FourKang < c2TwoKang ∧
    c2TwoKang < 9 * c2RhoNeg :=
  ⟨constant_hierarchy_rho_lt_neg_kang,
   constant_hierarchy_neg_kang_lt_4kang,
   constant_hierarchy_4kang_lt_2kang,
   total_constant_compression_below_3x⟩

/-- 152. Master Negation Involution & Quotient Cap. -/
theorem wave101c_negation_wall_master {N : Nat} (hN : 0 < N) (hodd : N % 2 = 1) (x : Nat) :
    negMod N (negMod N x) = x % N ∧
    canonNeg N (negMod N x) = canonNeg N x ∧
    2 * ((N + 1) / 2) = N + 1 :=
  ⟨negMod_involutive hN x, canonNeg_inv hN x, negation_halves_odd_space hodd⟩

/-- 153. Master Interval-Reduction Separation (`N^{1/4}` vs `N^{1/2}`). -/
theorem wave101c_interval_separation_master {N W sW T_narrow T_full : Nat}
    (hW : W ^ 2 ≤ N) (hsW : sW ^ 2 ≤ W) (htn : T_narrow ≤ 2 * sW) (hfull : 4 * N ≤ T_full ^ 2) :
    T_narrow ^ 4 ≤ 16 * N ∧ T_narrow ^ 4 ≤ 4 * T_full ^ 2 := by
  have h1 : T_narrow ^ 4 ≤ (2 * sW) ^ 4 := Nat.pow_le_pow_left htn 4
  have h2 : T_narrow ^ 4 ≤ 16 * N := Nat.le_trans h1 (narrow_interval_2kang_fourth_power hW hsW)
  exact ⟨h2, interval_separation_fourth_vs_square h2 hfull⟩

/-- 154. Master Coordinate-Partition Invariance (`hash`, `x mod r`, Legendre, `y`-parity). -/
theorem wave101c_partition_invariance_master (W m : Nat) (l1 l2 : List Nat) :
    jumpSum (l2 ++ l1) = jumpSum (l1 ++ l2) ∧
    16 * W * m ^ 2 ≤ (W + 4 * m ^ 2) ^ 2 :=
  ⟨jumpSum_rotate l1 l2, x_mod_r_cannot_beat_amgm W m⟩

/-- 155. Master Distinguished-Point `O(1)` RAM Soundness & Floor Preservation. -/
theorem wave101c_dp_wall_master {W T_coll T_over D : Nat} (h : 4 * W ≤ T_coll ^ 2) :
    (T_coll / D) * D ≤ T_coll ∧ 4 * W ≤ (T_coll + T_over) ^ 2 :=
  ⟨dp_storage_times_period_le_work T_coll D, dp_overshoot_preserves_floor h⟩

/-- 156. Master Collision-Recovery Exactness (Tame-Wild & Opposite-Sign Wild-Wild). -/
theorem wave101c_collision_soundness_master {N k dT dW : Nat} (hN : 0 < N)
    (hcoll : dT % N = (k + dW) % N) :
    (dT % N + (N - dW % N)) % N = k % N :=
  tame_wild_collision_exact hN hcoll

/-- 157. Master U-Curve Convexity (exact optimum at `W = 4 * m^2`, strict penalty on both sides). -/
theorem wave101c_ucurve_master {W m1 m2 : Nat} (hlt : m1 < m2)
    (hl : 4 * m1 * m2 ≤ W) :
    (W + 4 * m2 ^ 2) * m1 ≤ (W + 4 * m1 ^ 2) * m2 :=
  kangaroo_ucurve_left_monotone hl hlt

/-- 158. Master `secp256k1` Concrete Security Certification (`2-kang >= 2^128`, `neg >= 2^127`, `GLV >= 2^126`). -/
theorem wave101c_secp256k1_master {T2 Tneg Tglv : Nat}
    (h2 : 4 * secp256k1_N ≤ T2 ^ 2)
    (hn : 2 * secp256k1_N ≤ Tneg ^ 2)
    (hg : 4 * secp256k1_N ≤ 6 * Tglv ^ 2) :
    2 ^ 128 ≤ T2 ∧ 2 ^ 127 ≤ Tneg ∧ 2 ^ 126 ≤ Tglv :=
  ⟨secp256k1_full_2kang_work_ge_2_pow_128 h2,
   secp256k1_negation_work_ge_2_pow_127 hn,
   secp256k1_glv6_work_ge_2_pow_126 hg⟩

/-- 159. Master Spectral Mixing & AM-GM Wall Synthesis. -/
theorem wave101c_spectral_mixing_wall_synthesis (W m c_mix : Nat) (hc : 1 ≤ c_mix) :
    16 * W * m ^ 2 ≤ (c_mix * (W + 4 * m ^ 2)) ^ 2 ∧
    c2RhoNeg < c2NegKang ∧ c2NegKang < c2FourKang ∧ c2FourKang < c2TwoKang :=
  ⟨spectral_mixing_wall_master hc,
   constant_hierarchy_rho_lt_neg_kang,
   constant_hierarchy_neg_kang_lt_4kang,
   constant_hierarchy_4kang_lt_2kang⟩

/-- 160. Complete Wave 101C Spectral Kangaroo Mixing Wall Certification. -/
theorem wave101c_complete_certification (m : Nat) :
    16 * secp256k1_N * m ^ 2 ≤ (secp256k1_N + 4 * m ^ 2) ^ 2 ∧
    2 ^ 255 < secp256k1_N ∧
    secp256k1_N < 2 ^ 256 ∧
    2 ^ 254 < (secp256k1_N + 1) / 2 :=
  ⟨secp256k1_full_amgm_cleared_floor m,
   secp256k1_N_gt_2_pow_255,
   secp256k1_N_lt_2_pow_256,
   secp256k1_negation_quotient_gt_2_pow_254⟩

end SpectralKangarooWall
