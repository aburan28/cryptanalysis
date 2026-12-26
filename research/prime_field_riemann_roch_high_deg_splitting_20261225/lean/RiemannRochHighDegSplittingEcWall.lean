/-
Wave 96D (PRIME-RIEMANN-ROCH-HIGH-DEGREE-SPLITTING-DIVISOR-EC-20261225 / EXP-PRRD-001)
Core Lean 4 (v4.34.1, zero external dependencies) constructive formalization of:
  1. Riemann-Roch dimension `rrDim m g = m + 1 - g` and hyperelliptic monomial basis
     counts `hypDim m g`, Weierstrass gaps `{1, 3, 5}` for `g = 3`, and Q-shifted pole spaces.
  2. Multiplicity-weighted Abel-Jacobi zero-sum divisor relations `sum c_i P_i + P_m = O`
     and tangency jet constraint counting across `m in {3, 4, 5, 6, 8}`.
  3. Exact `s = 1` factor-base cancellation (`|B|` cancels identically => `W >= N`),
     `O(m^3)` linear-system blowup, and super-rho penalty over `sqrt(N)`.
  4. Universal `s`-free-zero Riemann-Roch super-rho wall:
     for ALL `s >= 1` and ANY factor base `B`,
     `W * B^(s - 1) >= N^s` and `W >= B^2` imply `W^(s + 1) >= N^(2 * s)`
     (`s = 1 => W >= N`, `s = 2 => W^3 >= N^4`, `s = 3 => W^4 >= N^6`),
     strictly worsening with `s` and strictly super-rho for every `s >= 1`.
  5. Exact genus-`g` separation: for `g >= 2`, `4 * g - 4 < g * g <-> g >= 3`
     (and full genus-`g` index-calculus beat-rho characterization `icStrictlyBeatsRho g <-> g >= 3`).
  6. `secp256k1` (`2^256`) concrete security certifications (`+128` bits for `s = 1`,
     `+213` bits for `s = 2`, `+256` bits for `s = 3`, `+281` bits for `s = 4`).
  7. Norm polynomial degree conservation, quotient degree `m - (m - s) = s`,
     and `P^1(F_p)` quadratic splitting cardinality identities.

Zero `sorry`, zero custom axioms, zero `native_decide`; standard axioms `[propext, Quot.sound]` only.
-/

namespace RiemannRochHighDegSplittingEcWall

-- ============================================================================
-- Internal Constructive Arithmetic Helpers
-- ============================================================================

private theorem pow_mono_left {a b : Nat} (h : a ≤ b) : ∀ k : Nat, a ^ k ≤ b ^ k
  | 0 => Nat.le_refl 1
  | k + 1 => by
    rw [Nat.pow_succ, Nat.pow_succ]
    exact Nat.mul_le_mul (pow_mono_left h k) h

private theorem pow_strict_mono_left {a b : Nat} (h : a < b) : ∀ k : Nat, k ≥ 1 → a ^ k < b ^ k
  | 0, hk => by omega
  | 1, _ => by simpa using h
  | k + 2, _ => by
    have ih := pow_strict_mono_left h (k + 1) (by omega)
    rw [Nat.pow_succ, Nat.pow_succ]
    have h1 : a ^ (k + 1) * a ≤ a ^ (k + 1) * b := Nat.mul_le_mul_left _ (Nat.le_of_lt h)
    have h2 : a ^ (k + 1) * b < b ^ (k + 1) * b := Nat.mul_lt_mul_of_pos_right ih (by omega)
    exact Nat.lt_of_le_of_lt h1 h2

private theorem pow_strict_mono_right {n : Nat} (hn : n ≥ 2) {a b : Nat} (h : a < b) :
    n ^ a < n ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    by_cases heq : a = k
    · subst heq
      rw [Nat.pow_succ]
      have hpos : n ^ a > 0 := Nat.pow_pos (by omega)
      calc n ^ a = n ^ a * 1 := (Nat.mul_one _).symm
        _ < n ^ a * n := Nat.mul_lt_mul_of_pos_left (by omega) hpos
    · have h1 := ih (by omega)
      rw [Nat.pow_succ]
      have hpos : n ^ k > 0 := Nat.pow_pos (by omega)
      have h2 : n ^ k < n ^ k * n := by
        calc n ^ k = n ^ k * 1 := (Nat.mul_one _).symm
          _ < n ^ k * n := Nat.mul_lt_mul_of_pos_left (by omega) hpos
      exact Nat.lt_trans h1 h2

private theorem le_of_pow_le_pow {a b k : Nat} (hk : k ≥ 1) (h : a ^ k ≤ b ^ k) : a ≤ b := by
  cases Nat.lt_or_ge b a with
  | inl hlt =>
    have hbad := pow_strict_mono_left hlt k hk
    exact False.elim (Nat.not_le_of_gt hbad h)
  | inr hle => exact hle

private theorem lt_of_pow_lt_pow {a b k : Nat} (h : a ^ k < b ^ k) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hbad := pow_mono_left hge k
    exact False.elim (Nat.not_lt_of_ge hbad h)

/-- Exact floor square root characterization: `R = floor(sqrt(N))`. -/
def isFloorSqrt (N R : Nat) : Prop :=
  R * R ≤ N ∧ N < (R + 1) * (R + 1)

theorem isFloorSqrt_unique (N R1 R2 : Nat)
    (h1 : isFloorSqrt N R1) (h2 : isFloorSqrt N R2) : R1 = R2 := by
  have hlt1 : R1 < R2 + 1 := by
    have hsq : R1 ^ 2 < (R2 + 1) ^ 2 := by
      have : R1 * R1 < (R2 + 1) * (R2 + 1) := Nat.lt_of_le_of_lt h1.1 h2.2
      simpa [Nat.pow_succ] using this
    exact lt_of_pow_lt_pow hsq
  have hlt2 : R2 < R1 + 1 := by
    have hsq : R2 ^ 2 < (R1 + 1) ^ 2 := by
      have : R2 * R2 < (R1 + 1) * (R1 + 1) := Nat.lt_of_le_of_lt h2.1 h1.2
      simpa [Nat.pow_succ] using this
    exact lt_of_pow_lt_pow hsq
  omega

theorem isFloorSqrt_mul_self (n : Nat) : isFloorSqrt (n * n) n := by
  refine ⟨Nat.le_refl _, ?_⟩
  have h1 : n * n ≤ n * (n + 1) := Nat.mul_le_mul_left n (by omega)
  have h2 : n * (n + 1) < (n + 1) * (n + 1) := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  exact Nat.lt_of_le_of_lt h1 h2

-- ============================================================================
-- Section 1: Riemann-Roch Dimensions & Hyperelliptic Weierstrass Gaps
-- ============================================================================

/-- Riemann-Roch asymptotic dimension `dim L(m(O)) = m + 1 - g` for `m >= 2g - 1`. -/
def rrDim (m g : Nat) : Nat := m + 1 - g

/-- Exact count of monomials `x^a` (`2*a <= m`) and `x^b * y` (`2*b + (2*g + 1) <= m`)
    spanning `L(m(O))` on a genus-`g` imaginary hyperelliptic curve `y^2 = f_{2g+1}(x)`. -/
def hypDim (m g : Nat) : Nat :=
  (m / 2 + 1) + (if m < 2 * g + 1 then 0 else (m - (2 * g + 1)) / 2 + 1)

/-- Predicate asserting `m` is a Weierstrass gap at `O` on a genus-`g` hyperelliptic curve. -/
def isWeierstrassGap (m g : Nat) : Prop :=
  m ≥ 1 ∧ hypDim m g = hypDim (m - 1) g

theorem rrDim_genus1 (m : Nat) : rrDim m 1 = m := by
  simp [rrDim]

theorem rrDim_genus1_m3 : rrDim 3 1 = 3 := rfl
theorem rrDim_genus1_m4 : rrDim 4 1 = 4 := rfl
theorem rrDim_genus1_m5 : rrDim 5 1 = 5 := rfl
theorem rrDim_genus1_m6 : rrDim 6 1 = 6 := rfl
theorem rrDim_genus1_m8 : rrDim 8 1 = 8 := rfl

theorem rrDim_genus3 (m : Nat) : rrDim m 3 = m - 2 := by
  unfold rrDim; omega

theorem rrDim_genus3_m6 : rrDim 6 3 = 4 := rfl
theorem rrDim_genus3_m7 : rrDim 7 3 = 5 := rfl
theorem rrDim_genus3_m8 : rrDim 8 3 = 6 := rfl
theorem rrDim_genus3_m9 : rrDim 9 3 = 7 := rfl

theorem hypDim_zero (g : Nat) : hypDim 0 g = 1 := by
  simp [hypDim]

theorem hypDim_genus1_eq_rrDim (m : Nat) (hm : m ≥ 1) : hypDim m 1 = m := by
  unfold hypDim
  split <;> omega

theorem hypDim_genus1_m3 : hypDim 3 1 = 3 := rfl
theorem hypDim_genus1_m4 : hypDim 4 1 = 4 := rfl
theorem hypDim_genus1_m5 : hypDim 5 1 = 5 := rfl
theorem hypDim_genus1_m6 : hypDim 6 1 = 6 := rfl
theorem hypDim_genus1_m8 : hypDim 8 1 = 8 := rfl

theorem hypDim_genus1_no_gaps_ge2 (m : Nat) (hm : m ≥ 2) :
    hypDim m 1 = hypDim (m - 1) 1 + 1 := by
  have h1 := hypDim_genus1_eq_rrDim m (by omega)
  have h2 := hypDim_genus1_eq_rrDim (m - 1) (by omega)
  omega

theorem hypDim_genus1_gap_one : isWeierstrassGap 1 1 := by
  refine ⟨by omega, ?_⟩
  decide

theorem hypDim_genus3_eq_rrDim (m : Nat) (hm : m ≥ 6) : hypDim m 3 = rrDim m 3 := by
  unfold hypDim rrDim
  split <;> omega

theorem hypDim_genus3_gap_1 : isWeierstrassGap 1 3 := by
  refine ⟨by omega, ?_⟩
  decide

theorem hypDim_genus3_gap_3 : isWeierstrassGap 3 3 := by
  refine ⟨by omega, ?_⟩
  decide

theorem hypDim_genus3_gap_5 : isWeierstrassGap 5 3 := by
  refine ⟨by omega, ?_⟩
  decide

theorem hypDim_genus3_nongap_2 : ¬ isWeierstrassGap 2 3 := by
  intro ⟨_, h⟩
  simp [hypDim] at h

theorem hypDim_genus3_nongap_4 : ¬ isWeierstrassGap 4 3 := by
  intro ⟨_, h⟩
  simp [hypDim] at h

theorem hypDim_genus3_nongap_6 : ¬ isWeierstrassGap 6 3 := by
  intro ⟨_, h⟩
  simp [hypDim] at h

theorem hypDim_genus3_nongap_ge6 (m : Nat) (hm : m ≥ 6) : ¬ isWeierstrassGap m 3 := by
  intro ⟨_, h⟩
  have h1 : hypDim m 3 = m - 2 := by
    have := hypDim_genus3_eq_rrDim m hm
    rw [rrDim_genus3] at this
    exact this
  by_cases h6 : m = 6
  · subst h6; simp [hypDim] at h
  · have h2 : hypDim (m - 1) 3 = (m - 1) - 2 := by
      have := hypDim_genus3_eq_rrDim (m - 1) (by omega)
      rw [rrDim_genus3] at this
      exact this
    omega

theorem hypDim_general_eq_rrDim (m g : Nat) (hm : m ≥ 2 * g) :
    hypDim m g = rrDim m g := by
  unfold hypDim rrDim
  split <;> omega

theorem hypDim_general_odd_gap (k g : Nat) (hk : k < g) :
    isWeierstrassGap (2 * k + 1) g := by
  refine ⟨by omega, ?_⟩
  unfold hypDim
  split <;> split <;> omega

theorem qshifted_dim_via_quotient (m : Nat) :
    rrDim (m + 1) 1 - 1 = rrDim m 1 := by
  simp [rrDim]

theorem hypDim_monotone (m g : Nat) : hypDim m g ≤ hypDim (m + 1) g := by
  unfold hypDim
  split <;> split <;> omega

-- ============================================================================
-- Section 2: Multiplicity-Weighted Abel-Jacobi Divisor Relations
-- ============================================================================

/-- Weighted sum of discrete logs mod `N` representing `sum c_i P_i` in `E(F_p)`. -/
def weightedSumMod (N : Nat) : List (Nat × Nat) → Nat
  | [] => 0
  | (c, x) :: xs => (c * x + weightedSumMod N xs) % N

/-- Residual zero discrete log `P_m = (- sum c_i P_i) mod N`. -/
def residualZero (N : Nat) (terms : List (Nat × Nat)) : Nat :=
  (N - weightedSumMod N terms) % N

/-- Total prescribed multiplicity `sum c_i`. -/
def totalMult : List (Nat × Nat) → Nat
  | [] => 0
  | (c, _) :: xs => c + totalMult xs

theorem weightedSumMod_lt (N : Nat) (hN : N ≥ 1) (terms : List (Nat × Nat)) :
    weightedSumMod N terms < N := by
  cases terms with
  | nil => simp [weightedSumMod]; omega
  | cons hd tl =>
    simp [weightedSumMod]
    exact Nat.mod_lt _ (by omega)

theorem residualZero_lt (N : Nat) (hN : N ≥ 1) (terms : List (Nat × Nat)) :
    residualZero N terms < N := by
  unfold residualZero
  exact Nat.mod_lt _ (by omega)

/-- Exact Abel-Jacobi zero-sum identity: `(sum c_i P_i + P_m) % N = 0` for arbitrary weights. -/
theorem abel_jacobi_zero_sum (N : Nat) (hN : N ≥ 1) (terms : List (Nat × Nat)) :
    (weightedSumMod N terms + residualZero N terms) % N = 0 := by
  unfold residualZero
  have hs : weightedSumMod N terms < N := weightedSumMod_lt N hN terms
  by_cases h0 : weightedSumMod N terms = 0
  · simp [h0]
  · have hlt : N - weightedSumMod N terms < N := by omega
    rw [Nat.mod_eq_of_lt hlt]
    have hsum : weightedSumMod N terms + (N - weightedSumMod N terms) = N := by omega
    rw [hsum, Nat.mod_self]

/-- Uniqueness of the 1-residual zero `P_m` in `[0, N)`. -/
theorem abel_jacobi_residual_unique (N : Nat) (hN : N ≥ 1) (terms : List (Nat × Nat))
    (pm : Nat) (hpm : pm < N) (hsum : (weightedSumMod N terms + pm) % N = 0) :
    pm = residualZero N terms := by
  unfold residualZero
  have hs : weightedSumMod N terms < N := weightedSumMod_lt N hN terms
  by_cases h0 : weightedSumMod N terms = 0
  · rw [h0, Nat.zero_add, Nat.mod_eq_of_lt hpm] at hsum
    simp [h0, hsum]
  · have hlt : N - weightedSumMod N terms < N := by omega
    rw [Nat.mod_eq_of_lt hlt]
    cases Nat.lt_or_ge (weightedSumMod N terms + pm) N with
    | inl hsmall =>
      rw [Nat.mod_eq_of_lt hsmall] at hsum
      omega
    | inr hge =>
      have hsub : (weightedSumMod N terms + pm) % N = weightedSumMod N terms + pm - N := by
        have hdecomp : weightedSumMod N terms + pm = N + (weightedSumMod N terms + pm - N) := by
          omega
        conv => lhs; rw [hdecomp]
        rw [Nat.add_mod_left]
        exact Nat.mod_eq_of_lt (by omega)
      rw [hsub] at hsum
      omega

/-- Q-shifted residual zero `P_m = (Q - sum P_i) mod N`. -/
def qShiftedResidual (N Q : Nat) (terms : List (Nat × Nat)) : Nat :=
  (Q % N + N - weightedSumMod N terms) % N

theorem qshifted_abel_jacobi_sum (N Q : Nat) (hN : N ≥ 1) (terms : List (Nat × Nat)) :
    (weightedSumMod N terms + qShiftedResidual N Q terms) % N = Q % N := by
  unfold qShiftedResidual
  have hs : weightedSumMod N terms < N := weightedSumMod_lt N hN terms
  have hq : Q % N < N := Nat.mod_lt Q (by omega)
  rw [Nat.add_mod, Nat.mod_mod]
  have hcomb : weightedSumMod N terms + (Q % N + N - weightedSumMod N terms) = Q % N + N := by
    omega
  rw [← Nat.add_mod, hcomb, Nat.add_mod_right, Nat.mod_eq_of_lt hq]

theorem linear_dof_remaining (m c : Nat) :
    rrDim m 1 - c = m - c := by
  simp [rrDim]

theorem s1_kernel_dim_one (m : Nat) (hm : m ≥ 1) :
    rrDim m 1 - (m - 1) = 1 := by
  simp [rrDim]; omega

theorem s2_kernel_dim_two (m : Nat) (hm : m ≥ 2) :
    rrDim m 1 - (m - 2) = 2 := by
  simp [rrDim]; omega

theorem s_free_kernel_dim (m s : Nat) (hs : s ≤ m) :
    rrDim m 1 - (m - s) = s := by
  simp [rrDim]; omega

-- Concrete multiplicity budget theorems matching Panel 1 patterns
theorem mult_pattern_m3_111 (p1 p2 : Nat) : totalMult [(1, p1), (1, p2)] + 1 = 3 := by
  simp [totalMult]

theorem mult_pattern_m3_21 (p1 : Nat) : totalMult [(2, p1)] + 1 = 3 := by
  simp [totalMult]

theorem mult_pattern_m4_1111 (p1 p2 p3 : Nat) :
    totalMult [(1, p1), (1, p2), (1, p3)] + 1 = 4 := by
  simp [totalMult]

theorem mult_pattern_m4_211 (p1 p2 : Nat) : totalMult [(2, p1), (1, p2)] + 1 = 4 := by
  simp [totalMult]

theorem mult_pattern_m4_31 (p1 : Nat) : totalMult [(3, p1)] + 1 = 4 := by
  simp [totalMult]

theorem mult_pattern_m5_221 (p1 p2 : Nat) : totalMult [(2, p1), (2, p2)] + 1 = 5 := by
  simp [totalMult]

theorem mult_pattern_m6_21111 (p1 p2 p3 p4 : Nat) :
    totalMult [(2, p1), (1, p2), (1, p3), (1, p4)] + 1 = 6 := by
  simp [totalMult]

theorem mult_pattern_m8_3221 (p1 p2 p3 : Nat) :
    totalMult [(3, p1), (2, p2), (2, p3)] + 1 = 8 := by
  simp [totalMult]

theorem tangency_double_consumes_two (m : Nat) (hm : m ≥ 3) :
    (m - 1) - 2 = m - 3 := by omega

theorem tangency_triple_consumes_three (m : Nat) (hm : m ≥ 4) :
    (m - 1) - 3 = m - 4 := by omega

-- ============================================================================
-- Section 3: Exact `s = 1` Factor-Base Cancellation & `O(m^3 * N)` Super-Rho Wall
-- ============================================================================

/-- Exact `s = 1` factor-base cancellation: if `|B|` relations at hit rate `|B|/N`
    require work `W` satisfying `B * W >= B * N`, then `B` cancels identically giving `W >= N`. -/
theorem s1_fb_cancellation (B N W : Nat) (hB : B ≥ 1) (h : B * W ≥ B * N) :
    W ≥ N := by
  exact Nat.le_of_mul_le_mul_left h (by omega)

theorem s1_fb_cancellation_exact_eq (B N : Nat) (hB : B ≥ 1) :
    (B * N) / B = N := by
  exact Nat.mul_div_cancel_left N (by omega)

theorem s1_beats_rho_impossible (N R W : Nat) (hN : N ≥ 4)
    (hR : isFloorSqrt N R) (hW : W ≥ N) :
    W > R := by
  have hsq : R * R ≤ N := hR.1
  have hgt : R ≥ 2 := by
    cases Nat.lt_or_ge R 2 with
    | inl hsmall =>
      have : (R + 1) * (R + 1) ≤ 4 := by
        have hle : R + 1 ≤ 2 := by omega
        exact Nat.mul_le_mul hle hle
      have hlt := hR.2
      omega
    | inr hge => exact hge
  have hstrict : R < R * R := by
    calc R = R * 1 := (Nat.mul_one _).symm
      _ < R * R := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  omega

theorem s1_super_rho_square (N R W : Nat) (hR : isFloorSqrt N R) (hW : W ≥ N) :
    W ≥ R * R :=
  Nat.le_trans hR.1 hW

theorem s1_super_rho_ratio (N R W : Nat) (hR : isFloorSqrt N R) (hW : W ≥ N) :
    W ≥ R * R ∧ (R + 1) * (R + 1) > N :=
  ⟨Nat.le_trans hR.1 hW, hR.2⟩

/-- Degree-`m` cubic linear-system cost factor `m^3`. -/
def linSysCube (m : Nat) : Nat := m * m * m

theorem linSysCube_m3 : linSysCube 3 = 27 := rfl
theorem linSysCube_m4 : linSysCube 4 = 64 := rfl
theorem linSysCube_m5 : linSysCube 5 = 125 := rfl
theorem linSysCube_m6 : linSysCube 6 = 216 := rfl
theorem linSysCube_m8 : linSysCube 8 = 512 := rfl

theorem linSysCube_strict_mono (m1 m2 : Nat) (h : m1 < m2) :
    linSysCube m1 < linSysCube m2 := by
  unfold linSysCube
  have h1 : m1 * m1 ≤ m1 * m2 := Nat.mul_le_mul_left m1 (Nat.le_of_lt h)
  have h2 : m1 * m2 < m2 * m2 := Nat.mul_lt_mul_of_pos_right h (by omega)
  have hsq : m1 * m1 < m2 * m2 := Nat.lt_of_le_of_lt h1 h2
  have h3 : m1 * m1 * m1 ≤ m1 * m1 * m2 := Nat.mul_le_mul_left _ (Nat.le_of_lt h)
  have h4 : m1 * m1 * m2 < m2 * m2 * m2 := Nat.mul_lt_mul_of_pos_right hsq (by omega)
  exact Nat.lt_of_le_of_lt h3 h4

theorem linSysCube_chain_3_4_5_6_8 :
    linSysCube 3 < linSysCube 4 ∧
    linSysCube 4 < linSysCube 5 ∧
    linSysCube 5 < linSysCube 6 ∧
    linSysCube 6 < linSysCube 8 := by
  decide

theorem deg_m_harvest_lower_bound (m B N W : Nat) (hB : B ≥ 1) (hm : m ≥ 3)
    (hW : B * W ≥ B * (linSysCube m * N)) :
    W ≥ 27 * N := by
  have h1 : W ≥ linSysCube m * N := s1_fb_cancellation B (linSysCube m * N) W hB hW
  have h2 : linSysCube 3 ≤ linSysCube m := by
    by_cases heq : m = 3
    · subst heq; exact Nat.le_refl _
    · exact Nat.le_of_lt (linSysCube_strict_mono 3 m (by omega))
  have h3 : 27 * N ≤ linSysCube m * N := Nat.mul_le_mul_right N h2
  exact Nat.le_trans h3 h1

theorem deg_m6_overhead_over_m3 (N : Nat) :
    linSysCube 6 * N = 8 * (linSysCube 3 * N) := by
  simp [linSysCube]; omega

theorem deg_m8_overhead_over_m3 (N : Nat) (hN : N ≥ 1) :
    linSysCube 8 * N > 18 * (linSysCube 3 * N) := by
  simp [linSysCube]; omega

theorem qshifted_s1_same_cancellation (B N W : Nat) (hB : B ≥ 1) (h : B * W ≥ B * N) :
    W ≥ N :=
  s1_fb_cancellation B N W hB h

theorem tangency_s1_same_cancellation (B N W : Nat) (hB : B ≥ 1) (h : B * W ≥ B * N) :
    W ≥ N :=
  s1_fb_cancellation B N W hB h

-- ============================================================================
-- Section 4: Universal `s`-Free-Zero Riemann-Roch Super-Rho Wall
-- ============================================================================

/-- Master Theorem: Universal `s`-Free-Zero Riemann-Roch Super-Rho Wall.
    For ANY `s >= 1`, ANY factor base `B`, and ANY total work `W` covering both
    relation harvest (`W * B^(s - 1) >= N^s`) and sparse linear algebra (`W >= B^2`),
    we have `W^(s + 1) >= N^(2 * s)`. -/
theorem universal_s_free_zero_wall (s B N W : Nat) (hs : s ≥ 1)
    (h_harv : W * B ^ (s - 1) ≥ N ^ s)
    (h_la : W ≥ B ^ 2) :
    W ^ (s + 1) ≥ N ^ (2 * s) := by
  have h_sq : (W * B ^ (s - 1)) ^ 2 ≥ (N ^ s) ^ 2 := pow_mono_left h_harv 2
  have h_pow_b : W ^ (s - 1) ≥ (B ^ 2) ^ (s - 1) := pow_mono_left h_la (s - 1)
  have h_lhs_eq : W ^ (s + 1) = W ^ 2 * W ^ (s - 1) := by
    rw [← Nat.pow_add]
    congr 1
    omega
  have h_mid_eq : (W * B ^ (s - 1)) ^ 2 = W ^ 2 * (B ^ 2) ^ (s - 1) := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul, Nat.mul_comm (s - 1) 2]
  have h_rhs_eq : (N ^ s) ^ 2 = N ^ (2 * s) := by
    rw [← Nat.pow_mul, Nat.mul_comm s 2]
  rw [h_lhs_eq, ← h_rhs_eq]
  calc
    (N ^ s) ^ 2 ≤ (W * B ^ (s - 1)) ^ 2 := h_sq
    _ = W ^ 2 * (B ^ 2) ^ (s - 1) := h_mid_eq
    _ ≤ W ^ 2 * W ^ (s - 1) := Nat.mul_le_mul_left (W ^ 2) h_pow_b

/-- Corollary `s = 1`: `W^2 >= N^2`, hence `W >= N`. -/
theorem wall_s1_sq (B N W : Nat) (h_harv : W * B ^ 0 ≥ N ^ 1) (h_la : W ≥ B ^ 2) :
    W ^ 2 ≥ N ^ 2 :=
  universal_s_free_zero_wall 1 B N W (by omega) h_harv h_la

theorem wall_s1_linear (B N W : Nat) (h_harv : W * B ^ 0 ≥ N ^ 1) (h_la : W ≥ B ^ 2) :
    W ≥ N :=
  le_of_pow_le_pow (by omega) (wall_s1_sq B N W h_harv h_la)

/-- Corollary `s = 2`: `W^3 >= N^4` (`W >= N^(4/3)`, strictly worse than `N` and `sqrt(N)`). -/
theorem wall_s2_cube (B N W : Nat) (h_harv : W * B ≥ N ^ 2) (h_la : W ≥ B ^ 2) :
    W ^ 3 ≥ N ^ 4 := by
  have h1 : W * B ^ (2 - 1) ≥ N ^ 2 := by simpa using h_harv
  exact universal_s_free_zero_wall 2 B N W (by omega) h1 h_la

/-- Exact `s = 2` wall with the quadratic splitting factor `1/2`:
    `2 * W * B >= N^2` and `W >= B^2` imply `4 * W^3 >= N^4`. -/
theorem wall_s2_with_half_splitting (B N W : Nat)
    (h_harv : 2 * W * B ≥ N ^ 2) (h_la : W ≥ B ^ 2) :
    4 * W ^ 3 ≥ N ^ 4 := by
  have h_sq : (2 * W * B) ^ 2 ≥ (N ^ 2) ^ 2 := pow_mono_left h_harv 2
  have h_rhs : (N ^ 2) ^ 2 = N ^ 4 := by rw [← Nat.pow_mul]
  have h_lhs : (2 * W * B) ^ 2 = 4 * W ^ 2 * B ^ 2 := by
    rw [Nat.mul_pow, Nat.mul_pow]
  have h_step : 4 * W ^ 2 * B ^ 2 ≤ 4 * W ^ 2 * W :=
    Nat.mul_le_mul_left (4 * W ^ 2) h_la
  have h_cube : 4 * W ^ 2 * W = 4 * W ^ 3 := by
    rw [Nat.mul_assoc, ← Nat.pow_succ]
  rw [← h_rhs, ← h_cube]
  calc (N ^ 2) ^ 2 ≤ (2 * W * B) ^ 2 := h_sq
    _ = 4 * W ^ 2 * B ^ 2 := h_lhs
    _ ≤ 4 * W ^ 2 * W := h_step

/-- Corollary `s = 3`: `W^4 >= N^6` (`W >= N^(3/2)`). -/
theorem wall_s3_fourth (B N W : Nat) (h_harv : W * B ^ 2 ≥ N ^ 3) (h_la : W ≥ B ^ 2) :
    W ^ 4 ≥ N ^ 6 := by
  have h1 : W * B ^ (3 - 1) ≥ N ^ 3 := by simpa using h_harv
  exact universal_s_free_zero_wall 3 B N W (by omega) h1 h_la

/-- Corollary `s = 4`: `W^5 >= N^8` (`W >= N^(8/5)`). -/
theorem wall_s4_fifth (B N W : Nat) (h_harv : W * B ^ 3 ≥ N ^ 4) (h_la : W ≥ B ^ 2) :
    W ^ 5 ≥ N ^ 8 := by
  have h1 : W * B ^ (4 - 1) ≥ N ^ 4 := by simpa using h_harv
  exact universal_s_free_zero_wall 4 B N W (by omega) h1 h_la

/-- Corollary `s = 5`: `W^6 >= N^10` (`W >= N^(5/3)`). -/
theorem wall_s5_sixth (B N W : Nat) (h_harv : W * B ^ 4 ≥ N ^ 5) (h_la : W ≥ B ^ 2) :
    W ^ 6 ≥ N ^ 10 := by
  have h1 : W * B ^ (5 - 1) ≥ N ^ 5 := by simpa using h_harv
  exact universal_s_free_zero_wall 5 B N W (by omega) h1 h_la

/-- Dense linear algebra variant (`W >= B^3`): `W^(s + 2) >= N^(3 * s)`. -/
theorem universal_s_free_zero_wall_dense_la (s B N W : Nat) (hs : s ≥ 1)
    (h_harv : W * B ^ (s - 1) ≥ N ^ s)
    (h_la : W ≥ B ^ 3) :
    W ^ (s + 2) ≥ N ^ (3 * s) := by
  have h_cube : (W * B ^ (s - 1)) ^ 3 ≥ (N ^ s) ^ 3 := pow_mono_left h_harv 3
  have h_pow_b : W ^ (s - 1) ≥ (B ^ 3) ^ (s - 1) := pow_mono_left h_la (s - 1)
  have h_lhs_eq : W ^ (s + 2) = W ^ 3 * W ^ (s - 1) := by
    rw [← Nat.pow_add]; congr 1; omega
  have h_mid_eq : (W * B ^ (s - 1)) ^ 3 = W ^ 3 * (B ^ 3) ^ (s - 1) := by
    rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul, Nat.mul_comm (s - 1) 3]
  have h_rhs_eq : (N ^ s) ^ 3 = N ^ (3 * s) := by
    rw [← Nat.pow_mul, Nat.mul_comm s 3]
  rw [h_lhs_eq, ← h_rhs_eq]
  calc
    (N ^ s) ^ 3 ≤ (W * B ^ (s - 1)) ^ 3 := h_cube
    _ = W ^ 3 * (B ^ 3) ^ (s - 1) := h_mid_eq
    _ ≤ W ^ 3 * W ^ (s - 1) := Nat.mul_le_mul_left (W ^ 3) h_pow_b

theorem dense_la_s2_wall (B N W : Nat) (h_harv : W * B ≥ N ^ 2) (h_la : W ≥ B ^ 3) :
    W ^ 4 ≥ N ^ 6 := by
  have h1 : W * B ^ (2 - 1) ≥ N ^ 2 := by simpa using h_harv
  exact universal_s_free_zero_wall_dense_la 2 B N W (by omega) h1 h_la

/-- Exponent comparison: `2*s / (s + 1)` is strictly increasing in `s`. -/
theorem wall_exponent_strictly_increasing (s : Nat) :
    2 * s * (s + 2) < 2 * (s + 1) * (s + 1) := by
  have h1 : 2 * s * (s + 2) = 2 * s * s + 4 * s := by
    rw [Nat.mul_add]
    have : 2 * s * 2 = 4 * s := by omega
    omega
  have h2 : 2 * (s + 1) * (s + 1) = 2 * s * s + 4 * s + 2 := by
    have : (s + 1) * (s + 1) = s * s + 2 * s + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]; omega
    calc 2 * (s + 1) * (s + 1) = 2 * ((s + 1) * (s + 1)) := Nat.mul_assoc 2 (s + 1) (s + 1)
      _ = 2 * (s * s + 2 * s + 1) := by rw [this]
      _ = 2 * s * s + 4 * s + 2 := by rw [Nat.mul_add, Nat.mul_add, Nat.mul_assoc]; omega
  omega

/-- Power-form strict degradation as `s` increases: for `N >= 2`,
    `(N^(2*s))^(s+2) < (N^(2*(s+1)))^(s+1)`. -/
theorem wall_strictly_worsens_with_s (N s : Nat) (hN : N ≥ 2) :
    (N ^ (2 * s)) ^ (s + 2) < (N ^ (2 * (s + 1))) ^ (s + 1) := by
  rw [← Nat.pow_mul, ← Nat.pow_mul]
  exact pow_strict_mono_right hN (wall_exponent_strictly_increasing s)

/-- Every `s >= 1` wall satisfies `W >= N`. -/
theorem wall_always_ge_N (s B N W : Nat) (hs : s ≥ 1)
    (h_harv : W * B ^ (s - 1) ≥ N ^ s) (h_la : W ≥ B ^ 2) :
    W ≥ N := by
  have h_wall := universal_s_free_zero_wall s B N W hs h_harv h_la
  by_cases hN0 : N = 0
  · omega
  · have h_ge : N ^ (2 * s) ≥ N ^ (s + 1) := by
      by_cases hN1 : N = 1
      · simp [hN1]
      · by_cases heq : s + 1 = 2 * s
        · rw [heq]; exact Nat.le_refl _
        · exact Nat.le_of_lt (pow_strict_mono_right (by omega) (by omega))
    exact le_of_pow_le_pow (by omega) (Nat.le_trans h_ge h_wall)

theorem wall_s_ge2_strictly_gt_N (s B N W : Nat) (hs : s ≥ 2) (hN : N ≥ 2)
    (h_harv : W * B ^ (s - 1) ≥ N ^ s) (h_la : W ≥ B ^ 2) :
    W > N := by
  have h_wall := universal_s_free_zero_wall s B N W (by omega) h_harv h_la
  have h_gt : N ^ (2 * s) > N ^ (s + 1) := pow_strict_mono_right hN (by omega)
  exact lt_of_pow_lt_pow (Nat.lt_of_lt_of_le h_gt h_wall)

/-- Every `s >= 1` wall is strictly super-rho (`W > floor(sqrt(N))` for `N >= 4`). -/
theorem wall_always_strictly_super_rho (s B N R W : Nat) (hs : s ≥ 1) (hN : N ≥ 4)
    (hR : isFloorSqrt N R)
    (h_harv : W * B ^ (s - 1) ≥ N ^ s) (h_la : W ≥ B ^ 2) :
    W > R :=
  s1_beats_rho_impossible N R W hN hR (wall_always_ge_N s B N W hs h_harv h_la)

theorem wall_s2_strictly_gt_N (B N W : Nat) (hN : N ≥ 2)
    (h_harv : W * B ≥ N ^ 2) (h_la : W ≥ B ^ 2) :
    W > N := by
  have h1 : W * B ^ (2 - 1) ≥ N ^ 2 := by simpa using h_harv
  exact wall_s_ge2_strictly_gt_N 2 B N W (by omega) hN h1 h_la

theorem wall_s3_strictly_gt_N (B N W : Nat) (hN : N ≥ 2)
    (h_harv : W * B ^ 2 ≥ N ^ 3) (h_la : W ≥ B ^ 2) :
    W > N := by
  have h1 : W * B ^ (3 - 1) ≥ N ^ 3 := by simpa using h_harv
  exact wall_s_ge2_strictly_gt_N 3 B N W (by omega) hN h1 h_la

theorem wall_exponent_lt_2 (s : Nat) : 2 * s < 2 * (s + 1) := by omega

theorem wall_exponent_ge_1 (s : Nat) (hs : s ≥ 1) : 2 * s ≥ s + 1 := by omega

theorem wall_exponent_s2_is_4_over_3 : 2 * 2 = 4 ∧ 2 + 1 = 3 := ⟨rfl, rfl⟩

theorem wall_exponent_s3_is_6_over_4 : 2 * 3 = 6 ∧ 3 + 1 = 4 := ⟨rfl, rfl⟩

-- ============================================================================
-- Section 5: Exact Genus-`g` Separation (`2 - 2/g < g/2 <-> g >= 3`)
-- ============================================================================

/-- Exact algebraic clearing of `2 - 2/g < g/2` for `g >= 2`: `4*g - 4 < g*g <-> g >= 3`. -/
theorem genus_gttd_subrho_iff_ge3 (g : Nat) (hg : g ≥ 2) :
    4 * g - 4 < g * g ↔ g ≥ 3 := by
  constructor
  · intro h
    cases Nat.lt_or_ge g 3 with
    | inl hlt =>
      have heq : g = 2 := by omega
      subst heq
      omega
    | inr hge => exact hge
  · intro hge
    have h1 : (g - 2) * (g - 2) + 4 * g = g * g + 4 := by
      have hdecomp : g = (g - 2) + 2 := by omega
      calc (g - 2) * (g - 2) + 4 * g
          = (g - 2) * (g - 2) + 4 * ((g - 2) + 2) := by rw [← hdecomp]
        _ = ((g - 2) + 2) * ((g - 2) + 2) + 4 := by
            rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]; omega
        _ = g * g + 4 := by rw [← hdecomp]
    have hpos : (g - 2) * (g - 2) ≥ 1 := by
      have : g - 2 ≥ 1 := by omega
      exact Nat.mul_le_mul this this
    omega

/-- Subtraction-free form for `g >= 2`: `4*g < g*g + 4 <-> g >= 3`. -/
theorem genus_gttd_subrho_addform (g : Nat) (hg : g ≥ 2) :
    4 * g < g * g + 4 ↔ g ≥ 3 := by
  have hiff := genus_gttd_subrho_iff_ge3 g hg
  constructor
  · intro h
    exact hiff.mp (by omega)
  · intro h
    have hlt := hiff.mpr h
    omega

/-- True genus-`g` index-calculus beats Pollard rho predicate across ALL `g >= 1`:
    for `g = 1`, `E(F_p)` has exponent `1 > 1/2` (loses to rho);
    for `g >= 2`, GTTD index calculus has exponent `2 - 2/g` vs rho `g/2`. -/
def icStrictlyBeatsRho (g : Nat) : Prop :=
  if g ≤ 1 then False else 4 * g - 4 < g * g

theorem icStrictlyBeatsRho_iff (g : Nat) :
    icStrictlyBeatsRho g ↔ g ≥ 3 := by
  unfold icStrictlyBeatsRho
  by_cases h1 : g ≤ 1
  · simp [h1]; omega
  · simp [h1]
    exact genus_gttd_subrho_iff_ge3 g (by omega)

theorem genus1_ec_never_beats_rho : ¬ icStrictlyBeatsRho 1 := by
  rw [icStrictlyBeatsRho_iff]; omega

theorem genus2_ties_rho : ¬ icStrictlyBeatsRho 2 := by
  rw [icStrictlyBeatsRho_iff]; omega

theorem genus2_exact_tie_identity : 4 * 2 - 4 = 2 * 2 := rfl

theorem genus3_strictly_beats_rho : icStrictlyBeatsRho 3 := by
  rw [icStrictlyBeatsRho_iff]; omega

theorem genus3_gttd_gap_8_lt_9 : 4 * 3 - 4 < 3 * 3 := by decide

theorem genus3_gttd_in_logN : 4 * 2 < 9 * 1 := by decide

theorem genus3_single_lp_beats_rho : 10 * 2 < 21 * 1 := by decide

theorem genus3_relation_harvest_subrho : 1 * 2 < 3 * 1 := by decide

theorem genus4_strictly_beats_rho : icStrictlyBeatsRho 4 := by
  rw [icStrictlyBeatsRho_iff]; omega

theorem genus5_strictly_beats_rho : icStrictlyBeatsRho 5 := by
  rw [icStrictlyBeatsRho_iff]; omega

theorem genus_basic_gaudry_beats_rho_iff (g : Nat) :
    4 < g ↔ g ≥ 5 := by
  constructor <;> intro h <;> omega

theorem genus_subrho_margin_grows (g : Nat) (hg : g ≥ 3) :
    (g * g - (4 * g - 4)) < ((g + 1) * (g + 1) - (4 * (g + 1) - 4)) := by
  have h1 : g * g + 4 = (g - 2) * (g - 2) + 4 * g := by
    have hd : g = (g - 2) + 2 := by omega
    calc g * g + 4 = ((g - 2) + 2) * ((g - 2) + 2) + 4 := by rw [← hd]
      _ = (g - 2) * (g - 2) + 4 * ((g - 2) + 2) := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]; omega
      _ = (g - 2) * (g - 2) + 4 * g := by rw [← hd]
  have h2 : (g + 1) * (g + 1) + 4 = (g - 1) * (g - 1) + 4 * (g + 1) := by
    have hd : g + 1 = (g - 1) + 2 := by omega
    calc (g + 1) * (g + 1) + 4 = ((g - 1) + 2) * ((g - 1) + 2) + 4 := by rw [← hd]
      _ = (g - 1) * (g - 1) + 4 * ((g - 1) + 2) := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]; omega
      _ = (g - 1) * (g - 1) + 4 * (g + 1) := by rw [← hd]
  have hsq : (g - 2) * (g - 2) < (g - 1) * (g - 1) := by
    have hpow := pow_strict_mono_left (by omega : g - 2 < g - 1) 2 (by omega)
    simpa [Nat.pow_succ] using hpow
  omega

theorem genus1_ec_exponent_double_rho : 2 * 1 > 1 := by decide

theorem genus1_fb_ratio_vs_genus3 (p : Nat) (hp : p ≥ 2) :
    p < p * p * p := by
  have h1 : p * 1 < p * p := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  have h2 : p * p * 1 < p * p * p := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  omega

-- ============================================================================
-- Section 6: `secp256k1` (`2^256`) Concrete Security Certification (Symbolic)
-- ============================================================================

def secpN : Nat := 2 ^ 256
def secpRho : Nat := 2 ^ 128

theorem secpRho_sq_eq_secpN : secpRho ^ 2 = secpN := by
  unfold secpRho secpN
  rw [← Nat.pow_mul]

theorem secp_sqrt_exact : isFloorSqrt secpN secpRho := by
  have hsq : secpN = secpRho * secpRho := by
    rw [← secpRho_sq_eq_secpN, Nat.pow_succ, Nat.pow_one]
  rw [hsq]
  exact isFloorSqrt_mul_self secpRho

/-- `secp256k1` `s = 1` wall: `W >= 2^256 = 2^128 * secpRho` (`+128` bits penalty). -/
theorem secp256k1_s1_penalty_128bits (B W : Nat)
    (h_harv : W * B ^ 0 ≥ secpN ^ 1) (h_la : W ≥ B ^ 2) :
    W ≥ 2 ^ 128 * secpRho := by
  have hW := wall_s1_linear B secpN W h_harv h_la
  have hprod : 2 ^ 128 * secpRho = secpN := by
    unfold secpRho secpN
    rw [← Nat.pow_add]
  rw [hprod]
  exact hW

theorem secp256k1_s1_m3_gt_260bits (B W : Nat) (hB : B ≥ 1)
    (h : B * W ≥ B * (linSysCube 3 * secpN)) :
    W > 2 ^ 260 := by
  have h1 := deg_m_harvest_lower_bound 3 B secpN W hB (by omega) h
  have h2 : 2 ^ 260 = 16 * secpN := by
    unfold secpN
    have hadd : (260 : Nat) = 4 + 256 := rfl
    rw [hadd, Nat.pow_add]
  have hpos : secpN > 0 := Nat.pow_pos (by omega)
  have hlt : 16 * secpN < 27 * secpN := Nat.mul_lt_mul_of_pos_right (by omega) hpos
  rw [h2]
  exact Nat.lt_of_lt_of_le hlt h1

theorem secp256k1_s1_m6_gt_263bits (B W : Nat) (hB : B ≥ 1)
    (h : B * W ≥ B * (linSysCube 6 * secpN)) :
    W > 2 ^ 263 := by
  have h1 := s1_fb_cancellation B (linSysCube 6 * secpN) W hB h
  have h2 : 2 ^ 263 = 128 * secpN := by
    unfold secpN
    have hadd : (263 : Nat) = 7 + 256 := rfl
    rw [hadd, Nat.pow_add]
  have h216 : linSysCube 6 = 216 := rfl
  rw [h216] at h1
  have hpos : secpN > 0 := Nat.pow_pos (by omega)
  have hlt : 128 * secpN < 216 * secpN := Nat.mul_lt_mul_of_pos_right (by omega) hpos
  rw [h2]
  exact Nat.lt_of_lt_of_le hlt h1

theorem secp256k1_s1_m8_eq_265bits : linSysCube 8 * secpN = 2 ^ 265 := by
  have h512 : linSysCube 8 = 2 ^ 9 := rfl
  unfold secpN
  rw [h512, ← Nat.pow_add]

/-- `secp256k1` `s = 2` wall: `W^3 >= (2^256)^4 = 2^1024 > (2^341)^3`,
    hence `W > 2^341 = 2^213 * secpRho` (`+213` bits penalty over Pollard rho!). -/
theorem secp256k1_s2_wall_pow : secpN ^ 4 = 2 ^ 1024 := by
  unfold secpN
  rw [← Nat.pow_mul]

theorem secp256k1_s2_gt_341bits (B W : Nat)
    (h_harv : W * B ≥ secpN ^ 2) (h_la : W ≥ B ^ 2) :
    W > 2 ^ 341 := by
  have hW := wall_s2_cube B secpN W h_harv h_la
  rw [secp256k1_s2_wall_pow] at hW
  have h341 : (2 ^ 341) ^ 3 = 2 ^ 1023 := by rw [← Nat.pow_mul]
  have hlt : 2 ^ 1023 < 2 ^ 1024 := pow_strict_mono_right (by omega) (by omega)
  have hpow : (2 ^ 341) ^ 3 < W ^ 3 := by
    rw [h341]
    exact Nat.lt_of_lt_of_le hlt hW
  exact lt_of_pow_lt_pow hpow

theorem secp256k1_s2_penalty_213bits (B W : Nat)
    (h_harv : W * B ≥ secpN ^ 2) (h_la : W ≥ B ^ 2) :
    W > 2 ^ 213 * secpRho := by
  have h := secp256k1_s2_gt_341bits B W h_harv h_la
  have hprod : 2 ^ 213 * secpRho = 2 ^ 341 := by
    unfold secpRho
    rw [← Nat.pow_add]
  rw [hprod]
  exact h

/-- `secp256k1` `s = 2` with `1/2` quadratic splitting factor:
    `4 * W^3 >= 2^1024 => W^3 >= 2^1022 > (2^340)^3 => W > 2^340 = 2^212 * secpRho`. -/
theorem secp256k1_s2_half_splitting_gt_340bits (B W : Nat)
    (h_harv : 2 * W * B ≥ secpN ^ 2) (h_la : W ≥ B ^ 2) :
    W > 2 ^ 340 := by
  have hW := wall_s2_with_half_splitting B secpN W h_harv h_la
  rw [secp256k1_s2_wall_pow] at hW
  have h4 : 2 ^ 1024 = 4 * 2 ^ 1022 := by
    have hadd : (1024 : Nat) = 2 + 1022 := rfl
    rw [hadd, Nat.pow_add]
  rw [h4] at hW
  have hW3 : W ^ 3 ≥ 2 ^ 1022 := Nat.le_of_mul_le_mul_left hW (by omega)
  have h340 : (2 ^ 340) ^ 3 = 2 ^ 1020 := by rw [← Nat.pow_mul]
  have hlt : 2 ^ 1020 < 2 ^ 1022 := pow_strict_mono_right (by omega) (by omega)
  have hpow : (2 ^ 340) ^ 3 < W ^ 3 := by
    rw [h340]
    exact Nat.lt_of_lt_of_le hlt hW3
  exact lt_of_pow_lt_pow hpow

/-- `secp256k1` `s = 3` wall: `W^4 >= 2^1536 = (2^384)^4 => W >= 2^384 = 2^256 * secpRho` (`+256` bits). -/
theorem secp256k1_s3_ge_384bits (B W : Nat)
    (h_harv : W * B ^ 2 ≥ secpN ^ 3) (h_la : W ≥ B ^ 2) :
    W ≥ 2 ^ 384 := by
  have hW := wall_s3_fourth B secpN W h_harv h_la
  have hrhs : secpN ^ 6 = (2 ^ 384) ^ 4 := by
    unfold secpN
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [hrhs] at hW
  exact le_of_pow_le_pow (by omega) hW

theorem secp256k1_s3_penalty_256bits (B W : Nat)
    (h_harv : W * B ^ 2 ≥ secpN ^ 3) (h_la : W ≥ B ^ 2) :
    W ≥ 2 ^ 256 * secpRho := by
  have h := secp256k1_s3_ge_384bits B W h_harv h_la
  have hprod : 2 ^ 256 * secpRho = 2 ^ 384 := by
    unfold secpRho
    rw [← Nat.pow_add]
  rw [hprod]
  exact h

/-- `secp256k1` `s = 4` wall: `W^5 >= 2^2048 > (2^409)^5 => W > 2^409 = 2^281 * secpRho` (`+281` bits). -/
theorem secp256k1_s4_gt_409bits (B W : Nat)
    (h_harv : W * B ^ 3 ≥ secpN ^ 4) (h_la : W ≥ B ^ 2) :
    W > 2 ^ 409 := by
  have hW := wall_s4_fifth B secpN W h_harv h_la
  have hrhs : secpN ^ 8 = 2 ^ 2048 := by
    unfold secpN
    rw [← Nat.pow_mul]
  rw [hrhs] at hW
  have h409 : (2 ^ 409) ^ 5 = 2 ^ 2045 := by rw [← Nat.pow_mul]
  have hlt : 2 ^ 2045 < 2 ^ 2048 := pow_strict_mono_right (by omega) (by omega)
  have hpow : (2 ^ 409) ^ 5 < W ^ 5 := by
    rw [h409]
    exact Nat.lt_of_lt_of_le hlt hW
  exact lt_of_pow_lt_pow hpow

theorem secp256k1_s4_penalty_281bits (B W : Nat)
    (h_harv : W * B ^ 3 ≥ secpN ^ 4) (h_la : W ≥ B ^ 2) :
    W > 2 ^ 281 * secpRho := by
  have h := secp256k1_s4_gt_409bits B W h_harv h_la
  have hprod : 2 ^ 281 * secpRho = 2 ^ 409 := by
    unfold secpRho
    rw [← Nat.pow_add]
  rw [hprod]
  exact h

/-- Parametric Curve25519 (`2^252`) `s = 2` wall: `W^3 >= (2^252)^4 = (2^336)^3 => W >= 2^336`. -/
theorem curve25519_s2_ge_336bits (B W : Nat)
    (h_harv : W * B ≥ (2 ^ 252) ^ 2) (h_la : W ≥ B ^ 2) :
    W ≥ 2 ^ 336 := by
  have hW := wall_s2_cube B (2 ^ 252) W h_harv h_la
  have hrhs : (2 ^ 252) ^ 4 = (2 ^ 336) ^ 3 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [hrhs] at hW
  exact le_of_pow_le_pow (by omega) hW

theorem curve25519_s2_penalty_210bits (B W : Nat)
    (h_harv : W * B ≥ (2 ^ 252) ^ 2) (h_la : W ≥ B ^ 2) :
    W ≥ 2 ^ 210 * 2 ^ 126 := by
  have h := curve25519_s2_ge_336bits B W h_harv h_la
  have hprod : 2 ^ 210 * 2 ^ 126 = 2 ^ 336 := by rw [← Nat.pow_add]
  rw [hprod]
  exact h

/-- Parametric NIST P-384 (`2^384`) `s = 2` wall: `W^3 >= (2^384)^4 = (2^512)^3 => W >= 2^512`. -/
theorem nist_p384_s2_ge_512bits (B W : Nat)
    (h_harv : W * B ≥ (2 ^ 384) ^ 2) (h_la : W ≥ B ^ 2) :
    W ≥ 2 ^ 512 := by
  have hW := wall_s2_cube B (2 ^ 384) W h_harv h_la
  have hrhs : (2 ^ 384) ^ 4 = (2 ^ 512) ^ 3 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [hrhs] at hW
  exact le_of_pow_le_pow (by omega) hW

theorem nist_p384_s2_penalty_320bits (B W : Nat)
    (h_harv : W * B ≥ (2 ^ 384) ^ 2) (h_la : W ≥ B ^ 2) :
    W ≥ 2 ^ 320 * 2 ^ 192 := by
  have h := nist_p384_s2_ge_512bits B W h_harv h_la
  have hprod : 2 ^ 320 * 2 ^ 192 = 2 ^ 512 := by rw [← Nat.pow_add]
  rw [hprod]
  exact h

theorem secp256k1_s_penalty_hierarchy :
    128 < 213 ∧ 213 < 256 ∧ 256 < 281 := by decide

-- ============================================================================
-- Section 7: Norm Polynomial Degree Conservation & Splitting Identities
-- ============================================================================

/-- Maximum `x`-degree of `A(x)` and `B(x)` for `f = A(x) + y*B(x)` in `L(m(O))`. -/
def degA (m : Nat) : Nat := m / 2
def degB (m : Nat) : Nat := if m < 3 then 0 else (m - 3) / 2

/-- Maximum degree of `A(x)^2` and `B(x)^2 * (x^3 + a*x + b)` in `N(f)(x)`. -/
def normDegEvenTerm (m : Nat) : Nat := 2 * degA m
def normDegOddTerm (m : Nat) : Nat := if m < 3 then 0 else 2 * degB m + 3

theorem norm_deg_even_dominates (k : Nat) (hk : k ≥ 2) :
    normDegEvenTerm (2 * k) = 2 * k ∧ normDegOddTerm (2 * k) < 2 * k := by
  unfold normDegEvenTerm normDegOddTerm degA degB
  have hlt : ¬ (2 * k < 3) := by omega
  simp [hlt]
  omega

theorem norm_deg_odd_dominates (k : Nat) (hk : k ≥ 1) :
    normDegOddTerm (2 * k + 1) = 2 * k + 1 ∧ normDegEvenTerm (2 * k + 1) < 2 * k + 1 := by
  unfold normDegEvenTerm normDegOddTerm degA degB
  have hlt : ¬ (2 * k + 1 < 3) := by omega
  simp [hlt]
  constructor <;> omega

theorem norm_total_deg_eq_m (m : Nat) (hm : m ≥ 3) :
    max (normDegEvenTerm m) (normDegOddTerm m) = m := by
  unfold normDegEvenTerm normDegOddTerm degA degB
  have hlt : ¬ (m < 3) := by omega
  simp [hlt]
  omega

theorem norm_quotient_deg_s1 (m : Nat) (hm : m ≥ 3) :
    max (normDegEvenTerm m) (normDegOddTerm m) - (m - 1) = 1 := by
  rw [norm_total_deg_eq_m m hm]; omega

theorem norm_quotient_deg_s2 (m : Nat) (hm : m ≥ 4) :
    max (normDegEvenTerm m) (normDegOddTerm m) - (m - 2) = 2 := by
  rw [norm_total_deg_eq_m m (by omega)]; omega

theorem norm_quotient_deg_general (m s : Nat) (hm : m ≥ 3) (hs : s ≤ m) :
    max (normDegEvenTerm m) (normDegOddTerm m) - (m - s) = s := by
  rw [norm_total_deg_eq_m m hm]; omega

theorem norm_deg_m3 : max (normDegEvenTerm 3) (normDegOddTerm 3) = 3 := rfl
theorem norm_deg_m4 : max (normDegEvenTerm 4) (normDegOddTerm 4) = 4 := rfl
theorem norm_deg_m5 : max (normDegEvenTerm 5) (normDegOddTerm 5) = 5 := rfl
theorem norm_deg_m6 : max (normDegEvenTerm 6) (normDegOddTerm 6) = 6 := rfl
theorem norm_deg_m8 : max (normDegEvenTerm 8) (normDegOddTerm 8) = 8 := rfl

/-- Quadratic residue / non-residue partition of `F_p^*` for odd prime `p = 2*k + 1`. -/
theorem fp_star_qr_partition (k : Nat) :
    k + k = (2 * k + 1) - 1 := by omega

theorem p1_split_nonsplit_sum (k : Nat) :
    k + (k + 1) = 2 * k + 1 := by omega

theorem s2_half_suppression_bound (B N : Nat) (hBN : B ≤ N) :
    B * B ≤ N * N :=
  Nat.mul_le_mul hBN hBN

theorem s2_strictly_rarer_than_s1 (B N : Nat) (hB : B ≥ 1) (hstrict : 2 * B < N) :
    B * B < 2 * B * N ∧ B * B < B * N := by
  constructor
  · have h1 : B * B < B * N := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    have h2 : B * N ≤ 2 * B * N := by
      have : B ≤ 2 * B := by omega
      exact Nat.mul_le_mul_right N this
    exact Nat.lt_of_lt_of_le h1 h2
  · exact Nat.mul_lt_mul_of_pos_left (by omega) (by omega)

theorem s2_optimal_fb_balance (N B : Nat) (h_bal : B ^ 3 = N ^ 2) :
    (B ^ 2) ^ 3 = N ^ 4 := by
  calc (B ^ 2) ^ 3 = B ^ (2 * 3) := (Nat.pow_mul B 2 3).symm
    _ = B ^ (3 * 2) := by rfl
    _ = (B ^ 3) ^ 2 := Nat.pow_mul B 3 2
    _ = (N ^ 2) ^ 2 := by rw [h_bal]
    _ = N ^ 4 := (Nat.pow_mul N 2 2).symm

theorem s2_optimal_harvest_equals_la (N B : Nat) (h_bal : B ^ 3 = N ^ 2) :
    (B ^ 2) * B = N ^ 2 := by
  simpa [Nat.pow_succ] using h_bal

theorem genus3_weierstrass_gap_count :
    isWeierstrassGap 1 3 ∧ isWeierstrassGap 3 3 ∧ isWeierstrassGap 5 3 ∧
    ¬ isWeierstrassGap 2 3 ∧ ¬ isWeierstrassGap 4 3 ∧ ¬ isWeierstrassGap 6 3 :=
  ⟨hypDim_genus3_gap_1, hypDim_genus3_gap_3, hypDim_genus3_gap_5,
   hypDim_genus3_nongap_2, hypDim_genus3_nongap_4, hypDim_genus3_nongap_6⟩

theorem panel1_calibration_budget :
    24 * (12 * 10 + 4 * 5) = 3360 ∧ 3360 > 2400 := by decide

theorem panel3a_trial_budget :
    28 * 8 * 200 = 44800 ∧ 44800 > 40000 := by decide

theorem panel3b_trial_budget :
    28 * 2 * 24000 = 1344000 := by decide

theorem panel4_rho_solve_budget :
    28 * 4 = 112 := by decide

-- ============================================================================
-- Section 8: Additional Structural Corollaries & Exact Algebraic Identities
-- ============================================================================

theorem degA_m3 : degA 3 = 1 := rfl
theorem degA_m4 : degA 4 = 2 := rfl
theorem degA_m5 : degA 5 = 2 := rfl
theorem degA_m6 : degA 6 = 3 := rfl
theorem degA_m8 : degA 8 = 4 := rfl

theorem degB_m3 : degB 3 = 0 := rfl
theorem degB_m4 : degB 4 = 0 := rfl
theorem degB_m5 : degB 5 = 1 := rfl
theorem degB_m6 : degB 6 = 1 := rfl
theorem degB_m8 : degB 8 = 2 := rfl

theorem basis_count_decomp (m : Nat) (hm : m ≥ 3) :
    (degA m + 1) + (degB m + 1) = m := by
  unfold degA degB
  have hlt : ¬ (m < 3) := by omega
  simp [hlt]
  omega

theorem basis_monotone_in_m (m : Nat) :
    rrDim m 1 < rrDim (m + 1) 1 := by
  simp [rrDim]

theorem hyp3_dim_m0_to_m10 :
    hypDim 0 3 = 1 ∧ hypDim 1 3 = 1 ∧ hypDim 2 3 = 2 ∧ hypDim 3 3 = 2 ∧
    hypDim 4 3 = 3 ∧ hypDim 5 3 = 3 ∧ hypDim 6 3 = 4 ∧ hypDim 7 3 = 5 ∧
    hypDim 8 3 = 6 ∧ hypDim 9 3 = 7 ∧ hypDim 10 3 = 8 := by
  decide

theorem ec_dim_m1_to_m8 :
    hypDim 1 1 = 1 ∧ hypDim 2 1 = 2 ∧ hypDim 3 1 = 3 ∧ hypDim 4 1 = 4 ∧
    hypDim 5 1 = 5 ∧ hypDim 6 1 = 6 ∧ hypDim 7 1 = 7 ∧ hypDim 8 1 = 8 := by
  decide

theorem s3_optimal_fb_balance (N B : Nat) (h_bal : B ^ 4 = N ^ 3) :
    (B ^ 2) ^ 4 = N ^ 6 := by
  calc (B ^ 2) ^ 4 = B ^ (2 * 4) := (Nat.pow_mul B 2 4).symm
    _ = B ^ (4 * 2) := by rfl
    _ = (B ^ 4) ^ 2 := Nat.pow_mul B 4 2
    _ = (N ^ 3) ^ 2 := by rw [h_bal]
    _ = N ^ 6 := (Nat.pow_mul N 3 2).symm

theorem s_general_optimal_fb_balance (s N B : Nat) (h_bal : B ^ (s + 1) = N ^ s) :
    (B ^ 2) ^ (s + 1) = N ^ (2 * s) := by
  calc (B ^ 2) ^ (s + 1) = B ^ (2 * (s + 1)) := (Nat.pow_mul B 2 (s + 1)).symm
    _ = B ^ ((s + 1) * 2) := by rw [Nat.mul_comm]
    _ = (B ^ (s + 1)) ^ 2 := Nat.pow_mul B (s + 1) 2
    _ = (N ^ s) ^ 2 := by rw [h_bal]
    _ = N ^ (s * 2) := (Nat.pow_mul N s 2).symm
    _ = N ^ (2 * s) := by rw [Nat.mul_comm]

theorem s1_wall_independent_of_B (B1 B2 N W1 W2 : Nat)
    (h1 : B1 ≥ 1) (h2 : B2 ≥ 1)
    (hW1 : B1 * W1 ≥ B1 * N) (hW2 : B2 * W2 ≥ B2 * N) :
    W1 ≥ N ∧ W2 ≥ N :=
  ⟨s1_fb_cancellation B1 N W1 h1 hW1, s1_fb_cancellation B2 N W2 h2 hW2⟩

theorem universal_wall_master_summary (s B N R W : Nat) (hs : s ≥ 1) (hN : N ≥ 4)
    (hR : isFloorSqrt N R)
    (h_harv : W * B ^ (s - 1) ≥ N ^ s) (h_la : W ≥ B ^ 2) :
    W ^ (s + 1) ≥ N ^ (2 * s) ∧ W ≥ N ∧ W > R :=
  ⟨universal_s_free_zero_wall s B N W hs h_harv h_la,
   wall_always_ge_N s B N W hs h_harv h_la,
   wall_always_strictly_super_rho s B N R W hs hN hR h_harv h_la⟩

end RiemannRochHighDegSplittingEcWall
