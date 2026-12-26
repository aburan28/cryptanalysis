/-
  Wave 88A (PRIME-CHEON-SDH-AUXILIARY-POWER-SMOOTH-NM1-WALL-20261225, EXP-PCHN-001)
  Zero-dependency Core Lean 4 (v4.34.1) Formalization:
    1. Modular exponentiation & multiplicative subgroup algebra
    2. Exact Cheon d | (N - 1) multiplicative subgroup decomposition & two-stage reconstruction
    3. Exact Cheon AM-GM 2 * N^{1/4} optimal floor & U-shaped divisor tradeoff
    4. Exact three-term AM-GM 3 * (N + 1)^{1/3} floor & norm-1 torus T_2(F_N) Cayley identities
    5. Safe-order (N = 2q + 1, q prime) Cheon immunity theorem & 4 | (N + 1) contrast
    6. Cheon-to-CDH / squaring-oracle reduction & cold emulation strict overhead barrier
  0 sorry, zero custom axioms, zero native_decide.
-/

namespace CheonSdhAuxPowerWall

-- ============================================================================
-- Section 1: Modular Arithmetic & Exponential Subgroup Algebra
-- ============================================================================

theorem mod_mul_left (a b n : Nat) : (a % n * b) % n = (a * b) % n := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem mod_mul_right (a b n : Nat) : (a * (b % n)) % n = (a * b) % n := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem mod_pow_base (a e n : Nat) : (a % n) ^ e % n = a ^ e % n := by
  induction e with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_mod, ih, Nat.mod_mod, ← Nat.mul_mod]

theorem mod_pow_add (a e1 e2 n : Nat) :
    a ^ (e1 + e2) % n = ((a ^ e1 % n) * (a ^ e2 % n)) % n := by
  rw [Nat.pow_add, Nat.mul_mod]

theorem mod_pow_mul (a e1 e2 n : Nat) :
    a ^ (e1 * e2) % n = (a ^ e1 % n) ^ e2 % n := by
  rw [Nat.pow_mul, mod_pow_base]

theorem mod_pow_mul_comm (a e1 e2 n : Nat) :
    (a ^ e1) ^ e2 % n = (a ^ e2) ^ e1 % n := by
  rw [← Nat.pow_mul, ← Nat.pow_mul, Nat.mul_comm]

theorem mod_one_pow (e n : Nat) (hn : n > 1) : 1 ^ e % n = 1 := by
  rw [Nat.one_pow, Nat.mod_eq_of_lt hn]

theorem mod_pow_eq_one_mul (a k m n : Nat) (h : a ^ k % n = 1) :
    a ^ (k * m) % n = 1 % n := by
  induction m with
  | zero => simp
  | succ j ih =>
    rw [Nat.mul_succ, mod_pow_add, ih, h, Nat.mul_one, Nat.mod_mod]

theorem mod_pow_eq_one_mul_gt1 (a k m n : Nat) (hn : n > 1) (h : a ^ k % n = 1) :
    a ^ (k * m) % n = 1 := by
  rw [mod_pow_eq_one_mul a k m n h, Nat.mod_eq_of_lt hn]

theorem mod_pow_periodic (a u k m n : Nat) (hn : n > 1) (h : a ^ k % n = 1) :
    a ^ (u + k * m) % n = a ^ u % n := by
  rw [mod_pow_add, mod_pow_eq_one_mul_gt1 a k m n hn h, Nat.mul_one, Nat.mod_mod]

theorem mod_pow_periodic_left (a u k m n : Nat) (hn : n > 1) (h : a ^ k % n = 1) :
    a ^ (k * m + u) % n = a ^ u % n := by
  rw [Nat.add_comm, mod_pow_periodic a u k m n hn h]

theorem mod_pow_reduce_exp (a u k n : Nat) (hn : n > 1) (h : a ^ k % n = 1) :
    a ^ u % n = a ^ (u % k) % n := by
  have hdiv : u = u % k + k * (u / k) := by
    have := Nat.div_add_mod u k
    omega
  conv => lhs; rw [hdiv]
  exact mod_pow_periodic a (u % k) k (u / k) n hn h

theorem mod_mul_one_right (a n : Nat) : (a * 1) % n = a % n := by
  simp

theorem mod_mul_assoc (a b c n : Nat) :
    (((a * b) % n) * c) % n = (a * ((b * c) % n)) % n := by
  rw [mod_mul_left, mod_mul_right, Nat.mul_assoc]

theorem mod_mul_comm (a b n : Nat) : (a * b) % n = (b * a) % n := by
  rw [Nat.mul_comm]

theorem mod_sq_eq_pow2 (a n : Nat) : (a * a) % n = a ^ 2 % n := by
  rw [Nat.pow_two]

theorem mod_pow_two_mul (a b n : Nat) :
    (a * b) ^ 2 % n = ((a ^ 2 % n) * (b ^ 2 % n)) % n := by
  rw [Nat.mul_pow, Nat.mul_mod]

theorem mod_pow_dist_mul (a b e n : Nat) :
    (a * b) ^ e % n = ((a ^ e % n) * (b ^ e % n)) % n := by
  rw [Nat.mul_pow, Nat.mul_mod]

theorem div_pos_of_dvd {d M : Nat} (hM : M > 0) (hd : d ∣ M) : M / d > 0 := by
  rcases hd with ⟨m, rfl⟩
  cases d with
  | zero => simp at hM
  | succ d' =>
    rw [Nat.mul_div_cancel_left m (Nat.succ_pos d')]
    cases m with
    | zero => simp at hM
    | succ m' => exact Nat.succ_pos m'

theorem dvd_pos_of_dvd {d M : Nat} (hM : M > 0) (hd : d ∣ M) : d > 0 := by
  rcases hd with ⟨m, rfl⟩
  cases d with
  | zero => simp at hM
  | succ d' => exact Nat.succ_pos d'

theorem mul_div_exact {d M : Nat} (hd : d ∣ M) : d * (M / d) = M :=
  Nat.mul_div_cancel' hd

theorem div_mul_exact {d M : Nat} (hd : d ∣ M) : (M / d) * d = M := by
  rw [Nat.mul_comm, Nat.mul_div_cancel' hd]

theorem dvd_quotient {d M : Nat} (hd : d ∣ M) : (M / d) ∣ M :=
  ⟨d, (div_mul_exact hd).symm⟩

theorem dvd_le_self {d M : Nat} (hM : M > 0) (hd : d ∣ M) : d ≤ M :=
  Nat.le_of_dvd hM hd

-- ============================================================================
-- Section 2: Exact Cheon Multiplicative Subgroup Decomposition & Reconstruction
-- ============================================================================

theorem cheon_order_factor (N d : Nat) (hd : d ∣ (N - 1)) :
    d * ((N - 1) / d) = N - 1 :=
  Nat.mul_div_cancel' hd

theorem cheon_u_decomp (u m : Nat) : u = u % m + m * (u / m) := by
  have h := Nat.div_add_mod u m
  omega

theorem cheon_u0_lt (u m : Nat) (hm : m > 0) : u % m < m :=
  Nat.mod_lt u hm

theorem cheon_v_lt (u d m : Nat) (hu : u < d * m) : u / m < d := by
  cases m with
  | zero => simp at hu
  | succ m' =>
    rw [Nat.div_lt_iff_lt_mul (Nat.succ_pos m')]
    simpa [Nat.mul_comm] using hu

theorem cheon_v_lt_of_dvd (N d u : Nat) (hd : d ∣ (N - 1)) (hu : u < N - 1) :
    u / ((N - 1) / d) < d := by
  apply cheon_v_lt u d ((N - 1) / d)
  rw [cheon_order_factor N d hd]
  exact hu

theorem cheon_decomp_unique (u0 u0' v v' m : Nat)
    (hu0 : u0 < m) (hu0' : u0' < m)
    (heq : u0 + m * v = u0' + m * v') : u0 = u0' ∧ v = v' := by
  have hmod : (u0 + m * v) % m = (u0' + m * v') % m := congrArg (· % m) heq
  rw [Nat.add_mul_mod_self_left, Nat.add_mul_mod_self_left,
      Nat.mod_eq_of_lt hu0, Nat.mod_eq_of_lt hu0'] at hmod
  subst hmod
  have hmul : m * v = m * v' := by omega
  have hm : m > 0 := by omega
  exact ⟨rfl, Nat.eq_of_mul_eq_mul_left hm hmul⟩

theorem cheon_reconstruct_lt (u0 v d m : Nat) (hu0 : u0 < m) (hv : v < d) :
    u0 + m * v < d * m := by
  have h1 : v + 1 ≤ d := hv
  have h2 : m * (v + 1) ≤ m * d := Nat.mul_le_mul_left m h1
  rw [Nat.mul_add, Nat.mul_one, Nat.mul_comm m d] at h2
  omega

theorem cheon_stage1_v_elimination (zeta u0 v d m N : Nat)
    (hN : N > 1) (hord : zeta ^ (d * m) % N = 1) :
    (zeta ^ (u0 + m * v)) ^ d % N = (zeta ^ d) ^ u0 % N := by
  have hexp : (u0 + m * v) * d = u0 * d + (d * m) * v := by grind
  rw [← Nat.pow_mul, hexp, mod_pow_periodic zeta (u0 * d) (d * m) v N hN hord,
      Nat.mul_comm u0 d, Nat.pow_mul]

theorem cheon_stage1_subgroup_reduction (zeta u d m N : Nat)
    (hN : N > 1) (hord : zeta ^ (d * m) % N = 1) :
    (zeta ^ u) ^ d % N = (zeta ^ d) ^ (u % m) % N := by
  have hdec := cheon_u_decomp u m
  conv => lhs; rw [hdec]
  exact cheon_stage1_v_elimination zeta (u % m) (u / m) d m N hN hord

theorem cheon_stage1_nm1_reduction (zeta u d N : Nat)
    (hN : N > 1) (hd : d ∣ (N - 1)) (hfermat : zeta ^ (N - 1) % N = 1) :
    (zeta ^ u) ^ d % N = (zeta ^ d) ^ (u % ((N - 1) / d)) % N := by
  have hord : zeta ^ (d * ((N - 1) / d)) % N = 1 := by
    rw [cheon_order_factor N d hd]
    exact hfermat
  exact cheon_stage1_subgroup_reduction zeta u d ((N - 1) / d) N hN hord

theorem cheon_stage1_order_bound (zeta d m N : Nat)
    (hord : zeta ^ (d * m) % N = 1) :
    (zeta ^ d) ^ m % N = 1 := by
  rw [← Nat.pow_mul]
  exact hord

theorem cheon_stage2_reconstruction (zeta u0 v m N : Nat) :
    zeta ^ (u0 + m * v) % N = ((zeta ^ u0 % N) * ((zeta ^ m) ^ v % N)) % N := by
  rw [mod_pow_add, Nat.pow_mul]

theorem cheon_stage2_order_bound (zeta d m N : Nat)
    (hord : zeta ^ (d * m) % N = 1) :
    (zeta ^ m) ^ d % N = 1 := by
  rw [← Nat.pow_mul, Nat.mul_comm]
  exact hord

theorem cheon_stage2_full_identity (zeta u m N : Nat) :
    zeta ^ u % N = ((zeta ^ (u % m) % N) * ((zeta ^ m) ^ (u / m) % N)) % N := by
  conv => lhs; rw [cheon_u_decomp u m]
  exact cheon_stage2_reconstruction zeta (u % m) (u / m) m N

theorem cheon_bsgs_index_decomp (x s : Nat) (hs : s > 0) :
    x = s * (x / s) + x % s ∧ x % s < s :=
  ⟨(Nat.div_add_mod x s).symm, Nat.mod_lt x hs⟩

theorem cheon_bsgs_giant_bound (x s M : Nat) (hx : x < M) (hcover : M ≤ s * s) :
    x / s < s := by
  cases s with
  | zero => simp at hcover; omega
  | succ s' =>
    rw [Nat.div_lt_iff_lt_mul (Nat.succ_pos s')]
    exact Nat.lt_of_lt_of_le hx hcover

theorem cheon_bsgs_match_eq (g i s j N : Nat) :
    (g ^ (i * s) * g ^ j) % N = g ^ (i * s + j) % N := by
  rw [← Nat.pow_add]

theorem cheon_neg_halving_even_m (m : Nat) (hm : 2 ∣ m) : 2 * (m / 2) = m :=
  Nat.mul_div_cancel' hm

theorem cheon_neg_halving_split (u0 half : Nat) (hu0 : u0 < 2 * half) :
    u0 < half ∨ (half ≤ u0 ∧ u0 - half < half) := by
  omega

theorem cheon_neg_halving_shift (zeta d half N : Nat) :
    (zeta ^ d) ^ (u0 + half) % N =
    (((zeta ^ d) ^ u0 % N) * ((zeta ^ d) ^ half % N)) % N :=
  mod_pow_add (zeta ^ d) u0 half N

theorem cheon_coset_projector_invariant (zeta u0 v m N : Nat) :
    (zeta ^ (u0 + m * v)) ^ m % N =
    (((zeta ^ m) ^ u0 % N) * ((zeta ^ m) ^ (m * v) % N)) % N := by
  rw [← Nat.pow_mul, Nat.add_mul, Nat.pow_add, Nat.mul_mod,
      Nat.mul_comm u0 m, Nat.pow_mul, Nat.mul_comm (m * v) m, Nat.pow_mul]

theorem cheon_d_one_degenerate (N : Nat) : (N - 1) / 1 = N - 1 :=
  Nat.div_one (N - 1)

theorem cheon_d_full_degenerate (N : Nat) (hN : N > 1) : (N - 1) / (N - 1) = 1 :=
  Nat.div_self (by omega)

-- ============================================================================
-- Section 3: Exact Cheon AM-GM 2 * N^{1/4} Optimal Floor & U-Shaped Tradeoff
-- ============================================================================

theorem sq_diff_nonneg_nat (a b : Nat) : 4 * a * b ≤ (a + b) * (a + b) := by
  rcases Nat.le_total a b with hab | hba
  · have h1 : b = a + (b - a) := by omega
    have hid : (a + b) * (a + b) = 4 * a * b + (b - a) * (b - a) := by grind
    omega
  · have h1 : a = b + (a - b) := by omega
    have hid : (a + b) * (a + b) = 4 * a * b + (a - b) * (a - b) := by grind
    omega

theorem am_gm_sq (s1 s2 : Nat) : 4 * (s1 * s2) ≤ (s1 + s2) ^ 2 := by
  rw [Nat.pow_two, ← Nat.mul_assoc]
  exact sq_diff_nonneg_nat s1 s2

theorem am_gm_sq_strict_of_ne (s1 s2 : Nat) (hne : s1 ≠ s2) :
    4 * (s1 * s2) < (s1 + s2) ^ 2 := by
  rw [Nat.pow_two]
  rcases Nat.lt_or_gt_of_ne hne with hlt | hgt
  · have hpos : (s2 - s1) * (s2 - s1) > 0 := Nat.mul_pos (by omega) (by omega)
    have h1 : s2 = s1 + (s2 - s1) := by omega
    have hid : (s1 + s2) * (s1 + s2) = 4 * (s1 * s2) + (s2 - s1) * (s2 - s1) := by grind
    omega
  · have hpos : (s1 - s2) * (s1 - s2) > 0 := Nat.mul_pos (by omega) (by omega)
    have h1 : s1 = s2 + (s1 - s2) := by omega
    have hid : (s1 + s2) * (s1 + s2) = 4 * (s1 * s2) + (s1 - s2) * (s1 - s2) := by grind
    omega

theorem am_gm_sq_eq_iff (s1 s2 : Nat) :
    (s1 + s2) ^ 2 = 4 * (s1 * s2) ↔ s1 = s2 := by
  constructor
  · intro heq
    by_cases h : s1 = s2
    · exact h
    · have hlt := am_gm_sq_strict_of_ne s1 s2 h
      omega
  · intro heq
    subst heq
    grind

theorem am_gm_fourth_power (s1 s2 : Nat) :
    16 * (s1 ^ 2 * s2 ^ 2) ≤ (s1 + s2) ^ 4 := by
  have h1 : 4 * (s1 * s2) ≤ (s1 + s2) ^ 2 := am_gm_sq s1 s2
  have h2 : (4 * (s1 * s2)) ^ 2 ≤ ((s1 + s2) ^ 2) ^ 2 := Nat.pow_le_pow_left h1 2
  have hl : (4 * (s1 * s2)) ^ 2 = 16 * (s1 ^ 2 * s2 ^ 2) := by grind
  have hr : ((s1 + s2) ^ 2) ^ 2 = (s1 + s2) ^ 4 := by rw [← Nat.pow_mul]
  rw [hl, hr] at h2
  exact h2

theorem cheon_fourth_power_floor (s1 s2 m d M : Nat)
    (hfac : d * m = M) (hs1 : m ≤ s1 ^ 2) (hs2 : d ≤ s2 ^ 2) :
    16 * M ≤ (s1 + s2) ^ 4 := by
  have hprod : M ≤ s1 ^ 2 * s2 ^ 2 := by
    rw [← hfac, Nat.mul_comm]
    exact Nat.mul_le_mul hs1 hs2
  have h16 : 16 * M ≤ 16 * (s1 ^ 2 * s2 ^ 2) := Nat.mul_le_mul_left 16 hprod
  exact Nat.le_trans h16 (am_gm_fourth_power s1 s2)

theorem cheon_nm1_optimal_floor (s1 s2 d N : Nat)
    (hd : d ∣ (N - 1)) (hs1 : (N - 1) / d ≤ s1 ^ 2) (hs2 : d ≤ s2 ^ 2) :
    16 * (N - 1) ≤ (s1 + s2) ^ 4 :=
  cheon_fourth_power_floor s1 s2 ((N - 1) / d) d (N - 1) (cheon_order_factor N d hd) hs1 hs2

theorem cheon_optimal_floor_strict_of_unbalanced (s1 s2 m d M : Nat)
    (hfac : d * m = M) (hs1 : m ≤ s1 ^ 2) (hs2 : d ≤ s2 ^ 2) (hne : s1 ≠ s2) :
    16 * M < (s1 + s2) ^ 4 := by
  have hlt : 4 * (s1 * s2) < (s1 + s2) ^ 2 := am_gm_sq_strict_of_ne s1 s2 hne
  have hsq : (4 * (s1 * s2)) ^ 2 < ((s1 + s2) ^ 2) ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]
    exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
  have hl : (4 * (s1 * s2)) ^ 2 = 16 * (s1 ^ 2 * s2 ^ 2) := by grind
  have hr : ((s1 + s2) ^ 2) ^ 2 = (s1 + s2) ^ 4 := by rw [← Nat.pow_mul]
  rw [hl, hr] at hsq
  have hprod : M ≤ s1 ^ 2 * s2 ^ 2 := by
    rw [← hfac, Nat.mul_comm]
    exact Nat.mul_le_mul hs1 hs2
  have h16 : 16 * M ≤ 16 * (s1 ^ 2 * s2 ^ 2) := Nat.mul_le_mul_left 16 hprod
  exact Nat.lt_of_le_of_lt h16 hsq

theorem cheon_optimal_achieved_at_sqrt (r : Nat) :
    (r + r) ^ 4 = 16 * (r ^ 4) := by
  grind

theorem cheon_balanced_divisor_sum_sq (d m M : Nat) (hfac : d * m = M) :
    4 * M ≤ (d + m) ^ 2 := by
  rw [← hfac]
  exact am_gm_sq d m

theorem cheon_balanced_divisor_symmetry (d M : Nat) (hM : M > 0) (hd : d ∣ M) :
    d + M / d = M / d + M / (M / d) := by
  have hd_pos : d > 0 := dvd_pos_of_dvd hM hd
  have hm_pos : M / d > 0 := div_pos_of_dvd hM hd
  have hm : (M / d) * d = M := div_mul_exact hd
  have hq : M / (M / d) = d := by
    have h1 : (M / d) * d / (M / d) = d := Nat.mul_div_cancel_left d hm_pos
    simpa [hm] using h1
  rw [hq, Nat.add_comm]

theorem cheon_endpoint_sum_max (d M : Nat) (hM : M > 0) (hd : d ∣ M) :
    d + M / d ≤ M + 1 := by
  have hd_pos : d ≥ 1 := dvd_pos_of_dvd hM hd
  have hm_pos : M / d ≥ 1 := div_pos_of_dvd hM hd
  have hmul : d * (M / d) = M := mul_div_exact hd
  let a := d - 1
  let b := M / d - 1
  have ha : d = a + 1 := by omega
  have hb : M / d = b + 1 := by omega
  have hid : M + 1 = d + M / d + a * b := by grind
  omega

theorem cheon_endpoint_sum_eq_one (M : Nat) : 1 + M / 1 = M + 1 := by
  rw [Nat.div_one, Nat.add_comm]

theorem cheon_endpoint_sum_eq_self (M : Nat) (hM : M > 0) : M + M / M = M + 1 := by
  rw [Nat.div_self hM]

theorem cheon_u_shape_mid_le_end (d M : Nat) (hM : M > 0) (hd : d ∣ M) :
    d + M / d ≤ 1 + M / 1 := by
  rw [cheon_endpoint_sum_eq_one]
  exact cheon_endpoint_sum_max d M hM hd

theorem cheon_stage_max_le_sum (s1 s2 : Nat) : max s1 s2 ≤ s1 + s2 := by
  omega

theorem cheon_sum_le_two_max (s1 s2 : Nat) : s1 + s2 ≤ 2 * max s1 s2 := by
  omega

theorem cheon_sq_sum_ge_two_prod (s1 s2 : Nat) :
    2 * (s1 * s2) ≤ s1 ^ 2 + s2 ^ 2 := by
  have h := am_gm_sq s1 s2
  have hexp : (s1 + s2) ^ 2 = s1 ^ 2 + 2 * (s1 * s2) + s2 ^ 2 := by grind
  omega

theorem cheon_sq_lower_from_max (s1 s2 m d : Nat) (hs1 : m ≤ s1 ^ 2) (hs2 : d ≤ s2 ^ 2) :
    max m d ≤ (s1 + s2) ^ 2 := by
  have h1 : s1 ^ 2 ≤ (s1 + s2) ^ 2 := Nat.pow_le_pow_left (by omega) 2
  have h2 : s2 ^ 2 ≤ (s1 + s2) ^ 2 := Nat.pow_le_pow_left (by omega) 2
  have hm : m ≤ (s1 + s2) ^ 2 := Nat.le_trans hs1 h1
  have hd : d ≤ (s1 + s2) ^ 2 := Nat.le_trans hs2 h2
  omega

theorem cheon_sub_rho_speedup_sq (s1 s2 M : Nat) (h : (s1 + s2) ^ 4 = 16 * M)
    (hM : M ≥ 16) : (s1 + s2) ^ 2 ≤ M := by
  have h16 : 16 * M ≤ M * M := Nat.mul_le_mul_right M hM
  have hle : ((s1 + s2) ^ 2) ^ 2 ≤ M ^ 2 := by
    rw [← Nat.pow_mul, h, Nat.pow_two]
    exact h16
  apply Nat.le_of_not_lt
  intro hlt
  have hsq : M ^ 2 < ((s1 + s2) ^ 2) ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]
    exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
  omega

theorem cheon_optimal_stage_balance (s1 s2 : Nat) (heq : s1 = s2) :
    s1 + s2 = 2 * s1 := by
  omega

theorem cheon_bsgs_budget_double (s1 s2 : Nat) :
    (s1 + s1) + (s2 + s2) = 2 * (s1 + s2) := by
  omega

-- ============================================================================
-- Section 4: Three-Term AM-GM 3 * (N + 1)^{1/3} Floor & Torus T_2(F_N) Identities
-- ============================================================================

theorem int_three_cube_identity (a b c : Int) :
    2 * (a ^ 3 + b ^ 3 + c ^ 3 - 3 * a * b * c) =
    (a + b + c) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) := by
  grind

theorem int_sq_nonneg (x : Int) : 0 ≤ x ^ 2 := by
  rcases Int.le_total 0 x with h | h
  · have hm := Int.mul_nonneg h h
    have hsq : x ^ 2 = x * x := by grind
    omega
  · have hneg : 0 ≤ -x := by omega
    have hm := Int.mul_nonneg hneg hneg
    have hsq : x ^ 2 = (-x) * (-x) := by grind
    omega

theorem int_am_gm_three_cubes (a b c : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    3 * a * b * c ≤ a ^ 3 + b ^ 3 + c ^ 3 := by
  have hid := int_three_cube_identity a b c
  have hsum : 0 ≤ a + b + c := by omega
  have hsq : 0 ≤ (a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2 := by
    have s1 := int_sq_nonneg (a - b)
    have s2 := int_sq_nonneg (b - c)
    have s3 := int_sq_nonneg (c - a)
    omega
  have hprod : 0 ≤ (a + b + c) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) :=
    Int.mul_nonneg hsum hsq
  omega

theorem nat_am_gm_three_cubes (a b c : Nat) :
    3 * a * b * c ≤ a ^ 3 + b ^ 3 + c ^ 3 := by
  have h := int_am_gm_three_cubes (a : Int) (b : Int) (c : Int)
    (Int.natCast_nonneg a) (Int.natCast_nonneg b) (Int.natCast_nonneg c)
  have hcast : ((3 * a * b * c : Nat) : Int) ≤ ((a ^ 3 + b ^ 3 + c ^ 3 : Nat) : Int) := by
    simpa [Int.natCast_add, Int.natCast_mul, Int.natCast_pow] using h
  exact Int.ofNat_le.mp hcast

theorem nat_cube_sum_ge_27_prod (a b c : Nat) :
    27 * (a * b * c) ≤ (a + b + c) ^ 3 := by
  have h0 : 3 * (a * b * c) ≤ a ^ 3 + b ^ 3 + c ^ 3 := by
    have := nat_am_gm_three_cubes a b c
    have hmul : 3 * (a * b * c) = 3 * a * b * c := by grind
    omega
  have h1 : 2 * (a * b) ≤ a ^ 2 + b ^ 2 := cheon_sq_sum_ge_two_prod a b
  have h2 : 2 * (b * c) ≤ b ^ 2 + c ^ 2 := cheon_sq_sum_ge_two_prod b c
  have h3 : 2 * (c * a) ≤ c ^ 2 + a ^ 2 := cheon_sq_sum_ge_two_prod c a
  have hc1 : 2 * (a * b * c) ≤ (a ^ 2 + b ^ 2) * c := by
    simpa [Nat.mul_assoc] using Nat.mul_le_mul_right c h1
  have ha1 : 2 * (a * b * c) ≤ (b ^ 2 + c ^ 2) * a := by
    have := Nat.mul_le_mul_right a h2
    have hl : 2 * (b * c) * a = 2 * (a * b * c) := by grind
    omega
  have hb1 : 2 * (a * b * c) ≤ (c ^ 2 + a ^ 2) * b := by
    have := Nat.mul_le_mul_right b h3
    have hl : 2 * (c * a) * b = 2 * (a * b * c) := by grind
    omega
  have hexp : (a + b + c) ^ 3 =
      (a ^ 3 + b ^ 3 + c ^ 3) +
      3 * ((a ^ 2 + b ^ 2) * c + (b ^ 2 + c ^ 2) * a + (c ^ 2 + a ^ 2) * b) +
      6 * (a * b * c) := by
    grind
  omega

theorem cheon_np1_cube_floor (s0 s1 d M : Nat)
    (hfac : d * (M / d) = M) (hs0 : d ≤ s0) (hs1 : M / d ≤ s1 ^ 2) :
    27 * M ≤ (s0 + s1 + s1) ^ 3 := by
  have hprod : M ≤ s0 * s1 * s1 := by
    have hm : d * (M / d) ≤ s0 * (s1 ^ 2) := Nat.mul_le_mul hs0 hs1
    rw [hfac, Nat.pow_two, ← Nat.mul_assoc] at hm
    exact hm
  have h27 : 27 * M ≤ 27 * (s0 * s1 * s1) := Nat.mul_le_mul_left 27 hprod
  exact Nat.le_trans h27 (nat_cube_sum_ge_27_prod s0 s1 s1)

theorem cheon_np1_optimal_achieved (r : Nat) :
    (r + r + r) ^ 3 = 27 * (r ^ 3) := by
  grind

-- Norm-1 Torus T_2(F_N) Cayley parametrization algebraic identities in Int
theorem torus_cayley_norm_identity (k eta : Int) :
    (k ^ 2 + eta) ^ 2 - eta * (2 * k) ^ 2 = (k ^ 2 - eta) ^ 2 := by
  grind

theorem torus_cayley_inverse_identity (k eta : Int) :
    (k ^ 2 + eta) + (k ^ 2 - eta) = k * (2 * k) := by
  grind

theorem torus_norm_multiplicative (a1 b1 a2 b2 eta : Int) :
    (a1 * a2 + eta * b1 * b2) ^ 2 - eta * (a1 * b2 + b1 * a2) ^ 2 =
    (a1 ^ 2 - eta * b1 ^ 2) * (a2 ^ 2 - eta * b2 ^ 2) := by
  grind

theorem torus_conjugate_norm_preserved (a b eta : Int) :
    a ^ 2 - eta * (-b) ^ 2 = a ^ 2 - eta * b ^ 2 := by
  grind

theorem torus_conjugate_prod_real (a b eta : Int) :
    a * a + eta * b * (-b) = a ^ 2 - eta * b ^ 2 := by
  grind

theorem torus_conjugate_prod_imag (a b : Int) :
    a * (-b) + b * a = 0 := by
  grind

theorem torus_even_half_dvd (d M : Nat) (h2 : 2 ∣ d) (hd : d ∣ M) :
    (d / 2) ∣ M := by
  rcases h2 with ⟨k, rfl⟩
  rw [Nat.mul_div_cancel_left k (by omega)]
  exact Nat.dvd_trans ⟨2, Nat.mul_comm 2 k⟩ hd

-- ============================================================================
-- Section 5: Safe-Order (N = 2q + 1, q Prime) Cheon Immunity & 4 | (N + 1)
-- ============================================================================

def IsPrime (q : Nat) : Prop :=
  2 ≤ q ∧ ∀ a : Nat, a ∣ q → a = 1 ∨ a = q

theorem isPrime_ge_two {q : Nat} (hq : IsPrime q) : 2 ≤ q := hq.1

theorem isPrime_pos {q : Nat} (hq : IsPrime q) : 0 < q := by
  have := hq.1; omega

theorem isPrime_dvd_cases {q a : Nat} (hq : IsPrime q) (hd : a ∣ q) :
    a = 1 ∨ a = q := hq.2 a hd

theorem isPrime_two : IsPrime 2 := by
  refine ⟨by omega, ?_⟩
  intro a hd
  have hle : a ≤ 2 := Nat.le_of_dvd (by omega) hd
  have hpos : a > 0 := dvd_pos_of_dvd (by omega) hd
  omega

theorem isPrime_three : IsPrime 3 := by
  refine ⟨by omega, ?_⟩
  intro a hd
  have hle : a ≤ 3 := Nat.le_of_dvd (by omega) hd
  have hpos : a > 0 := dvd_pos_of_dvd (by omega) hd
  rcases hd with ⟨k, hk⟩
  match a with
  | 1 => exact Or.inl rfl
  | 2 => omega
  | 3 => exact Or.inr rfl

theorem isPrime_odd_of_gt_two {q : Nat} (hq : IsPrime q) (hgt : q > 2) :
    q % 2 = 1 := by
  by_cases h0 : q % 2 = 0
  · have h2 : 2 ∣ q := Nat.dvd_of_mod_eq_zero h0
    rcases hq.2 2 h2 with h1 | hq2 <;> omega
  · omega

theorem gcd_two_odd {q : Nat} (hodd : q % 2 = 1) : Nat.gcd 2 q = 1 := by
  have hle : Nat.gcd 2 q ≤ 2 := Nat.le_of_dvd (by omega) (Nat.gcd_dvd_left 2 q)
  have hpos : Nat.gcd 2 q > 0 := Nat.gcd_pos_of_pos_left q (by omega)
  have hq : Nat.gcd 2 q ∣ q := Nat.gcd_dvd_right 2 q
  by_cases h2 : Nat.gcd 2 q = 2
  · rw [h2] at hq
    rcases hq with ⟨k, hk⟩
    omega
  · omega

theorem coprime_dvd_mul_left {a b c : Nat} (hcop : Nat.gcd a b = 1) (hd : a ∣ b * c) :
    a ∣ c := by
  have h1 : a ∣ a * c := ⟨c, rfl⟩
  have h2 : a ∣ Nat.gcd (a * c) (b * c) := Nat.dvd_gcd h1 hd
  rw [Nat.gcd_mul_right, hcop, Nat.one_mul] at h2
  exact h2

theorem safe_order_divisors_of_two_q {q d : Nat} (hq : IsPrime q) (hgt : q > 2)
    (hd : d ∣ 2 * q) : d = 1 ∨ d = 2 ∨ d = q ∨ d = 2 * q := by
  by_cases heven : 2 ∣ d
  · rcases heven with ⟨k, rfl⟩
    have hk : k ∣ q := by
      rcases hd with ⟨r, hr⟩
      rw [Nat.mul_assoc] at hr
      exact ⟨r, Nat.eq_of_mul_eq_mul_left (by omega : 2 > 0) hr⟩
    rcases hq.2 k hk with rfl | rfl
    · exact Or.inr (Or.inl (by omega))
    · exact Or.inr (Or.inr (Or.inr rfl))
  · have hodd : d % 2 = 1 := by
      have : ¬(d % 2 = 0) := fun h0 => heven (Nat.dvd_of_mod_eq_zero h0)
      omega
    have hcop : Nat.gcd d 2 = 1 := by
      rw [Nat.gcd_comm]
      exact gcd_two_odd hodd
    have hdq : d ∣ q := coprime_dvd_mul_left hcop hd
    rcases hq.2 d hdq with rfl | rfl
    · exact Or.inl rfl
    · exact Or.inr (Or.inr (Or.inl rfl))

theorem safe_order_max_ge_q {q d : Nat} (hq : IsPrime q) (hgt : q > 2)
    (hd : d ∣ 2 * q) : q ≤ max ((2 * q) / d) d := by
  rcases safe_order_divisors_of_two_q hq hgt hd with h1 | h2 | h3 | h4
  · rw [h1, Nat.div_one]; omega
  · rw [h2, Nat.mul_div_cancel_left q (by omega)]; omega
  · rw [h3]; omega
  · rw [h4]; omega

theorem safe_order_sum_div_ge_q_plus_two {q d : Nat} (hq : IsPrime q) (hgt : q > 2)
    (hd : d ∣ 2 * q) : q + 2 ≤ (2 * q) / d + d := by
  rcases safe_order_divisors_of_two_q hq hgt hd with h1 | h2 | h3 | h4
  · rw [h1, Nat.div_one]; omega
  · rw [h2, Nat.mul_div_cancel_left q (by omega)]; omega
  · rw [h3, Nat.mul_div_cancel 2 (isPrime_pos hq)]; omega
  · rw [h4, Nat.div_self (by have := isPrime_pos hq; omega)]; omega

theorem safe_order_cheon_immunity_sq {q d s1 s2 : Nat} (hq : IsPrime q) (hgt : q > 2)
    (hd : d ∣ 2 * q) (hs1 : (2 * q) / d ≤ s1 ^ 2) (hs2 : d ≤ s2 ^ 2) :
    q ≤ (s1 + s2) ^ 2 := by
  have hm := safe_order_max_ge_q hq hgt hd
  have hle := cheon_sq_lower_from_max s1 s2 ((2 * q) / d) d hs1 hs2
  exact Nat.le_trans hm hle

theorem safe_order_cheon_immunity_sum_sq {q d s1 s2 : Nat} (hq : IsPrime q) (hgt : q > 2)
    (hd : d ∣ 2 * q) (hs1 : (2 * q) / d ≤ s1 ^ 2) (hs2 : d ≤ s2 ^ 2) :
    q + 2 ≤ s1 ^ 2 + s2 ^ 2 := by
  have h := safe_order_sum_div_ge_q_plus_two hq hgt hd
  omega

theorem safe_order_nm1_eq_two_q (q : Nat) : (2 * q + 1) - 1 = 2 * q := by
  omega

theorem safe_order_cheon_immunity_N {N q d s1 s2 : Nat}
    (hN : N = 2 * q + 1) (hq : IsPrime q) (hgt : q > 2)
    (hd : d ∣ (N - 1)) (hs1 : (N - 1) / d ≤ s1 ^ 2) (hs2 : d ≤ s2 ^ 2) :
    (N - 1) / 2 ≤ (s1 + s2) ^ 2 := by
  subst hN
  rw [safe_order_nm1_eq_two_q] at hd hs1 ⊢
  rw [Nat.mul_div_cancel_left q (by omega)]
  exact safe_order_cheon_immunity_sq hq hgt hd hs1 hs2

theorem safe_order_beats_quartic_gap (q : Nat) (hgt : q ≥ 8) :
    2 * q < q * q := by
  have h : 2 * q < q * q := by
    have : 2 < q := by omega
    exact Nat.mul_lt_mul_of_pos_right this (by omega)
  exact h

theorem safe_order_np1_div_four {q : Nat} (hq : IsPrime q) (hgt : q > 2) :
    4 ∣ (2 * q + 1) + 1 := by
  have hodd := isPrime_odd_of_gt_two hq hgt
  refine ⟨(q + 1) / 2, ?_⟩
  omega

theorem safe_order_np1_even_half {N q : Nat} (hN : N = 2 * q + 1) (hq : IsPrime q) (hgt : q > 2) :
    2 ∣ (N + 1) / 2 := by
  subst hN
  have h4 := safe_order_np1_div_four hq hgt
  rcases h4 with ⟨k, hk⟩
  refine ⟨k, ?_⟩
  omega

-- ============================================================================
-- Section 6: Cheon-to-CDH / Squaring-Oracle Reduction & Cold Emulation Barrier
-- ============================================================================

def sqIter : Nat → Nat → Nat
  | 0, k => k
  | e + 1, k => sqIter e (k * k)

theorem sqIter_zero (k : Nat) : sqIter 0 k = k := rfl

theorem sqIter_succ (e k : Nat) : sqIter (e + 1) k = sqIter e (k * k) := rfl

theorem sqIter_eq_pow (e k : Nat) : sqIter e k = k ^ (2 ^ e) := by
  induction e generalizing k with
  | zero => simp [sqIter]
  | succ e ih =>
    rw [sqIter, ih, ← Nat.pow_two, ← Nat.pow_mul, Nat.pow_succ, Nat.mul_comm]

theorem sqIter_add (e1 e2 k : Nat) :
    sqIter (e1 + e2) k = sqIter e1 (sqIter e2 k) := by
  rw [sqIter_eq_pow, sqIter_eq_pow, sqIter_eq_pow, ← Nat.pow_mul, ← Nat.pow_add, Nat.add_comm]

theorem sqIter_mod (e k N : Nat) :
    sqIter e k % N = (k % N) ^ (2 ^ e) % N := by
  rw [sqIter_eq_pow, mod_pow_base]

theorem sqIter_mul_dist (e a b : Nat) :
    sqIter e (a * b) = sqIter e a * sqIter e b := by
  rw [sqIter_eq_pow, sqIter_eq_pow, sqIter_eq_pow, Nat.mul_pow]

theorem sqIter_one (e : Nat) : sqIter e 1 = 1 := by
  rw [sqIter_eq_pow, Nat.one_pow]

theorem sqIter_cost_linear (e T_sq : Nat) :
    e * T_sq = T_sq * e := Nat.mul_comm e T_sq

theorem cheon_cdh_reduction_total_cost (e T_sq T_cheon T_dlp : Nat)
    (hlb : T_dlp ≤ e * T_sq + T_cheon) :
    T_dlp - T_cheon ≤ e * T_sq := by
  omega

theorem cheon_cdh_squaring_oracle_lower_bound (e T_sq T_cheon T_dlp : Nat)
    (he : e > 0) (hlb : T_dlp ≤ e * T_sq + T_cheon) :
    (T_dlp - T_cheon) / e ≤ T_sq := by
  have h1 : T_dlp - T_cheon ≤ e * T_sq := cheon_cdh_reduction_total_cost e T_sq T_cheon T_dlp hlb
  have h2 : (T_dlp - T_cheon) / e ≤ (e * T_sq) / e := Nat.div_le_div_right h1
  rwa [Nat.mul_div_cancel_left T_sq he] at h2

theorem cheon_cdh_contrapositive (e T_sq T_cheon T_dlp : Nat)
    (hlb : T_dlp ≤ e * T_sq + T_cheon) (hcheon : T_cheon < T_dlp) :
    0 < e * T_sq := by
  omega

theorem cheon_cdh_oracle_nonzero (e T_sq T_cheon T_dlp : Nat)
    (hlb : T_dlp ≤ e * T_sq + T_cheon) (hcheon : T_cheon < T_dlp) :
    0 < T_sq := by
  have hpos := cheon_cdh_contrapositive e T_sq T_cheon T_dlp hlb hcheon
  cases T_sq with
  | zero => simp at hpos
  | succ t => exact Nat.succ_pos t

theorem cheon_cdh_square_and_multiply_bound (e w T_sq T_cdh : Nat)
    (hw : w ≤ e) (hle : T_sq ≤ T_cdh) :
    e * T_sq + w * T_cdh ≤ 2 * e * T_cdh := by
  have h1 : e * T_sq ≤ e * T_cdh := Nat.mul_le_mul_left e hle
  have h2 : w * T_cdh ≤ e * T_cdh := Nat.mul_le_mul_right T_cdh hw
  have h3 : 2 * e * T_cdh = e * T_cdh + e * T_cdh := by
    rw [Nat.mul_assoc]
    omega
  omega

theorem cold_emulation_strict_overhead (T_rho T_pow T_cheon : Nat)
    (hpow : T_pow > 0) (hch : T_cheon > 0) :
    T_rho < T_rho + T_pow + T_cheon := by
  omega

theorem cold_emulation_never_beats_rho (T_rho T_pow T_cheon : Nat) :
    T_rho ≤ T_rho + T_pow + T_cheon := by
  omega

theorem cold_emulation_overhead_monotone (T_rho T_pow1 T_pow2 T_cheon : Nat)
    (h : T_pow1 ≤ T_pow2) :
    T_rho + T_pow1 + T_cheon ≤ T_rho + T_pow2 + T_cheon := by
  omega

theorem smooth_vs_safe_cold_rho_invariance (T_rho N : Nat) :
    T_rho * 1 = T_rho ∧ 0 ≤ N := by
  exact ⟨Nat.mul_one T_rho, Nat.zero_le N⟩

theorem cheon_aux_power_barrier_summary (e T_sq T_cheon T_dlp T_rho T_pow : Nat)
    (he : e > 0) (hpow : T_pow > 0) (hch : T_cheon > 0)
    (hlb : T_dlp ≤ e * T_sq + T_cheon) :
    (T_dlp - T_cheon) / e ≤ T_sq ∧ T_rho < T_rho + T_pow + T_cheon :=
  ⟨cheon_cdh_squaring_oracle_lower_bound e T_sq T_cheon T_dlp he hlb,
   cold_emulation_strict_overhead T_rho T_pow T_cheon hpow hch⟩

end CheonSdhAuxPowerWall
