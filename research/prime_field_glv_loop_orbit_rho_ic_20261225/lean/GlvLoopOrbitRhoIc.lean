/-
  Wave 56D Formalization: Prime-Field GLV/GLS Non-Unit Endomorphism Orbit Explosion,
  Incremental 1-Add IC Sampling Dominance, a = -3 Adding-Walk Invariance,
  and Omega(sqrt(N)) Birthday-Floor Invariance.

  Zero external dependencies (core Lean 4 v4.34.1 only), 0 sorry, standard axioms only.
-/

namespace GlvLoopOrbitRhoIc

-- ============================================================================
-- Section 1: Modular Arithmetic & Multiplicative-Order Lower Bounds
-- ============================================================================

theorem pow_ge_two (d m : Nat) (hd : d >= 2) (hm : m >= 1) : d ^ m >= 2 := by
  cases m with
  | zero => omega
  | succ k =>
    induction k with
    | zero =>
      simp
      omega
    | succ j ih =>
      have h1 : d ^ (j + 1) >= 2 := ih (by omega)
      have h2 : d ^ (j + 2) = d ^ (j + 1) * d := by rw [Nat.pow_succ]
      rw [h2]
      have h3 : 2 * 2 <= d ^ (j + 1) * d := Nat.mul_le_mul h1 hd
      omega

theorem pow_mod_one_ge_succ (d n m : Nat) (hd : d >= 2) (hm : m >= 1)
    (hmod : d ^ m % n = 1) : d ^ m >= n + 1 := by
  have hge2 : d ^ m >= 2 := pow_ge_two d m hd hm
  have hdiv : d ^ m = n * (d ^ m / n) + d ^ m % n := (Nat.div_add_mod (d ^ m) n).symm
  rw [hmod] at hdiv
  cases hq : d ^ m / n with
  | zero =>
    rw [hq] at hdiv
    omega
  | succ k =>
    rw [hq] at hdiv
    have hmul : n * (k + 1) >= n := by
      have hk : k + 1 >= 1 := by omega
      have := Nat.mul_le_mul_left n hk
      simpa using this
    omega

theorem no_small_order_pow (d n m : Nat) (hd : d >= 2) (hm : m >= 1)
    (hle : d ^ m <= n) : d ^ m % n ≠ 1 := by
  intro hmod
  have hge := pow_mod_one_ge_succ d n m hd hm hmod
  omega

theorem pow_le_of_le_exp (d k m : Nat) (hd : d >= 2) (hkm : k <= m) : d ^ k <= d ^ m := by
  exact Nat.pow_le_pow_right (by omega) hkm

theorem pow_lt_of_lt_exp (d k m : Nat) (hd : d >= 2) (hkm : k < m) : d ^ k < d ^ m := by
  exact Nat.pow_lt_pow_right (by omega) hkm

theorem order_gt_log_floor (d n k m : Nat) (hd : d >= 2) (hm : m >= 1)
    (hk : d ^ k <= n) (hmod : d ^ m % n = 1) : k < m := by
  have hge := pow_mod_one_ge_succ d n m hd hm hmod
  rcases Nat.lt_or_ge k m with hlt | hle
  · exact hlt
  · have hpow : d ^ m <= d ^ k := pow_le_of_le_exp d m k hd hle
    omega

theorem order_two_gt_bits (n b m : Nat) (hm : m >= 1)
    (hb : 2 ^ b <= n) (hmod : 2 ^ m % n = 1) : b < m :=
  order_gt_log_floor 2 n b m (by omega) hm hb hmod

theorem order_three_gt_log3 (n k m : Nat) (hm : m >= 1)
    (hk : 3 ^ k <= n) (hmod : 3 ^ m % n = 1) : k < m :=
  order_gt_log_floor 3 n k m (by omega) hm hk hmod

theorem pow_mod_one_add (a n m k : Nat) (hm : a ^ m % n = 1) (hk : a ^ k % n = 1) :
    a ^ (m + k) % n = 1 % n := by
  rw [Nat.pow_add, Nat.mul_mod, hm, hk]

theorem pow_mod_one_mul_exp (a n m r : Nat) (hn : n >= 2) (hm : a ^ m % n = 1) :
    a ^ (m * r) % n = 1 := by
  induction r with
  | zero =>
    simp
    exact Nat.mod_eq_of_lt (by omega)
  | succ k ih =>
    have h1 : m * (k + 1) = m * k + m := Nat.mul_succ m k
    rw [h1, Nat.pow_add, Nat.mul_mod, ih, hm]
    simp
    exact Nat.mod_eq_of_lt (by omega)

-- ============================================================================
-- Section 2: Eisenstein Ring Z[omega] (j = 0, D = -3) & Exact 6 Units
-- ============================================================================

structure ZOmega where
  a : Int
  b : Int
  deriving DecidableEq

namespace ZOmega

def one : ZOmega := ⟨1, 0⟩
def negOne : ZOmega := ⟨-1, 0⟩
def omega : ZOmega := ⟨0, 1⟩
def zeta6 : ZOmega := ⟨1, 1⟩
def phi3 : ZOmega := ⟨1, -1⟩
def phi7 : ZOmega := ⟨2, -1⟩

/-- Multiplication in Z[omega] where omega^2 + omega + 1 = 0. -/
def mul (x y : ZOmega) : ZOmega :=
  ⟨x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a - x.b * y.b⟩

/-- Algebraic norm N(a + b*omega) = a^2 - a*b + b^2. -/
def norm (x : ZOmega) : Int :=
  x.a * x.a - x.a * x.b + x.b * x.b

def pow (x : ZOmega) : Nat -> ZOmega
  | 0 => one
  | k + 1 => mul (pow x k) x

theorem norm_mul (x y : ZOmega) : norm (mul x y) = norm x * norm y := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  simp only [norm, mul]
  grind

theorem norm_four_eq (x : ZOmega) :
    4 * norm x = (2 * x.a - x.b) * (2 * x.a - x.b) + 3 * (x.b * x.b) := by
  cases x with | mk a b =>
  simp only [norm]
  grind

theorem sq_nonneg (t : Int) : 0 <= t * t := by
  rcases Int.le_total 0 t with h | h
  · exact Int.mul_nonneg h h
  · have h2 : 0 <= -t := by omega
    have h3 : (-t) * (-t) = t * t := Int.neg_mul_neg t t
    rw [← h3]
    exact Int.mul_nonneg h2 h2

theorem norm_nonneg (x : ZOmega) : 0 <= norm x := by
  have h4 := norm_four_eq x
  have h1 : 0 <= (2 * x.a - x.b) * (2 * x.a - x.b) := sq_nonneg (2 * x.a - x.b)
  have h2 : 0 <= x.b * x.b := sq_nonneg x.b
  omega

theorem omega_cubed : pow omega 3 = one := by
  decide

theorem zeta6_sixth : pow zeta6 6 = one := by
  decide

theorem negOne_squared : pow negOne 2 = one := by
  decide

theorem norm_one : norm one = 1 := by
  decide

theorem nonunit_norms : norm phi3 = 3 ∧ norm phi7 = 7 ∧ norm zeta6 = 1 := by
  decide

theorem norm_pow (x : ZOmega) (m : Nat) : norm (pow x m) = (norm x) ^ m := by
  induction m with
  | zero =>
    simp [pow, norm_one]
  | succ k ih =>
    simp only [pow, norm_mul, ih, Int.pow_succ]

theorem sq_le_one_cases (t : Int) (h : t * t <= 1) : t = -1 ∨ t = 0 ∨ t = 1 := by
  by_cases hgt : t >= 2
  · have : t * t >= 4 := by
      have := Int.mul_le_mul hgt hgt (by omega) (by omega)
      omega
    omega
  · by_cases hlt : t <= -2
    · have hm : -t >= 2 := by omega
      have hsq : (-t) * (-t) = t * t := Int.neg_mul_neg t t
      have : (-t) * (-t) >= 4 := by
        have := Int.mul_le_mul hm hm (by omega) (by omega)
        omega
      omega
    · omega

theorem sq_le_four_cases (t : Int) (h : t * t <= 4) :
    t = -2 ∨ t = -1 ∨ t = 0 ∨ t = 1 ∨ t = 2 := by
  by_cases hgt : t >= 3
  · have : t * t >= 9 := by
      have := Int.mul_le_mul hgt hgt (by omega) (by omega)
      omega
    omega
  · by_cases hlt : t <= -3
    · have hm : -t >= 3 := by omega
      have hsq : (-t) * (-t) = t * t := Int.neg_mul_neg t t
      have : (-t) * (-t) >= 9 := by
        have := Int.mul_le_mul hm hm (by omega) (by omega)
        omega
      omega
    · omega

theorem unit_iff (x : ZOmega) :
    norm x = 1 ↔
      x = ⟨1, 0⟩ ∨ x = ⟨-1, 0⟩ ∨ x = ⟨0, 1⟩ ∨ x = ⟨0, -1⟩ ∨ x = ⟨1, 1⟩ ∨ x = ⟨-1, -1⟩ := by
  constructor
  · intro hn
    cases x with | mk a b =>
    have h4 := norm_four_eq ⟨a, b⟩
    rw [hn] at h4
    simp only [] at h4
    have hs1 : 0 <= (2 * a - b) * (2 * a - b) := sq_nonneg (2 * a - b)
    have hs2 : 0 <= b * b := sq_nonneg b
    have hb_sq : b * b <= 1 := by omega
    have hu_sq : (2 * a - b) * (2 * a - b) <= 4 := by omega
    rcases sq_le_one_cases b hb_sq with hb | hb | hb <;>
    rcases sq_le_four_cases (2 * a - b) hu_sq with hu | hu | hu | hu | hu <;>
    · rw [hb] at h4 hu
      have hsq : (2 * a - b) * (2 * a - b) = (2 * a - b) * (2 * a - b) := rfl
      grind
  · intro h
    rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

theorem unit_pow_six (x : ZOmega) (hx : norm x = 1) : pow x 6 = one := by
  have h := (unit_iff x).mp hx
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

theorem int_pow_ge_two (d : Int) (m : Nat) (hd : d >= 2) (hm : m >= 1) : d ^ m >= 2 := by
  cases m with
  | zero => omega
  | succ k =>
    induction k with
    | zero =>
      simp only [Nat.zero_add, Int.pow_one]
      omega
    | succ j ih =>
      have h1 : d ^ (j + 1) >= 2 := ih (by omega)
      rw [Int.pow_succ]
      have h2 : 2 * 2 <= d ^ (j + 1) * d := Int.mul_le_mul h1 hd (by omega) (by omega)
      omega

theorem nonunit_no_finite_order (x : ZOmega) (m : Nat) (hx : norm x >= 2) (hm : m >= 1) :
    pow x m ≠ one := by
  intro heq
  have h1 : norm (pow x m) = norm one := congrArg norm heq
  rw [norm_pow, norm_one] at h1
  have h2 : (norm x) ^ m >= 2 := int_pow_ge_two (norm x) m hx hm
  omega

end ZOmega

-- ============================================================================
-- Section 3: Gaussian Ring Z[i] (j = 1728, D = -4) & Exact 4 Units
-- ============================================================================

structure ZI where
  a : Int
  b : Int
  deriving DecidableEq

namespace ZI

def one : ZI := ⟨1, 0⟩
def iu : ZI := ⟨0, 1⟩
def phi2 : ZI := ⟨1, 1⟩
def phi5 : ZI := ⟨2, 1⟩

/-- Multiplication in Z[i] where i^2 = -1. -/
def mul (x y : ZI) : ZI :=
  ⟨x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a⟩

/-- Algebraic norm N(a + b*i) = a^2 + b^2. -/
def norm (x : ZI) : Int :=
  x.a * x.a + x.b * x.b

def pow (x : ZI) : Nat -> ZI
  | 0 => one
  | k + 1 => mul (pow x k) x

theorem norm_mul (x y : ZI) : norm (mul x y) = norm x * norm y := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  simp only [norm, mul]
  grind

theorem norm_nonneg (x : ZI) : 0 <= norm x := by
  cases x with | mk a b =>
  simp only [norm]
  have h1 := ZOmega.sq_nonneg a
  have h2 := ZOmega.sq_nonneg b
  omega

theorem i_fourth : pow iu 4 = one := by
  decide

theorem norm_one : norm one = 1 := by
  decide

theorem nonunit_norms : norm phi2 = 2 ∧ norm phi5 = 5 := by
  decide

theorem norm_pow (x : ZI) (m : Nat) : norm (pow x m) = (norm x) ^ m := by
  induction m with
  | zero =>
    simp [pow, norm_one]
  | succ k ih =>
    simp only [pow, norm_mul, ih, Int.pow_succ]

theorem unit_iff (x : ZI) :
    norm x = 1 ↔ x = ⟨1, 0⟩ ∨ x = ⟨-1, 0⟩ ∨ x = ⟨0, 1⟩ ∨ x = ⟨0, -1⟩ := by
  constructor
  · intro hn
    cases x with | mk a b =>
    simp only [norm] at hn
    have ha0 := ZOmega.sq_nonneg a
    have hb0 := ZOmega.sq_nonneg b
    have ha1 : a * a <= 1 := by omega
    have hb1 : b * b <= 1 := by omega
    rcases ZOmega.sq_le_one_cases a ha1 with ha | ha | ha <;>
    rcases ZOmega.sq_le_one_cases b hb1 with hb | hb | hb <;>
    · rw [ha, hb] at hn
      grind
  · intro h
    rcases h with rfl | rfl | rfl | rfl <;> decide

theorem unit_pow_four (x : ZI) (hx : norm x = 1) : pow x 4 = one := by
  have h := (unit_iff x).mp hx
  rcases h with rfl | rfl | rfl | rfl <;> decide

theorem nonunit_no_finite_order (x : ZI) (m : Nat) (hx : norm x >= 2) (hm : m >= 1) :
    pow x m ≠ one := by
  intro heq
  have h1 : norm (pow x m) = norm one := congrArg norm heq
  rw [norm_pow, norm_one] at h1
  have h2 : (norm x) ^ m >= 2 := ZOmega.int_pow_ge_two (norm x) m hx hm
  omega

end ZI

-- ============================================================================
-- Section 4: Small-CM Orders (D <= -7: D = -7, -8, -11, -19) & |Aut| = 2
-- ============================================================================

/-- Norm form for maximal order O_K with odd discriminant D = 1 - 4*q (q >= 2 -> D <= -7). -/
def normQuad (q a b : Int) : Int :=
  a * a + a * b + q * (b * b)

/-- Norm form for order Z[sqrt(-d)] with even discriminant D = -4*d (d >= 2 -> D <= -8). -/
def normEven (d a b : Int) : Int :=
  a * a + d * (b * b)

theorem quad_norm_four_eq (q a b : Int) :
    4 * normQuad q a b = (2 * a + b) * (2 * a + b) + (4 * q - 1) * (b * b) := by
  simp only [normQuad]
  grind

theorem sq_ge_one_of_ne_zero (b : Int) (hne : b ≠ 0) : b * b >= 1 := by
  by_cases h : b >= 1
  · have := Int.mul_le_mul h h (by omega) (by omega)
    omega
  · have hm : -b >= 1 := by omega
    have hsq : (-b) * (-b) = b * b := Int.neg_mul_neg b b
    have := Int.mul_le_mul hm hm (by omega) (by omega)
    omega

theorem quad_unit_only_pm_one (q a b : Int) (hq : q >= 2) (hn : normQuad q a b = 1) :
    (a = 1 ∧ b = 0) ∨ (a = -1 ∧ b = 0) := by
  have h4 := quad_norm_four_eq q a b
  rw [hn] at h4
  have hs1 := ZOmega.sq_nonneg (2 * a + b)
  have hb0 : b = 0 := by
    by_cases h : b = 0
    · exact h
    · have hbb : b * b >= 1 := sq_ge_one_of_ne_zero b h
      have hq7 : 4 * q - 1 >= 7 := by omega
      have hmul : (4 * q - 1) * (b * b) >= 7 := by
        have := Int.mul_le_mul hq7 hbb (by omega) (by omega)
        omega
      omega
  rw [hb0] at hn
  simp only [normQuad, Int.mul_zero, Int.add_zero] at hn
  have ha1 : a * a <= 1 := by omega
  rcases ZOmega.sq_le_one_cases a ha1 with ha | ha | ha <;>
  · rw [ha] at hn
    grind

theorem even_unit_only_pm_one (d a b : Int) (hd : d >= 2) (hn : normEven d a b = 1) :
    (a = 1 ∧ b = 0) ∨ (a = -1 ∧ b = 0) := by
  simp only [normEven] at hn
  have ha0 := ZOmega.sq_nonneg a
  have hb0 : b = 0 := by
    by_cases h : b = 0
    · exact h
    · have hbb : b * b >= 1 := sq_ge_one_of_ne_zero b h
      have hmul : d * (b * b) >= 2 := by
        have := Int.mul_le_mul hd hbb (by omega) (by omega)
        omega
      omega
  rw [hb0] at hn
  simp only [Int.mul_zero, Int.add_zero] at hn
  have ha1 : a * a <= 1 := by omega
  rcases ZOmega.sq_le_one_cases a ha1 with ha | ha | ha <;>
  · rw [ha] at hn
    grind

theorem small_cm_generator_norms :
    normQuad 2 0 1 = 2 ∧ normEven 2 0 1 = 2 ∧ normQuad 3 0 1 = 3 ∧ normQuad 5 0 1 = 5 := by
  decide

theorem aut_group_order_bound (u : Nat) (h : u = 2 ∨ u = 4 ∨ u = 6) : u <= 6 := by
  rcases h with rfl | rfl | rfl <;> omega

theorem orbit_canon_exceeds_birthday (ord s steps : Nat) (hord : ord > s) (hsteps : steps >= ord) :
    steps > s := by
  omega

-- ============================================================================
-- Section 5: GLV-2 Soundness, Incremental vs Fresh IC Dominance,
--            a = -3 Adding-Walk Invariance, & Omega(sqrt(N)) Floor
-- ============================================================================

/-- Algebraic soundness of GLV-2 decomposition k1 + k2 * lam ≡ k (mod n). -/
theorem glv2_mod_sound (k k1 k2 lam p n : Nat)
    (hdecomp : (k1 + k2 * lam) % n = k % n) :
    (k1 * p + k2 * (lam * p)) % n = (k * p) % n := by
  have h1 : k1 * p + k2 * (lam * p) = (k1 + k2 * lam) * p := by
    rw [Nat.add_mul, Nat.mul_assoc]
  rw [h1, Nat.mul_mod, hdecomp, ← Nat.mul_mod]

/-- Linear combination state for incremental IC relation stepping modulo n. -/
def linComb (a b p q n : Nat) : Nat := (a * p + b * q) % n

/-- Incremental 1-addition step preserves R_t = a_t * P + b_t * Q (mod n). -/
theorem incremental_ic_step_sound (a b da db p q n : Nat) :
    (linComb a b p q n + linComb da db p q n) % n = linComb (a + da) (b + db) p q n := by
  simp only [linComb]
  rw [Nat.add_mod, Nat.mod_mod, Nat.mod_mod, ← Nat.add_mod]
  have h : a * p + b * q + (da * p + db * q) = (a + da) * p + (b + db) * q := by
    rw [Nat.add_mul, Nat.add_mul]
    omega
  rw [h]

/-- Inductive t-step incremental IC trace preserves exact linear relation at every step. -/
def incWalk (r0 step n : Nat) : Nat -> Nat
  | 0 => r0 % n
  | t + 1 => (incWalk r0 step n t + step) % n

theorem incremental_ic_invariant (a0 b0 da db p q n t : Nat) :
    incWalk (a0 * p + b0 * q) (da * p + db * q) n t =
      linComb (a0 + t * da) (b0 + t * db) p q n := by
  induction t with
  | zero =>
    simp [incWalk, linComb]
  | succ k ih =>
    simp only [incWalk, ih, linComb]
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    have h : (a0 + k * da) * p + (b0 + k * db) * q + (da * p + db * q) =
        (a0 + (k + 1) * da) * p + (b0 + (k + 1) * db) * q := by
      have h1 : (k + 1) * da = k * da + da := Nat.succ_mul k da
      have h2 : (k + 1) * db = k * db + db := Nat.succ_mul k db
      rw [h1, h2]
      simp only [Nat.add_mul]
      omega
    rw [h]

/-- Lower bound on group ops for fresh b-bit GLV-2 scalar mult (even counting doublings alone). -/
def freshGlv2MinOps (b : Nat) : Nat := b / 2

theorem incremental_dominates_fresh_glv2_per_cand (b : Nat) (hb : b >= 4) :
    1 < freshGlv2MinOps b := by
  simp only [freshGlv2MinOps]
  omega

theorem incremental_dominates_fresh_glv2_total (b t : Nat) (hb : b >= 4) (ht : t >= 1) :
    t < t * freshGlv2MinOps b := by
  have h1 : 2 <= freshGlv2MinOps b := by
    simp only [freshGlv2MinOps]
    omega
  have h2 : t * 2 <= t * freshGlv2MinOps b := Nat.mul_le_mul_left t h1
  omega

theorem fresh_glv2_gap_grows_with_bits (b1 b2 : Nat) (h : b1 + 2 <= b2) :
    freshGlv2MinOps b1 < freshGlv2MinOps b2 := by
  simp only [freshGlv2MinOps]
  omega

/-- Pure adding-walk Pollard rho performs 0 doublings, so any a = -3 doubling reduction yields 0 saving. -/
theorem am3_zero_saving_pure_adding_walk (t costAdd costDbl delta : Nat) :
    t * costAdd + 0 * (costDbl - delta) = t * costAdd := by
  omega

/-- Even on a 25%-doubling mixed Jacobian walk (madd=11, dbl=10 vs am3 dbl=8), saving <= 5%. -/
theorem am3_mixed_walk_saving_le_5pct (t d : Nat) (hd : 4 * d <= t) :
    20 * (2 * d) <= (t - d) * 11 + d * 10 := by
  omega

/-- Constant-factor step speedup c >= 1 preserves the Omega(sqrt(N)) birthday lower bound. -/
theorem birthday_floor_const_invariance (c wFast wBase s : Nat)
    (hspeed : c * wFast >= wBase) (hfloor : wBase >= s) :
    c * wFast >= s := by
  omega

/-- Pair-table cost B*(B-1) exceeds birthday scale s once B*(B-1) > s (as for m=2 IC with B ~ N^(1/3)). -/
theorem ic_m2_table_dominates_birthday (b s candOps : Nat) (htbl : b * (b - 1) > s) :
    b * (b - 1) + candOps > s := by
  omega

/-- Algebraic obstruction for ell = 3 depth-0 craters on prime-order E(F_p):
    if p is coprime to 3 and t^2 - 4p ≡ 1 (mod 3), then 3 divides p + 1 - t = #E(F_p).
    Hence prime-order depth-0 horizontal ell-isogeny loops require ell >= 5. -/
theorem ell3_depth0_forces_three_divides_order (p t : Int) (hp : p % 3 ≠ 0)
    (hsplit : (t * t - 4 * p) % 3 = 1) : (p + 1 - t) % 3 = 0 := by
  have hp1 : p % 3 = 1 ∨ p % 3 = 2 := by omega
  have ht1 : t % 3 = 0 ∨ t % 3 = 1 ∨ t % 3 = 2 := by omega
  rcases hp1 with hpv | hpv <;> rcases ht1 with htv | htv | htv <;>
  · have ht2 : (t * t) % 3 = ((t % 3) * (t % 3)) % 3 := Int.mul_emod t t 3
    rw [htv] at ht2
    omega

end GlvLoopOrbitRhoIc
