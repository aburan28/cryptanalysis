/-
  HigherReciprocityRDescentEcWall.lean — Wave 93D Core Lean 4 Formalization
  Study: PRIME-HIGHER-RECIPROCITY-R-DESCENT-CHARACTER-VANISHING-EC-20261225 (EXP-PHPR-001)
  Zero external dependencies (leanprover/lean4:v4.34.1), 0 sorry, standard axioms only.
-/

namespace HigherReciprocityRDescentEcWall

-- ============================================================================
-- SECTION 1: Modular Exponentiation & Higher Power-Residue Characters chi_r
-- ============================================================================

def modPow (base exp m : Nat) : Nat :=
  match exp with
  | 0 => 1 % m
  | n + 1 => (base * modPow base n m) % m

def chi (r p x : Nat) : Nat :=
  modPow x ((p - 1) / r) p

theorem modPow_zero (base m : Nat) :
    modPow base 0 m = 1 % m := rfl

theorem modPow_succ (base exp m : Nat) :
    modPow base (exp + 1) m = (base * modPow base exp m) % m := rfl

theorem modPow_one_exp (base m : Nat) :
    modPow base 1 m = base % m := by
  simp [modPow]

theorem modPow_lt (base exp m : Nat) (hm : 0 < m) :
    modPow base exp m < m := by
  cases exp with
  | zero => exact Nat.mod_lt _ hm
  | succ n => exact Nat.mod_lt _ hm

theorem modPow_mod_self (base exp m : Nat) :
    modPow base exp m % m = modPow base exp m := by
  cases exp <;> simp [modPow]

theorem modPow_mod_base (base exp m : Nat) :
    modPow (base % m) exp m = modPow base exp m := by
  induction exp with
  | zero => rfl
  | succ n ih =>
    simp only [modPow, ih]
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem modPow_one_base (exp m : Nat) :
    modPow 1 exp m = 1 % m := by
  induction exp with
  | zero => rfl
  | succ n ih =>
    simp [modPow, ih]

theorem modPow_zero_base_succ (n m : Nat) :
    modPow 0 (n + 1) m = 0 := by
  simp [modPow]

theorem modPow_add (base a b m : Nat) :
    modPow base (a + b) m = (modPow base a m * modPow base b m) % m := by
  induction a with
  | zero =>
    simp only [Nat.zero_add, modPow_zero]
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.one_mul, modPow_mod_self]
  | succ n ih =>
    rw [Nat.succ_add, modPow_succ, ih, modPow_succ]
    calc
      base * (modPow base n m * modPow base b m % m) % m
        = base * (modPow base n m * modPow base b m) % m := by
            rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
      _ = base * modPow base n m * modPow base b m % m := by
            rw [Nat.mul_assoc]
      _ = base * modPow base n m % m * modPow base b m % m := by
            rw [Nat.mul_mod, modPow_mod_self]

theorem modPow_mul_base (a b exp m : Nat) :
    modPow (a * b) exp m = (modPow a exp m * modPow b exp m) % m := by
  induction exp with
  | zero =>
    simp [modPow]
  | succ n ih =>
    simp only [modPow, ih]
    calc
      a * b * (modPow a n m * modPow b n m % m) % m
        = a * b * (modPow a n m * modPow b n m) % m := by
            rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
      _ = (a * modPow a n m) * (b * modPow b n m) % m := by
            have h : a * b * (modPow a n m * modPow b n m) =
                (a * modPow a n m) * (b * modPow b n m) := by ac_rfl
            rw [h]
      _ = (a * modPow a n m % m) * (b * modPow b n m % m) % m := by
            rw [Nat.mul_mod]

theorem modPow_mul_exp (base a b m : Nat) :
    modPow base (a * b) m = modPow (modPow base a m) b m := by
  induction b with
  | zero => simp [modPow]
  | succ n ih =>
    rw [Nat.mul_succ, modPow_add, ih, modPow_succ]
    rw [Nat.mul_comm (modPow (modPow base a m) n m)]

theorem modPow_eq_one_of_base_eq_one (x e m : Nat) (hx : x % m = 1 % m) :
    modPow x e m = 1 % m := by
  rw [← modPow_mod_base, hx, modPow_mod_base, modPow_one_base]

theorem chi_one (r p : Nat) :
    chi r p 1 = 1 % p :=
  modPow_one_base _ _

theorem chi_mul (r p a b : Nat) :
    chi r p (a * b) = (chi r p a * chi r p b) % p :=
  modPow_mul_base a b ((p - 1) / r) p

theorem chi_pow (r p x k : Nat) :
    chi r p (modPow x k p) = modPow (chi r p x) k p := by
  unfold chi
  rw [← modPow_mul_exp, Nat.mul_comm, modPow_mul_exp]

theorem chi_pow_raw (r p x k : Nat) :
    chi r p (x ^ k) = modPow (chi r p x) k p := by
  induction k with
  | zero => simp [chi_one, modPow_zero]
  | succ n ih =>
    rw [Nat.pow_succ, Nat.mul_comm (x ^ n) x, chi_mul, ih, modPow_succ]

theorem chi_mod (r p x : Nat) :
    chi r p (x % p) = chi r p x :=
  modPow_mod_base x ((p - 1) / r) p

theorem chi_lt (r p x : Nat) (hp : 0 < p) :
    chi r p x < p :=
  modPow_lt _ _ _ hp

theorem chi_rth_power_trivial (r p x : Nat) (hdiv : r ∣ (p - 1))
    (hfermat : modPow x (p - 1) p = 1 % p) :
    chi r p (modPow x r p) = 1 % p := by
  unfold chi
  rw [← modPow_mul_exp]
  have hr : r * ((p - 1) / r) = p - 1 := Nat.mul_div_cancel' hdiv
  rw [hr]
  exact hfermat

theorem chi_period_mod_r (r p g k q : Nat) (hdiv : r ∣ (p - 1))
    (hfermat : modPow g (p - 1) p = 1 % p) :
    chi r p (modPow g (k + r * q) p) = chi r p (modPow g k p) := by
  rw [modPow_add, chi_mod, chi_mul]
  have h1 : chi r p (modPow g (r * q) p) = 1 % p := by
    rw [modPow_mul_exp, chi_pow, chi_rth_power_trivial r p g hdiv hfermat]
    exact modPow_eq_one_of_base_eq_one _ _ _ (by simp)
  rw [h1, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_one, chi, modPow_mod_self]

theorem chi_residue_invariance (r p g k : Nat) (hdiv : r ∣ (p - 1))
    (hfermat : modPow g (p - 1) p = 1 % p) :
    chi r p (modPow g k p) = chi r p (modPow g (k % r) p) := by
  have hk : k % r + r * (k / r) = k := Nat.mod_add_div k r
  calc
    chi r p (modPow g k p)
      = chi r p (modPow g (k % r + r * (k / r)) p) := by rw [hk]
    _ = chi r p (modPow g (k % r) p) := chi_period_mod_r r p g (k % r) (k / r) hdiv hfermat

-- ============================================================================
-- SECTION 2: CRT Reconstruction for Moduli (4, 3, 5, 7) and 420 / 60
-- ============================================================================

theorem coprime_4_3 : Nat.Coprime 4 3 := by decide
theorem coprime_4_5 : Nat.Coprime 4 5 := by decide
theorem coprime_4_7 : Nat.Coprime 4 7 := by decide
theorem coprime_3_5 : Nat.Coprime 3 5 := by decide
theorem coprime_3_7 : Nat.Coprime 3 7 := by decide
theorem coprime_5_7 : Nat.Coprime 5 7 := by decide
theorem coprime_12_5 : Nat.Coprime 12 5 := by decide
theorem coprime_60_7 : Nat.Coprime 60 7 := by decide
theorem prod_4_3_5_eq_60 : 4 * 3 * 5 = 60 := by decide
theorem prod_4_3_5_7_eq_420 : 4 * 3 * 5 * 7 = 420 := by decide
theorem dvd_2_420 : 2 ∣ 420 := by decide
theorem dvd_3_420 : 3 ∣ 420 := by decide
theorem dvd_4_420 : 4 ∣ 420 := by decide
theorem dvd_5_420 : 5 ∣ 420 := by decide
theorem dvd_7_420 : 7 ∣ 420 := by decide
theorem crt_420_bits_between_8_and_9 : 2 ^ 8 < 420 ∧ 420 < 2 ^ 9 := by decide

theorem dvd_mul_of_coprime_dvd {m n d : Nat} (hcop : Nat.Coprime m n)
    (hm : m ∣ d) (hn : n ∣ d) : (m * n) ∣ d :=
  hcop.mul_dvd_of_dvd_of_dvd hm hn

private theorem dvd_sub_of_mod_eq {x y m : Nat} (hle : y ≤ x) (h : x % m = y % m) :
    m ∣ (x - y) := by
  have hx := Nat.div_add_mod x m
  have hy := Nat.div_add_mod y m
  have hdiv : y / m ≤ x / m := Nat.div_le_div_right hle
  refine ⟨x / m - y / m, ?_⟩
  rw [Nat.mul_sub_left_distrib]
  omega

theorem crt_uniqueness_pair (x y m n : Nat) (hcop : Nat.Coprime m n)
    (h1 : x % m = y % m) (h2 : x % n = y % n) :
    x % (m * n) = y % (m * n) := by
  by_cases hle : y ≤ x
  · have hdm : m ∣ (x - y) := dvd_sub_of_mod_eq hle h1
    have hdn : n ∣ (x - y) := dvd_sub_of_mod_eq hle h2
    obtain ⟨k, hk⟩ := hcop.mul_dvd_of_dvd_of_dvd hdm hdn
    have hx : x = y + m * n * k := by omega
    rw [hx, Nat.add_mul_mod_self_left]
  · have hlt : x ≤ y := by omega
    have hdm : m ∣ (y - x) := dvd_sub_of_mod_eq hlt h1.symm
    have hdn : n ∣ (y - x) := dvd_sub_of_mod_eq hlt h2.symm
    obtain ⟨k, hk⟩ := hcop.mul_dvd_of_dvd_of_dvd hdm hdn
    have hy : y = x + m * n * k := by omega
    rw [hy, Nat.add_mul_mod_self_left]

theorem crt_uniqueness_60 (x y : Nat)
    (h4 : x % 4 = y % 4) (h3 : x % 3 = y % 3) (h5 : x % 5 = y % 5) :
    x % 60 = y % 60 := by
  have h12 : x % 12 = y % 12 := crt_uniqueness_pair x y 4 3 coprime_4_3 h4 h3
  exact crt_uniqueness_pair x y 12 5 coprime_12_5 h12 h5

theorem crt_uniqueness_420 (x y : Nat)
    (h4 : x % 4 = y % 4) (h3 : x % 3 = y % 3) (h5 : x % 5 = y % 5) (h7 : x % 7 = y % 7) :
    x % 420 = y % 420 := by
  have h60 : x % 60 = y % 60 := crt_uniqueness_60 x y h4 h3 h5
  exact crt_uniqueness_pair x y 60 7 coprime_60_7 h60 h7

-- ============================================================================
-- SECTION 3: Gaussian Integers Z[i] & Quartic Reciprocity Ring Identities
-- ============================================================================

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  cases x with
  | ofNat n =>
    exact Int.mul_nonneg (Int.natCast_nonneg n) (Int.natCast_nonneg n)
  | negSucc n =>
    have h : Int.negSucc n ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos h h

structure GaussInt where
  a : Int
  b : Int
  deriving DecidableEq

def gZero : GaussInt := ⟨0, 0⟩
def gOne : GaussInt := ⟨1, 0⟩
def gNegOne : GaussInt := ⟨-1, 0⟩
def gI : GaussInt := ⟨0, 1⟩

def gAdd (z w : GaussInt) : GaussInt := ⟨z.a + w.a, z.b + w.b⟩
def gMul (z w : GaussInt) : GaussInt := ⟨z.a * w.a - z.b * w.b, z.a * w.b + z.b * w.a⟩
def gConj (z : GaussInt) : GaussInt := ⟨z.a, -z.b⟩
def gNorm (z : GaussInt) : Int := z.a * z.a + z.b * z.b

def gIsPrimary (z : GaussInt) : Prop :=
  z.b % 2 = 0 ∧ (z.a + z.b) % 4 = 1

theorem gAdd_comm (z w : GaussInt) : gAdd z w = gAdd w z := by
  cases z; cases w; simp only [gAdd, GaussInt.mk.injEq]; exact ⟨Int.add_comm _ _, Int.add_comm _ _⟩

theorem gAdd_assoc (x y z : GaussInt) : gAdd (gAdd x y) z = gAdd x (gAdd y z) := by
  cases x; cases y; cases z; simp only [gAdd, GaussInt.mk.injEq]; exact ⟨Int.add_assoc _ _ _, Int.add_assoc _ _ _⟩

theorem gMul_comm (z w : GaussInt) : gMul z w = gMul w z := by
  cases z with | mk za zb =>
  cases w with | mk wa wb =>
  simp only [gMul, GaussInt.mk.injEq]
  constructor
  · rw [Int.mul_comm za wa, Int.mul_comm zb wb]
  · rw [Int.mul_comm za wb, Int.mul_comm zb wa, Int.add_comm]

theorem gMul_one (z : GaussInt) : gMul z gOne = z := by
  cases z; simp [gMul, gOne]

theorem gOne_mul (z : GaussInt) : gMul gOne z = z := by
  cases z; simp [gMul, gOne]

theorem gMul_zero (z : GaussInt) : gMul z gZero = gZero := by
  cases z; simp [gMul, gZero]

theorem gI_sq_eq_neg_one : gMul gI gI = gNegOne := by decide

theorem gI_pow4_eq_one : gMul (gMul gI gI) (gMul gI gI) = gOne := by decide

theorem gConj_involutive (z : GaussInt) : gConj (gConj z) = z := by
  cases z; simp [gConj]

theorem gConj_mul (z w : GaussInt) : gConj (gMul z w) = gMul (gConj z) (gConj w) := by
  cases z with | mk za zb =>
  cases w with | mk wa wb =>
  simp only [gConj, gMul, GaussInt.mk.injEq]
  constructor
  · rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
  · rw [Int.neg_mul, Int.mul_neg]; omega

theorem gNorm_one : gNorm gOne = 1 := by decide
theorem gNorm_i : gNorm gI = 1 := by decide
theorem gNorm_neg_one : gNorm gNegOne = 1 := by decide

theorem gNorm_conj (z : GaussInt) : gNorm (gConj z) = gNorm z := by
  cases z with | mk a b =>
  simp only [gNorm, gConj]
  rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]

theorem gNorm_nonneg (z : GaussInt) : 0 ≤ gNorm z := by
  cases z with | mk a b =>
  simp only [gNorm]
  have ha : 0 ≤ a * a := int_sq_nonneg a
  have hb : 0 ≤ b * b := int_sq_nonneg b
  omega

theorem gMul_conj_eq_norm (z : GaussInt) : gMul z (gConj z) = ⟨gNorm z, 0⟩ := by
  cases z with | mk a b =>
  simp only [gMul, gConj, gNorm, GaussInt.mk.injEq]
  constructor
  · rw [Int.mul_neg]; omega
  · rw [Int.mul_neg, Int.mul_comm b a]; omega

theorem gNorm_mul (z w : GaussInt) : gNorm (gMul z w) = gNorm z * gNorm w := by
  cases z with | mk a b =>
  cases w with | mk c d =>
  simp only [gNorm, gMul]
  have s1 : (a * c - b * d) * (a * c - b * d) =
      a * c * (a * c) - a * c * (b * d) - b * d * (a * c) + b * d * (b * d) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have s2 : (a * d + b * c) * (a * d + b * c) =
      a * d * (a * d) + a * d * (b * c) + b * c * (a * d) + b * c * (b * c) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
  have s3 : (a * a + b * b) * (c * c + d * d) =
      a * a * (c * c) + a * a * (d * d) + b * b * (c * c) + b * b * (d * d) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
  have c1 : a * c * (a * c) = a * a * (c * c) := by ac_rfl
  have c2 : b * d * (b * d) = b * b * (d * d) := by ac_rfl
  have c3 : a * d * (a * d) = a * a * (d * d) := by ac_rfl
  have c4 : b * c * (b * c) = b * b * (c * c) := by ac_rfl
  have c5 : a * c * (b * d) = a * d * (b * c) := by ac_rfl
  have c6 : b * d * (a * c) = b * c * (a * d) := by ac_rfl
  rw [s1, s2, s3, c1, c2, c3, c4, c5, c6]
  omega

theorem gPrimary_one : gIsPrimary gOne := by
  simp [gIsPrimary, gOne]

theorem quartic_sign_exp_symm (p q : Nat) :
    (((p - 1) / 4) * ((q - 1) / 4)) % 2 = (((q - 1) / 4) * ((p - 1) / 4)) % 2 := by
  rw [Nat.mul_comm]

theorem quartic_sign_exp_zero_of_mod8_eq1 (p q : Nat) (hp : p % 8 = 1) :
    (((p - 1) / 4) * ((q - 1) / 4)) % 2 = 0 := by
  have heven : ((p - 1) / 4) % 2 = 0 := by omega
  rw [Nat.mul_mod, heven, Nat.zero_mul, Nat.zero_mod]

-- ============================================================================
-- SECTION 4: Eisenstein Integers Z[omega] & Cubic Reciprocity Ring Identities
-- ============================================================================

structure EisenInt where
  a : Int
  b : Int
  deriving DecidableEq

def eZero : EisenInt := ⟨0, 0⟩
def eOne : EisenInt := ⟨1, 0⟩
def eOmega : EisenInt := ⟨0, 1⟩
def eOmegaSq : EisenInt := ⟨-1, -1⟩

def eAdd (z w : EisenInt) : EisenInt := ⟨z.a + w.a, z.b + w.b⟩
def eMul (z w : EisenInt) : EisenInt :=
  ⟨z.a * w.a - z.b * w.b, z.a * w.b + z.b * w.a - z.b * w.b⟩
def eConj (z : EisenInt) : EisenInt := ⟨z.a - z.b, -z.b⟩
def eNorm (z : EisenInt) : Int := z.a * z.a - z.a * z.b + z.b * z.b

def eIsPrimary (z : EisenInt) : Prop :=
  z.a % 3 = 2 ∧ z.b % 3 = 0

theorem eAdd_comm (z w : EisenInt) : eAdd z w = eAdd w z := by
  cases z; cases w; simp only [eAdd, EisenInt.mk.injEq]; exact ⟨Int.add_comm _ _, Int.add_comm _ _⟩

theorem eAdd_assoc (x y z : EisenInt) : eAdd (eAdd x y) z = eAdd x (eAdd y z) := by
  cases x; cases y; cases z; simp only [eAdd, EisenInt.mk.injEq]; exact ⟨Int.add_assoc _ _ _, Int.add_assoc _ _ _⟩

theorem eMul_comm (z w : EisenInt) : eMul z w = eMul w z := by
  cases z with | mk za zb =>
  cases w with | mk wa wb =>
  simp only [eMul, EisenInt.mk.injEq]
  constructor
  · rw [Int.mul_comm za wa, Int.mul_comm zb wb]
  · rw [Int.mul_comm za wb, Int.mul_comm zb wa, Int.mul_comm zb wb, Int.add_comm]

theorem eMul_one (z : EisenInt) : eMul z eOne = z := by
  cases z; simp [eMul, eOne]

theorem eOne_mul (z : EisenInt) : eMul eOne z = z := by
  cases z; simp [eMul, eOne]

theorem eMul_zero (z : EisenInt) : eMul z eZero = eZero := by
  cases z; simp [eMul, eZero]

theorem eOmega_sq_eq : eMul eOmega eOmega = eOmegaSq := by decide

theorem eOmega_minimal_poly : eAdd (eAdd (eMul eOmega eOmega) eOmega) eOne = eZero := by decide

theorem eOmega_cube_eq_one : eMul (eMul eOmega eOmega) eOmega = eOne := by decide

theorem eNorm_one : eNorm eOne = 1 := by decide
theorem eNorm_omega : eNorm eOmega = 1 := by decide
theorem eNorm_omega_sq : eNorm eOmegaSq = 1 := by decide

theorem eConj_involutive (z : EisenInt) : eConj (eConj z) = z := by
  cases z with | mk a b =>
  simp only [eConj, EisenInt.mk.injEq]
  constructor <;> omega

private theorem eisen_quad_identity (a b : Int) :
    (2 * a - b) * (2 * a - b) + 3 * (b * b) = 4 * (a * a - a * b + b * b) := by
  have t1 : (2 * a - b) * (2 * a - b) =
      2 * a * (2 * a) - 2 * a * b - b * (2 * a) + b * b := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have t2 : 2 * a * (2 * a) = 4 * (a * a) := by
    have : 2 * a * (2 * a) = (2 * 2) * (a * a) := by ac_rfl
    omega
  have t3 : 2 * a * b = 2 * (a * b) := by ac_rfl
  have t4 : b * (2 * a) = 2 * (a * b) := by ac_rfl
  rw [t1, t2, t3, t4]
  omega

theorem eNorm_nonneg (z : EisenInt) : 0 ≤ eNorm z := by
  cases z with | mk a b =>
  simp only [eNorm]
  have h1 : 0 ≤ (2 * a - b) * (2 * a - b) := int_sq_nonneg (2 * a - b)
  have h2 : 0 ≤ b * b := int_sq_nonneg b
  have hexp := eisen_quad_identity a b
  omega

theorem eNorm_conj (z : EisenInt) : eNorm (eConj z) = eNorm z := by
  cases z with | mk a b =>
  simp only [eNorm, eConj]
  have h1 : (a - b) * (a - b) = a * a - a * b - b * a + b * b := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have h2 : (a - b) * -b = -(a * b) + b * b := by
    rw [Int.sub_mul, Int.mul_neg, Int.mul_neg]; omega
  have h3 : -b * -b = b * b := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
  have h4 : b * a = a * b := Int.mul_comm b a
  rw [h1, h2, h3, h4]
  omega

theorem eMul_conj_eq_norm (z : EisenInt) : eMul z (eConj z) = ⟨eNorm z, 0⟩ := by
  cases z with | mk a b =>
  simp only [eMul, eConj, eNorm, EisenInt.mk.injEq]
  have h1 : a * (a - b) = a * a - a * b := Int.mul_sub a a b
  have h2 : b * -b = -(b * b) := Int.mul_neg b b
  have h3 : a * -b = -(a * b) := Int.mul_neg a b
  have h4 : b * (a - b) = b * a - b * b := Int.mul_sub b a b
  have h5 : b * a = a * b := Int.mul_comm b a
  constructor
  · rw [h1, h2]; omega
  · rw [h3, h4, h5, h2]; omega

theorem eNorm_mul (z w : EisenInt) : eNorm (eMul z w) = eNorm z * eNorm w := by
  cases z with | mk a b =>
  cases w with | mk c d =>
  simp only [eNorm, eMul]
  have s1 : (a * c - b * d) * (a * c - b * d) =
      a * c * (a * c) - a * c * (b * d) - b * d * (a * c) + b * d * (b * d) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have s2 : (a * c - b * d) * (a * d + b * c - b * d) =
      a * c * (a * d) + a * c * (b * c) - a * c * (b * d)
      - b * d * (a * d) - b * d * (b * c) + b * d * (b * d) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_add, Int.mul_sub, Int.mul_add]; omega
  have s3 : (a * d + b * c - b * d) * (a * d + b * c - b * d) =
      a * d * (a * d) + a * d * (b * c) - a * d * (b * d)
      + b * c * (a * d) + b * c * (b * c) - b * c * (b * d)
      - b * d * (a * d) - b * d * (b * c) + b * d * (b * d) := by
    rw [Int.sub_mul, Int.add_mul, Int.mul_sub, Int.mul_add, Int.mul_sub, Int.mul_add,
        Int.mul_sub, Int.mul_add]; omega
  have s4 : (a * a - a * b + b * b) * (c * c - c * d + d * d) =
      a * a * (c * c) - a * a * (c * d) + a * a * (d * d)
      - a * b * (c * c) + a * b * (c * d) - a * b * (d * d)
      + b * b * (c * c) - b * b * (c * d) + b * b * (d * d) := by
    rw [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_add, Int.mul_sub,
        Int.mul_add, Int.mul_sub]; omega
  have c1 : a * c * (a * c) = a * a * (c * c) := by ac_rfl
  have c2 : b * d * (b * d) = b * b * (d * d) := by ac_rfl
  have c3 : a * d * (a * d) = a * a * (d * d) := by ac_rfl
  have c4 : b * c * (b * c) = b * b * (c * c) := by ac_rfl
  have c5 : a * c * (a * d) = a * a * (c * d) := by ac_rfl
  have c6 : a * c * (b * c) = a * b * (c * c) := by ac_rfl
  have c7 : a * c * (b * d) = a * b * (c * d) := by ac_rfl
  have c8 : b * d * (a * c) = a * b * (c * d) := by ac_rfl
  have c9 : b * d * (a * d) = a * b * (d * d) := by ac_rfl
  have c10 : b * d * (b * c) = b * b * (c * d) := by ac_rfl
  have c11 : a * d * (b * c) = a * b * (c * d) := by ac_rfl
  have c12 : b * c * (a * d) = a * b * (c * d) := by ac_rfl
  have c13 : a * d * (b * d) = a * b * (d * d) := by ac_rfl
  have c14 : b * c * (b * d) = b * b * (c * d) := by ac_rfl
  rw [s1, s2, s3, s4, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12, c13, c14]
  omega

theorem ePrimary_neg_one : eIsPrimary ⟨-1, 0⟩ := by
  simp [eIsPrimary]

theorem ePrimary_two : eIsPrimary ⟨2, 0⟩ := by
  simp [eIsPrimary]

-- ============================================================================
-- SECTION 5: Prime-Order r-Divisibility & Zero-Quotient Theorem E/rE = {0}
-- ============================================================================

def IsPrimeNat (N : Nat) : Prop :=
  1 < N ∧ ∀ d, d ∣ N → d = 1 ∨ d = N

/-- Constructive extended Euclidean algorithm yielding Bézout coefficients (u, v). -/
def egcd (a b : Nat) : Int × Int :=
  if h : b = 0 then
    (1, 0)
  else
    let _ := h
    let (u, v) := egcd b (a % b)
    (v, u - (a / b : Int) * v)
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.pos_of_ne_zero h)

theorem egcd_bezout (a b : Nat) :
    (Nat.gcd a b : Int) = (a : Int) * (egcd a b).1 + (b : Int) * (egcd a b).2 := by
  by_cases hb : b = 0
  · subst hb
    simp [egcd]
  · unfold egcd
    simp only [hb, ↓reduceDIte]
    have ih := egcd_bezout b (a % b)
    have hrec : Nat.gcd a b = Nat.gcd b (a % b) := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    have hdiv_nat : b * (a / b) + a % b = a := Nat.div_add_mod a b
    have hdiv : (a : Int) = (b : Int) * (a / b : Int) + (a % b : Int) := by
      have hc : ((b * (a / b) + a % b : Nat) : Int) = (a : Int) := congrArg Int.ofNat hdiv_nat
      simp only [Int.natCast_add, Int.natCast_mul] at hc
      exact hc.symm
    let u := (egcd b (a % b)).1
    let v := (egcd b (a % b)).2
    have ih' : (Nat.gcd b (a % b) : Int) = (b : Int) * u + (a % b : Int) * v := ih
    have hmul : (b : Int) * (u - (a / b : Int) * v) =
        (b : Int) * u - (b : Int) * (a / b : Int) * v := by
      rw [Int.mul_sub, Int.mul_assoc]
    have ha_mul : (a : Int) * v = (b : Int) * (a / b : Int) * v + (a % b : Int) * v := by
      calc
        (a : Int) * v = ((b : Int) * (a / b : Int) + (a % b : Int)) * v := congrArg (· * v) hdiv
        _ = (b : Int) * (a / b : Int) * v + (a % b : Int) * v := Int.add_mul _ _ _
    rw [hrec, ih']
    change (b : Int) * u + (a % b : Int) * v = (a : Int) * v + (b : Int) * (u - (a / b : Int) * v)
    rw [hmul, ha_mul]
    omega
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.pos_of_ne_zero hb)

theorem exists_mod_inv_of_coprime (r N : Nat) (hN : 1 < N) (hcop : Nat.Coprime r N) :
    ∃ s, s < N ∧ (r * s) % N = 1 := by
  have hbez := egcd_bezout r N
  have hgcd : Nat.gcd r N = 1 := hcop
  rw [hgcd] at hbez
  let u : Int := (egcd r N).1
  let v : Int := (egcd r N).2
  have hbez' : (1 : Int) = (r : Int) * u + (N : Int) * v := hbez
  let sInt : Int := u % (N : Int)
  have hs_nonneg : 0 ≤ sInt := Int.emod_nonneg u (by omega)
  have hs_lt : sInt < (N : Int) := Int.emod_lt_of_pos u (by omega)
  let s : Nat := sInt.toNat
  have hs_cast : (s : Int) = sInt := Int.toNat_of_nonneg hs_nonneg
  have hs_lt_nat : s < N := by omega
  refine ⟨s, hs_lt_nat, ?_⟩
  have hmod : ((r : Int) * (s : Int)) % (N : Int) = 1 % (N : Int) := by
    rw [hs_cast]
    have hstep1 : ((r : Int) * (u % (N : Int))) % (N : Int) = ((r : Int) * u) % (N : Int) := by
      rw [Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
    rw [hstep1]
    have hstep2 : (r : Int) * u = 1 + (-v) * (N : Int) := by
      have hv : (-v) * (N : Int) = -((N : Int) * v) := by
        rw [Int.neg_mul, Int.mul_comm]
      omega
    rw [hstep2, Int.add_mul_emod_self_right]
  have h1mod : (1 : Int) % (N : Int) = (1 : Int) := Int.emod_eq_of_lt (by omega) (by omega)
  rw [h1mod] at hmod
  have hnat : ((r * s % N : Nat) : Int) = ((r : Int) * (s : Int)) % (N : Int) := by
    simp [Int.natCast_emod, Int.natCast_mul]
  omega

theorem mul_r_inverse_left (r s N x : Nat) (hinv : (r * s) % N = 1) (hx : x < N) :
    (r * ((s * x) % N)) % N = x := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hx

theorem mul_r_inverse_right (r s N x : Nat) (hinv : (r * s) % N = 1) (hx : x < N) :
    (s * ((r * x) % N)) % N = x := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_comm s r, Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hx

theorem r_divisibility_surjective (r N : Nat) (hN : 1 < N) (hcop : Nat.Coprime r N) :
    ∀ x, x < N → ∃ y, y < N ∧ (r * y) % N = x := by
  obtain ⟨s, _, hinv⟩ := exists_mod_inv_of_coprime r N hN hcop
  intro x hx
  refine ⟨(s * x) % N, Nat.mod_lt _ (by omega), ?_⟩
  exact mul_r_inverse_left r s N x hinv hx

theorem mul_r_injective_mod (r N : Nat) (hN : 1 < N) (hcop : Nat.Coprime r N)
    (x y : Nat) (hx : x < N) (hy : y < N) (heq : (r * x) % N = (r * y) % N) :
    x = y := by
  obtain ⟨s, _, hinv⟩ := exists_mod_inv_of_coprime r N hN hcop
  have hx' := mul_r_inverse_right r s N x hinv hx
  have hy' := mul_r_inverse_right r s N y hinv hy
  rw [heq] at hx'
  rw [← hx', hy']

theorem r_torsion_kernel_trivial (r N : Nat) (hN : 1 < N) (hcop : Nat.Coprime r N)
    (x : Nat) (hx : x < N) (htor : (r * x) % N = 0) :
    x = 0 := by
  apply mul_r_injective_mod r N hN hcop x 0 hx (by omega)
  simp [htor]

theorem r_divisibility_unique (r N : Nat) (hN : 1 < N) (hcop : Nat.Coprime r N)
    (x y1 y2 : Nat) (hy1 : y1 < N) (hy2 : y2 < N)
    (h1 : (r * y1) % N = x) (h2 : (r * y2) % N = x) :
    y1 = y2 := by
  apply mul_r_injective_mod r N hN hcop y1 y2 hy1 hy2
  rw [h1, h2]

theorem coprime_of_prime_lt (r N : Nat) (hp : IsPrimeNat N) (hr1 : 1 ≤ r) (hrN : r < N) :
    Nat.Coprime r N := by
  unfold Nat.Coprime
  have hdvd : Nat.gcd r N ∣ N := Nat.gcd_dvd_right r N
  cases hp.2 (Nat.gcd r N) hdvd with
  | inl h1 => exact h1
  | inr hN =>
    have hle : Nat.gcd r N ≤ r := Nat.gcd_le_left N (by omega)
    omega

theorem prime_order_r_quotient_trivial (r N : Nat) (hp : IsPrimeNat N)
    (hr1 : 1 ≤ r) (hrN : r < N) :
    ∀ x, x < N → ∃ y, y < N ∧ (r * y) % N = x :=
  r_divisibility_surjective r N hp.1 (coprime_of_prime_lt r N hp hr1 hrN)

theorem prime_order_r_torsion_trivial (r N : Nat) (hp : IsPrimeNat N)
    (hr1 : 1 ≤ r) (hrN : r < N) (x : Nat) (hx : x < N) (htor : (r * x) % N = 0) :
    x = 0 :=
  r_torsion_kernel_trivial r N hp.1 (coprime_of_prime_lt r N hp hr1 hrN) x hx htor

theorem prime_gt7_div2 (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N) :
    ∀ x, x < N → ∃ y, y < N ∧ (2 * y) % N = x :=
  prime_order_r_quotient_trivial 2 N hp (by omega) (by omega)

theorem prime_gt7_div3 (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N) :
    ∀ x, x < N → ∃ y, y < N ∧ (3 * y) % N = x :=
  prime_order_r_quotient_trivial 3 N hp (by omega) (by omega)

theorem prime_gt7_div4 (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N) :
    ∀ x, x < N → ∃ y, y < N ∧ (4 * y) % N = x :=
  prime_order_r_quotient_trivial 4 N hp (by omega) (by omega)

theorem prime_gt7_div5 (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N) :
    ∀ x, x < N → ∃ y, y < N ∧ (5 * y) % N = x :=
  prime_order_r_quotient_trivial 5 N hp (by omega) (by omega)

theorem prime_gt7_div7 (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N) :
    ∀ x, x < N → ∃ y, y < N ∧ (7 * y) % N = x :=
  prime_order_r_quotient_trivial 7 N hp (by omega) (by omega)

theorem prime_gt7_tor2_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (x : Nat) (hx : x < N) (ht : (2 * x) % N = 0) : x = 0 :=
  prime_order_r_torsion_trivial 2 N hp (by omega) (by omega) x hx ht

theorem prime_gt7_tor3_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (x : Nat) (hx : x < N) (ht : (3 * x) % N = 0) : x = 0 :=
  prime_order_r_torsion_trivial 3 N hp (by omega) (by omega) x hx ht

theorem prime_gt7_tor4_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (x : Nat) (hx : x < N) (ht : (4 * x) % N = 0) : x = 0 :=
  prime_order_r_torsion_trivial 4 N hp (by omega) (by omega) x hx ht

theorem prime_gt7_tor5_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (x : Nat) (hx : x < N) (ht : (5 * x) % N = 0) : x = 0 :=
  prime_order_r_torsion_trivial 5 N hp (by omega) (by omega) x hx ht

theorem prime_gt7_tor7_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (x : Nat) (hx : x < N) (ht : (7 * x) % N = 0) : x = 0 :=
  prime_order_r_torsion_trivial 7 N hp (by omega) (by omega) x hx ht

-- ============================================================================
-- SECTION 6: Character-Vanishing Theorem: Hom(Z/NZ, Z/MZ) = {0} & Hom(E, F_p^*) = {1}
-- ============================================================================

structure AddHomMod (N M : Nat) where
  f : Nat → Nat
  map_zero : f 0 % M = 0
  map_add : ∀ a b, f (a + b) % M = (f a + f b) % M
  map_period_N : ∀ x, f (x + N) % M = f x % M

theorem addHom_map_mul {N M : Nat} (h : AddHomMod N M) (k x : Nat) :
    h.f (k * x) % M = (k * h.f x) % M := by
  induction k with
  | zero => simp [h.map_zero]
  | succ n ih =>
    rw [Nat.succ_mul, h.map_add, Nat.add_mod, ih, ← Nat.add_mod, Nat.succ_mul]

theorem addHom_N_mul_eq_zero {N M : Nat} (h : AddHomMod N M) (x : Nat) :
    (N * h.f x) % M = 0 := by
  rw [← addHom_map_mul h N x]
  induction x with
  | zero => simp [h.map_zero]
  | succ n ih =>
    rw [Nat.mul_succ, h.map_period_N, ih]

theorem addHom_vanishes_of_coprime {N M : Nat} (hcop : Nat.Coprime N M)
    (h : AddHomMod N M) (x : Nat) :
    h.f x % M = 0 := by
  have hdvd : M ∣ (N * h.f x) := Nat.dvd_of_mod_eq_zero (addHom_N_mul_eq_zero h x)
  have hM : M ∣ h.f x := (Nat.Coprime.symm hcop).dvd_of_dvd_mul_left hdvd
  exact Nat.mod_eq_zero_of_dvd hM

theorem addHom_constant_of_coprime {N M : Nat} (hcop : Nat.Coprime N M)
    (h : AddHomMod N M) (x y : Nat) :
    h.f x % M = h.f y % M := by
  rw [addHom_vanishes_of_coprime hcop h x, addHom_vanishes_of_coprime hcop h y]

theorem addHom_prime_to_r_vanishes (N r : Nat) (hp : IsPrimeNat N)
    (hr1 : 1 ≤ r) (hrN : r < N) (h : AddHomMod N r) (x : Nat) :
    h.f x % r = 0 :=
  addHom_vanishes_of_coprime (Nat.Coprime.symm (coprime_of_prime_lt r N hp hr1 hrN)) h x

structure MulHomMod (N M p : Nat) where
  phi : Nat → Nat
  map_zero : phi 0 % p = 1 % p
  map_add : ∀ a b, phi (a + b) % p = (phi a * phi b) % p
  pow_N_one : ∀ x, modPow (phi x) N p = 1 % p
  pow_M_one : ∀ x, modPow (phi x) M p = 1 % p

theorem mulHom_map_mul_pow {N M p : Nat} (h : MulHomMod N M p) (k x : Nat) :
    h.phi (k * x) % p = modPow (h.phi x) k p := by
  induction k with
  | zero => simp [h.map_zero, modPow_zero]
  | succ n ih =>
    rw [Nat.succ_mul, h.map_add, Nat.mul_mod, ih, modPow_succ]
    rw [Nat.mul_comm (modPow (h.phi x) n p)]
    calc
      h.phi x % p * modPow (h.phi x) n p % p
        = h.phi x % p * (modPow (h.phi x) n p % p) % p := by rw [modPow_mod_self]
      _ = h.phi x * modPow (h.phi x) n p % p := by rw [← Nat.mul_mod]

theorem mulHom_pow_mul_one {N M p : Nat} (h : MulHomMod N M p) (x k : Nat) :
    modPow (h.phi x) (N * k) p = 1 % p := by
  rw [modPow_mul_exp, h.pow_N_one]
  exact modPow_eq_one_of_base_eq_one _ _ _ (by simp)

theorem mulHom_pow_M_mul_one {N M p : Nat} (h : MulHomMod N M p) (x k : Nat) :
    modPow (h.phi x) (M * k) p = 1 % p := by
  rw [modPow_mul_exp, h.pow_M_one]
  exact modPow_eq_one_of_base_eq_one _ _ _ (by simp)

theorem mulHom_vanishes_of_coprime {N M p : Nat} (hM : 1 < M)
    (hcop : Nat.Coprime N M) (h : MulHomMod N M p) (x : Nat) :
    h.phi x % p = 1 % p := by
  obtain ⟨s, _, hinv⟩ := exists_mod_inv_of_coprime N M hM hcop
  have hNs : N * s = 1 + M * ((N * s) / M) := by
    have hdiv := Nat.mod_add_div (N * s) M
    omega
  have h1 : modPow (h.phi x) (N * s) p = 1 % p := mulHom_pow_mul_one h x s
  rw [hNs, modPow_add, mulHom_pow_M_mul_one h x ((N * s) / M)] at h1
  rw [modPow_one_exp, Nat.mul_mod, Nat.mod_mod, Nat.mod_mod 1, ← Nat.mul_mod, Nat.mul_one] at h1
  exact h1

theorem mulHom_constant_of_coprime {N M p : Nat} (hM : 1 < M)
    (hcop : Nat.Coprime N M) (h : MulHomMod N M p) (x y : Nat) :
    h.phi x % p = h.phi y % p := by
  rw [mulHom_vanishes_of_coprime hM hcop h x, mulHom_vanishes_of_coprime hM hcop h y]

theorem mulHom_ec_to_fp_star_trivial {N p : Nat} (hp : 2 < p)
    (hcop : Nat.Coprime N (p - 1)) (h : MulHomMod N (p - 1) p) (x : Nat) :
    h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime (by omega) hcop h x

theorem mulHom_ec_to_mu_r_trivial {N r p : Nat} (hr : 1 < r)
    (hcop : Nat.Coprime N r) (h : MulHomMod N r p) (x : Nat) :
    h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime hr hcop h x

theorem mulHom_ec_to_mu2_trivial {N p : Nat} (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : MulHomMod N 2 p) (x : Nat) : h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime (by decide)
    (Nat.Coprime.symm (coprime_of_prime_lt 2 N hp (by omega) (by omega))) h x

theorem mulHom_ec_to_mu3_trivial {N p : Nat} (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : MulHomMod N 3 p) (x : Nat) : h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime (by decide)
    (Nat.Coprime.symm (coprime_of_prime_lt 3 N hp (by omega) (by omega))) h x

theorem mulHom_ec_to_mu4_trivial {N p : Nat} (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : MulHomMod N 4 p) (x : Nat) : h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime (by decide)
    (Nat.Coprime.symm (coprime_of_prime_lt 4 N hp (by omega) (by omega))) h x

theorem mulHom_ec_to_mu5_trivial {N p : Nat} (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : MulHomMod N 5 p) (x : Nat) : h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime (by decide)
    (Nat.Coprime.symm (coprime_of_prime_lt 5 N hp (by omega) (by omega))) h x

theorem mulHom_ec_to_mu7_trivial {N p : Nat} (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : MulHomMod N 7 p) (x : Nat) : h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime (by decide)
    (Nat.Coprime.symm (coprime_of_prime_lt 7 N hp (by omega) (by omega))) h x

theorem mulHom_ec_to_mu420_trivial {N p : Nat} (hp : IsPrimeNat N) (h420 : 420 < N)
    (h : MulHomMod N 420 p) (x : Nat) : h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime (by decide)
    (Nat.Coprime.symm (coprime_of_prime_lt 420 N hp (by omega) h420)) h x

theorem coprime_divisor_of_coprime {N M r : Nat} (hcop : Nat.Coprime N M) (hr : r ∣ M) :
    Nat.Coprime N r := by
  unfold Nat.Coprime
  have h1 : Nat.gcd N r ∣ N := Nat.gcd_dvd_left N r
  have h2 : Nat.gcd N r ∣ M := Nat.dvd_trans (Nat.gcd_dvd_right N r) hr
  have h3 : Nat.gcd N r ∣ Nat.gcd N M := Nat.dvd_gcd h1 h2
  rw [hcop] at h3
  exact Nat.eq_one_of_dvd_one h3

theorem mulHom_any_divisor_of_pm1_trivial {N r p : Nat} (hr : 1 < r)
    (hdiv : r ∣ (p - 1)) (hcop : Nat.Coprime N (p - 1)) (h : MulHomMod N r p) (x : Nat) :
    h.phi x % p = 1 % p :=
  mulHom_vanishes_of_coprime hr (coprime_divisor_of_coprime hcop hdiv) h x

-- ============================================================================
-- SECTION 7: Tate-Lichtenbaum Divisor Degrees, Miller f_{5,T} & Cofactor Dichotomy
-- ============================================================================

structure PrincipalDivisor4 where
  mT : Int
  m2T : Int
  mNeg2T : Int
  mO : Int
  deriving DecidableEq

def divAdd (d1 d2 : PrincipalDivisor4) : PrincipalDivisor4 :=
  ⟨d1.mT + d2.mT, d1.m2T + d2.m2T, d1.mNeg2T + d2.mNeg2T, d1.mO + d2.mO⟩

def divScale (k : Int) (d : PrincipalDivisor4) : PrincipalDivisor4 :=
  ⟨k * d.mT, k * d.m2T, k * d.mNeg2T, k * d.mO⟩

def divDegree (d : PrincipalDivisor4) : Int :=
  d.mT + d.m2T + d.mNeg2T + d.mO

def div2Descent : PrincipalDivisor4 := ⟨2, 0, 0, -2⟩
def div3Tangent : PrincipalDivisor4 := ⟨3, 0, 0, -3⟩
def divTangentT : PrincipalDivisor4 := ⟨2, 0, 1, -3⟩
def divVertical2T : PrincipalDivisor4 := ⟨0, 1, 1, -2⟩
def divTangent2TFor5Torsion : PrincipalDivisor4 := ⟨1, 2, 0, -3⟩

def divMillerStep1 : PrincipalDivisor4 :=
  divAdd divTangentT (divScale (-1) divVertical2T)

def divMillerF5 : PrincipalDivisor4 :=
  divAdd (divScale 2 divMillerStep1) divTangent2TFor5Torsion

theorem div2Descent_degree_zero : divDegree div2Descent = 0 := by decide
theorem div3Tangent_degree_zero : divDegree div3Tangent = 0 := by decide
theorem divTangentT_degree_zero : divDegree divTangentT = 0 := by decide
theorem divVertical2T_degree_zero : divDegree divVertical2T = 0 := by decide
theorem divTangent2TFor5Torsion_degree_zero : divDegree divTangent2TFor5Torsion = 0 := by decide
theorem divMillerStep1_exact : divMillerStep1 = ⟨2, -1, 0, -1⟩ := by decide
theorem divMillerStep1_degree_zero : divDegree divMillerStep1 = 0 := by decide
theorem divMillerF5_exact_5T_minus_5O : divMillerF5 = ⟨5, 0, 0, -5⟩ := by decide
theorem divMillerF5_degree_zero : divDegree divMillerF5 = 0 := by decide

theorem divAdd_degree (d1 d2 : PrincipalDivisor4) :
    divDegree (divAdd d1 d2) = divDegree d1 + divDegree d2 := by
  cases d1; cases d2; simp [divAdd, divDegree]; omega

theorem divScale_degree (k : Int) (d : PrincipalDivisor4) :
    divDegree (divScale k d) = k * divDegree d := by
  cases d with | mk a b c e =>
  simp only [divScale, divDegree]
  rw [Int.mul_add, Int.mul_add, Int.mul_add]

/-- Cofactor-divisible r-descent gives an exact surjective homomorphism Z/(r*q)Z -> Z/rZ. -/
def cofactorModHom (r q : Nat) : AddHomMod (r * q) r where
  f := fun x => x % r
  map_zero := by simp
  map_add := fun a b => by simp [Nat.add_mod]
  map_period_N := fun x => by
    rw [Nat.add_mul_mod_self_left, Nat.mod_mod]

theorem cofactor_descent_surjective (r q : Nat) (hq : 0 < q) :
    ∀ c, c < r → ∃ x, x < r * q ∧ (cofactorModHom r q).f x = c := by
  intro c hc
  refine ⟨c, ?_, Nat.mod_eq_of_lt hc⟩
  have : r ≤ r * q := Nat.le_mul_of_pos_right r hq
  omega

theorem cofactor_descent_kernel_size_witness (r q k : Nat) (hr : 0 < r) (hk : k < q) :
    r * k < r * q ∧ (cofactorModHom r q).f (r * k) = 0 := by
  constructor
  · exact Nat.mul_lt_mul_of_pos_left hk hr
  · simp [cofactorModHom]

theorem cofactor_vs_prime_dichotomy_3 (q N : Nat) (hq : 0 < q) (hp : IsPrimeNat N) (h7 : 7 < N) :
    (∀ c < 3, ∃ x < 3 * q, (cofactorModHom 3 q).f x = c) ∧
    (∀ (h : AddHomMod N 3) (x : Nat), h.f x % 3 = 0) :=
  ⟨cofactor_descent_surjective 3 q hq,
   fun h x => addHom_prime_to_r_vanishes N 3 hp (by decide) (by omega) h x⟩

theorem cofactor_vs_prime_dichotomy_5 (q N : Nat) (hq : 0 < q) (hp : IsPrimeNat N) (h7 : 7 < N) :
    (∀ c < 5, ∃ x < 5 * q, (cofactorModHom 5 q).f x = c) ∧
    (∀ (h : AddHomMod N 5) (x : Nat), h.f x % 5 = 0) :=
  ⟨cofactor_descent_surjective 5 q hq,
   fun h x => addHom_prime_to_r_vanishes N 5 hp (by decide) (by omega) h x⟩

-- ============================================================================
-- SECTION 8: Generic Omega(sqrt(N)) Wall & secp256k1 (2^256) Certification
-- ============================================================================

def p_secp256k1 : Nat := 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
def n_secp256k1 : Nat := 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem sq_mono {a b : Nat} (h : a ≤ b) : a * a ≤ b * b :=
  Nat.mul_le_mul h h

theorem sq_strict_mono {a b : Nat} (h : a < b) : a * a < b * b :=
  Nat.mul_lt_mul_of_lt_of_lt h h

theorem le_of_sq_le_lt_succ {T S N : Nat} (hT : T * T ≤ N) (hS : N < (S + 1) * (S + 1)) :
    T ≤ S := by
  if h : T ≤ S then
    exact h
  else
    have hlt : S + 1 ≤ T := by omega
    have hsq : (S + 1) * (S + 1) ≤ T * T := Nat.mul_le_mul hlt hlt
    omega

theorem birthday_collision_quad_bound (T S N : Nat) (hT : T * T < N) (hS : N < (S + 1) * (S + 1)) :
    T ≤ S :=
  le_of_sq_le_lt_succ (Nat.le_of_lt hT) hS

theorem generic_sqrt_exceeds_log_at_256 : 256 * 256 < 2 ^ 127 := by decide

theorem secp256k1_p_formula : p_secp256k1 = 2 ^ 256 - 2 ^ 32 - 977 := by decide

theorem secp256k1_p_mod_3_eq_1 : p_secp256k1 % 3 = 1 := by decide

theorem secp256k1_p_mod_6_eq_1 : p_secp256k1 % 6 = 1 := by decide

theorem secp256k1_p_mod_4_eq_3 : p_secp256k1 % 4 = 3 := by decide

theorem secp256k1_n_lt_p : n_secp256k1 < p_secp256k1 := by decide

theorem secp256k1_p_gt_2 : 2 < p_secp256k1 := by decide

theorem secp256k1_gcd_n_pm1_eq_1 : Nat.Coprime n_secp256k1 (p_secp256k1 - 1) := by decide

theorem secp256k1_gcd_n_2_eq_1 : Nat.Coprime n_secp256k1 2 := by decide

theorem secp256k1_gcd_n_3_eq_1 : Nat.Coprime n_secp256k1 3 := by decide

theorem secp256k1_gcd_n_4_eq_1 : Nat.Coprime n_secp256k1 4 := by decide

theorem secp256k1_gcd_n_5_eq_1 : Nat.Coprime n_secp256k1 5 := by decide

theorem secp256k1_gcd_n_7_eq_1 : Nat.Coprime n_secp256k1 7 := by decide

theorem secp256k1_gcd_n_420_eq_1 : Nat.Coprime n_secp256k1 420 := by decide

theorem secp256k1_n_ge_2_pow_255 : 2 ^ 255 < n_secp256k1 := by decide

theorem secp256k1_n_lt_2_pow_256 : n_secp256k1 < 2 ^ 256 := by decide

theorem secp256k1_sqrt_lower_bound_127 :
    (2 ^ 127) * (2 ^ 127) ≤ n_secp256k1 ∧ n_secp256k1 < (2 ^ 128) * (2 ^ 128) := by decide

theorem secp256k1_all_r_divisible_2 :
    ∀ x, x < n_secp256k1 → ∃ y, y < n_secp256k1 ∧ (2 * y) % n_secp256k1 = x :=
  r_divisibility_surjective 2 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_2_eq_1)

theorem secp256k1_all_r_divisible_3 :
    ∀ x, x < n_secp256k1 → ∃ y, y < n_secp256k1 ∧ (3 * y) % n_secp256k1 = x :=
  r_divisibility_surjective 3 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_3_eq_1)

theorem secp256k1_all_r_divisible_5 :
    ∀ x, x < n_secp256k1 → ∃ y, y < n_secp256k1 ∧ (5 * y) % n_secp256k1 = x :=
  r_divisibility_surjective 5 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_5_eq_1)

theorem secp256k1_all_r_divisible_7 :
    ∀ x, x < n_secp256k1 → ∃ y, y < n_secp256k1 ∧ (7 * y) % n_secp256k1 = x :=
  r_divisibility_surjective 7 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_7_eq_1)

theorem secp256k1_hom_fp_star_trivial
    (h : MulHomMod n_secp256k1 (p_secp256k1 - 1) p_secp256k1) (x : Nat) :
    h.phi x % p_secp256k1 = 1 % p_secp256k1 :=
  mulHom_ec_to_fp_star_trivial secp256k1_p_gt_2 secp256k1_gcd_n_pm1_eq_1 h x

theorem secp256k1_hom_cubic_character_trivial
    (h : MulHomMod n_secp256k1 3 p_secp256k1) (x : Nat) :
    h.phi x % p_secp256k1 = 1 % p_secp256k1 :=
  mulHom_ec_to_mu_r_trivial (by decide) secp256k1_gcd_n_3_eq_1 h x

theorem secp256k1_hom_crt420_trivial
    (h : MulHomMod n_secp256k1 420 p_secp256k1) (x : Nat) :
    h.phi x % p_secp256k1 = 1 % p_secp256k1 :=
  mulHom_ec_to_mu_r_trivial (by decide) secp256k1_gcd_n_420_eq_1 h x

-- ============================================================================
-- SECTION 9: Structural Character & Norm Corollaries
-- ============================================================================

theorem chi_square_eq_chi_mul_self (r p x : Nat) :
    chi r p (x * x) = (chi r p x * chi r p x) % p :=
  chi_mul r p x x

theorem chi_cube_eq_pow3 (r p x : Nat) :
    chi r p (x ^ 3) = modPow (chi r p x) 3 p :=
  chi_pow_raw r p x 3

theorem chi_quartic_eq_pow4 (r p x : Nat) :
    chi r p (x ^ 4) = modPow (chi r p x) 4 p :=
  chi_pow_raw r p x 4

theorem chi_quintic_eq_pow5 (r p x : Nat) :
    chi r p (x ^ 5) = modPow (chi r p x) 5 p :=
  chi_pow_raw r p x 5

theorem chi_septic_eq_pow7 (r p x : Nat) :
    chi r p (x ^ 7) = modPow (chi r p x) 7 p :=
  chi_pow_raw r p x 7

theorem gNorm_eq_zero_iff (z : GaussInt) :
    gNorm z = 0 ↔ z = gZero := by
  cases z with | mk a b =>
  simp only [gNorm, gZero, GaussInt.mk.injEq]
  constructor
  · intro h
    have ha : 0 ≤ a * a := int_sq_nonneg a
    have hb : 0 ≤ b * b := int_sq_nonneg b
    have ha0 : a * a = 0 := by omega
    have hb0 : b * b = 0 := by omega
    exact ⟨(Int.mul_eq_zero.mp ha0).elim id id, (Int.mul_eq_zero.mp hb0).elim id id⟩
  · rintro ⟨rfl, rfl⟩
    rfl

theorem eNorm_eq_zero_iff (z : EisenInt) :
    eNorm z = 0 ↔ z = eZero := by
  cases z with | mk a b =>
  simp only [eNorm, eZero, EisenInt.mk.injEq]
  constructor
  · intro h
    have h1 : 0 ≤ (2 * a - b) * (2 * a - b) := int_sq_nonneg (2 * a - b)
    have h2 : 0 ≤ b * b := int_sq_nonneg b
    have hexp := eisen_quad_identity a b
    have hb2 : b * b = 0 := by omega
    have hb0 : b = 0 := (Int.mul_eq_zero.mp hb2).elim id id
    subst hb0
    have ha2 : a * a = 0 := by omega
    exact ⟨(Int.mul_eq_zero.mp ha2).elim id id, rfl⟩
  · rintro ⟨rfl, rfl⟩
    rfl

theorem prime_gt7_hom_add2_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : AddHomMod N 2) (x : Nat) : h.f x % 2 = 0 :=
  addHom_prime_to_r_vanishes N 2 hp (by decide) (by omega) h x

theorem prime_gt7_hom_add3_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : AddHomMod N 3) (x : Nat) : h.f x % 3 = 0 :=
  addHom_prime_to_r_vanishes N 3 hp (by decide) (by omega) h x

theorem prime_gt7_hom_add4_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : AddHomMod N 4) (x : Nat) : h.f x % 4 = 0 :=
  addHom_prime_to_r_vanishes N 4 hp (by decide) (by omega) h x

theorem prime_gt7_hom_add5_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : AddHomMod N 5) (x : Nat) : h.f x % 5 = 0 :=
  addHom_prime_to_r_vanishes N 5 hp (by decide) (by omega) h x

theorem prime_gt7_hom_add7_trivial (N : Nat) (hp : IsPrimeNat N) (h7 : 7 < N)
    (h : AddHomMod N 7) (x : Nat) : h.f x % 7 = 0 :=
  addHom_prime_to_r_vanishes N 7 hp (by decide) (by omega) h x

theorem prime_gt420_hom_add420_trivial (N : Nat) (hp : IsPrimeNat N) (h420 : 420 < N)
    (h : AddHomMod N 420) (x : Nat) : h.f x % 420 = 0 :=
  addHom_prime_to_r_vanishes N 420 hp (by decide) h420 h x

theorem secp256k1_add_hom_420_trivial (h : AddHomMod n_secp256k1 420) (x : Nat) :
    h.f x % 420 = 0 :=
  addHom_vanishes_of_coprime secp256k1_gcd_n_420_eq_1 h x

theorem secp256k1_tor2_trivial (x : Nat) (hx : x < n_secp256k1) (ht : (2 * x) % n_secp256k1 = 0) :
    x = 0 :=
  r_torsion_kernel_trivial 2 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_2_eq_1) x hx ht

theorem secp256k1_tor3_trivial (x : Nat) (hx : x < n_secp256k1) (ht : (3 * x) % n_secp256k1 = 0) :
    x = 0 :=
  r_torsion_kernel_trivial 3 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_3_eq_1) x hx ht

theorem secp256k1_tor4_trivial (x : Nat) (hx : x < n_secp256k1) (ht : (4 * x) % n_secp256k1 = 0) :
    x = 0 :=
  r_torsion_kernel_trivial 4 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_4_eq_1) x hx ht

theorem secp256k1_tor5_trivial (x : Nat) (hx : x < n_secp256k1) (ht : (5 * x) % n_secp256k1 = 0) :
    x = 0 :=
  r_torsion_kernel_trivial 5 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_5_eq_1) x hx ht

theorem secp256k1_tor7_trivial (x : Nat) (hx : x < n_secp256k1) (ht : (7 * x) % n_secp256k1 = 0) :
    x = 0 :=
  r_torsion_kernel_trivial 7 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_7_eq_1) x hx ht

theorem secp256k1_all_r_divisible_4 :
    ∀ x, x < n_secp256k1 → ∃ y, y < n_secp256k1 ∧ (4 * y) % n_secp256k1 = x :=
  r_divisibility_surjective 4 n_secp256k1 (by decide) (Nat.Coprime.symm secp256k1_gcd_n_4_eq_1)

theorem prime_order_quotient_size_one_bijection (r N : Nat) (hN : 1 < N) (hcop : Nat.Coprime r N) :
    (∀ x < N, ∃ y < N, (r * y) % N = x) ∧
    (∀ x y, x < N → y < N → (r * x) % N = (r * y) % N → x = y) :=
  ⟨r_divisibility_surjective r N hN hcop, mul_r_injective_mod r N hN hcop⟩

theorem cofactor_vs_prime_dichotomy_2 (q N : Nat) (hq : 0 < q) (hp : IsPrimeNat N) (h7 : 7 < N) :
    (∀ c < 2, ∃ x < 2 * q, (cofactorModHom 2 q).f x = c) ∧
    (∀ (h : AddHomMod N 2) (x : Nat), h.f x % 2 = 0) :=
  ⟨cofactor_descent_surjective 2 q hq,
   fun h x => addHom_prime_to_r_vanishes N 2 hp (by decide) (by omega) h x⟩

end HigherReciprocityRDescentEcWall
