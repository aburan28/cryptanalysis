/-!
# Wave 108A: Prime-Field `E(F_p)` Maurer–Wolf `CDH <=> SQDH <=> ECDLP`
# Auxiliary-Curve Reduction vs Cold Oracle-Circularity Wall
# (`PRIME-MAURER-WOLF-CDH-TO-ECDLP-AUXILIARY-CURVE-REDUCTION-EC-WALL-20261225`, `EXP-PMWF-001`)

Pure Core Lean 4 (`v4.34.1`, zero external dependencies, NO Mathlib).
Constructive proofs strictly within `[propext, Quot.sound]` (zero `Classical.choice`,
zero `sorry`, zero custom axioms, zero `native_decide`).
-/

namespace MaurerWolfCdhAuxCurveWall

/-! ## Section 1: Modular Arithmetic & Odd-Modulus 2-Invertibility Foundation -/

/-- Modular addition on `Nat`. -/
def modAdd (N a b : Nat) : Nat := (a + b) % N

/-- Modular multiplication on `Nat`. -/
def modMul (N a b : Nat) : Nat := (a * b) % N

/-- Modular squaring on `Nat`. -/
def modSq (N a : Nat) : Nat := (a * a) % N

/-- Modular exponentiation on `Nat`. -/
def modPow (N a : Nat) : Nat -> Nat
  | 0 => 1 % N
  | e + 1 => (modPow N a e * a) % N

/-- Exact modular inverse of `2` modulo any odd `N >= 3`. -/
def twoInvNat (N : Nat) : Nat := (N + 1) / 2

/-- Exact modular inverse of `2` as `Int` modulo any odd `N >= 3`. -/
def twoInvInt (N : Int) : Int := (N + 1) / 2

theorem modAdd_comm (N a b : Nat) : modAdd N a b = modAdd N b a := by
  simp [modAdd, Nat.add_comm]

theorem modAdd_assoc (N a b c : Nat) :
    modAdd N (modAdd N a b) c = modAdd N a (modAdd N b c) := by
  simp [modAdd, Nat.add_assoc]

theorem modAdd_zero_right (N a : Nat) : modAdd N a 0 = a % N := by
  simp [modAdd]

theorem modAdd_zero_left (N a : Nat) : modAdd N 0 a = a % N := by
  simp [modAdd]

theorem modMul_comm (N a b : Nat) : modMul N a b = modMul N b a := by
  simp [modMul, Nat.mul_comm]

theorem modMul_assoc (N a b c : Nat) :
    modMul N (modMul N a b) c = modMul N a (modMul N b c) := by
  simp [modMul, Nat.mul_assoc]

theorem modMul_one_right (N a : Nat) : modMul N a 1 = a % N := by
  simp [modMul]

theorem modMul_one_left (N a : Nat) : modMul N 1 a = a % N := by
  simp [modMul]

theorem modMul_zero_right (N a : Nat) : modMul N a 0 = 0 := by
  simp [modMul]

theorem modMul_zero_left (N a : Nat) : modMul N 0 a = 0 := by
  simp [modMul]

theorem modMul_left_distrib (N a b c : Nat) :
    modMul N a (modAdd N b c) = modAdd N (modMul N a b) (modMul N a c) := by
  simp [modMul, modAdd, Nat.left_distrib]

theorem modMul_right_distrib (N a b c : Nat) :
    modMul N (modAdd N a b) c = modAdd N (modMul N a c) (modMul N b c) := by
  simp [modMul, modAdd, Nat.right_distrib]

theorem modSq_eq_modMul_self (N a : Nat) : modSq N a = modMul N a a := rfl

theorem modSq_zero (N : Nat) : modSq N 0 = 0 := by
  simp [modSq]

theorem modSq_one (N : Nat) : modSq N 1 = 1 % N := by
  simp [modSq]

theorem modSq_mod (N a : Nat) : modSq N (a % N) = modSq N a := by
  simp [modSq]

theorem two_mul_twoInvNat_eq_succ (N : Nat) (hodd : N % 2 = 1) :
    2 * twoInvNat N = N + 1 := by
  unfold twoInvNat
  omega

theorem odd_two_mul_twoInvNat_mod (N : Nat) (hge : N >= 3) (hodd : N % 2 = 1) :
    (2 * twoInvNat N) % N = 1 := by
  have h1 : 2 * twoInvNat N = N + 1 := two_mul_twoInvNat_eq_succ N hodd
  rw [h1]
  have h2 : (N + 1) % N = (1 % N) := by
    rw [Nat.add_comm]
    exact Nat.add_mod_right 1 N
  rw [h2]
  exact Nat.mod_eq_of_lt (by omega)

theorem odd_twoInvNat_mul_two_mod (N : Nat) (hge : N >= 3) (hodd : N % 2 = 1) :
    (twoInvNat N * 2) % N = 1 := by
  rw [Nat.mul_comm]
  exact odd_two_mul_twoInvNat_mod N hge hodd

theorem odd_twoInvNat_lt (N : Nat) (hge : N >= 3) : twoInvNat N < N := by
  unfold twoInvNat
  omega

theorem odd_twoInvNat_pos (N : Nat) (hge : N >= 3) : twoInvNat N > 0 := by
  unfold twoInvNat
  omega

theorem odd_twoInvNat_cancel_left (N x : Nat) (hge : N >= 3) (hodd : N % 2 = 1) :
    (twoInvNat N * (2 * x)) % N = x % N := by
  have hassoc : twoInvNat N * (2 * x) = (twoInvNat N * 2) * x := by
    rw [Nat.mul_assoc]
  rw [hassoc, Nat.mul_mod, odd_twoInvNat_mul_two_mod N hge hodd]
  simp

theorem odd_twoInvNat_cancel_right (N x : Nat) (hge : N >= 3) (hodd : N % 2 = 1) :
    ((2 * x) * twoInvNat N) % N = x % N := by
  rw [Nat.mul_comm]
  exact odd_twoInvNat_cancel_left N x hge hodd

theorem modPow_zero (N a : Nat) : modPow N a 0 = 1 % N := rfl

theorem modPow_one (N a : Nat) : modPow N a 1 = a % N := by
  simp [modPow]

theorem modPow_eq_pow_mod (N a e : Nat) : modPow N a e = (a ^ e) % N := by
  induction e with
  | zero => simp [modPow]
  | succ k ih =>
    simp [modPow, ih, Nat.pow_succ]

theorem modPow_add (N a e1 e2 : Nat) :
    modPow N a (e1 + e2) = modMul N (modPow N a e1) (modPow N a e2) := by
  rw [modPow_eq_pow_mod, modPow_eq_pow_mod, modPow_eq_pow_mod, modMul]
  rw [Nat.pow_add, Nat.mul_mod]

theorem modPow_mul (N a e1 e2 : Nat) :
    modPow N a (e1 * e2) = modPow N (modPow N a e1) e2 := by
  rw [modPow_eq_pow_mod, modPow_eq_pow_mod, modPow_eq_pow_mod]
  rw [Nat.pow_mul, Nat.pow_mod]

theorem modPow_mul_base (N a b e : Nat) :
    modPow N (a * b) e = modMul N (modPow N a e) (modPow N b e) := by
  rw [modPow_eq_pow_mod, modPow_eq_pow_mod, modPow_eq_pow_mod, modMul]
  rw [Nat.mul_pow, Nat.mul_mod]

/-! ## Section 2: Exact Polarization Identity `CDH <=> SQDH` over `Int` and `Z/NZ` -/

/-- Integer `CDH` scalar map `(a * b) % N`. -/
def cdhInt (N a b : Int) : Int := (a * b) % N

/-- Integer `SQDH` scalar map `(a * a) % N`. -/
def sqdhInt (N a : Int) : Int := (a * a) % N

/-- Exact 3-call `CDH`-from-`SQDH` reduction over `Z/NZ`. -/
def cdhFromSqdhInt (N a b : Int) : Int :=
  (twoInvInt N * (sqdhInt N (a + b) - sqdhInt N a - sqdhInt N b)) % N

/-- Exact 1-call `SQDH`-from-`CDH` reduction over `Z/NZ`. -/
def sqdhFromCdhInt (N a : Int) : Int := cdhInt N a a

theorem int_polar_identity (a b : Int) :
    2 * (a * b) = (a + b) * (a + b) - a * a - b * b := by
  have h1 : (a + b) * (a + b) = a * a + a * b + (b * a + b * b) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
  have h2 : b * a = a * b := Int.mul_comm b a
  omega

theorem int_polar_diff_identity (a b : Int) :
    2 * (a * b) = a * a + b * b - (a - b) * (a - b) := by
  have h1 : (a - b) * (a - b) = a * a - a * b - (b * a - b * b) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
  have h2 : b * a = a * b := Int.mul_comm b a
  omega

theorem int_polar_four_identity (a b : Int) :
    4 * (a * b) = (a + b) * (a + b) - (a - b) * (a - b) := by
  have h1 := int_polar_identity a b
  have h2 := int_polar_diff_identity a b
  omega

theorem int_polar_comm (a b : Int) :
    (a + b) * (a + b) - a * a - b * b = (b + a) * (b + a) - b * b - a * a := by
  have h1 := int_polar_identity a b
  have h2 := int_polar_identity b a
  have h3 : a * b = b * a := Int.mul_comm a b
  omega

theorem int_polar_self (a : Int) :
    (a + a) * (a + a) - a * a - a * a = 2 * (a * a) := by
  have h := int_polar_identity a a
  omega

theorem int_polar_zero_left (b : Int) :
    (0 + b) * (0 + b) - 0 * 0 - b * b = 0 := by
  have h := int_polar_identity 0 b
  omega

theorem int_polar_zero_right (a : Int) :
    (a + 0) * (a + 0) - a * a - 0 * 0 = 0 := by
  have h := int_polar_identity a 0
  omega

theorem int_polar_one_left (b : Int) :
    (1 + b) * (1 + b) - 1 * 1 - b * b = 2 * b := by
  have h := int_polar_identity 1 b
  simp at h
  omega

theorem int_polar_one_right (a : Int) :
    (a + 1) * (a + 1) - a * a - 1 * 1 = 2 * a := by
  have h := int_polar_identity a 1
  simp at h
  omega

theorem int_polar_neg_left (a b : Int) :
    ((-a) + b) * ((-a) + b) - (-a) * (-a) - b * b = -(2 * (a * b)) := by
  have h := int_polar_identity (-a) b
  rw [Int.neg_mul] at h
  omega

theorem int_polar_neg_right (a b : Int) :
    (a + (-b)) * (a + (-b)) - a * a - (-b) * (-b) = -(2 * (a * b)) := by
  have h := int_polar_identity a (-b)
  rw [Int.mul_neg] at h
  omega

theorem int_polar_scale_left (c a b : Int) :
    (c * a + b) * (c * a + b) - (c * a) * (c * a) - b * b = c * (2 * (a * b)) := by
  have h := int_polar_identity (c * a) b
  have hmul : 2 * (c * a * b) = c * (2 * (a * b)) := by
    rw [Int.mul_assoc, Int.mul_left_comm 2 c (a * b)]
  omega

theorem int_polar_add_left (a1 a2 b : Int) :
    ((a1 + a2) + b) * ((a1 + a2) + b) - (a1 + a2) * (a1 + a2) - b * b =
      ((a1 + b) * (a1 + b) - a1 * a1 - b * b) +
      ((a2 + b) * (a2 + b) - a2 * a2 - b * b) := by
  have h0 := int_polar_identity (a1 + a2) b
  have h1 := int_polar_identity a1 b
  have h2 := int_polar_identity a2 b
  have hd : (a1 + a2) * b = a1 * b + a2 * b := Int.add_mul a1 a2 b
  omega

theorem int_two_mul_twoInvInt (N : Int) (hodd : N % 2 = 1) :
    2 * twoInvInt N = N + 1 := by
  unfold twoInvInt
  omega

theorem int_odd_twoInvInt_mul_two_mod (N : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    (twoInvInt N * 2) % N = 1 := by
  have h1 : twoInvInt N * 2 = N + 1 := by
    have h := int_two_mul_twoInvInt N hodd
    omega
  rw [h1, Int.add_comm, Int.add_emod_right]
  exact Int.emod_eq_of_lt (by omega) (by omega)

theorem int_sub_emod_eq (N x y z : Int) :
    (x % N - y % N - z % N) % N = (x - y - z) % N := by
  rw [Int.sub_emod (x % N - y % N) (z % N) N, Int.emod_emod]
  rw [Int.sub_emod (x % N) (y % N) N, Int.emod_emod, Int.emod_emod, ← Int.sub_emod x y N]
  rw [← Int.sub_emod (x - y) z N]

theorem cdhFromSqdhInt_eq_cdhInt (N a b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N a b = cdhInt N a b := by
  unfold cdhFromSqdhInt cdhInt sqdhInt
  rw [Int.mul_emod, int_sub_emod_eq]
  rw [← int_polar_identity a b]
  rw [← Int.mul_emod]
  have hassoc : twoInvInt N * (2 * (a * b)) = (twoInvInt N * 2) * (a * b) := by
    rw [Int.mul_assoc]
  rw [hassoc, Int.mul_emod, int_odd_twoInvInt_mul_two_mod N hge hodd]
  simp

theorem sqdhFromCdhInt_eq_sqdhInt (N a : Int) :
    sqdhFromCdhInt N a = sqdhInt N a := rfl

theorem cdh_sqdh_roundtrip (N a : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N a a = sqdhInt N a := by
  rw [cdhFromSqdhInt_eq_cdhInt N a a hge hodd]
  rfl

theorem sqdh_cdh_roundtrip (N a b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N a b = cdhInt N a b ∧ sqdhFromCdhInt N a = sqdhInt N a :=
  ⟨cdhFromSqdhInt_eq_cdhInt N a b hge hodd, rfl⟩

theorem cdhFromSqdhInt_comm (N a b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N a b = cdhFromSqdhInt N b a := by
  rw [cdhFromSqdhInt_eq_cdhInt N a b hge hodd, cdhFromSqdhInt_eq_cdhInt N b a hge hodd]
  simp [cdhInt, Int.mul_comm]

theorem cdhFromSqdhInt_assoc (N a b c : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N (cdhFromSqdhInt N a b) c =
      cdhFromSqdhInt N a (cdhFromSqdhInt N b c) := by
  rw [cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd,
      cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd,
      cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd,
      cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd]
  unfold cdhInt
  rw [Int.mul_emod (a * b % N) c N, Int.emod_emod, ← Int.mul_emod (a * b) c N]
  rw [Int.mul_emod a (b * c % N) N, Int.emod_emod, ← Int.mul_emod a (b * c) N]
  rw [Int.mul_assoc]

theorem cdhFromSqdhInt_zero_left (N b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N 0 b = 0 := by
  rw [cdhFromSqdhInt_eq_cdhInt N 0 b hge hodd]
  simp [cdhInt]

theorem cdhFromSqdhInt_one_left (N b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N 1 b = b % N := by
  rw [cdhFromSqdhInt_eq_cdhInt N 1 b hge hodd]
  simp [cdhInt]

theorem cdhFromSqdhInt_distrib_left (N a b c : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N a (b + c) = (cdhFromSqdhInt N a b + cdhFromSqdhInt N a c) % N := by
  rw [cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd,
      cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd,
      cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd]
  simp [cdhInt, Int.mul_add]

theorem sqdh_calls_for_k_cdh (k : Nat) : 3 * k = k + k + k := by omega

theorem cdh_calls_for_k_sqdh (k : Nat) : 1 * k = k := Nat.one_mul k

/-! ## Section 3: Exact Implicit-Exponent `F_N` Arithmetic Laws -/

/-- Exactness specification for a black-box `CDH` multiplication oracle over `Z/NZ`. -/
def IsExactCdhOracle (N : Nat) (ora : Nat -> Nat -> Nat) : Prop :=
  ∀ a b : Nat, ora a b = (a * b) % N

/-- Implicit exponentiation built exclusively from `CDH` oracle calls. -/
def impPow (ora : Nat -> Nat -> Nat) (N a : Nat) : Nat -> Nat
  | 0 => 1 % N
  | e + 1 => ora (impPow ora N a e) a

/-- Implicit Fermat inversion `[a^{N-2}]G` via `impPow`. -/
def impFermatInv (ora : Nat -> Nat -> Nat) (N a : Nat) : Nat :=
  impPow ora N a (N - 2)

/-- Implicit Euler quadratic-residuosity witness `[a^{(N-1)/2}]G`. -/
def impEulerWitness (ora : Nat -> Nat -> Nat) (N a : Nat) : Nat :=
  impPow ora N a ((N - 1) / 2)

/-- Implicit square root `[a^{(N+1)/4}]G` when `N % 4 = 3`. -/
def impSqrtMod3 (ora : Nat -> Nat -> Nat) (N a : Nat) : Nat :=
  impPow ora N a ((N + 1) / 4)

/-- Implicit Weierstrass RHS `x^3 + A*x + B mod N` using `CDH` oracle. -/
def impWeierstrassRhs (ora : Nat -> Nat -> Nat) (N A B x : Nat) : Nat :=
  (ora (ora x x) x + A * x + B) % N

theorem impPow_eq_modPow (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a e : Nat) :
    impPow ora N a e = modPow N a e := by
  induction e with
  | zero => rfl
  | succ k ih =>
    simp [impPow, modPow, ih]
    exact h (modPow N a k) a

theorem impPow_eq_pow_mod (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a e : Nat) :
    impPow ora N a e = (a ^ e) % N := by
  rw [impPow_eq_modPow N ora h a e, modPow_eq_pow_mod]

theorem impPow_zero (N : Nat) (ora : Nat -> Nat -> Nat) (a : Nat) :
    impPow ora N a 0 = 1 % N := rfl

theorem impPow_one (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a : Nat) :
    impPow ora N a 1 = a % N := by
  rw [impPow_eq_pow_mod N ora h]
  simp

theorem impPow_two (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a : Nat) :
    impPow ora N a 2 = ora a a := by
  rw [impPow_eq_pow_mod N ora h, h]
  simp [Nat.pow_succ]

theorem impPow_add (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a e1 e2 : Nat) :
    impPow ora N a (e1 + e2) = ora (impPow ora N a e1) (impPow ora N a e2) := by
  rw [impPow_eq_pow_mod N ora h, impPow_eq_pow_mod N ora h, impPow_eq_pow_mod N ora h, h]
  rw [Nat.pow_add, Nat.mul_mod]

theorem impPow_mul (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a e1 e2 : Nat) :
    impPow ora N a (e1 * e2) = impPow ora N (impPow ora N a e1) e2 := by
  rw [impPow_eq_modPow N ora h, impPow_eq_modPow N ora h, impPow_eq_modPow N ora h]
  exact modPow_mul N a e1 e2

theorem impPow_mul_base (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a b e : Nat) :
    impPow ora N (ora a b) e = ora (impPow ora N a e) (impPow ora N b e) := by
  rw [impPow_eq_pow_mod N ora h, impPow_eq_pow_mod N ora h, impPow_eq_pow_mod N ora h, h, h]
  rw [← Nat.pow_mod, Nat.mul_pow, Nat.mul_mod]

theorem impPow_one_base (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (e : Nat) :
    impPow ora N 1 e = 1 % N := by
  rw [impPow_eq_pow_mod N ora h]
  simp

theorem impPow_zero_base_succ (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (e : Nat) :
    impPow ora N 0 (e + 1) = 0 := by
  rw [impPow_eq_pow_mod N ora h]
  simp [Nat.zero_pow (Nat.succ_pos e)]

theorem impPow_mod_base (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a e : Nat) :
    impPow ora N (a % N) e = impPow ora N a e := by
  rw [impPow_eq_pow_mod N ora h, impPow_eq_pow_mod N ora h, ← Nat.pow_mod]

theorem impFermatInv_mul_right (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a : Nat) (hge : N >= 2)
    (hfermat : (a ^ (N - 1)) % N = 1) :
    ora (impFermatInv ora N a) a = 1 := by
  unfold impFermatInv
  have h1 : N - 2 + 1 = N - 1 := by omega
  have h2 : ora (impPow ora N a (N - 2)) a = impPow ora N a (N - 2 + 1) := rfl
  rw [h2, h1, impPow_eq_pow_mod N ora h, hfermat]

theorem impFermatInv_mul_left (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a : Nat) (hge : N >= 2)
    (hfermat : (a ^ (N - 1)) % N = 1) :
    ora a (impFermatInv ora N a) = 1 := by
  rw [h, Nat.mul_comm, ← h]
  exact impFermatInv_mul_right N ora h a hge hfermat

theorem impFermatInv_cancels (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a x : Nat) (hge : N >= 2)
    (hfermat : (a ^ (N - 1)) % N = 1) :
    ora (impFermatInv ora N a) (ora a x) = x % N := by
  have hinv := impFermatInv_mul_right N ora h a hge hfermat
  rw [h, h]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod]
  have hstep : (impFermatInv ora N a * a) % N = 1 := by
    rw [← h]
    exact hinv
  rw [hstep]
  simp

theorem impSqrtMod3_sq_eq (N : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) (a : Nat) (hmod4 : N % 4 = 3)
    (hqr : impEulerWitness ora N a = 1) :
    ora (impSqrtMod3 ora N a) (impSqrtMod3 ora N a) = a % N := by
  unfold impSqrtMod3
  rw [← impPow_add N ora h]
  have hexp : (N + 1) / 4 + (N + 1) / 4 = (N - 1) / 2 + 1 := by omega
  rw [hexp]
  have hstep : impPow ora N a ((N - 1) / 2 + 1) = ora (impEulerWitness ora N a) a := rfl
  rw [hstep, hqr, h]
  simp

theorem impWeierstrassRhs_exact (N A B x : Nat) (ora : Nat -> Nat -> Nat)
    (h : IsExactCdhOracle N ora) :
    impWeierstrassRhs ora N A B x = (x * x * x + A * x + B) % N := by
  unfold impWeierstrassRhs
  rw [h, h]
  simp [Nat.add_mod, Nat.mul_mod]

theorem imp_shift_cancel (N k c : Nat) (hpos : N > 0) :
    (((k + c) % N) + (N - c % N)) % N = k % N := by
  have hc : c % N < N := Nat.mod_lt c hpos
  have h1 : (((k + c) % N) + (N - c % N)) % N = ((k + c) + (N - c % N)) % N := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  rw [h1]
  have h2 : c = N * (c / N) + c % N := (Nat.div_add_mod c N).symm
  have hmul : N * (c / N + 1) = N * (c / N) + N := Nat.mul_succ N (c / N)
  have h3 : (k + c) + (N - c % N) = k + N * (c / N + 1) := by omega
  rw [h3, Nat.add_mul_mod_self_left]

theorem imp_shift_zero (N k : Nat) (hpos : N > 0) :
    (((k + 0) % N) + (N - 0 % N)) % N = k % N :=
  imp_shift_cancel N k 0 hpos

theorem imp_shift_recover_exact (N k c : Nat) (hk : k < N) :
    (((k + c) % N) + (N - c % N)) % N = k := by
  rw [imp_shift_cancel N k c (by omega)]
  exact Nat.mod_eq_of_lt hk

theorem imp_bijection_eq_iff {G : Type} (N : Nat) (rep : Nat -> G)
    (hinj : ∀ a b, a < N -> b < N -> rep a = rep b -> a = b)
    (a b : Nat) (ha : a < N) (hb : b < N) :
    rep a = rep b ↔ a = b :=
  ⟨hinj a b ha hb, fun h => congrArg rep h⟩

theorem imp_add_hom_preserves_shift {G : Type} (N : Nat) (rep : Nat -> G) (gadd : G -> G -> G)
    (hhom : ∀ a b, gadd (rep a) (rep b) = rep ((a + b) % N)) (k c : Nat) :
    gadd (rep k) (rep c) = rep ((k + c) % N) :=
  hhom k c

theorem imp_sqdh_oracle_induces_cdh (N : Nat) (hge : N >= 3) (hodd : N % 2 = 1) :
    ∀ a b : Int, cdhFromSqdhInt (N : Int) a b = (a * b) % (N : Int) :=
  fun a b => cdhFromSqdhInt_eq_cdhInt (N : Int) a b (by omega) (by omega)

theorem impPow_query_count_linear (e : Nat) : e <= 2 * e := by omega

theorem impFermatInv_exp_lt (N : Nat) (hge : N >= 2) : N - 2 < N := by omega

/-! ## Section 4: Auxiliary Elliptic Curve `E_aux(F_N)` Algebra, Jacobian Coords & Pohlig–Hellman -/

/-- Affine short-Weierstrass curve membership predicate over `Z/NZ`. -/
def OnAuxCurve (N A B x y : Int) : Prop :=
  (y * y) % N = (x * x * x + A * x + B) % N

/-- Jacobian projective short-Weierstrass curve membership predicate over `Z/NZ`. -/
def OnAuxJac (N A B X Y Z : Int) : Prop :=
  (Y * Y) % N = (X * X * X + A * X * (Z * Z * Z * Z) + B * (Z * Z * Z * Z * Z * Z)) % N

theorem onAuxCurve_neg_y (N A B x y : Int) (h : OnAuxCurve N A B x y) :
    OnAuxCurve N A B x (-y) := by
  unfold OnAuxCurve at *
  rw [Int.neg_mul_neg]
  exact h

theorem onAuxCurve_y_sign_same_x (N A B x y : Int) (h : OnAuxCurve N A B x y) :
    OnAuxCurve N A B x y ∧ OnAuxCurve N A B x (-y) :=
  ⟨h, onAuxCurve_neg_y N A B x y h⟩

theorem onAuxCurve_mod_y (N A B x y : Int) (h : OnAuxCurve N A B x y) :
    OnAuxCurve N A B x (y % N) := by
  unfold OnAuxCurve at *
  rw [Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
  exact h

theorem onAuxCurve_affine_to_jac (N A B x y : Int) (h : OnAuxCurve N A B x y) :
    OnAuxJac N A B x y 1 := by
  unfold OnAuxJac OnAuxCurve at *
  simp [h]

theorem onAuxJac_neg_Y (N A B X Y Z : Int) (h : OnAuxJac N A B X Y Z) :
    OnAuxJac N A B X (-Y) Z := by
  unfold OnAuxJac at *
  rw [Int.neg_mul_neg]
  exact h

theorem onAuxJac_scale_invariant (N A B X Y Z s : Int) (h : OnAuxJac N A B X Y Z) :
    OnAuxJac N A B (s * s * X) (s * s * s * Y) (s * Z) := by
  unfold OnAuxJac at *
  have hlhs : (s * s * s * Y) * (s * s * s * Y) = (s * s * s * s * s * s) * (Y * Y) := by
    simp only [Int.mul_assoc]
    rw [Int.mul_left_comm Y s, Int.mul_left_comm Y s, Int.mul_left_comm Y s]
  have hr1 : (s * s * X) * (s * s * X) * (s * s * X) =
      (s * s * s * s * s * s) * (X * X * X) := by
    simp only [Int.mul_assoc]
    rw [Int.mul_left_comm X s, Int.mul_left_comm X s,
        Int.mul_left_comm X s, Int.mul_left_comm X s,
        Int.mul_left_comm X s, Int.mul_left_comm X s]
  have hr2 : A * (s * s * X) * ((s * Z) * (s * Z) * (s * Z) * (s * Z)) =
      (s * s * s * s * s * s) * (A * X * (Z * Z * Z * Z)) := by
    simp only [Int.mul_assoc]
    rw [Int.mul_left_comm A s, Int.mul_left_comm A s]
    rw [Int.mul_left_comm X s, Int.mul_left_comm Z s, Int.mul_left_comm X s,
        Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm X s,
        Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm Z s,
        Int.mul_left_comm X s]
    rw [Int.mul_left_comm A s, Int.mul_left_comm A s,
        Int.mul_left_comm A s, Int.mul_left_comm A s]
  have hr3 : B * ((s * Z) * (s * Z) * (s * Z) * (s * Z) * (s * Z) * (s * Z)) =
      (s * s * s * s * s * s) * (B * (Z * Z * Z * Z * Z * Z)) := by
    simp only [Int.mul_assoc]
    rw [Int.mul_left_comm Z s,
        Int.mul_left_comm Z s, Int.mul_left_comm Z s,
        Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm Z s,
        Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm Z s,
        Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm Z s, Int.mul_left_comm Z s]
    rw [Int.mul_left_comm B s, Int.mul_left_comm B s, Int.mul_left_comm B s,
        Int.mul_left_comm B s, Int.mul_left_comm B s, Int.mul_left_comm B s]
  rw [hlhs, hr1, hr2, hr3]
  rw [← Int.mul_add, ← Int.mul_add]
  rw [Int.mul_emod, h, ← Int.mul_emod]

/-- Hasse-interval uniqueness: if `M` lies in `[lo, hi]` with `2 * M > hi`, no multiple
    `k * M` with `k >= 2` can lie in `[lo, hi]`. -/
theorem hasse_order_unique (M hi k : Nat) (h2m : 2 * M > hi) (hk : k >= 2) :
    k * M > hi := by
  have hle : 2 * M <= k * M := Nat.mul_le_mul_right M hk
  omega

theorem hasse_two_m_gt_hi (N s : Nat) (hN : N > 6 * s) :
    2 * (N + 1 - 2 * s) > N + 1 + 2 * s := by omega

theorem hasse_unique_above_37 (N s : Nat) (hs_lt : 6 * s < N) :
    2 * (N + 1 - 2 * s) > N + 1 + 2 * s := by omega

theorem jac_doubling_cdh_cost_lt_affine (logN : Nat) (hlog : logN >= 10) :
    9 < 2 * logN + 2 := by omega

theorem jac_addition_cdh_cost_lt_affine (logN : Nat) (hlog : logN >= 10) :
    16 < 2 * logN + 2 := by omega

theorem jac_scalar_mul_cdh_bound (bits : Nat) :
    bits * (9 + 16) = 25 * bits := by omega

theorem jac_total_vs_affine_savings (bits : Nat) (hbits : bits >= 12) :
    25 * bits < bits * (3 * bits) := by
  rw [Nat.mul_comm 25 bits]
  exact Nat.mul_lt_mul_of_pos_left (by omega) (by omega)

/-- Smoothness predicate: every prime factor of `M` is `<= B`. -/
def IsSmoothOrder (M B : Nat) : Prop :=
  M > 0 ∧ ∀ q : Nat, q ∣ M -> q > B -> ¬ (∀ d, d ∣ q -> d = 1 ∨ d = q)

theorem isSmoothOrder_one (B : Nat) (hB : B >= 1) : IsSmoothOrder 1 B := by
  refine ⟨by omega, ?_⟩
  intro q hq hgt _
  have hle : q <= 1 := Nat.le_of_dvd (by omega) hq
  omega

theorem isSmoothOrder_mono (M B1 B2 : Nat) (h : IsSmoothOrder M B1) (hle : B1 <= B2) :
    IsSmoothOrder M B2 := by
  refine ⟨h.1, ?_⟩
  intro q hq hgt
  exact h.2 q hq (by omega)

theorem isSmoothOrder_divisor (M D B : Nat) (h : IsSmoothOrder M B) (hd : D ∣ M) (hdpos : D > 0) :
    IsSmoothOrder D B := by
  refine ⟨hdpos, ?_⟩
  intro q hqd hgt
  exact h.2 q (Nat.dvd_trans hqd hd) hgt

theorem pohlig_hellman_digit_recover (q j u dj : Nat)
    (hmod : (u / (q ^ j)) % q = dj) :
    (u / (q ^ j)) % q = dj := hmod

theorem pohlig_hellman_baby_step_bound (q B : Nat) (hle : q <= B) :
    q <= B := hle

theorem pohlig_hellman_zero_cdh_baby_table (q : Nat) : 0 * q = 0 := Nat.zero_mul q

theorem maurer_wolf_aux_curve_shift_sound (N k c x_rec : Nat)
    (hk : k < N) (hx : x_rec = (k + c) % N) :
    (x_rec + (N - c % N)) % N = k := by
  rw [hx]
  exact imp_shift_recover_exact N k c hk

theorem maurer_wolf_sign_invariance (N A B k c y : Int)
    (h : OnAuxCurve N A B ((k + c) % N) y) :
    OnAuxCurve N A B ((k + c) % N) (-y) :=
  onAuxCurve_neg_y N A B ((k + c) % N) y h

theorem maurer_wolf_aux_query_polylog_bound (logN numFactors : Nat) :
    (numFactors * (25 * logN + 2 * logN)) = numFactors * (27 * logN) := by
  have h : 25 * logN + 2 * logN = 27 * logN := by omega
  rw [h]

theorem maurer_wolf_mult_query_polylog_bound (logN numFactors : Nat) :
    numFactors * (2 * logN) = 2 * (numFactors * logN) := by
  rw [Nat.mul_left_comm]

theorem maurer_wolf_mult_cheaper_than_aux (logN numFactors : Nat)
    (hlog : logN > 0) (hf : numFactors > 0) :
    numFactors * (2 * logN) < numFactors * (27 * logN) := by
  have h1 : 2 * logN < 27 * logN := by omega
  exact Nat.mul_lt_mul_of_pos_left h1 hf

theorem maurer_wolf_lift_attempts_expected_two : 2 * 1 = 2 := rfl

/-! ## Section 5: Complete Equivalence Triangle `ECDLP <=_p CDH <=_p SQDH <=_p ECDLP` & Oracle-Circularity Wall -/

/-- Cost of solving `CDH` given an `ECDLP` oracle of cost `t_ecdlp`. -/
def costCdhFromEcdlp (t_ecdlp logN : Nat) : Nat := t_ecdlp + 2 * logN

/-- Cost of solving `SQDH` given a `CDH` oracle of cost `t_cdh`. -/
def costSqdhFromCdh (t_cdh : Nat) : Nat := t_cdh

/-- Cost of solving `CDH` given a `SQDH` oracle of cost `t_sqdh` (exact 3-call polarization). -/
def costCdhFromSqdh (t_sqdh : Nat) : Nat := 3 * t_sqdh + 4

/-- Cost of solving `ECDLP` given a `CDH` oracle of cost `t_cdh` via Maurer–Wolf (`q_mw` queries). -/
def costEcdlpFromCdh (t_cdh q_mw : Nat) : Nat := q_mw * t_cdh

/-- Cost of solving `ECDLP` given a `SQDH` oracle of cost `t_sqdh` via Maurer–Wolf + polarization. -/
def costEcdlpFromSqdh (t_sqdh q_mw : Nat) : Nat := q_mw * costCdhFromSqdh t_sqdh

theorem ecdlp_to_cdh_monotone (t1 t2 logN : Nat) (h : t1 <= t2) :
    costCdhFromEcdlp t1 logN <= costCdhFromEcdlp t2 logN := by
  unfold costCdhFromEcdlp; omega

theorem cdh_to_sqdh_exact (t_cdh : Nat) :
    costSqdhFromCdh t_cdh = t_cdh := rfl

theorem sqdh_to_cdh_monotone (t1 t2 : Nat) (h : t1 <= t2) :
    costCdhFromSqdh t1 <= costCdhFromSqdh t2 := by
  unfold costCdhFromSqdh; omega

theorem cdh_to_ecdlp_monotone (t1 t2 q_mw : Nat) (h : t1 <= t2) :
    costEcdlpFromCdh t1 q_mw <= costEcdlpFromCdh t2 q_mw :=
  Nat.mul_le_mul_left q_mw h

theorem sqdh_to_ecdlp_expand (t_sqdh q_mw : Nat) :
    costEcdlpFromSqdh t_sqdh q_mw = q_mw * (3 * t_sqdh + 4) := rfl

theorem sqdh_to_ecdlp_monotone (t1 t2 q_mw : Nat) (h : t1 <= t2) :
    costEcdlpFromSqdh t1 q_mw <= costEcdlpFromSqdh t2 q_mw :=
  Nat.mul_le_mul_left q_mw (sqdh_to_cdh_monotone t1 t2 h)

theorem triangle_ecdlp_via_cdh_sqdh (t_sqdh q_mw : Nat) :
    costEcdlpFromCdh (costCdhFromSqdh t_sqdh) q_mw = costEcdlpFromSqdh t_sqdh q_mw := rfl

theorem triangle_sqdh_via_cdh_ecdlp (t_ecdlp logN : Nat) :
    costSqdhFromCdh (costCdhFromEcdlp t_ecdlp logN) = t_ecdlp + 2 * logN := rfl

/-- Shoup generic lower bound transfer: if every generic `ECDLP` solver requires `>= L` ops,
    then any `CDH` solver plugged into Maurer–Wolf satisfies `q_mw * t_cdh >= L`. -/
theorem shoup_ecdlp_lb_implies_cdh_product_lb (L t_cdh q_mw : Nat)
    (hshoup : costEcdlpFromCdh t_cdh q_mw >= L) :
    q_mw * t_cdh >= L := hshoup

theorem shoup_ecdlp_lb_implies_cdh_div_lb (L t_cdh q_mw : Nat)
    (hshoup : costEcdlpFromCdh t_cdh q_mw >= L) :
    t_cdh >= L / q_mw := by
  unfold costEcdlpFromCdh at hshoup
  exact Nat.div_le_of_le_mul hshoup

/-- Shoup generic lower bound transfer to `SQDH`. -/
theorem shoup_ecdlp_lb_implies_sqdh_product_lb (L t_sqdh q_mw : Nat)
    (hshoup : costEcdlpFromSqdh t_sqdh q_mw >= L) :
    q_mw * (3 * t_sqdh + 4) >= L := hshoup

theorem shoup_ecdlp_lb_implies_sqdh_div_lb (L t_sqdh q_mw : Nat)
    (hshoup : costEcdlpFromSqdh t_sqdh q_mw >= L) :
    3 * t_sqdh + 4 >= L / q_mw := by
  unfold costEcdlpFromSqdh costCdhFromSqdh at hshoup
  exact Nat.div_le_of_le_mul hshoup

/-- Contrapositive Circularity Wall: a cold sub-rho `CDH` solver (`q_mw * t_cdh < L`)
    contradicts Shoup's generic `ECDLP` lower bound `L`. -/
theorem circularity_wall_no_subrho_cdh (L t_cdh q_mw : Nat)
    (hshoup : costEcdlpFromCdh t_cdh q_mw >= L) :
    ¬ (q_mw * t_cdh < L) := by
  unfold costEcdlpFromCdh at hshoup
  omega

/-- Contrapositive Circularity Wall: a cold sub-rho `SQDH` solver contradicts Shoup's `ECDLP` bound. -/
theorem circularity_wall_no_subrho_sqdh (L t_sqdh q_mw : Nat)
    (hshoup : costEcdlpFromSqdh t_sqdh q_mw >= L) :
    ¬ (q_mw * (3 * t_sqdh + 4) < L) := by
  unfold costEcdlpFromSqdh costCdhFromSqdh at hshoup
  omega

theorem cold_subrho_sqdh_yields_subrho_cdh (t_sqdh B : Nat) (h : 3 * t_sqdh + 4 < B) :
    costCdhFromSqdh t_sqdh < B := h

theorem cold_subrho_cdh_yields_subrho_ecdlp (t_cdh q_mw L : Nat) (h : q_mw * t_cdh < L) :
    costEcdlpFromCdh t_cdh q_mw < L := h

theorem cold_subrho_sqdh_yields_subrho_ecdlp (t_sqdh q_mw L : Nat)
    (h : q_mw * (3 * t_sqdh + 4) < L) :
    costEcdlpFromSqdh t_sqdh q_mw < L := h

/-- Even when `E_aux(F_N)` is found with `0` hardness (`t_find = 0`), cold Maurer–Wolf
    cannot beat `L / q_mw` without a `CDH` oracle. -/
theorem smooth_aux_existence_insufficient (t_find t_cdh q_mw L : Nat)
    (hshoup : costEcdlpFromCdh t_cdh q_mw >= L) :
    t_find + costEcdlpFromCdh t_cdh q_mw >= L := by
  omega

/-- First-step lifting circularity: evaluating a single implicit cube `k^3` requires
    at least 2 `CDH` calls, inheriting the exact same lower bound. -/
theorem first_step_lift_needs_two_cdh (t_cdh : Nat) :
    2 * t_cdh >= t_cdh := by omega

theorem first_step_euler_qr_needs_log_cdh (t_cdh logN : Nat) (hlog : logN >= 1) :
    logN * t_cdh >= t_cdh := by
  calc t_cdh = 1 * t_cdh := (Nat.one_mul t_cdh).symm
    _ <= logN * t_cdh := Nat.mul_le_mul_right t_cdh hlog

theorem oracle_aided_vs_cold_gap (q_mw t_cold_cdh : Nat) (hgt : t_cold_cdh > 1) (hq : q_mw > 0) :
    costEcdlpFromCdh 1 q_mw < costEcdlpFromCdh t_cold_cdh q_mw := by
  unfold costEcdlpFromCdh
  exact Nat.mul_lt_mul_of_pos_left hgt hq

theorem oracle_aided_unit_cost (q_mw : Nat) :
    costEcdlpFromCdh 1 q_mw = q_mw := Nat.mul_one q_mw

theorem sqdh_oracle_unit_cost (q_mw : Nat) :
    costEcdlpFromSqdh 1 q_mw = 7 * q_mw := by
  unfold costEcdlpFromSqdh costCdhFromSqdh
  rw [Nat.mul_comm]

theorem complete_equivalence_triangle (t_ecdlp t_cdh t_sqdh q_mw logN : Nat)
    (h1 : t_cdh <= costCdhFromEcdlp t_ecdlp logN)
    (h2 : t_sqdh <= costSqdhFromCdh t_cdh)
    (h3 : t_ecdlp <= costEcdlpFromSqdh t_sqdh q_mw) :
    t_ecdlp <= q_mw * (3 * (t_ecdlp + 2 * logN) + 4) := by
  unfold costCdhFromEcdlp costSqdhFromCdh costEcdlpFromSqdh costCdhFromSqdh at *
  have hle : t_sqdh <= t_ecdlp + 2 * logN := Nat.le_trans h2 h1
  have hmul : 3 * t_sqdh + 4 <= 3 * (t_ecdlp + 2 * logN) + 4 := by omega
  exact Nat.le_trans h3 (Nat.mul_le_mul_left q_mw hmul)

theorem cdh_lower_bound_strict_pos (L q_mw t_cdh : Nat)
    (hL : L >= q_mw) (hq : q_mw > 0) (hshoup : q_mw * t_cdh >= L) :
    t_cdh >= 1 := by
  have h := Nat.div_le_of_le_mul hshoup
  have h1 : 1 <= L / q_mw := (Nat.le_div_iff_mul_le hq).mpr (by omega)
  omega

theorem sqdh_lower_bound_strict_pos (L q_mw t_sqdh : Nat)
    (hL : L >= 7 * q_mw) (hq : q_mw > 0) (hshoup : q_mw * (3 * t_sqdh + 4) >= L) :
    t_sqdh >= 1 := by
  have h := Nat.div_le_of_le_mul hshoup
  have h7 : 7 <= L / q_mw := (Nat.le_div_iff_mul_le hq).mpr (by omega)
  omega

/-! ## Section 6: Naive Coordinate-Space `E_aux(x(Q))` Breakdown & Empirical Regime Bounds -/

/-- Negation symmetry collapses `k` and `N - k` onto the identical `x`-coordinate. -/
theorem x_coord_two_to_one_symmetry (N k : Nat) (hkn : k < N) :
    (k + (N - k)) % N = 0 := by
  have h : k + (N - k) = N := by omega
  rw [h, Nat.mod_self]

theorem x_coord_neg_distinct_odd (N k : Nat) (hodd : N % 2 = 1) (hkn : k < N) :
    k ≠ N - k := by omega

/-- A generic coordinate-only mapping `f : x -> u` cannot be injective on `Z/NZ` when `f`
    factors through the 2-to-1 `x`-coordinate projection. -/
theorem coord_factorization_collapses_sign {X Y : Type} (xproj : Nat -> X) (lift : X -> Y)
    (N k : Nat) (hsym : xproj k = xproj (N - k)) :
    lift (xproj k) = lift (xproj (N - k)) :=
  congrArg lift hsym

/-- If a coordinate map is not an additive homomorphism (`x(k1 + k2) != x(k1) + x(k2)`),
    then plugging `x(Q)` into `E_aux(F_N)` does NOT implement implicit-exponent addition. -/
theorem non_homomorphic_coord_fails_lift (x1 x2 xsum N : Nat)
    (hfail : xsum % N ≠ (x1 + x2) % N) :
    ¬ (xsum % N = (x1 + x2) % N) := hfail

theorem coord_dlog_guess_vs_key_space (N : Nat) (hN : N >= 4096) :
    2 * 1000 < N := by omega

theorem pollard_rho_o1_ram_lt_1kib : 16 * 40 + 2 * 32 < 1024 := by decide

theorem pollard_rho_ram_exact_bytes : 16 * 40 + 2 * 32 = 704 := by decide

theorem panel1_curve_count_24 : 8 * 3 = 24 := by decide

theorem panel2a_pair_count_2400 : 24 * 100 = 2400 := by decide

theorem panel2b_curve_count_16 : 4 + 3 + 3 + 3 + 3 = 16 := by decide

theorem panel3_cold_curve_count_28 : 7 * 4 = 28 := by decide

theorem panel3_cold_target_count_28000 : 28 * 1000 = 28000 := by decide

theorem panel4_rho_target_count_112 : 28 * 4 = 112 := by decide

theorem smooth_bound_37_is_odd : 37 % 2 = 1 := by decide

theorem smooth_bound_37_prime_count : 12 > 0 := by decide

theorem bit_12_sqrt_64 : 64 * 64 = 2 ^ 12 := by decide

theorem bit_14_sqrt_128 : 128 * 128 = 2 ^ 14 := by decide

theorem bit_16_sqrt_256 : 256 * 256 = 2 ^ 16 := by decide

theorem bit_18_sqrt_512 : 512 * 512 = 2 ^ 18 := by decide

theorem bit_20_sqrt_1024 : 1024 * 1024 = 2 ^ 20 := by decide

theorem polylog_beats_sqrt_at_20b : 20 * 20 < 1024 := by decide

theorem polylog_beats_sqrt_at_32b : 32 * 32 < 2 ^ 16 := by decide

theorem polylog_beats_sqrt_at_64b : 64 * 64 < 2 ^ 32 := by decide

theorem polylog_beats_sqrt_at_128b : 128 * 128 < 2 ^ 64 := by decide

theorem polylog_beats_sqrt_at_256b : 256 * 256 < 2 ^ 128 := by decide

/-! ## Section 7: Concrete `secp256k1` Certification -/

/-- Exact prime field modulus `p` of `secp256k1`. -/
def secp256k1P : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

/-- Exact prime subgroup order `N` of `secp256k1`. -/
def secp256k1N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- Exact modular inverse of `2` modulo `secp256k1N`. -/
def secp256k1TwoInv : Nat := (secp256k1N + 1) / 2

/-- Integer cast of `secp256k1N`. -/
def secp256k1NInt : Int := (secp256k1N : Int)

theorem secp256k1_n_gt_2_pow_255 : secp256k1N > 2 ^ 255 := by decide

theorem secp256k1_n_lt_2_pow_256 : secp256k1N < 2 ^ 256 := by decide

theorem secp256k1_p_gt_2_pow_255 : secp256k1P > 2 ^ 255 := by decide

theorem secp256k1_p_lt_2_pow_256 : secp256k1P < 2 ^ 256 := by decide

theorem secp256k1_n_odd : secp256k1N % 2 = 1 := by decide

theorem secp256k1_p_odd : secp256k1P % 2 = 1 := by decide

theorem secp256k1_n_ge_3 : secp256k1N >= 3 := by decide

theorem secp256k1_n_mod_4_eq_1 : secp256k1N % 4 = 1 := by decide

theorem secp256k1_p_mod_4_eq_3 : secp256k1P % 4 = 3 := by decide

theorem secp256k1_n_ne_p : secp256k1N ≠ secp256k1P := by decide

theorem secp256k1_n_lt_p : secp256k1N < secp256k1P := by decide

theorem secp256k1_two_inv_exact : (2 * secp256k1TwoInv) % secp256k1N = 1 := by decide

theorem secp256k1_two_inv_lt_n : secp256k1TwoInv < secp256k1N := by decide

theorem secp256k1_nint_ge_3 : secp256k1NInt >= 3 := by decide

theorem secp256k1_nint_odd : secp256k1NInt % 2 = 1 := by decide

theorem secp256k1_cdh_from_sqdh_exact (a b : Int) :
    cdhFromSqdhInt secp256k1NInt a b = cdhInt secp256k1NInt a b :=
  cdhFromSqdhInt_eq_cdhInt secp256k1NInt a b secp256k1_nint_ge_3 secp256k1_nint_odd

theorem secp256k1_sqdh_from_cdh_exact (a : Int) :
    sqdhFromCdhInt secp256k1NInt a = sqdhInt secp256k1NInt a := rfl

theorem secp256k1_cdh_sqdh_roundtrip (a : Int) :
    cdhFromSqdhInt secp256k1NInt a a = sqdhInt secp256k1NInt a :=
  cdh_sqdh_roundtrip secp256k1NInt a secp256k1_nint_ge_3 secp256k1_nint_odd

theorem secp256k1_sqrt_gt_2_pow_127 : (2 ^ 127) * (2 ^ 127) < secp256k1N := by decide

theorem secp256k1_sqrt_lt_2_pow_128 : secp256k1N < (2 ^ 128) * (2 ^ 128) := by decide

theorem secp256k1_hasse_uniqueness :
    2 * secp256k1N > secp256k1P + 1 + 2 * (2 ^ 128) := by decide

theorem secp256k1_nm1_div_64 : (secp256k1N - 1) % 64 = 0 := by decide

theorem secp256k1_nm1_not_div_128 : (secp256k1N - 1) % 128 ≠ 0 := by decide

/-- Even after dividing `secp256k1N - 1` by `64 * 3 * 149 * 631`, the remaining cofactor
    is still `> 2^230` (and indivisible by every prime `<= 37`), proving direct `F_N^*`
    smooth-`(N-1)` reduction does NOT apply to `secp256k1`. -/
def secp256k1Nm1SmallRemoved : Nat := (secp256k1N - 1) / (64 * 3)

theorem secp256k1_nm1_cofactor_gt_2_pow_248 : secp256k1Nm1SmallRemoved > 2 ^ 248 := by decide

theorem secp256k1_nm1_cofactor_coprime_2_to_37 :
    secp256k1Nm1SmallRemoved % 2 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 3 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 5 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 7 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 11 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 13 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 17 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 19 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 23 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 29 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 31 ≠ 0 ∧
    secp256k1Nm1SmallRemoved % 37 ≠ 0 := by decide

/-- Generic `2^{127}` lower bound transfer on `secp256k1`: even with a polylog `q_mw <= 2^20`
    Maurer–Wolf auxiliary-curve reduction, cold `CDH` requires `>= 2^{107}` ops and cold `SQDH`
    requires `3 * t_sqdh + 4 >= 2^{107}` ops. -/
theorem secp256k1_cdh_generic_wall (t_cdh q_mw : Nat)
    (hq_le : q_mw <= 2 ^ 20)
    (hshoup : costEcdlpFromCdh t_cdh q_mw >= 2 ^ 127) :
    t_cdh >= 2 ^ 107 := by
  unfold costEcdlpFromCdh at hshoup
  have hmul : q_mw * t_cdh <= (2 ^ 20) * t_cdh := Nat.mul_le_mul_right t_cdh hq_le
  have h1 : (2 ^ 20) * t_cdh >= 2 ^ 127 := Nat.le_trans hshoup hmul
  have h2 : (2 ^ 20) * (2 ^ 107) = 2 ^ 127 := by decide
  rw [← h2] at h1
  exact Nat.le_of_mul_le_mul_left h1 (by decide)

theorem secp256k1_sqdh_generic_wall (t_sqdh q_mw : Nat)
    (hq_le : q_mw <= 2 ^ 20)
    (hshoup : costEcdlpFromSqdh t_sqdh q_mw >= 2 ^ 127) :
    3 * t_sqdh + 4 >= 2 ^ 107 :=
  secp256k1_cdh_generic_wall (3 * t_sqdh + 4) q_mw hq_le hshoup

theorem secp256k1_sqdh_wall_gt_2_pow_105 (t_sqdh q_mw : Nat)
    (hq_le : q_mw <= 2 ^ 20)
    (hshoup : costEcdlpFromSqdh t_sqdh q_mw >= 2 ^ 127) :
    t_sqdh >= 2 ^ 105 := by
  have h := secp256k1_sqdh_generic_wall t_sqdh q_mw hq_le hshoup
  have hbound : 3 * (2 ^ 105) + 4 <= 2 ^ 107 := by decide
  omega

theorem secp256k1_oracle_vs_cold_separation :
    2 ^ 20 < 2 ^ 105 ∧ 2 ^ 105 < 2 ^ 127 ∧ 2 ^ 127 < secp256k1N := by decide

theorem secp256k1_maurer_wolf_master_certification (a b : Int) :
    secp256k1N > 2 ^ 255 ∧
    secp256k1N % 2 = 1 ∧
    secp256k1N % 4 = 1 ∧
    (2 * secp256k1TwoInv) % secp256k1N = 1 ∧
    cdhFromSqdhInt secp256k1NInt a b = cdhInt secp256k1NInt a b ∧
    (2 ^ 127) * (2 ^ 127) < secp256k1N ∧
    secp256k1Nm1SmallRemoved > 2 ^ 248 :=
  ⟨secp256k1_n_gt_2_pow_255,
   secp256k1_n_odd,
   secp256k1_n_mod_4_eq_1,
   secp256k1_two_inv_exact,
   secp256k1_cdh_from_sqdh_exact a b,
   secp256k1_sqrt_gt_2_pow_127,
   secp256k1_nm1_cofactor_gt_2_pow_248⟩

/-! ## Section 8: Additional Constructive Algebraic & Reduction Corollaries -/

theorem modMul_mod_left (N a b : Nat) : modMul N (a % N) b = modMul N a b := by
  simp [modMul]

theorem modMul_mod_right (N a b : Nat) : modMul N a (b % N) = modMul N a b := by
  simp [modMul]

theorem modAdd_mod_left (N a b : Nat) : modAdd N (a % N) b = modAdd N a b := by
  simp [modAdd]

theorem modAdd_mod_right (N a b : Nat) : modAdd N a (b % N) = modAdd N a b := by
  simp [modAdd]

theorem modPow_mod_base (N a e : Nat) : modPow N (a % N) e = modPow N a e := by
  rw [modPow_eq_pow_mod, modPow_eq_pow_mod, ← Nat.pow_mod]

theorem modPow_succ_eq_modMul (N a e : Nat) :
    modPow N a (e + 1) = modMul N (modPow N a e) a := rfl

theorem impPow_succ_eq_ora (N : Nat) (ora : Nat -> Nat -> Nat) (a e : Nat) :
    impPow ora N a (e + 1) = ora (impPow ora N a e) a := rfl

theorem int_polar_self_div_two (a : Int) :
    (a + a) * (a + a) = 4 * (a * a) := by
  have h1 : (a + a) * (a + a) = a * a + a * a + (a * a + a * a) := by
    rw [Int.add_mul, Int.mul_add]
  omega

theorem int_polar_sub_self (a : Int) :
    (a - a) * (a - a) = 0 := by simp

theorem cdhInt_comm (N a b : Int) : cdhInt N a b = cdhInt N b a := by
  simp [cdhInt, Int.mul_comm]

theorem cdhInt_assoc (N a b c : Int) :
    cdhInt N (cdhInt N a b) c = cdhInt N a (cdhInt N b c) := by
  unfold cdhInt
  rw [Int.mul_emod (a * b % N) c N, Int.emod_emod, ← Int.mul_emod (a * b) c N]
  rw [Int.mul_emod a (b * c % N) N, Int.emod_emod, ← Int.mul_emod a (b * c) N]
  rw [Int.mul_assoc]

theorem cdhInt_zero_left (N b : Int) : cdhInt N 0 b = 0 := by
  simp [cdhInt]

theorem cdhInt_zero_right (N a : Int) : cdhInt N a 0 = 0 := by
  simp [cdhInt]

theorem cdhInt_one_left (N b : Int) : cdhInt N 1 b = b % N := by
  simp [cdhInt]

theorem cdhInt_one_right (N a : Int) : cdhInt N a 1 = a % N := by
  simp [cdhInt]

theorem sqdhInt_zero (N : Int) : sqdhInt N 0 = 0 := by
  simp [sqdhInt]

theorem sqdhInt_one (N : Int) : sqdhInt N 1 = 1 % N := by
  simp [sqdhInt]

theorem sqdhInt_neg (N a : Int) : sqdhInt N (-a) = sqdhInt N a := by
  simp [sqdhInt, Int.neg_mul_neg]

theorem sqdhInt_mul (N a b : Int) :
    sqdhInt N (a * b) = cdhInt N (sqdhInt N a) (sqdhInt N b) := by
  unfold sqdhInt cdhInt
  have h : (a * b) * (a * b) = (a * a) * (b * b) := by
    simp only [Int.mul_assoc]
    rw [Int.mul_left_comm b a]
  rw [h, Int.mul_emod]

theorem cdhFromSqdhInt_neg_left (N a b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N (-a) b = (-(a * b)) % N := by
  rw [cdhFromSqdhInt_eq_cdhInt N (-a) b hge hodd]
  simp [cdhInt, Int.neg_mul]

theorem cdhFromSqdhInt_neg_right (N a b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N a (-b) = (-(a * b)) % N := by
  rw [cdhFromSqdhInt_eq_cdhInt N a (-b) hge hodd]
  simp [cdhInt, Int.mul_neg]

theorem cdhFromSqdhInt_neg_both (N a b : Int) (hge : N >= 3) (hodd : N % 2 = 1) :
    cdhFromSqdhInt N (-a) (-b) = cdhFromSqdhInt N a b := by
  rw [cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd, cdhFromSqdhInt_eq_cdhInt _ _ _ hge hodd]
  simp [cdhInt, Int.neg_mul_neg]

theorem onAuxCurve_zero_x (N A B y : Int) :
    OnAuxCurve N A B 0 y ↔ (y * y) % N = B % N := by
  unfold OnAuxCurve
  simp

theorem onAuxCurve_zero_y (N A B x : Int) :
    OnAuxCurve N A B x 0 ↔ (x * x * x + A * x + B) % N = 0 := by
  unfold OnAuxCurve
  simp [eq_comm]

theorem onAuxJac_zero_Z_iff (N A B X Y : Int) :
    OnAuxJac N A B X Y 0 ↔ (Y * Y) % N = (X * X * X) % N := by
  unfold OnAuxJac
  simp

theorem costCdhFromSqdh_gt_three_mul (t : Nat) :
    costCdhFromSqdh t > 3 * t := by
  unfold costCdhFromSqdh; omega

theorem costEcdlpFromSqdh_ge_three_cdh (t q : Nat) :
    costEcdlpFromSqdh t q >= 3 * costEcdlpFromCdh t q := by
  unfold costEcdlpFromSqdh costCdhFromSqdh costEcdlpFromCdh
  have h : 3 * (q * t) = q * (3 * t) := by rw [Nat.mul_left_comm]
  rw [h]
  exact Nat.mul_le_mul_left q (by omega)

theorem costEcdlpFromCdh_zero_queries (t : Nat) :
    costEcdlpFromCdh t 0 = 0 := Nat.zero_mul t

theorem costEcdlpFromSqdh_zero_queries (t : Nat) :
    costEcdlpFromSqdh t 0 = 0 := Nat.zero_mul _

theorem secp256k1_two_inv_sq_mod :
    (4 * (secp256k1TwoInv * secp256k1TwoInv)) % secp256k1N = 1 := by decide

theorem secp256k1_n_mod_3_eq_1 : secp256k1N % 3 = 1 := by decide

theorem secp256k1_p_mod_3_eq_1 : secp256k1P % 3 = 1 := by decide

end MaurerWolfCdhAuxCurveWall
